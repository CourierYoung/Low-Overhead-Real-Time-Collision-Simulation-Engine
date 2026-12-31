using System;
using System.Collections.Generic;
using UnityEngine;
using Object = UnityEngine.Object;

namespace SurfaceCollision
{
    public struct UnityMotion
    {
        public Vector3 Translation, RotationRadians, LinearVelocity, AngularVelocity;

        private static Vector3 Vector(ScVec v) { return new Vector3(v.X, v.Y, v.Z); }

        internal UnityMotion(ScMotion result)
        {
            Translation = Vector(result.Translation);
            RotationRadians = Vector(result.Rotation);
            LinearVelocity = Vector(result.LinearVelocity);
            AngularVelocity = Vector(result.AngularVelocity);
        }
    }

    // Call on the Unity main thread. Treat shared meshes as read-only and keep captured poses separate from deformed output.
    public sealed class UnitySurface : IDisposable
    {
        private readonly CollisionWorld world;
        private readonly ulong instance;
        private object registration;
        private bool disposed;
        private Mesh source, baked, output;
        private ScVec[] positions, normals, offsets;
        private readonly List<Vector3> baseline = new List<Vector3>();
        private readonly List<Vector3> localNormals = new List<Vector3>();
        private readonly List<Vector3> corrected = new List<Vector3>();
        private Matrix4x4 toLocal;
        private ulong stagedBatch, readBatch;

        public UnitySurface(CollisionWorld world, ulong instance, Mesh source,
                            float radius, float inverseMass = 1f, bool enableFit = false)
            : this(world, instance, source, Uniform(source, radius, inverseMass), enableFit) { }

        public UnitySurface(CollisionWorld world, ulong instance, Mesh source,
                            ScNode[] nodes, bool enableFit = false)
        {
            this.world = world ?? throw new ArgumentNullException(nameof(world));
            this.instance = instance;
            if (world.Registration(instance) != null)
                throw new InvalidOperationException("This instance is already bound. Call Replace to change the model.");
            Replace(source, nodes, enableFit);
        }

        private static int Count(Mesh mesh)
        {
            if (!mesh) throw new ArgumentNullException(nameof(mesh));
            if (!mesh.isReadable)
                throw new ArgumentException("Enable Read/Write on the source mesh.", nameof(mesh));
            int count = mesh.vertexCount;
            if (count < 1 || count > 65534)
                throw new ArgumentException("A mesh must contain between 1 and 65534 vertices.", nameof(mesh));
            return count;
        }

        private static ScNode[] Uniform(Mesh mesh, float radius, float inverseMass)
        {
            var nodes = new ScNode[Count(mesh)];
            var node = new ScNode(radius, inverseMass);
            for (int i = 0; i < nodes.Length; ++i) nodes[i] = node;
            return nodes;
        }

        private static void AddEdge(uint a, uint b, HashSet<ulong> seen, List<ScEdge> edges)
        {
            if (a > b) { uint swap = a; a = b; b = swap; }
            if (seen.Add(((ulong)a << 32) | b)) edges.Add(new ScEdge(a, b));
        }

        public void Replace(Mesh mesh, float radius, float inverseMass = 1f, bool enableFit = false)
        {
            Replace(mesh, Uniform(mesh, radius, inverseMass), enableFit);
        }

        // Rebind only when the mesh, topology or node properties change. Register faces only when fitting is needed.
        public void Replace(Mesh mesh, ScNode[] nodes, bool enableFit = false)
        {
            CheckOwner();
            if (world.HasPendingFrame) throw new InvalidOperationException("Finish the current frame first.");
            int count = Count(mesh);
            if (mesh == output || mesh == baked)
                throw new ArgumentException("The temporary mesh cannot be used as input.", nameof(mesh));
            if (nodes == null || nodes.Length != count)
                throw new ArgumentException("The node count must match the mesh vertex count.", nameof(nodes));

            for (int i = 0; i < mesh.subMeshCount; ++i)
                if (mesh.GetTopology(i) != MeshTopology.Triangles)
                    throw new ArgumentException("Only triangle meshes are supported.", nameof(mesh));

            var triangles = mesh.triangles;
            var seen = new HashSet<ulong>();
            var edges = new List<ScEdge>();
            var faces = enableFit ? new List<ScFace>(triangles.Length / 3) : null;
            for (int i = 0; i < triangles.Length; i += 3)
            {
                uint a = (uint)triangles[i], b = (uint)triangles[i + 1], c = (uint)triangles[i + 2];
                if (a >= count || b >= count || c >= count)
                    throw new ArgumentException("A triangle references an invalid vertex.", nameof(mesh));
                if (a == b || b == c || c == a) continue;
                AddEdge(a, b, seen, edges);
                AddEdge(b, c, seen, edges);
                AddEdge(c, a, seen, edges);
                if (enableFit) faces.Add(new ScFace(a, b, c));
            }
            if (enableFit && (faces.Count == 0 || faces.Count > 4 * count + 1024))
                throw new ArgumentException("The usable triangle count is outside the range supported for local fitting.", nameof(mesh));

            var nextPositions = new ScVec[count];
            var nextNormals = new ScVec[count];
            var nextOffsets = new ScVec[count];
            world.Bind(instance, nodes, edges.ToArray());
            registration = world.Registration(instance);
            ReleaseMeshes();
            source = null;
            try
            {
                if (enableFit) world.Faces(instance, faces.ToArray());
            }
            catch
            {
                world.Unbind(instance);
                registration = null;
                throw;
            }
            source = mesh;
            positions = nextPositions;
            normals = nextNormals;
            offsets = nextOffsets;
            stagedBatch = readBatch = 0;
        }

        private void CheckOwner()
        {
            if (disposed || world.IsDisposed) throw new ObjectDisposedException(nameof(UnitySurface));
            if (!ReferenceEquals(world.Registration(instance), registration))
                throw new InvalidOperationException("Another caller changed the binding for this instance.");
        }

        // Use the same commonOrigin for every participant. Ordinary contact requires different owners.
        public void Stage(ulong owner, Transform transform, Vector3 commonOrigin)
        {
            try
            {
                CheckOwner();
                if (!transform) throw new ArgumentNullException(nameof(transform));
                Capture(owner, source, transform.localToWorldMatrix, commonOrigin);
            }
            catch { world.Cancel(); throw; }
        }

        public void Stage(ulong owner, SkinnedMeshRenderer renderer, Vector3 commonOrigin)
        {
            try
            {
                CheckOwner();
                if (!renderer) throw new ArgumentNullException(nameof(renderer));
                if (!source || renderer.sharedMesh != source)
                    throw new InvalidOperationException("The skinned mesh has changed. Call Replace.");
                if (!baked)
                {
                    baked = new Mesh();
                    baked.MarkDynamic();
                }
                // BakeMesh omits Transform scale by default. Apply it once in the matrix below.
                renderer.BakeMesh(baked);
                Capture(owner, baked, renderer.transform.localToWorldMatrix, commonOrigin);
            }
            catch { world.Cancel(); throw; }
        }

        private void Capture(ulong owner, Mesh mesh, Matrix4x4 toCommon, Vector3 origin)
        {
            if (!mesh) throw new InvalidOperationException("The source mesh is no longer available.");
            mesh.GetVertices(baseline);
            mesh.GetNormals(localNormals);
            if (baseline.Count != positions.Length || localNormals.Count != positions.Length)
                throw new InvalidOperationException("The vertex count changed or the normals are incomplete.");

            toCommon.m03 -= origin.x;
            toCommon.m13 -= origin.y;
            toCommon.m23 -= origin.z;
            float det = toCommon.determinant;
            if (det == 0f || float.IsNaN(det) || float.IsInfinity(det))
                throw new InvalidOperationException("The mesh transform is not invertible.");
            toLocal = toCommon.inverse;
            var normalMatrix = toLocal.transpose;
            for (int i = 0; i < positions.Length; ++i)
            {
                Vector3 p = toCommon.MultiplyPoint3x4(baseline[i]);
                Vector3 n = normalMatrix.MultiplyVector(localNormals[i]);
                float length = n.magnitude;
                if (!(length > 0f) || float.IsInfinity(length))
                    throw new InvalidOperationException("The mesh contains invalid normals.");
                positions[i] = new ScVec(p.x, p.y, p.z);
                normals[i] = new ScVec(n.x / length, n.y / length, n.z / length);
            }
            world.Stage(owner, instance, positions, normals);
            stagedBatch = world.Batch;
            readBatch = 0;
        }

        private void Read()
        {
            CheckOwner();
            if (!world.IsSolved || stagedBatch == 0 || world.Batch != stagedBatch)
                throw new InvalidOperationException("No solver result is available for this mesh in the current frame.");
            if (readBatch == stagedBatch) return;
            world.Read(instance, offsets);
            readBatch = stagedBatch;
        }

        // Use the Stage origin for the capsule and supply lengths in meters. Write back only after all fits succeed.
        public ScFit Fit(ScCapsule capsule, uint[] active)
        {
            try
            {
                Read();
                return world.Fit(instance, capsule, active, offsets);
            }
            catch { world.Cancel(); throw; }
        }

        // Use the same local axes as drive. RotationRadians is an axis-angle vector. This call leaves the Transform unchanged.
        public UnityMotion Motion(ulong control, MotionFlags flags, ScDrive drive)
        {
            try
            {
                CheckOwner();
                if (!world.IsSolved || stagedBatch == 0 || stagedBatch != world.Batch)
                    throw new InvalidOperationException("No solver result is available for this mesh in the current frame.");
                return new UnityMotion(world.Motion(instance, control, flags, drive));
            }
            catch { world.Cancel(); throw; }
        }

        private Vector3 LocalOffset(int index)
        {
            ScVec d = offsets[index];
            return toLocal.MultiplyVector(new Vector3(d.X, d.Y, d.Z));
        }

        public void ReadLocalOffsets(Vector3[] destination)
        {
            try
            {
                Read();
                if (destination == null || destination.Length != offsets.Length)
                    throw new ArgumentException("The offset array length must match the vertex count.", nameof(destination));
                for (int i = 0; i < offsets.Length; ++i) destination[i] = LocalOffset(i);
            }
            catch { world.Cancel(); throw; }
        }

        // This instance owns the copy until Replace or Dispose. Use the skinned output with a MeshFilter in the same space.
        public Mesh CreateDynamicMesh()
        {
            CheckOwner();
            if (!source) throw new InvalidOperationException("The source mesh is no longer available.");
            if (!output)
            {
                output = Object.Instantiate(source);
                output.MarkDynamic();
            }
            return output;
        }

        public void WriteTo(Mesh target, bool recalculateNormals = true)
        {
            try
            {
                Read();
                if (!target || target != output || target == source || target.vertexCount != offsets.Length)
                    throw new ArgumentException("Pass the separate mesh returned by CreateDynamicMesh.", nameof(target));
                corrected.Clear();
                for (int i = 0; i < offsets.Length; ++i)
                    corrected.Add(baseline[i] + LocalOffset(i));
                target.SetVertices(corrected);
                if (recalculateNormals) target.RecalculateNormals();
                else target.SetNormals(localNormals);
                target.RecalculateBounds();
            }
            catch { world.Cancel(); throw; }
        }

        private static void Release(ref Mesh mesh)
        {
            if (!mesh) return;
            if (Application.isPlaying) Object.Destroy(mesh);
            else Object.DestroyImmediate(mesh);
            mesh = null;
        }

        private void ReleaseMeshes()
        {
            Release(ref baked);
            Release(ref output);
        }

        public void Dispose()
        {
            if (disposed) return;
            if (registration != null && ReferenceEquals(world.Registration(instance), registration))
            {
                world.Cancel();
                world.Unbind(instance);
            }
            ReleaseMeshes();
            disposed = true;
        }
    }
}
