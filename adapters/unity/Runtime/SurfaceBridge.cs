using System;
using System.Collections.Generic;
using System.Runtime.InteropServices;

namespace SurfaceCollision
{
    [Flags]
    public enum CollisionFlags : uint
    {
        DetectionOnly = 0, SoftBody = 1, PressureSpread = 2, Damping = 4,
        DistanceConstraints = 8, Parallel = 16, Timing = 32, Sampling = 64, Default = 127
    }

    public enum BridgeError
    {
        Invalid = 1, State = 2, Unknown = 3, Count = 4, Internal = 5, Budget = 6
    }

    public sealed class BridgeException : InvalidOperationException
    {
        public BridgeError Code { get; private set; }
        internal BridgeException(int code) : base("surface_bridge: " + (BridgeError)code)
        {
            Code = (BridgeError)code;
        }
    }

    // Match the natural alignment in surface_bridge.h. Unity lengths are in meters.
    [StructLayout(LayoutKind.Sequential)]
    public struct ScVec
    {
        public float X, Y, Z;
        public ScVec(float x, float y, float z) { X = x; Y = y; Z = z; }
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScNode
    {
        public float Radius, InverseMass;
        public ScNode(float radius, float inverseMass = 1f) { Radius = radius; InverseMass = inverseMass; }
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScEdge
    {
        public uint A, B;
        public ScEdge(uint a, uint b) { A = a; B = b; }
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScFace
    {
        public uint A, B, C;
        public ScFace(uint a, uint b, uint c) { A = a; B = b; C = c; }
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScCapsule
    {
        public ScVec Start, End;
        public float Radius, MaxCorrection;
        public uint Passes, MaxFaces;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScStats
    {
        public ulong DetectNs, SolveNs, TotalNs;
        public uint Contacts, ActiveEdges;
        public float MaxDepth, MaxOffset;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScFit
    {
        public uint Faces, Changed;
        public float BeforeDepth, AfterDepth, MaxCorrection;
    }

    [Flags]
    public enum MotionFlags : uint
    {
        None = 0, Linear = 1, Angular = 2, Both = Linear | Angular
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScChannel
    {
        public float FrequencyHz, DampingRatio;
        public ScVec Lower, Upper, Acceleration;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScDrive
    {
        public ScChannel Linear, Angular;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct ScMotion
    {
        public ScVec Translation, Rotation, LinearVelocity, AngularVelocity;
    }

    internal static class Native
    {
        private const string Dll = "surface_bridge";
        private const CallingConvention Cdecl = CallingConvention.Cdecl;

        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern uint sc_version();
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern IntPtr sc_create(uint coordinates);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern void sc_destroy(IntPtr world);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_reset(IntPtr world);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_bind(IntPtr world, ulong instance, [In] ScNode[] nodes,
                                           uint count, [In] ScEdge[] edges, uint edgeCount);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_unbind(IntPtr world, ulong instance);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_stage(IntPtr world, ulong owner, ulong instance,
            [In] ScVec[] positions, [In] ScVec[] normals, uint count);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_solve(IntPtr world, ulong session, ulong tick, ulong capturedNs,
            float dt, CollisionFlags flags, out ScStats stats);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_read(IntPtr world, ulong instance, [Out] ScVec[] offsets, uint count);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_finish(IntPtr world, int accepted);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_faces(IntPtr world, ulong instance, [In] ScFace[] faces, uint count);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_fit(IntPtr world, ulong instance, [In] ref ScCapsule capsule,
            [In] uint[] active, uint activeCount, [In, Out] ScVec[] offsets, uint count, out ScFit fit);
        [DllImport(Dll, CallingConvention = Cdecl, ExactSpelling = true)]
        internal static extern int sc_motion(IntPtr world, ulong instance, ulong control,
            MotionFlags flags, [In] ref ScDrive drive, out ScMotion result);
    }

    // Use one thread. Stage all participants, call Solve once, then call Finish(true) only after all reads and writes succeed.
    // Call Cancel on failure. Input and native solver errors also cancel the batch.
    public sealed class CollisionWorld : IDisposable
    {
        private IntPtr handle;
        private readonly Dictionary<ulong, object> bindings = new Dictionary<ulong, object>();
        internal ulong Batch { get; private set; }
        public bool HasPendingFrame { get; private set; }
        public bool IsSolved { get; private set; }
        public bool IsDisposed { get { return handle == IntPtr.Zero; } }

        public CollisionWorld()
        {
            if (Native.sc_version() != 1) throw new NotSupportedException("Incompatible surface_bridge version.");
            handle = Native.sc_create(1);
            if (IsDisposed) throw new InvalidOperationException("Could not create the collision world.");
        }

        ~CollisionWorld() { Release(); }

        private void Release()
        {
            IntPtr old = handle;
            handle = IntPtr.Zero;
            HasPendingFrame = IsSolved = false;
            if (old != IntPtr.Zero) Native.sc_destroy(old);
        }

        public void Dispose()
        {
            Release();
            bindings.Clear();
            GC.SuppressFinalize(this);
        }

        private IntPtr Handle
        {
            get
            {
                if (IsDisposed) throw new ObjectDisposedException(nameof(CollisionWorld));
                return handle;
            }
        }

        private void Check(int code)
        {
            GC.KeepAlive(this);
            if (code != 0) throw new BridgeException(code);
        }

        private void RequireIdle()
        {
            if (HasPendingFrame) throw new InvalidOperationException("Finish the current frame before changing bindings.");
        }

        internal object Registration(ulong instance)
        {
            object token;
            return bindings.TryGetValue(instance, out token) ? token : null;
        }

        public void Bind(ulong instance, ScNode[] nodes, ScEdge[] edges = null)
        {
            RequireIdle();
            if (nodes == null || nodes.Length == 0 || nodes.Length > 65534)
                throw new ArgumentOutOfRangeException(nameof(nodes));
            // Rebinding replaces the model and clears its registered fitting faces.
            var token = new object();
            Check(Native.sc_bind(Handle, instance, nodes, (uint)nodes.Length, edges,
                                 edges == null ? 0u : (uint)edges.Length));
            bindings[instance] = token;
        }

        public void Faces(ulong instance, ScFace[] faces)
        {
            RequireIdle();
            if (faces == null) throw new ArgumentNullException(nameof(faces));
            Check(Native.sc_faces(Handle, instance, faces, (uint)faces.Length));
        }

        public void Unbind(ulong instance)
        {
            RequireIdle();
            Check(Native.sc_unbind(Handle, instance));
            bindings.Remove(instance);
        }

        public void Reset()
        {
            Check(Native.sc_reset(Handle));
            HasPendingFrame = IsSolved = false;
        }

        public void Stage(ulong owner, ulong instance, ScVec[] positions, ScVec[] normals)
        {
            try
            {
                if (positions == null || normals == null || positions.Length != normals.Length)
                    throw new ArgumentException("Positions and normals must have the same number of elements.");
                Check(Native.sc_stage(Handle, owner, instance, positions, normals, (uint)positions.Length));
                if (!HasPendingFrame) ++Batch;
                HasPendingFrame = true;
            }
            catch { Cancel(); throw; }
        }

        public ScStats Solve(ulong session, ulong tick, ulong capturedNs, float dt,
                             CollisionFlags flags = CollisionFlags.Default)
        {
            try
            {
                ScStats stats;
                Check(Native.sc_solve(Handle, session, tick, capturedNs, dt, flags, out stats));
                if (!HasPendingFrame) ++Batch;
                HasPendingFrame = IsSolved = true;
                return stats;
            }
            catch { Cancel(); throw; }
        }

        public void Read(ulong instance, ScVec[] offsets)
        {
            try
            {
                if (offsets == null) throw new ArgumentNullException(nameof(offsets));
                Check(Native.sc_read(Handle, instance, offsets, (uint)offsets.Length));
            }
            catch { Cancel(); throw; }
        }

        // Pass all offsets returned by Read for this batch. The native call replaces only entries listed in active.
        public ScFit Fit(ulong instance, ScCapsule capsule, uint[] active, ScVec[] offsets)
        {
            try
            {
                if (active == null || active.Length > 4096) throw new ArgumentOutOfRangeException(nameof(active));
                if (offsets == null) throw new ArgumentNullException(nameof(offsets));
                ScFit fit;
                Check(Native.sc_fit(Handle, instance, ref capsule, active, (uint)active.Length,
                                    offsets, (uint)offsets.Length, out fit));
                return fit;
            }
            catch { Cancel(); throw; }
        }

        // Call per control point after Solve and before Finish. Use local XYZ axes, meters and rotation vectors in radians.
        public ScMotion Motion(ulong instance, ulong control, MotionFlags flags, ScDrive drive)
        {
            try
            {
                if (control == 0) throw new ArgumentOutOfRangeException(nameof(control));
                if ((flags & ~MotionFlags.Both) != 0) throw new ArgumentOutOfRangeException(nameof(flags));
                ScMotion result;
                Check(Native.sc_motion(Handle, instance, control, flags, ref drive, out result));
                return result;
            }
            catch { Cancel(); throw; }
        }

        public void Cancel()
        {
            if (HasPendingFrame) Finish(false);
        }

        public void Finish(bool accepted)
        {
            if (!accepted && !HasPendingFrame) return;
            if (accepted && !IsSolved)
            {
                Cancel();
                throw new InvalidOperationException("The current frame has not been solved.");
            }
            Check(Native.sc_finish(Handle, accepted ? 1 : 0));
            HasPendingFrame = IsSolved = false;
        }
    }
}
