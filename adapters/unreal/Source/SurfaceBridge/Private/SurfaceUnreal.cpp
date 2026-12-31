#include "SurfaceUnreal.h"
#include "SurfaceBridgeModule.h"

#include <cfloat>

namespace SurfaceBridge {
namespace {

bool PackVector(const FVector& Value, ScVec& Out)
{
    if (Value.ContainsNaN() || Value.GetAbsMax() > FLT_MAX) return false;
    Out = {float(Value.X), float(Value.Y), float(Value.Z)};
    return true;
}

} // namespace

FMeshWorld::FMeshWorld() : World(FSurfaceBridgeModule::IsReady()) {}
FMeshWorld::~FMeshWorld() = default;

int FMeshWorld::Reset()
{
    const int Result = World.Reset();
    if (Result == SC_OK)
    {
        Poses.Reset();
        bInFrame = bSolved = false;
    }
    return Result;
}

int FMeshWorld::Bind(uint64 Instance, const TArray<ScNode>& Nodes, const TArray<ScEdge>& Edges)
{
    if (bInFrame) return SC_STATE;
    return World.Bind(Instance, Nodes.GetData(), uint32(Nodes.Num()), Edges.GetData(), uint32(Edges.Num()));
}

int FMeshWorld::Faces(uint64 Instance, const TArray<ScFace>& Triangles)
{
    if (bInFrame) return SC_STATE;
    return World.Faces(Instance, Triangles.GetData(), uint32(Triangles.Num()));
}

int FMeshWorld::Unbind(uint64 Instance)
{
    return bInFrame ? SC_STATE : World.Unbind(Instance);
}

int FMeshWorld::BeginFrame(const FVector& CommonOrigin)
{
    if (bInFrame || !World.IsValid()) return SC_STATE;
    if (CommonOrigin.ContainsNaN()) return SC_INVALID;
    Origin = CommonOrigin;
    bInFrame = true;
    return SC_OK;
}

int FMeshWorld::Stage(uint64 Owner, uint64 Instance, const FTransform& LocalToWorld,
                      const TArray<FVector>& LocalPositions, const TArray<FVector>& LocalNormals)
{
    if (!bInFrame || bSolved || Poses.Contains(Instance)) return SC_STATE;
    const int32 Count = LocalPositions.Num();
    if (Count < 1 || Count > 65534 || Count != LocalNormals.Num()) return SC_COUNT;
    if (!LocalToWorld.IsValid()) return SC_INVALID;
    const FVector Scale = LocalToWorld.GetScale3D();
    if (FMath::Abs(Scale.X) <= 1.e-8 || FMath::Abs(Scale.Y) <= 1.e-8 ||
        FMath::Abs(Scale.Z) <= 1.e-8) return SC_INVALID;

    // Subtract the shared translation in double precision before adding each point's relative position.
    const FVector Relative = LocalToWorld.GetTranslation() - Origin;
    const FQuat Rotation = LocalToWorld.GetRotation();
    const FVector InvScale(1.0 / Scale.X, 1.0 / Scale.Y, 1.0 / Scale.Z);
    Positions.Reset(Count);
    Normals.Reset(Count);
    Positions.SetNumUninitialized(Count);
    Normals.SetNumUninitialized(Count);
    for (int32 Index = 0; Index < Count; ++Index)
    {
        const FVector Point = Relative + Rotation.RotateVector(Scale * LocalPositions[Index]);
        // Transform normals with the inverse transpose to preserve the sign of mirrored scales.
        FVector Normal = Rotation.RotateVector(InvScale * LocalNormals[Index]);
        if (!Normal.Normalize(0.0) || !PackVector(Point, Positions[Index]) ||
            !PackVector(Normal, Normals[Index])) return SC_INVALID;
    }
    const int Result = World.Stage(Owner, Instance, Positions.GetData(), Normals.GetData(), uint32(Count));
    if (Result == SC_OK) Poses.Add(Instance, FPose{LocalToWorld, Count});
    return Result;
}

int FMeshWorld::Solve(uint64 Session, uint64 Tick, uint64 CapturedNs, float Dt,
                      uint32 Flags, ScStats* Stats)
{
    if (!bInFrame || bSolved || !Poses.Num()) return SC_STATE;
    const int Result = World.Solve(Session, Tick, CapturedNs, Dt, Flags, Stats);
    bSolved = Result == SC_OK;
    return Result;
}

int FMeshWorld::Read(uint64 Instance, TArray<ScVec>& WorldOffsets)
{
    if (!bSolved) return SC_STATE;
    const FPose* Pose = Poses.Find(Instance);
    if (!Pose) return SC_UNKNOWN;
    WorldOffsets.Reset(Pose->Count);
    WorldOffsets.SetNumUninitialized(Pose->Count);
    const int Result = World.Read(Instance, WorldOffsets.GetData(), uint32(Pose->Count));
    if (Result != SC_OK) WorldOffsets.Reset();
    return Result;
}

int FMeshWorld::Fit(uint64 Instance, const FVector& WorldStart, const FVector& WorldEnd,
                    float RadiusCm, float MaxCorrectionCm, uint32 Passes, uint32 MaxFaces,
                    const TArray<uint32>& Active, TArray<ScVec>& WorldOffsets, ScFit& Report)
{
    if (!bSolved) return SC_STATE;
    ScCapsule Capsule{{}, {}, RadiusCm, MaxCorrectionCm, Passes, MaxFaces};
    if (!PackVector(WorldStart - Origin, Capsule.start) || !PackVector(WorldEnd - Origin, Capsule.end))
        return SC_INVALID;
    return World.Fit(Instance, Capsule, Active.GetData(), uint32(Active.Num()),
                     WorldOffsets.GetData(), uint32(WorldOffsets.Num()), Report);
}

int FMeshWorld::ToLocal(uint64 Instance, const TArray<FVector>& LocalPositions,
                        const TArray<ScVec>& WorldOffsets, TArray<FVector>& OutLocal)
{
    if (!bSolved) return SC_STATE;
    const FPose* Pose = Poses.Find(Instance);
    if (!Pose) return SC_UNKNOWN;
    if (LocalPositions.Num() != Pose->Count || WorldOffsets.Num() != Pose->Count) return SC_COUNT;

    // Apply only inverse rotation and scale to offsets to avoid subtracting two large coordinates.
    LocalScratch.Reset(Pose->Count);
    for (int32 Index = 0; Index < Pose->Count; ++Index)
    {
        const ScVec V = WorldOffsets[Index];
        const FVector Delta = Pose->Transform.InverseTransformVector(FVector(V.x, V.y, V.z));
        const FVector Point = LocalPositions[Index] + Delta;
        if (Point.ContainsNaN()) return SC_INVALID;
        LocalScratch.Add(Point);
    }
    Swap(OutLocal, LocalScratch);
    return SC_OK;
}

int FMeshWorld::Motion(uint64 Instance, uint64 Control, uint32 Flags,
                       const ScDrive& Drive, ScMotion& Result)
{
    if (!bSolved) return SC_STATE;
    return World.Motion(Instance, Control, Flags, Drive, Result);
}

int FMeshWorld::Finish(bool Accepted)
{
    if (!bInFrame || (Accepted && !bSolved)) return SC_STATE;
    const int Result = World.Finish(Accepted);
    if (Result == SC_OK)
    {
        Poses.Reset();
        bInFrame = bSolved = false;
    }
    return Result;
}

} // namespace SurfaceBridge
