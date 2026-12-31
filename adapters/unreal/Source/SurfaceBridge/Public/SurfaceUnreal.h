#pragma once

#include "CoreMinimal.h"
#include "SurfaceWorld.hpp"

namespace SurfaceBridge {

// Each group of instances shares one world. The host keeps the original pose and submits the final mesh.
class SURFACEBRIDGE_API FMeshWorld final
{
public:
    FMeshWorld();
    ~FMeshWorld();
    bool IsValid() const { return World.IsValid(); }
    int Reset();
    int Bind(uint64 Instance, const TArray<ScNode>& Nodes, const TArray<ScEdge>& Edges = {});
    int Faces(uint64 Instance, const TArray<ScFace>& Triangles);
    int Unbind(uint64 Instance);

    // Use one world origin per frame. Specify node radii and fitting limits in world-space centimeters.
    int BeginFrame(const FVector& CommonOrigin);
    int Stage(uint64 Owner, uint64 Instance, const FTransform& LocalToWorld,
              const TArray<FVector>& LocalPositions, const TArray<FVector>& LocalNormals);
    int Solve(uint64 Session, uint64 Tick, uint64 CapturedNs, float Dt,
              uint32 Flags = SC_DEFAULT_FLAGS, ScStats* Stats = nullptr);
    int Read(uint64 Instance, TArray<ScVec>& WorldOffsets);

    // Fit can run repeatedly after Read. Use absolute world positions for endpoints and world-space vectors for offsets.
    int Fit(uint64 Instance, const FVector& WorldStart, const FVector& WorldEnd,
            float RadiusCm, float MaxCorrectionCm, uint32 Passes, uint32 MaxFaces,
            const TArray<uint32>& Active, TArray<ScVec>& WorldOffsets, ScFit& Report);
    // Reuse the undeformed vertices supplied to Stage. Replace OutLocal only on success.
    int ToLocal(uint64 Instance, const TArray<FVector>& LocalPositions,
                const TArray<ScVec>& WorldOffsets, TArray<FVector>& OutLocal);
    // Use a nonzero control point ID. Returns a local offset in centimeters and a rotation vector in radians without modifying the object.
    int Motion(uint64 Instance, uint64 Control, uint32 Flags, const ScDrive& Drive, ScMotion& Result);
    int Finish(bool Accepted);

private:
    struct FPose
    {
        FTransform Transform;
        int32 Count;
    };

    FWorld World;
    FVector Origin = FVector::ZeroVector;
    TMap<uint64, FPose> Poses;
    TArray<ScVec> Positions;
    TArray<ScVec> Normals;
    TArray<FVector> LocalScratch;
    bool bInFrame = false;
    bool bSolved = false;
};

} // namespace SurfaceBridge
