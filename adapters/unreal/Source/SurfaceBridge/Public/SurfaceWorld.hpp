#pragma once

#if __has_include("../../../ThirdParty/include/surface_bridge.h")
# include "../../../ThirdParty/include/surface_bridge.h"
#elif __has_include("../../../../native/surface_bridge.h")
# include "../../../../native/surface_bridge.h"
#else
# include <surface_bridge.h>
#endif
#include <vector>

namespace SurfaceBridge {

// Each world owns one native handle. Use centimeters and seconds. Submit each frame serially.
class FWorld final
{
public:
    explicit FWorld(bool Enabled = true)
        : Handle(Enabled && sc_version() == SC_ABI ? sc_create(SC_UNREAL) : nullptr) {}
    ~FWorld() { if (Handle) sc_destroy(Handle); }
    FWorld(const FWorld&) = delete;
    FWorld& operator=(const FWorld&) = delete;
    bool IsValid() const { return Handle != nullptr; }

    int Reset() { return Handle ? sc_reset(Handle) : SC_STATE; }
    int Unbind(uint64_t Instance) { return Handle ? sc_unbind(Handle, Instance) : SC_STATE; }

    int Bind(uint64_t Instance, const ScNode* Nodes, uint32_t Count,
             const ScEdge* Edges = nullptr, uint32_t EdgeCount = 0)
    {
        return Handle ? sc_bind(Handle, Instance, Nodes, Count, Edges, EdgeCount) : SC_STATE;
    }
    int Bind(uint64_t Instance, const std::vector<ScNode>& Nodes,
             const std::vector<ScEdge>& Edges = {})
    {
        if (Nodes.size() > 65534u || Edges.size() > UINT32_MAX) return SC_COUNT;
        return Bind(Instance, Nodes.data(), uint32_t(Nodes.size()), Edges.data(), uint32_t(Edges.size()));
    }
    int Faces(uint64_t Instance, const ScFace* Triangles, uint32_t Count)
    {
        return Handle ? sc_faces(Handle, Instance, Triangles, Count) : SC_STATE;
    }
    int Faces(uint64_t Instance, const std::vector<ScFace>& Triangles)
    {
        if (Triangles.size() > UINT32_MAX) return SC_COUNT;
        return Faces(Instance, Triangles.data(), uint32_t(Triangles.size()));
    }

    // Stage each instance once per frame. Ordinary contact requires different Owner values.
    int Stage(uint64_t Owner, uint64_t Instance, const ScVec* Positions, const ScVec* Normals, uint32_t Count)
    {
        return Handle ? sc_stage(Handle, Owner, Instance, Positions, Normals, Count) : SC_STATE;
    }
    int Stage(uint64_t Owner, uint64_t Instance, const std::vector<ScVec>& Positions,
              const std::vector<ScVec>& Normals)
    {
        if (Positions.size() != Normals.size() || Positions.size() > 65534u) return SC_COUNT;
        return Stage(Owner, Instance, Positions.data(), Normals.data(), uint32_t(Positions.size()));
    }
    int Solve(uint64_t Session, uint64_t Tick, uint64_t CapturedNs, float Dt,
              uint32_t Flags = SC_DEFAULT_FLAGS, ScStats* Stats = nullptr)
    {
        ScStats Discard{};
        return Handle ? sc_solve(Handle, Session, Tick, CapturedNs, Dt, Flags, Stats ? Stats : &Discard)
                      : SC_STATE;
    }

    // Read fills an array sized to the bound vertex count. Fit changes only the caller's offsets and preserves the native baseline.
    int Read(uint64_t Instance, ScVec* Offsets, uint32_t Count)
    {
        return Handle ? sc_read(Handle, Instance, Offsets, Count) : SC_STATE;
    }
    int Read(uint64_t Instance, std::vector<ScVec>& Offsets)
    {
        if (Offsets.size() > 65534u) return SC_COUNT;
        return Read(Instance, Offsets.data(), uint32_t(Offsets.size()));
    }
    int Fit(uint64_t Instance, const ScCapsule& Capsule, const uint32_t* Active, uint32_t ActiveCount,
            ScVec* Offsets, uint32_t Count, ScFit& Report)
    {
        return Handle ? sc_fit(Handle, Instance, &Capsule, Active, ActiveCount, Offsets, Count, &Report)
                      : SC_STATE;
    }
    int Fit(uint64_t Instance, const ScCapsule& Capsule, const std::vector<uint32_t>& Active,
            std::vector<ScVec>& Offsets, ScFit& Report)
    {
        if (Active.size() > 4096u) return SC_BUDGET;
        if (Offsets.size() > 65534u) return SC_COUNT;
        return Fit(Instance, Capsule, Active.data(), uint32_t(Active.size()),
                   Offsets.data(), uint32_t(Offsets.size()), Report);
    }

    // Use local XYZ axes. Modes 0, 1, 2 and 3 select off, translation, rotation or both. Use centimeters and radians.
    int Motion(uint64_t Instance, uint64_t Control, uint32_t Flags,
               const ScDrive& Drive, ScMotion& Result)
    {
        if (!Control || Flags > uint32_t(SC_LINEAR | SC_ANGULAR)) return SC_INVALID;
        return Handle ? sc_motion(Handle, Instance, Control, Flags, &Drive, &Result) : SC_STATE;
    }

    // Pass true only after accepting all results. Pass false to discard the batch on rejection, cancellation or failure.
    int Finish(bool Accepted) { return Handle ? sc_finish(Handle, Accepted ? 1 : 0) : SC_STATE; }

private:
    ScWorld* Handle;
};

} // namespace SurfaceBridge
