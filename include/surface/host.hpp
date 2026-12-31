#pragma once

#include <surface/surface.hpp>

namespace surface {

// The adapter declares access each frame. Read and write callbacks are separate. Writes are disabled by default.
struct HostAccess {
    bool readPositions{}, readNormals{}, writePose{}, writeOffsets{};
};
enum class HostState {
    MissingPositions, MissingNormals, MissingWriter, Inactive,
    ReadOnly, Accepted, Rejected
};
using WritePose = bool (*)(void*, const Alignment&);
using InspectContacts = void (*)(void*, std::span<const Result>);

struct HostAlignment {
    HostState state{HostState::Inactive};
    Alignment proposal{};
};
struct HostStep {
    HostState state{HostState::Inactive};
    StepInfo step{};
    Modules used = Modules::coreOnly();
    bool computed{};
};

// A supplied contour is the sole alignment target. Disabling ContourFit suppresses the proposal without selecting a substitute.
// The contour guides alignment only. It registers no new contact region with the core.
// Only Suggested attempts a write. After accepting it, the host must resubmit the pose that actually took effect.
[[nodiscard]] HostAlignment alignHost(HostAccess access, Modules settings, const Frame& frame,
    const Pose& target, const Pose& probe, AlignmentRequest request,
    WritePose write = nullptr, void* context = nullptr, std::span<const U> orderedRing = {});

// Without offset write access, force detection only. Optionally call inspect and never call write.
// If deformation is disabled but writes are allowed, submit a full array of zero offsets to clear the last correction.
// step.accepted records core acceptance of the frame. Only state == Accepted confirms that the host accepted the write.
// Missing input or a missing declared writer clears previous contacts and returns computed=false.
[[nodiscard]] HostStep stepHost(Simulation& simulation, HostAccess access, Modules settings,
    Frame frame, std::span<const Pose> poses, Submit write = nullptr,
    void* context = nullptr, InspectContacts inspect = nullptr);

} // namespace surface
