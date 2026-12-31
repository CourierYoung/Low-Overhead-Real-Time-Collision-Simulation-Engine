#pragma once
#include <surface/local_transfer.hpp>

namespace surface {

struct ChainSphere {
    Vec3 center{};
    float radius{}; // Meters
};
struct ChainSegment {
    float stiffness{}; // Speed of return toward the pose direction, in m/s
    float drag{};      // Fraction of inertia discarded per fixed step in [0, 1]
    float hitRadius{}; // Tip radius in meters
};
struct ChainOptions {
    float frequencyHz{};     // Positive fixed-step frequency. Changing it restarts the chain from the input pose.
    U maxSubsteps{};         // Allow at least one step per frame. Drop and report excess whole steps.
    std::size_t maxChecks{}; // Per-frame limit on tip-sphere checks, including final validation
    float looseness{1};      // Positive values only. Larger values allow greater deviation from the pose direction.
    Vec3 drift{};            // External direction times speed in m/s. Integrate with the first power of the time step.
    bool useSupport{};
    float supportSeconds{};  // Time constant for following layer limits. Zero applies them immediately.
};
enum class ChainState { Advanced, Paused, Repeated, Disabled, Invalid, OutOfOrder, BudgetLimit };
struct ChainReport {
    ChainState state{ChainState::Invalid};
    std::span<const Vec3> points{}; // Root and tips, valid until the next call. Use the host pose if empty.
    U substeps{};
    std::size_t checks{};
    double maxPenetration{}; // Maximum residual penetration of output tips into candidate spheres, in meters
    double support{1};       // Smoothed fraction of permitted motion
    double droppedSeconds{};
};

// Use one instance per chain. Supply all positions in meters in the same host-local coordinate system.
class BoneChain {
public:
    // Bind segments from root to tip. Concatenate sphere indices in group order, keeping the first occurrence of each.
    // Empty candidate lists skip sphere reads. Invalid segments throw std::invalid_argument.
    void bind(std::span<const ChainSegment> segments,std::span<const U> sphereIndices={});
    // Clear history but keep bindings on interruption, teleport or rejected writeback.
    void reset() noexcept;
    // Shift the current tips once from firstSegment (zero-based) to the end, leaving the previous step unchanged.
    // Apply on the next new tick. Reject the entire shift for missing history, out-of-range indices or invalid offsets.
    [[nodiscard]] bool push(U firstSegment,Vec3 shift) noexcept;
    // pose contains the root and each segment tip before this module's deformation, for a total of segments.size()+1 points.
    // Chains may share a sphere table. Rebind after changing the index mapping.
    // With layer limits enabled, each layer supplies a fraction in (0, 1]. Smooth the minimum and use it to scale looseness.
    // Reuse results within a tick. Pauses accumulate no time. Clear history on disable, invalid input or an exceeded check budget.
    [[nodiscard]] ChainReport update(Modules modules,Frame frame,TransferKey key,
        std::span<const Vec3> pose,std::span<const ChainSphere> spheres,ChainOptions options,
        std::span<const float> layerLimits={}) noexcept;
private:
    struct Joint {
        ChainSegment segment{};
        Vec3d previous{},current{},rest{},drive{};
        double length{};
    };
    std::vector<Joint> joints_;
    std::vector<U> indices_;
    std::vector<Vec3> points_;
    TransferKey key_{};
    Id tick_{},capturedNs_{};
    float frequencyHz_{};
    double phase_{},support_{1},penetration_{};
};

} // namespace surface
