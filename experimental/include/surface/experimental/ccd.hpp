#pragma once

#include <surface/modules.hpp>
#include <surface/vec3.hpp>
#include <array>

namespace surface::experimental {

// Interpolate vertices linearly between poses of one instance with unchanged topology. The caller selects candidate pairs.
struct VertexMotion { Vec3 previous, current; };
using MovingEdge = std::array<VertexMotion, 2>;
using MovingTriangle = std::array<VertexMotion, 3>;

struct SweepOptions {
    double gap{};                   // Combined thickness of both sides in meters
    double timeTolerance{1.e-4};    // Fraction of a frame in [1e-9, 1]
    unsigned maxEvaluations{64};    // Maximum distance queries per pair, at least 2
};

enum class SweepState {
    Invalid, Clear, InitialContact, Contact, Possible, BudgetLimit, Disabled
};

struct SweepResult {
    SweepState state{SweepState::Invalid};
    // The interval [0, begin) is clear. Contact has a sampled hit in [begin, end].
    // Possible identifies the earliest unresolved interval. A later hit remains possible.
    // BudgetLimit leaves [begin, 1] unresolved. Never treat Possible or BudgetLimit as clear.
    double begin{}, end{};
    // All states except Disabled, Invalid and Clear include a sample. Contact may occur at a different time from sampleTime.
    double sampleTime{}, distance{};
    Vec3d pointA{}, pointB{};
    unsigned evaluations{};
};

// Estimate time and contact points with conservative floating-point bounds. Leave poses unchanged. No exact root solve.
[[nodiscard]] SweepResult sweepVertexFace(const VertexMotion& point,
    const MovingTriangle& face, SweepOptions options = {}) noexcept;
[[nodiscard]] SweepResult sweepEdgeEdge(const MovingEdge& first,
    const MovingEdge& second, SweepOptions options = {}) noexcept;

// Disabled skips detection. On resuming, supply consecutive valid poses without bridging the disabled interval.
[[nodiscard]] inline SweepResult sweepVertexFaceIfEnabled(const Modules& modules,
        const VertexMotion& point, const MovingTriangle& face, SweepOptions options = {}) noexcept {
    if (!modules.enabled(Module::CCD)) return {SweepState::Disabled};
    return sweepVertexFace(point, face, options);
}
[[nodiscard]] inline SweepResult sweepEdgeEdgeIfEnabled(const Modules& modules,
        const MovingEdge& first, const MovingEdge& second, SweepOptions options = {}) noexcept {
    if (!modules.enabled(Module::CCD)) return {SweepState::Disabled};
    return sweepEdgeEdge(first, second, options);
}

} // namespace surface::experimental
