#pragma once

#include <surface/modules.hpp>
#include <surface/vec3.hpp>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace surface::experimental {

struct SubstepOptions {
    float maxStepSeconds{1.f/120.f};
    float maxTravel{.005f}; // Target travel per substep in meters. A limited budget may allow more.
    unsigned maxSubsteps{8};
    unsigned iterations{2}; // Projection iterations per substep
    std::uint64_t maxProjections{(std::numeric_limits<std::uint64_t>::max)()};
};

enum class StepState { Invalid, Paused, InsufficientBudget, Planned, Advanced, NumericalFailure, Disabled };

struct StepReport {
    StepState state{StepState::Invalid};
    unsigned substeps{};
    float stepSeconds{};
    bool capped{}; // The budget limits the number of substeps. The full frame still advances.
    std::uint64_t projections{}; // Planned reports the estimated count. Execution reports the actual calls.
};

// The host can request just the schedule. travel is the estimated maximum displacement for the frame.
[[nodiscard]] StepReport planSubsteps(float seconds, double travel,
    std::size_t constraintCount, SubstepOptions options = {}) noexcept;

[[nodiscard]] inline StepReport planSubstepsIfEnabled(const Modules& modules, float seconds,
        double travel, std::size_t constraintCount, SubstepOptions options = {}) noexcept {
    if (!modules.enabled(Module::AdaptiveSubsteps)) return {StepState::Disabled};
    return planSubsteps(seconds, travel, constraintCount, options);
}

struct Particle {
    Vec3 position{}, velocity{}; // Meters and meters per second
    float inverseMass{1.f};     // Zero follows the input velocity at constant speed. Zero velocity then pins the point.
};

struct DistanceLink {
    std::size_t a{}, b{};
    float restLength{}, stiffness{}; // Rest length in meters. Zero stiffness selects the rigid constraint used by the core.
};

struct StepInput {
    float seconds{};
    Vec3 acceleration{};    // Uniform acceleration of movable points in m/s^2
    float externalTravel{}; // Optional distance traveled by a moving external target this frame, in meters
};

// Reuse one instance per independent solve. Only project distance constraints. Leave detection and submission to the host.
class DistanceStepper {
public:
    // Update input points only on full-frame success. Reset multipliers per substep and share them across its iterations.
    [[nodiscard]] StepReport advance(std::span<Particle> particles,
        std::span<const DistanceLink> links, StepInput input, SubstepOptions options = {});
    // Disabled leaves particles untouched. Resume from the caller's current state without simulating the time skipped.
    [[nodiscard]] StepReport advanceIfEnabled(const Modules& modules, std::span<Particle> particles,
            std::span<const DistanceLink> links, StepInput input, SubstepOptions options = {}) {
        if (!modules.enabled(Module::AdaptiveSubsteps)) return {StepState::Disabled};
        return advance(particles, links, input, options);
    }
private:
    std::vector<Particle> pending_;
    std::vector<Vec3> previous_;
    std::vector<float> lambda_;
};

} // namespace surface::experimental
