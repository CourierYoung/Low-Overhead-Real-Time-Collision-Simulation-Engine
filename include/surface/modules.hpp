#pragma once
#include <cstdint>

namespace surface {

// Ordinary contact detection, frame and instance management, and batch submission always run.
enum class Module : std::uint8_t {
    Primary, Secondary, Continuity, SoftBody, Reaction, PressureSpread,
    Lift, Damping, DistanceConstraints, AxisStability, SeamCorrection,
    FaceSeparation, Parallel, Sampling, Timing, Shift, Turn,
    // The following modules default to off. The core handles pause retention. Call the others explicitly with the same frame settings.
    PauseRetention, CurvedPath, CCD, AdaptiveSubsteps,
    Measurement, ContourFit, LocalTransfer, LocalFit, LinearMotion, AngularMotion,
    BoneChain, Fabric, DistanceField, Count
};

// Copy once per frame. Disabling a parent suspends dependent modules without overwriting their configured switches.
class Modules {
    using Bits = std::uint32_t;
    static_assert(static_cast<unsigned>(Module::Count) < 32);
    static constexpr Bits bit(Module m) noexcept {
        return m < Module::Count ? Bits{1} << static_cast<unsigned>(m) : 0;
    }
    Bits bits = bit(Module::PauseRetention) - 1;
public:
    static constexpr Modules coreOnly() noexcept {
        Modules result;
        result.bits = 0;
        return result;
    }
    constexpr bool enabled(Module m) const noexcept { return (bits & bit(m)) != 0; }
    constexpr void enable(Module m) noexcept { bits |= bit(m); }
    constexpr void disable(Module m) noexcept { bits &= ~bit(m); }
    constexpr bool operator==(const Modules&) const = default;
    constexpr Modules resolved() const noexcept {
        Modules result = *this;
        if (!enabled(Module::Secondary)) {
            result.disable(Module::Continuity);
            result.disable(Module::AxisStability);
        }
        if (!result.enabled(Module::Continuity)) result.disable(Module::PauseRetention);
        if (!enabled(Module::SoftBody)) {
            result.disable(Module::Reaction);
            result.disable(Module::PressureSpread);
            result.disable(Module::Lift);
            result.disable(Module::Damping);
            result.disable(Module::DistanceConstraints);
            result.disable(Module::AxisStability);
        }
        if (!enabled(Module::SoftBody) || !enabled(Module::Primary)) {
            result.disable(Module::SeamCorrection);
            result.disable(Module::FaceSeparation);
        }
        return result;
    }
};

// Reports this step only. External alignment and experimental calls return their results separately.
struct ModuleReport {
    Modules requested = Modules::coreOnly();
    Modules effective = Modules::coreOnly();  // Dependencies met. Suitable geometry may still be missing.
    Modules executed = Modules::coreOnly();   // Calculation ran. The resulting displacement may be zero.
    bool blocked(Module m) const noexcept {
        return requested.enabled(m) && !effective.enabled(m);
    }
    // Time stages separately. surfaceNs includes setup and writeback shared by seam correction and face separation.
    std::uint64_t reactionNs{}, spreadNs{}, liftNs{}, integrationNs{}, constraintNs{};
    std::uint64_t primaryNs{}, secondaryNs{}, scatterNs{}, surfaceNs{}, separationNs{}, samplingNs{};
};
} // namespace surface
