#pragma once

#include <surface/modules.hpp>
#include <surface/vec3.hpp>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace surface {

struct MeasurementAxis {
    Vec3 base{}, tip{};
};

struct MeasurementInput {
    // All three identifiers must be nonzero. Update binding when topology, level of detail, binding, reference points or weights change.
    std::uint64_t session{}, instance{}, binding{};
    // Keep reference constant for the binding lifetime. Use matching indices for positions. Both arrays use meters.
    std::span<const Vec3> reference, positions;
    MeasurementAxis referenceAxis{}, axis{};
    // Express section centers and half-widths as fractions of the full reference axis length. Sampling bands must not overlap.
    std::array<float,2> sections{.25f,.75f};
    float halfBand{.10f};
    float scale{1.f}; // Binding scale used only to decide when to reselect samples. Current positions already include scale.
    std::span<const float> weights{}; // Optional per-point weights in [0, 1]. Zero excludes a point.
};

// Initialize once per frame and pass to objects in sequence. Both counters track remaining entries.
struct MeasurementBudget {
    std::size_t candidates{}; // Reference point checks, including exclusions. Selection may span frames.
    std::size_t samples{(std::numeric_limits<std::size_t>::max)()}; // Current pose reads this frame
};

enum class MeasurementState {
    Disabled, InvalidInput, Selecting, Incomplete, AwaitingSamples, InvalidPose, Ready
};

struct MeasurementResult {
    MeasurementState state{MeasurementState::InvalidInput};
    std::size_t scanned{}, sampled{}, remaining{}; // Selection checks and pose reads this call, followed by candidates still to check
    std::array<float,2> radii{};
    float radius{}, extension{}; // Mean radius of both sections and extension past the current axis endpoint
    [[nodiscard]] bool ready() const noexcept { return state==MeasurementState::Ready; }
};

// Reuse one instance per object. Cache only static indices and selection progress. Discard input views and old measurements.
// Fewer than eight directions yield Incomplete. The representative radius estimates size and may leave parts of the surface outside.
class MeasurementCache {
public:
    void reset() noexcept;
    [[nodiscard]] MeasurementResult update(const Modules& modules,const MeasurementInput& input,
                                           MeasurementBudget& budget) noexcept;
private:
    static constexpr std::size_t sectors=8;
    static constexpr std::size_t missing=(std::numeric_limits<std::size_t>::max)();
    struct Pick {
        std::size_t index{missing};
        double cost{}, angularError{}, radialSquared{};
    };
    struct End {
        std::size_t index{};
        double depth{};
    };
    std::array<Pick,2*sectors> picks_{};
    std::array<End,4> ends_{};
    std::size_t count_{}, cursor_{}, endCount_{}, filled_{};
    std::uint64_t session_{}, instance_{}, binding_{};
    MeasurementAxis referenceAxis_{};
    std::array<float,2> sections_{};
    float halfBand_{}, scale_{};
    bool weighted_{}, invalid_{};

    [[nodiscard]] bool matches(const MeasurementInput& input) const noexcept;
    void bind(const MeasurementInput& input) noexcept;
    void select(const MeasurementInput& input,std::size_t entries) noexcept;
};

} // namespace surface
