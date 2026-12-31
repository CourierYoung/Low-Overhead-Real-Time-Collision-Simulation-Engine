#pragma once
#include <surface/local_transfer.hpp>
#include <array>

namespace surface {

// Store samples in x + nx*(y + ny*z) order. origin is the local position of grid point (0,0,0).
// Negative distances are inside. Overrides replace distances only. Empty overrides use base values. Missing contributions default to 1.
struct FieldGrid {
    std::array<U,3> size{};
    Vec3 origin{};
    float spacing{}, unit{}; // Grid spacing and distance per quantization unit, both in meters
    std::vector<std::int16_t> distance;
    std::vector<std::uint8_t> share;
    std::vector<std::vector<std::int16_t>> variants;
};
struct FieldPose {
    Vec3 translation{}, x{1,0,0}, y{0,1,0}, z{0,0,1}; // Orthonormal local-to-world axes
    U variant{}; // 0 selects the base table. Values 1..N select overrides.
};
struct FieldPoint {
    VertexOffset input;               // Total upstream offset for this frame
    float clearance{};                // Target surface clearance in meters
    std::span<const U> candidates;     // Query only the supplied field indices, in strictly increasing order.
};
struct FieldOptions {
    float maxCorrection{};             // Maximum total distance this module may move a point, in meters. Zero measures only.
    float nearBand{}, fadeCells{};     // Blend width beyond clearance in meters and fade width at the grid boundary in cells
    float shareLow{}, shareHigh{1};    // Smooth contribution interval within [0, 1]
    float minWeight{};                 // If total weight is too small, rely only on the nearest field that reaches shareHigh.
    U passes{1};                       // 1..8 passes, excluding final validation
    std::size_t maxPoints{(std::numeric_limits<std::size_t>::max)()};
    std::size_t maxChecks{(std::numeric_limits<std::size_t>::max)()};
};
struct FieldSample {
    Vec3 normal{};                    // Zero if the direction is unreliable
    float distance{};
    bool covered{}, fallback{};       // Without coverage, distance cannot establish separation.
};
enum class FieldState { Ready, Limited, Disabled, Invalid, BudgetLimit };
struct FieldReport {
    FieldState state{FieldState::Invalid};
    // Ready and Limited provide output. Limited means some points lack coverage or clearance.
    std::span<const VertexOffset> offsets{};
    std::span<const FieldSample> samples{}; // Resampled at output positions, in the same order as offsets and input points
    std::size_t checks{}, cells{}, uncovered{}, unresolved{}, limited{}, flat{};
    float maxResidual{};              // Largest clearance deficit among covered points, in meters
};

// Move static data into the field at bind time. Each project call visits only active points and their candidate fields.
// Points are independent. Repeated queries for a vertex stay separate. Views remain valid until the next call.
// If disabled, invalid or over budget, return no partial results. The host keeps the current input.
class DistanceField {
public:
    void bind(std::vector<FieldGrid> grids);
    [[nodiscard]] FieldReport project(Modules modules, std::span<const Vec3> positions,
        std::span<const FieldPose> poses, std::span<const FieldPoint> points,
        FieldOptions options);
private:
    std::vector<FieldGrid> grids_;
    std::vector<unsigned char> checked_;
    std::vector<U> touched_;
    std::vector<VertexOffset> output_;
    std::vector<FieldSample> samples_;
};
} // namespace surface
