#pragma once

#include <surface/modules.hpp>
#include <surface/vec3.hpp>
#include <cstdint>
#include <span>

namespace surface {

enum class ContourState { Disabled, InvalidInput, Degenerate, NonPlanar, Ready };

struct ContourOptions {
    Vec3 referenceNormal{}; // Optional direction for the normal. Use contour winding when omitted.
    Vec3 referenceAxis{};   // Optional reference for the principal axis sign and the direction of nearly circular contours.
    float minAxisContrast{.10f};      // In [0, 1]. Below this threshold the geometry cannot reliably identify the major axis.
    float maxRelativeDeviation{.15f}; // Maximum allowed ratio of out-of-plane deviation to projected radius
};

struct ContourFit {
    ContourState state{ContourState::InvalidInput};
    Vec3 center{}, normal{}, axis{};
    float perimeter{}, radius{}, maxDeviation{}; // Meters. Radius is the largest projected distance from the center in the contour plane.
    float axisContrast{}; // Difference between the two in-plane second moments divided by their sum. Near zero the axes are hard to distinguish.
    bool axisReliable{};  // When false, use axis only as a reference. It cannot determine rotation about the normal.
    [[nodiscard]] constexpr bool valid() const noexcept { return state == ContourState::Ready; }
};

// Supply one simple closed contour in loop order using current coordinates. Closure is implicit. Repeating the first point is allowed.
// The caller supplies connectivity and rules out self-intersections. Only indexed points are visited, in linear time with no allocations or history.
// NonPlanar retains diagnostics. Only valid() results support alignment. Near circles still yield a center and normal.
[[nodiscard]] ContourFit fitContour(Modules modules, std::span<const Vec3> positions,
                                    std::span<const std::uint32_t> ring,
                                    ContourOptions options = {}) noexcept;

} // namespace surface
