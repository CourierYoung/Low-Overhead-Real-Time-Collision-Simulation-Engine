#pragma once

#include <surface/modules.hpp>
#include <surface/vec3.hpp>
#include <optional>
#include <span>
#include <vector>

namespace surface::experimental {

struct PathKnot {
    Vec3 center;
    float radius{}; // Meters. Use zero for a centerline only.
};

struct PathSample {
    Vec3 center, tangent; // World position and unit tangent in control point order
    double radius{}, arc{}; // Meters. Arc length starts at the first point.
};

struct PathProjection {
    PathSample target;
    double distance{}; // Distance to the selected point on the centerline
    double depth{};    // Tangent extrapolation gives negative depth before the start and depth beyond the total length past the end.
};

struct ArcWindow {
    double begin{}, end{}; // Allowed arc length interval for the same target, in meters
};

enum class PathState { Disabled, Invalid, Ready };

// Use one path per target. Queries leave poses unchanged and retain no target from the previous frame.
class TargetPath {
public:
    // Build a polyline arc length table with smooth tangents from the current pose. Reject adjacent coincident points and cusps.
    // Failure clears the previous path. Queries are read-only and allocate no memory.
    [[nodiscard]] bool rebuild(std::span<const PathKnot> knots, unsigned spansPerSegment = 8);
    // Call before querying each frame. When disabled, pass no points to invalidate the path while retaining capacity.
    [[nodiscard]] PathState rebuildIfEnabled(const Modules& modules,
            std::span<const PathKnot> knots, unsigned spansPerSegment = 8) {
        if (!modules.enabled(Module::CurvedPath)) {
            nodes_.clear();
            return PathState::Disabled;
        }
        return rebuild(knots, spansPerSegment) ? PathState::Ready : PathState::Invalid;
    }
    [[nodiscard]] double length() const noexcept;
    [[nodiscard]] std::optional<PathSample> sample(double arc) const noexcept; // Clamped to the path endpoints
    // Search the entire path by default. Ties favor smaller arc lengths. Use a window to select a branch.
    [[nodiscard]] std::optional<PathProjection> project(
        Vec3 point, std::optional<ArcWindow> window = {}) const noexcept;

private:
    struct Node {
        Vec3d center, tangent;
        double radius{}, arc{};
    };
    std::vector<Node> nodes_;
    [[nodiscard]] Node at(double arc) const noexcept;
    static PathSample pack(const Node& node) noexcept;
};

} // namespace surface::experimental
