#include <surface/contour.hpp>
#include <algorithm>
#include <cmath>
#include <limits>

namespace surface {
namespace {

Vec3d tangent(const Vec3d& normal, Vec3d reference) noexcept {
    Vec3d planar = reference - normal * reference.dot(normal);
    if (planar.squaredNorm() <= reference.squaredNorm() * 1.e-12) {
        // If the reference is missing or nearly parallel to the normal, choose the coordinate axis with the longest projection.
        const Vec3d a = normal.cwiseAbs();
        const Vec3d basis = a.x() <= a.y() && a.x() <= a.z() ? Vec3d::UnitX()
                         : a.y() <= a.z() ? Vec3d::UnitY() : Vec3d::UnitZ();
        planar = basis - normal * basis.dot(normal);
    }
    return planar / planar.norm();
}

} // namespace

ContourFit fitContour(Modules modules, std::span<const Vec3> positions,
                      std::span<const std::uint32_t> ring, ContourOptions options) noexcept {
    if (!modules.enabled(Module::ContourFit)) return {ContourState::Disabled};
    if (ring.size() < 3 || ring.front() >= positions.size() ||
        !options.referenceNormal.allFinite() || !options.referenceAxis.allFinite() ||
        !(options.minAxisContrast >= 0 && options.minAxisContrast <= 1) ||
        !std::isfinite(options.maxRelativeDeviation) || options.maxRelativeDeviation < 0)
        return {ContourState::InvalidInput};

    // Convert to double and shift to the local origin before computing area vectors to avoid cancellation at large coordinates.
    const Vec3d origin = positions[ring.front()].cast<double>();
    if (!origin.allFinite()) return {ContourState::InvalidInput};
    Vec3d a{}, moment{}, area{};
    double perimeter = 0;
    for (auto i : ring.subspan(1)) {
        if (i >= positions.size() || !positions[i].allFinite()) return {ContourState::InvalidInput};
        const Vec3d b = positions[i].cast<double>() - origin;
        const double length = (b - a).norm();
        perimeter += length;
        moment += (a + b) * (0.5 * length);
        area += a.cross(b);
        a = b;
    }
    // The closing edge ends at the local origin and contributes zero area.
    const double closing = a.norm();
    perimeter += closing;
    moment += a * (0.5 * closing);
    const double twiceArea = area.norm();
    if (!(twiceArea > 1.e-8 * perimeter * perimeter)) return {ContourState::Degenerate};

    const Vec3d center = moment / perimeter;
    Vec3d normal = area / twiceArea;
    if (normal.dot(options.referenceNormal.cast<double>()) < 0) normal = -normal;
    const Vec3d x = tangent(normal, options.referenceAxis.cast<double>());
    const Vec3d y = normal.cross(x);

    double radius2 = 0, deviation = 0, xx = 0, yy = 0, xy = 0;
    a -= center;
    double ax = a.dot(x), ay = a.dot(y);
    for (auto i : ring) {
        const Vec3d b = (positions[i].cast<double>() - origin) - center;
        const double bx = b.dot(x), by = b.dot(y);
        radius2 = (std::max)(radius2, bx * bx + by * by);
        deviation = (std::max)(deviation, std::abs(b.dot(normal)));
        // Integrate over each straight edge. Vertex or midpoint approximations of second moments make the principal axis depend on subdivision.
        const double length = (b - a).norm();
        const double mx = (ax + bx) * .5, my = (ay + by) * .5;
        const double dx = bx - ax, dy = by - ay;
        xx += length * (mx * mx + dx * dx / 12.);
        yy += length * (my * my + dy * dy / 12.);
        xy += length * (mx * my + dx * dy / 12.);
        a = b;
        ax = bx;
        ay = by;
    }

    const double radius = std::sqrt(radius2);
    const double gap = std::hypot(xx - yy, 2 * xy);
    const double trace = xx + yy;
    if (!(radius > 0 && trace > 0 && gap < trace * (1 - 1.e-12)))
        return {ContourState::Degenerate};
    const Vec3d world = origin + center;
    constexpr double limit = (std::numeric_limits<float>::max)();
    if (perimeter > limit || radius > limit || deviation > limit || world.cwiseAbs().maxCoeff() > limit)
        return {ContourState::InvalidInput};

    ContourFit result;
    result.state = deviation > radius * options.maxRelativeDeviation
                 ? ContourState::NonPlanar : ContourState::Ready;
    result.center = world.cast<float>();
    result.normal = normal.cast<float>();
    result.perimeter = static_cast<float>(perimeter);
    result.radius = static_cast<float>(radius);
    result.maxDeviation = static_cast<float>(deviation);
    result.axisContrast = static_cast<float>(gap / trace);
    result.axisReliable = result.valid() &&
                          result.axisContrast >= (std::max)(1.e-6f, options.minAxisContrast);
    Vec3d axis = x;
    if (result.axisReliable) {
        // Choose the eigenvector formula that avoids cancellation, then orient it using the reference direction.
        const double diff = xx - yy;
        axis = diff >= 0 ? x * (gap + diff) + y * (2 * xy)
                         : x * (2 * xy) + y * (gap - diff);
        axis /= axis.norm();
        // When the principal axis is perpendicular to the reference, break the tie with the secondary direction to keep the sign stable under subdivision.
        const double along = axis.dot(x);
        if (std::abs(along) < 1.e-6 ? axis.dot(y) < 0 : along < 0) axis = -axis;
    }
    result.axis = axis.cast<float>();
    return result;
}

} // namespace surface
