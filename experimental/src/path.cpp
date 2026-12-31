#include <surface/experimental/path.hpp>
#include <algorithm>
#include <cmath>
#include <limits>

namespace surface::experimental {

bool TargetPath::rebuild(std::span<const PathKnot> knots, unsigned spans) {
    nodes_.clear();
    if (knots.size() < 2 || spans == 0 || spans > 64 ||
        knots.size() - 1 > (nodes_.max_size() - 1) / spans) return false;
    for (const auto& k : knots)
        if (!k.center.allFinite() || !std::isfinite(k.radius) || k.radius < 0) return false;

    nodes_.reserve(1 + (knots.size() - 1) * spans);
    const auto invalid = [this] { nodes_.clear(); return false; };
    const auto point = [&](std::size_t i) { return knots[i].center.cast<double>(); };
    const auto chord = [&](std::size_t i) { return point(i + 1) - point(i); };
    constexpr double epsilon = 1.e-9;
    Vec3d tangent = chord(0);
    if (tangent.norm() <= epsilon) return false;
    tangent /= tangent.norm();
    nodes_.push_back({point(0), tangent, knots[0].radius, 0.});
    for (std::size_t i = 0; i + 1 < knots.size(); ++i) {
        const Vec3d delta = chord(i);
        const double len = delta.norm();
        Vec3d next = delta / len;
        if (i + 2 < knots.size()) {
            const auto outgoing = chord(i + 1);
            if (outgoing.norm() <= epsilon) return invalid();
            next += outgoing / outgoing.norm();
            if (next.norm() <= epsilon) return invalid();
            next /= next.norm();
        }
        // Chord-length Hermite interpolation. Adjacent segments share a joint tangent scaled by each segment's length.
        const Vec3d a = tangent * len;
        const Vec3d b = delta * 3. - (tangent * 2. + next) * len;
        const Vec3d c = (tangent + next) * len - delta * 2.;
        for (unsigned j = 1; j <= spans; ++j) {
            const double t = double(j) / spans;
            const Vec3d p = j == spans ? point(i + 1) : point(i) + ((c * t + b) * t + a) * t;
            const Vec3d v = j == spans ? next * len : (c * (3. * t) + b * 2.) * t + a;
            const auto& last = nodes_.back();
            const double s = last.arc + (p - last.center).norm();
            const double r = std::lerp(double(knots[i].radius), double(knots[i+1].radius), t);
            if (!(s > last.arc) || !(v.norm() > 0.) || !p.cast<float>().allFinite() ||
                (last.tangent + v / v.norm()).squaredNorm() < 1.e-16) return invalid();
            nodes_.push_back({p, v / v.norm(), r, s});
        }
        tangent = next;
    }
    return true;
}

double TargetPath::length() const noexcept {
    return nodes_.empty() ? 0. : nodes_.back().arc;
}

TargetPath::Node TargetPath::at(double s) const noexcept {
    if (s <= 0.) return nodes_.front();
    if (s >= length()) return nodes_.back();
    const auto hi = std::lower_bound(nodes_.begin(), nodes_.end(), s,
        [](const Node& n, double value) { return n.arc < value; });
    const auto& lo = *(hi - 1);
    const double t = (s - lo.arc) / (hi->arc - lo.arc);
    const Vec3d dir = lo.tangent * (1.-t) + hi->tangent * t;
    return {lo.center * (1.-t) + hi->center * t, dir / dir.norm(),
            std::lerp(lo.radius, hi->radius, t), s};
}

PathSample TargetPath::pack(const Node& n) noexcept {
    return {n.center.cast<float>(), n.tangent.cast<float>(), n.radius, n.arc};
}

std::optional<PathSample> TargetPath::sample(double s) const noexcept {
    if (nodes_.empty() || !std::isfinite(s)) return {};
    return pack(at(s));
}

std::optional<PathProjection> TargetPath::project(
        Vec3 point, std::optional<ArcWindow> window) const noexcept {
    if (nodes_.empty() || !point.allFinite()) return {};
    auto [begin, end] = window.value_or(ArcWindow{0., length()});
    if (!std::isfinite(begin) || !std::isfinite(end)) return {};
    begin = (std::max)(begin, 0.);
    end = (std::min)(end, length());
    if (begin > end) return {};

    const auto p = point.cast<double>();
    double best = (std::numeric_limits<double>::infinity)();
    double arc = begin;
    auto hi = std::lower_bound(nodes_.begin() + 1, nodes_.end(), begin,
        [](const Node& n, double value) { return n.arc < value; });
    for (; hi != nodes_.end(); ++hi) {
        const auto& lo = *(hi - 1);
        if (lo.arc > end) break;
        const auto d = hi->center - lo.center;
        const double ds = hi->arc - lo.arc;
        const double t = std::clamp((p - lo.center).dot(d) / d.squaredNorm(),
            (std::max)(0., (begin - lo.arc) / ds), (std::min)(1., (end - lo.arc) / ds));
        const double distance2 = ((p - lo.center) - d * t).squaredNorm();
        if (distance2 < best) {
            best = distance2;
            arc = std::clamp(std::lerp(lo.arc, hi->arc, t), begin, end);
        }
    }
    const auto n = at(arc);
    const Vec3d offset = p - n.center;
    double depth = n.arc;
    if (n.arc == 0.) depth += (std::min)(0., offset.dot(n.tangent));
    if (n.arc == length()) depth += (std::max)(0., offset.dot(n.tangent));
    return PathProjection{pack(n), offset.norm(), depth};
}

} // namespace surface::experimental
