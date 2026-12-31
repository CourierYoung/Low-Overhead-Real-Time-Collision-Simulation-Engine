#include <surface/experimental/ccd.hpp>
#include <algorithm>
#include <cmath>
#include <limits>

namespace surface::experimental {
namespace {

struct Pair {
    Vec3d a, b;
    double d2{(std::numeric_limits<double>::infinity)()};

    void consider(Vec3d x, Vec3d y) noexcept {
        const double d = (x - y).squaredNorm();
        if (d < d2) *this = {x, y, d};
    }
};

Vec3d closestOnEdge(Vec3d p, Vec3d a, Vec3d b) noexcept {
    const auto edge = b - a;
    const double len2 = edge.squaredNorm();
    if (len2 == 0.) return a;
    return a + edge * std::clamp((p - a).dot(edge) / len2, 0., 1.);
}

using Points = std::array<Vec3d, 4>;

Pair vertexFace(const Points& x) noexcept {
    const auto& [p, a, b, c] = x;
    const Vec3d ab = b - a, ac = c - a, n = ab.cross(ac);
    const double denom = n.squaredNorm();
    Pair best;
    if (denom > 0.) {
        const double u = (p-a).cross(ac).dot(n) / denom;
        const double v = ab.cross(p-a).dot(n) / denom;
        if (u >= 0. && v >= 0. && u + v <= 1.) best.consider(p, a + ab*u + ac*v);
    }
    // Handle triangles that collapse into a line segment or a point.
    best.consider(p, closestOnEdge(p, a, b));
    best.consider(p, closestOnEdge(p, b, c));
    best.consider(p, closestOnEdge(p, c, a));
    return best;
}

Pair edgeEdge(const Points& x) noexcept {
    const auto& [a, b, c, d] = x;
    const Vec3d u = b - a, v = d - c, n = u.cross(v);
    const double denom = n.squaredNorm();
    Pair best;
    if (denom > 0.) {
        const double s = (c-a).cross(v).dot(n) / denom;
        const double t = (c-a).cross(u).dot(n) / denom;
        if (s >= 0. && s <= 1. && t >= 0. && t <= 1.) best.consider(a + u*s, c + v*t);
    }
    best.consider(a, closestOnEdge(a, c, d));
    best.consider(b, closestOnEdge(b, c, d));
    best.consider(closestOnEdge(c, a, b), c);
    best.consider(closestOnEdge(d, a, b), d);
    return best;
}

struct Sample {
    double time;
    Pair pair;
};

Vec3d between(Vec3d a, Vec3d b, double t) noexcept {
    return a * (1.-t) + b * t;
}

// Exactly four points. Split counts the points on the first side. Work in a frame that translates with the first point.
template<unsigned Split>
struct Query {
    Points start{}, finish{};
    Vec3d from{}, to{};
    SweepOptions options;
    double margin{};
    unsigned count{};

    Sample sample(double t) noexcept {
        ++count;
        Points x;
        for (unsigned i = 0; i < 4; ++i) x[i] = between(start[i], finish[i], t);
        if constexpr (Split == 1) return {t, vertexFace(x)};
        else return {t, edgeEdge(x)};
    }

    // For every vertex pair, the projected separation on a fixed axis varies linearly. If that axis separates both hulls
    // at both endpoints, it separates them throughout. Closest points only select the axis. Sample distances alone cannot rule out contact.
    bool separated(double lo, double hi, const Pair& pair) const noexcept {
        if (pair.d2 == 0.) return false;
        const Vec3d axis = (pair.a - pair.b) / std::sqrt(pair.d2);
        for (unsigned i = 0; i < Split; ++i) {
            for (unsigned j = Split; j < 4; ++j) {
                const double u = (start[i] - start[j]).dot(axis);
                const double v = (finish[i] - finish[j]).dot(axis);
                if (!(std::lerp(u, v, lo) > margin && std::lerp(u, v, hi) > margin))
                    return false;
            }
        }
        return true;
    }

    SweepResult report(SweepState state, double begin, double end, const Sample& s) const noexcept {
        const auto offset = between(from, to, s.time);
        return {state, begin, end, s.time, std::sqrt(s.pair.d2),
                s.pair.a + offset, s.pair.b + offset, count};
    }

    // Search the earlier half first. Advance only after ruling it out completely. Limit recursion depth to 30.
    SweepResult search(const Sample& l, const Sample& r) noexcept {
        const double a = l.time, b = r.time;
        const bool hit = std::sqrt(r.pair.d2) <= options.gap;
        if (!hit && (separated(a, b, l.pair) || separated(a, b, r.pair)))
            return {SweepState::Clear};
        const auto& closer = l.pair.d2 < r.pair.d2 ? l : r;
        if (b - a <= options.timeTolerance)
            return report(hit ? SweepState::Contact : SweepState::Possible, a, b, closer);
        if (count >= options.maxEvaluations)
            return report(SweepState::BudgetLimit, a, 1., closer);
        const auto mid = sample((a + b) * .5);
        if (!hit && separated(a, b, mid.pair)) return {SweepState::Clear};
        const auto left = search(l, mid);
        if (left.state != SweepState::Clear) return left;
        return search(mid, r);
    }

    SweepResult run(const std::array<VertexMotion, 4>& motion, SweepOptions settings) noexcept {
        if (!std::isfinite(settings.gap) || settings.gap < 0. ||
            !(settings.timeTolerance >= 1.e-9 && settings.timeTolerance <= 1.) ||
            settings.maxEvaluations < 2) return {};
        options = settings;
        from = motion[0].previous.cast<double>();
        to = motion[0].current.cast<double>();
        double scale = 0.;
        for (unsigned i = 0; i < 4; ++i) {
            if (!motion[i].previous.allFinite() || !motion[i].current.allFinite()) return {};
            start[i] = motion[i].previous.cast<double>() - from;
            finish[i] = motion[i].current.cast<double>() - to;
            scale = (std::max)({scale, start[i].norm(), finish[i].norm()});
        }
        margin = options.gap + 128. * std::numeric_limits<double>::epsilon() * scale;
        const auto initial = sample(0.);
        if (std::sqrt(initial.pair.d2) <= options.gap)
            return report(SweepState::InitialContact, 0., 0., initial);
        auto result = search(initial, sample(1.));
        if (result.state == SweepState::Clear) {
            result.begin = result.end = 1.;
            result.evaluations = count;
        }
        return result;
    }
};

} // namespace

SweepResult sweepVertexFace(const VertexMotion& p, const MovingTriangle& f,
                            SweepOptions options) noexcept {
    return Query<1>{}.run({p, f[0], f[1], f[2]}, options);
}

SweepResult sweepEdgeEdge(const MovingEdge& a, const MovingEdge& b,
                          SweepOptions options) noexcept {
    return Query<2>{}.run({a[0], a[1], b[0], b[1]}, options);
}

} // namespace surface::experimental
