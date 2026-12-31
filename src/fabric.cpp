#include <surface/fabric.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace surface {
namespace {
constexpr U missing = (std::numeric_limits<U>::max)();
constexpr double minLength = 1e-9;
constexpr double angleTolerance = 1e-6;

bool fraction(float x) { return x >= 0 && x <= 1; }

// Store the signed dihedral angle and heights needed for its gradient. Reject nearly collapsed shared edges or faces.
struct HingeFrame {
    Vec3d axis, n0, n1;
    double length, h0, h1, sine, cosine;
    bool build(Vec3d e, Vec3d v, Vec3d w) {
        const auto length2 = e.squaredNorm();
        const auto threshold2 = std::max(minLength * minLength,
            1e-16 * std::max({length2, v.squaredNorm(), w.squaredNorm()}));
        if (!(length2 > threshold2)) return false;
        length = std::sqrt(length2);
        axis = e / length;
        n0 = axis.cross(v);
        n1 = w.cross(axis);
        h0 = n0.norm();
        h1 = n1.norm();
        if (!(h0*h0 > threshold2 && h1*h1 > threshold2)) return false;
        n0 /= h0;
        n1 /= h1;
        sine = axis.dot(n0.cross(n1));
        cosine = n0.dot(n1);
        return true;
    }
};
} // namespace

// Index each constraint type separately to skip even the adjacency lookup for disabled types.
template<class Nodes>
void Fabric::Index::build(std::size_t vertices, std::size_t count, Nodes nodes) {
    if (!count) return;
    starts.resize(vertices + 1);
    seen.resize(count);
    for (U row = 0; row < count; ++row)
        for (U v : nodes(row)) ++starts[v + 1];
    std::partial_sum(starts.begin(), starts.end(), starts.begin());
    auto cursor = starts;
    neighbors.resize(starts.back());
    for (U row = 0; row < count; ++row)
        for (U v : nodes(row)) neighbors[cursor[v]++] = row;
}

bool Fabric::Index::gather(U vertex, std::size_t& remaining) {
    if (starts.empty()) return true;
    for (auto p = starts[vertex]; p < starts[vertex + 1]; ++p) {
        const U row = neighbors[p];
        if (seen[row]) continue;
        if (!remaining) return false;
        --remaining;
        selected.push_back(row);
        seen[row] = 1;
    }
    return true;
}

void Fabric::Index::reset() noexcept {
    for (U row : selected) seen[row] = 0;
    selected.clear();
}

FabricBinding Fabric::bind(std::span<const Vec3> rest, std::span<const Edge> edges,
        std::span<const FabricTether> tethers, std::span<const FabricHinge> hinges,
        std::span<const float> inverseMass) {
    constexpr auto maxRows = (std::numeric_limits<std::size_t>::max)() / 4;
    if (rest.empty() || rest.size() >= missing || edges.size() >= missing ||
        tethers.size() >= missing || hinges.size() >= missing ||
        std::max({edges.size(), tethers.size(), hinges.size()}) > maxRows ||
        (!inverseMass.empty() && inverseMass.size() != rest.size()))
        throw std::invalid_argument("Invalid fabric mesh size");

    Fabric next;
    FabricBinding result;
    next.slots_.assign(rest.size(), missing);
    next.massWeights_.resize(rest.size(), 1.f);
    for (U i = 0; i < rest.size(); ++i) {
        if (!rest[i].allFinite() || (!inverseMass.empty() && !fraction(inverseMass[i])))
            throw std::invalid_argument("Invalid fabric vertex");
        if (!inverseMass.empty()) next.massWeights_[i] = inverseMass[i];
    }
    auto point = [&](U i) {
        if (i >= rest.size()) throw std::invalid_argument("Invalid fabric index");
        return rest[i].cast<double>();
    };
    next.edges_.reserve(edges.size());
    for (auto edge : edges) {
        const auto length = (point(edge.a) - point(edge.b)).norm();
        if (length > minLength) next.edges_.push_back({edge, length});
        else ++result.skippedEdges;
    }
    for (auto t : tethers) {
        if (t.vertex >= rest.size() || t.anchor >= rest.size() || t.vertex == t.anchor ||
            !std::isfinite(t.maxDistance) || t.maxDistance < 0)
            throw std::invalid_argument("Invalid fabric tether");
        next.massWeights_[t.anchor] = 0;
    }
    next.tethers_.assign(tethers.begin(), tethers.end());
    next.hinges_.reserve(hinges.size());
    for (auto h : hinges) {
        HingeFrame f;
        const auto p = point(h.i);
        if (f.build(point(h.j)-p, point(h.k)-p, point(h.m)-p) && h.k != h.m)
            next.hinges_.push_back({h, f.sine, f.cosine});
        else ++result.skippedHinges;
    }
    next.edgeIndex_.build(rest.size(), next.edges_.size(), [&](U row) {
        const auto e = next.edges_[row].edge;
        return std::array{e.a, e.b};
    });
    next.tetherIndex_.build(rest.size(), tethers.size(), [&](U row) {
        return std::array{tethers[row].vertex};
    });
    next.hingeIndex_.build(rest.size(), next.hinges_.size(), [&](U row) {
        const auto h = next.hinges_[row].hinge;
        return std::array{h.i, h.j, h.k, h.m};
    });
    *this = std::move(next);
    return result;
}

FabricReport Fabric::project(Modules modules, std::span<const Vec3> positions,
        std::span<const VertexOffset> active, FabricOptions options) {
    if (!modules.enabled(Module::Fabric)) return {FabricState::Disabled};
    if (active.size() > options.maxVertices) return {FabricState::BudgetLimit};
    if (slots_.empty() || positions.size() != slots_.size() || active.size() > slots_.size() ||
        !(options.maxCorrection > 0) || !std::isfinite(options.maxCorrection) ||
        !fraction(options.stretch) || !fraction(options.compression) ||
        !fraction(options.tether) || !fraction(options.bend) ||
        options.passes == 0 || options.passes > 8) return {};

    // Reuse the full output of the previous batch or a slice of it as input to the next batch.
    const std::less<const VertexOffset*> before;
    if (!active.empty() && !output_.empty() && !before(active.data(), output_.data()) &&
        before(active.data(), output_.data() + output_.size())) {
        inputCopy_.assign(active.begin(), active.end());
        active = inputCopy_;
    }
    for (const auto& v : output_) slots_[v.vertex] = missing;
    output_.clear();
    edgeIndex_.reset();
    tetherIndex_.reset();
    hingeIndex_.reset();

    FabricReport report;
    auto remaining = options.maxConstraints;
    for (const auto& v : active) {
        const auto i = v.vertex;
        if (i >= slots_.size() || slots_[i] != missing || !v.delta.allFinite() ||
            !positions[i].allFinite()) return {};
        output_.push_back(v);
        slots_[i] = static_cast<U>(output_.size() - 1);
        if (massWeights_[i] == 0) continue;
        ++report.movable;
        if (((options.stretch > 0 || options.compression > 0) && !edgeIndex_.gather(i, remaining)) ||
            (options.tether > 0 && !tetherIndex_.gather(i, remaining)) ||
            (options.bend > 0 && !hingeIndex_.gather(i, remaining)))
            return {FabricState::BudgetLimit};
    }
    report.vertices = active.size();
    report.edges = edgeIndex_.selected.size();
    report.tethers = tetherIndex_.selected.size();
    report.hinges = hingeIndex_.selected.size();
    correction_.assign(active.size(), {});
    auto point = [&](U i) {
        auto p = positions[i].cast<double>();
        const U s = slots_[i];
        if (s != missing) p += output_[s].delta.cast<double>() + correction_[s];
        return p;
    };
    auto weight = [&](U i) -> double { return slots_[i] == missing ? 0. : massWeights_[i]; };
    const double cap = options.maxCorrection;
    bool changed{}, limited{};
    auto move = [&](U i, Vec3d amount) {
        if (weight(i) == 0) return;
        auto& current = correction_[slots_[i]];
        auto next = current + amount;
        const auto squared = next.squaredNorm();
        if (squared > cap * cap) next *= cap / std::sqrt(squared);
        if ((next-current).squaredNorm() > 0) changed = true;
        current = next;
    };

    // Each projection reads the preceding result. Validate only the final single-precision offsets in the last pass.
    auto scan = [&](bool solve) {
        auto length = [&](U a, U b, double target, bool tether) {
            const auto gap = point(b) - point(a);
            const double d = gap.norm();
            if (!std::isfinite(d)) return false;
            const double error = d - target;
            const auto gain = tether ? (error > 0 ? options.tether : 0.f)
                                     : (error > 0 ? options.stretch : options.compression);
            if (gain == 0) return true;
            const auto tolerance = std::max(minLength, target * 1e-6);
            if (!solve) {
                auto& maximum = tether ? report.maxTetherError : report.maxLengthError;
                maximum = std::max(maximum, std::abs(error));
                if (std::abs(error) > tolerance) limited = true;
            }
            if (std::abs(error) <= tolerance) return true;
            if (d <= minLength) {
                if (!solve) ++report.skipped;
                return true;
            }
            if (solve) {
                const auto wa = weight(a), wb = weight(b);
                const auto step = gap * (gain * error / (d * (wa + wb)));
                move(a, step * wa);
                move(b, step * -wb);
            }
            return true;
        };
        for (U row : edgeIndex_.selected) {
            const auto& link = edges_[row];
            if (!length(link.edge.a, link.edge.b, link.length, false)) return false;
        }
        for (U row : tetherIndex_.selected) {
            const auto& t = tethers_[row];
            if (!length(t.vertex, t.anchor, t.maxDistance, true)) return false;
        }
        for (U row : hingeIndex_.selected) {
            const auto& rest = hinges_[row];
            const auto [i,j,k,m] = rest.hinge;
            const auto p = point(i);
            const auto e = point(j)-p, v = point(k)-p, w = point(m)-p;
            if (!e.allFinite() || !v.allFinite() || !w.allFinite()) return false;
            HingeFrame f;
            if (!f.build(e, v, w)) {
                if (!solve) ++report.skipped;
                continue;
            }
            // Compute the sine and cosine of the angle difference directly to take the shortest path across +/-pi.
            const double error = std::atan2(f.sine*rest.cosine - f.cosine*rest.sine,
                                             f.cosine*rest.cosine + f.sine*rest.sine);
            if (!solve) {
                report.maxAngleError = std::max(report.maxAngleError, std::abs(error));
                if (std::abs(error) > angleTolerance) limited = true;
                continue;
            }
            if (std::abs(error) <= angleTolerance) continue;
            // Move opposite vertices along their normals. Share the reaction between the edge endpoints to preserve translation and rotation invariance.
            const auto gk = -f.n0 / f.h0, gm = -f.n1 / f.h1;
            const auto gj = -(gk * f.axis.dot(v) + gm * f.axis.dot(w)) / f.length;
            const auto gi = -gj - gk - gm;
            const double sum = weight(i)*gi.squaredNorm() + weight(j)*gj.squaredNorm()
                             + weight(k)*gk.squaredNorm() + weight(m)*gm.squaredNorm();
            if (!(sum > 0)) continue;
            const double step = -options.bend * error / sum;
            move(i, gi * (weight(i)*step));
            move(j, gj * (weight(j)*step));
            move(k, gk * (weight(k)*step));
            move(m, gm * (weight(m)*step));
        }
        return true;
    };

    if (remaining != options.maxConstraints) {
        for (unsigned pass = 0; pass < options.passes; ++pass) {
            changed = false;
            if (!scan(true)) return {};
            ++report.passes;
            if (!changed) break;
        }
    }
    for (std::size_t s = 0; s < active.size(); ++s) {
        const auto initial = active[s].delta.cast<double>();
        const auto delta = initial + correction_[s];
        if (!delta.allFinite() || delta.cwiseAbs().maxCoeff() > (std::numeric_limits<float>::max)())
            return {};
        auto rounded = delta.cast<float>();
        auto distance = (rounded.cast<double>() - initial).norm();
        // If rounding overshoots, step back by one representable value so the returned offset respects the limit.
        if (distance > cap) {
            for (U axis = 0; axis < 3; ++axis)
                rounded[axis] = std::nextafter(rounded[axis], active[s].delta[axis]);
            distance = (rounded.cast<double>() - initial).norm();
            if (distance > cap) return {};
        }
        if (distance > 0) ++report.changed;
        report.maxCorrection = std::max(report.maxCorrection, distance);
        output_[s].delta = rounded;
        correction_[s] = {};
    }
    if (!scan(false)) return {};
    report.state = limited || report.skipped ? FabricState::Limited : FabricState::Ready;
    report.offsets = output_;
    return report;
}

} // namespace surface
