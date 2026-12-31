#include "contact_geometry.hpp"
#include <surface/contour.hpp>
#include <numbers>

namespace surface {

Vec3 Alignment::rotate(Vec3 direction) const noexcept {
    if (rotationRadians == 0) return direction;
    const float s = std::sin(rotationRadians), c = std::cos(rotationRadians);
    const auto tangent = rotationAxis.cross(direction);
    return direction + tangent * s + rotationAxis.cross(tangent) * (1 - c);
}

Vec3 Alignment::transformPoint(Vec3 position) const noexcept {
    if (rotationRadians == 0) return position + translation;
    return pivot + rotate(position - pivot) + translation;
}

namespace {
using Status = AlignmentStatus;
constexpr float epsilon = 1.e-6f;

bool validLimits(const AlignmentRequest& r) noexcept {
    return std::isfinite(r.captureRadius) && r.captureRadius > 0 &&
           std::isfinite(r.maxGap) && r.maxGap >= 0 &&
           r.maxTilt > 0 && r.maxTilt < std::numbers::pi_v<float> / 2 &&
           std::isfinite(r.maxShift) && r.maxShift >= 0 &&
           std::isfinite(r.maxTurn) && r.maxTurn >= 0 &&
           r.strength >= 0 && r.strength <= 1 &&
           (r.tip == ProbeTip::First || r.tip == ProbeTip::Last) &&
           (r.phase == AlignmentPhase::Approach || r.phase == AlignmentPhase::Tracking);
}

// Leave the central 80% at full strength. Fade at the spatial boundary without
// retaining a previous correction that could leak across a cut or an outfit swap.
float falloff(float value, float limit) noexcept {
    if (value == 0) return 1;
    return limit > 0 ? smooth(5.f * (1.f - value / limit)) : 0.f;
}

struct Plane {
    V center, normal;
    float depth(V point) const noexcept { return (point - center).dot(normal); }
    V lateral(V v) const noexcept { return v - normal * normal.dot(v); }
};

// A valid basis fitted to nearby skin does not guarantee that the visible
// opening still exists. A collapsed or edge-on rim cannot guide a probe.
bool spansPlane(std::span<const U> ring, const Pose& pose, const Plane& plane) noexcept {
    V first{};
    for (U i : ring) {
        const V p = plane.lateral(pose.positions[i] - plane.center);
        const float length2 = p.squaredNorm();
        if (!std::isfinite(length2)) return false;
        if (length2 <= epsilon * epsilon) continue;
        if (first.squaredNorm() == 0) first = p / std::sqrt(length2);
        else if (std::abs(plane.normal.dot(first.cross(p))) > epsilon) return true;
    }
    return false;
}

Status fitTarget(const Pose& target, const Pose& probe, AlignmentRegion region, Plane& plane) {
    const auto& rig = *target.shape;
    const auto at = [&](U i) { return target.positions[i]; };
    if (region == AlignmentRegion::Primary) {
        if (rig.role != Role::Socket) return Status::Unavailable;
        Aperture rim;
        rim.fit(rig, at);
        if (!rim.valid || !std::isfinite(rim.size) || rim.size <= epsilon)
            return Status::Degenerate;
        plane = {rim.pivot, unit(rim.x.cross(rim.y))};
    } else if (region == AlignmentRegion::Secondary) {
        if (target.primaryOnly || probe.primaryOnly || rig.rear.ring.empty())
            return Status::Unavailable;
        RearFrame rim;
        rim.fit(rig.rear, at);
        if (!rim.valid) return Status::Degenerate;
        plane = {rim.pivot, rim.axis};
    } else return Status::InvalidInput;
    if (!plane.center.allFinite() || !plane.normal.allFinite() ||
        plane.normal.squaredNorm() < .9f) return Status::Degenerate;
    const auto& ring = region == AlignmentRegion::Primary ? rig.outer : rig.rear.ring;
    if (!spansPlane(ring, target, plane)) return Status::Degenerate;
    return Status::Suggested;
}

struct Segment {
    V base, tip;
    bool crossing{};
};

// Read only the section witnesses, from the declared tip toward the base.
// A folded centerline with several crossings has no single rigid correction.
Status chooseSegment(const Pose& probe, ProbeTip tip, const Plane& plane, Segment& selected) {
    const auto& cuts = probe.shape->samples;
    const auto count = cuts.size() / spokes;
    if (count < 2) return Status::Unavailable;
    auto center = [&](size_t i) {
        const auto first = (tip == ProbeTip::First ? i : count - 1 - i) * spokes;
        V sum{};
        for (U j = 0; j < spokes; ++j)
            sum += sectionPoint(cuts[first + j], [&](U node) { return probe.positions[node]; });
        return sum / float(spokes);
    };
    V front = center(0);
    float a = plane.depth(front), previous = 0;
    if (!front.allFinite() || !std::isfinite(a)) return Status::Degenerate;
    for (size_t i = 1; i < count; ++i) {
        const V back = center(i);
        const float b = plane.depth(back);
        if (!back.allFinite() || !std::isfinite(b)) return Status::Degenerate;
        if (i == 1) selected = {back, front, false};
        if (a == 0 && (b == 0 || (i > 1 && (b > 0) == (previous > 0))))
            return Status::Ambiguous; // tangent or coplanar
        if ((i == 1 && a == 0) || (a < 0 && b >= 0) || (a > 0 && b <= 0)) {
            if (selected.crossing) return Status::Ambiguous;
            selected = {back, front, true};
        }
        front = back;
        previous = a;
        a = b;
    }
    return Status::Suggested;
}

// Difference from the extended axis/plane intersection to the target.
// Constrain translation to the target plane even before the tip reaches it.
V miss(const Plane& plane, V pivot, V axis) noexcept {
    const V aim = plane.center - pivot;
    return plane.lateral(aim - axis * (aim.dot(plane.normal) / axis.dot(plane.normal)));
}

Status solve(Modules modules, const Frame& frame, const Pose& target, const Pose& probe,
             const AlignmentRequest& r, Alignment& out, std::span<const U> orderedRing) noexcept {
    if (r.region == AlignmentRegion::None || r.phase == AlignmentPhase::Inactive ||
        r.phase == AlignmentPhase::Withdraw || r.strength == 0) return Status::Inactive;
    if (!frame.session || !frame.tick || !frame.capturedNs || !std::isfinite(frame.dt) ||
        frame.dt < 0 || !validLimits(r)) return Status::InvalidInput;
    if (frame.dt == 0) return Status::Paused;
    if (!target.instance || !probe.instance || target.instance == probe.instance ||
        !target.owner || !probe.owner || !target.shape || !probe.shape ||
        target.positions.size() != target.shape->attr.size() ||
        probe.positions.size() != probe.shape->attr.size()) return Status::InvalidInput;
    if (target.owner == probe.owner || probe.shape->role != Role::Probe ||
        target.shape->role == Role::Probe) return Status::Unavailable;

    Plane plane{};
    if (orderedRing.empty()) {
        const auto status = fitTarget(target, probe, r.region, plane);
        if (status != Status::Suggested) return status;
    } else {
        if (r.region != AlignmentRegion::Primary && r.region != AlignmentRegion::Secondary)
            return Status::InvalidInput;
        if (r.region == AlignmentRegion::Secondary && (target.primaryOnly || probe.primaryOnly))
            return Status::Unavailable;
        const auto contour = fitContour(modules, target.positions, orderedRing);
        if (!contour.valid()) return contour.state == ContourState::InvalidInput ?
            Status::InvalidInput : Status::Degenerate;
        plane = {contour.center, contour.normal};
    }
    Segment segment{};
    const auto status = chooseSegment(probe, r.tip, plane, segment);
    if (status != Status::Suggested) return status;
    const V axis = unit(segment.tip - segment.base);
    if (!axis.allFinite() || axis.squaredNorm() < .9f) return Status::Degenerate;

    // Winding does not define the allowed approach side. The nominated tip does.
    if (axis.dot(plane.normal) < 0) plane.normal = -plane.normal;
    const float facing = axis.dot(plane.normal);
    const V turn = axis.cross(plane.normal);
    const float sine = turn.norm();
    out.tilt = std::atan2(sine, facing);
    if (facing <= epsilon || out.tilt >= r.maxTilt) return Status::TooOblique;

    const float tipDepth = plane.depth(segment.tip);
    V pivot = segment.tip;
    if (!segment.crossing) {
        if (tipDepth > 0) return Status::WrongEnd;
        out.gap = -tipDepth;
        if (r.phase != AlignmentPhase::Approach || out.gap >= r.maxGap)
            return Status::OutOfReach;
    } else {
        // Rotate about the material point already in the target plane.
        pivot -= axis * (tipDepth / facing);
    }
    const V before = miss(plane, pivot, axis);
    const float error = before.norm();
    if (!pivot.allFinite() || !std::isfinite(error)) return Status::Degenerate;
    out.lateralError = error;
    if (error >= r.captureRadius) return Status::OutsideRadius;
    if (error <= epsilon && out.tilt <= epsilon) return Status::Aligned;

    const float w = r.strength * falloff(error, r.captureRadius) *
                    falloff(out.gap, r.maxGap) * falloff(out.tilt, r.maxTilt);
    const float maxMove = r.maxShift * w;
    out.pivot = pivot;
    out.weight = w;
    if (sine > epsilon && r.maxTurn > 0) {
        out.rotationAxis = turn / sine;
        out.rotationRadians = std::min(out.tilt, r.maxTurn) * w;
    }

    // Before contact, turning about the physical tip also moves the projected
    // intersection. Compensate that motion before applying the translation cap.
    const V after = miss(plane, pivot, out.rotate(axis));
    if (!std::isfinite(after.squaredNorm())) return Status::Degenerate;
    out.translation = limited(after - before * (1 - w), maxMove);
    if ((after - out.translation).norm() > error + epsilon) {
        // An already well-aimed oblique probe can be made worse by turning
        // without enough lateral freedom. Keep the original direction then.
        out.rotationRadians = 0;
        out.rotationAxis = {};
        out.translation = limited(before * w, maxMove);
    }
    if (!out.translation.allFinite()) return Status::Degenerate;
    if (out.translation.squaredNorm() == 0 && out.rotationRadians == 0)
        return Status::Blocked;
    return Status::Suggested;
}
Alignment query(Modules modules, const Frame& frame, const Pose& target, const Pose& probe,
                const AlignmentRequest& request, std::span<const U> ring) noexcept {
    Alignment out{};
    out.session = frame.session;
    out.tick = frame.tick;
    out.target = target.instance;
    out.probe = probe.instance;
    out.region = request.region;
    out.status = solve(modules, frame, target, probe, request, out, ring);
    if (out.status != Status::Suggested) {
        out.pivot = out.translation = out.rotationAxis = {};
        out.rotationRadians = out.weight = 0;
    }
    return out;
}
Alignment queryEnabled(Modules modules, const Frame& frame, const Pose& target,
                       const Pose& probe, AlignmentRequest request, std::span<const U> ring) noexcept {
    if (!modules.enabled(Module::Shift)) request.maxShift = 0;
    if (!modules.enabled(Module::Turn)) request.maxTurn = 0;
    if ((!modules.enabled(Module::Shift) && !modules.enabled(Module::Turn)) ||
        (request.region == AlignmentRegion::Primary && !modules.enabled(Module::Primary)) ||
        (request.region == AlignmentRegion::Secondary && !modules.enabled(Module::Secondary))) {
        return {frame.session,frame.tick,target.instance,probe.instance,request.region,AlignmentStatus::Inactive};
    }
    return query(modules,frame,target,probe,request,ring);
}
} // namespace

Alignment suggestAlignment(const Frame& frame, const Pose& target, const Pose& probe,
                           const AlignmentRequest& request) noexcept {
    return query({},frame,target,probe,request,{});
}
Alignment suggestAlignment(Modules modules, const Frame& frame, const Pose& target,
                           const Pose& probe, AlignmentRequest request) noexcept {
    return queryEnabled(modules,frame,target,probe,request,{});
}
Alignment suggestContourAlignment(Modules modules, const Frame& frame, const Pose& target,
                                  const Pose& probe, AlignmentRequest request,
                                  std::span<const U> orderedRing) noexcept {
    if (!modules.enabled(Module::ContourFit) || orderedRing.empty())
        return {frame.session,frame.tick,target.instance,probe.instance,request.region,
                orderedRing.empty() && modules.enabled(Module::ContourFit) ?
                Status::InvalidInput : Status::Inactive};
    return queryEnabled(modules,frame,target,probe,request,orderedRing);
}
} // namespace surface
