#pragma once

#include <surface/local_transfer.hpp>
#include <array>

namespace surface {

// Specify a frequency (> 0 Hz) and damping ratio (>= 0) for each enabled channel.
// Each axis range must include zero. Two zero bounds lock that axis to the reference pose.
struct MotionChannel {
    float frequencyHz{}, dampingRatio{};
    Vec3 lower{}, upper{}, acceleration{};
};

struct MotionInput {
    MotionChannel linear;  // Local translation in meters and acceleration in m/s^2
    MotionChannel angular; // Local rotation vector in radians and acceleration in rad/s^2
};

enum class MotionState { Advanced, Paused, Repeated, Disabled, Invalid, OutOfOrder };
// Defaults to a valid identity transform. Rows produce X, Y and Z in a shared local frame.
// Multiply each row by the column vector [x,y,z,1]. Input, output and the fourth column use meters.
// The fourth column includes translation from rotation about the pivot. Do not subtract the pivot again.
class MotionTransform {
public:
    using Rows=std::array<std::array<double,4>,3>;
    [[nodiscard]] bool valid() const noexcept { return valid_; }
    [[nodiscard]] const Rows& rows() const noexcept { return rows_; }
    // Return displacement from the original point. Return zero on invalid transforms, invalid points or overflow.
    [[nodiscard]] Vec3 offsetAt(Vec3 point) const noexcept;
    [[nodiscard]] bool tryOffsetAt(Vec3 point,Vec3& delta) const noexcept;
private:
    friend struct MotionReport;
    Rows rows_{{{1,0,0,0},{0,1,0,0},{0,0,1,0}}};
    Vec3d pivot_{}, translation_{}, diagonalDelta_{};
    bool valid_{true};
    [[nodiscard]] Vec3d rotationDelta(const Vec3d& relative) const noexcept;
};

struct MotionReport {
    MotionState state{MotionState::Invalid};
    // angularVelocity gives the rate of change of each local rotation vector component.
    Vec3 translation{}, rotation{}, linearVelocity{}, angularVelocity{};

    // The local rotation vector gives the axis by direction and the angle by length. Rotate about pivot, then translate.
    // Build once for all points sharing the transform. Disabled, failed or unavailable results return an identity flagged as invalid.
    [[nodiscard]] MotionTransform transform(Vec3 pivot) const noexcept;
    // Return displacement from this frame's point before secondary motion. Use it directly as ControlOffset::delta.
    // Return zero when disabled, unavailable, outside the representable range or given invalid coordinates.
    [[nodiscard]] Vec3 offsetAt(Vec3 point,Vec3 pivot) const noexcept;
};

// Use one instance per control point. Inputs and outputs share a local frame that moves with the object.
// Update generation when the binding or local frame changes. Call reset() after interruptions or rejected submissions.
class SecondaryMotion {
public:
    void reset() noexcept;
    // Use only this frame's active time for dt in seconds. Pauses and redraws of the same tick do not reapply forces.
    // Call every frame, even when disabled. Disabling clears only that channel. Omit parameters for disabled channels.
    [[nodiscard]] MotionReport update(Modules modules,Frame frame,TransferKey key,
                                      const MotionInput& input) noexcept;
private:
    struct ChannelState {
        Vec3d position{}, velocity{};
        void constrain(const MotionChannel& input) noexcept;
        bool advance(const MotionChannel& input,double dt) noexcept;
    };
    ChannelState linear_,angular_;
    TransferKey key_{};
    Id tick_{}, capturedNs_{};
};

} // namespace surface
