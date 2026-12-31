#pragma once

#include <surface/vec3.hpp>
#include <cmath>

namespace surface {

// One XPBD distance projection. The caller retains lambda across iterations of the same substep.
// Zero stiffness selects a rigid constraint. Return zero correction if the direction is undefined or neither point can move.
inline bool solveDistanceConstraint(
    const V& a, float inverseMassA, const V& b, float inverseMassB,
    float restLength, float stiffness, float dt, float& lambda,
    V& correctionA, V& correctionB) noexcept {
    const V edge = a - b;
    correctionA = correctionB = V::Zero();
    constexpr float epsilon = 1.e-6f;
    const float length = edge.norm();
    if (!std::isfinite(length)) return false;
    if (length <= epsilon) return true;
    if (stiffness != 0.f && !(dt > 0.f)) return false;

    const float compliance = stiffness == 0.f ? 0.f : 1.f / (stiffness * dt * dt);
    const float denominator = (inverseMassA + inverseMassB) + compliance;
    if (!std::isfinite(denominator)) return false;
    if (std::abs(denominator) <= epsilon) return true;

    const float residual = (length - restLength) + compliance * lambda;
    const float increment = (-1.f / denominator) * residual;
    const float next = lambda + increment;
    if (!std::isfinite(next)) return false;
    const V impulse = (edge / length) * increment;
    correctionA = impulse * inverseMassA;
    correctionB = impulse * -inverseMassB;
    lambda = next;
    return true;
}

} // namespace surface
