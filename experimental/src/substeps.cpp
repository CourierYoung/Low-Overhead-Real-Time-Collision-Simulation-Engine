#include <surface/experimental/substeps.hpp>
#include "distance_constraint.hpp"
#include <algorithm>
#include <cmath>

namespace surface::experimental {

StepReport planSubsteps(float seconds, double travel, std::size_t count,
                       SubstepOptions options) noexcept {
    if (!std::isfinite(seconds) || seconds < 0 || !std::isfinite(travel) || travel < 0 ||
        !std::isfinite(options.maxStepSeconds) || options.maxStepSeconds <= 0 ||
        !std::isfinite(options.maxTravel) || options.maxTravel <= 0 ||
        !options.maxSubsteps || !options.iterations) return {};
    if (seconds == 0) return {StepState::Paused};

    // Divide before multiplying to avoid overflow when budgeting for many edges.
    std::uint64_t cap = options.maxSubsteps;
    if (count)
        cap = (std::min)(cap, options.maxProjections / count / options.iterations);
    if (!cap) return {StepState::InsufficientBudget};
    const double required = std::ceil((std::max)({1., double(seconds) / options.maxStepSeconds,
                                                 travel / options.maxTravel}));
    const unsigned steps = static_cast<unsigned>((std::min)(required, double(cap)));
    const float h = seconds / static_cast<float>(steps);
    if (!(h > 0)) return {StepState::NumericalFailure};
    return {StepState::Planned, steps, h, required > double(cap),
            std::uint64_t(count) * options.iterations * steps};
}

StepReport DistanceStepper::advance(std::span<Particle> particles,
        std::span<const DistanceLink> links, StepInput input, SubstepOptions options) {
    if (particles.empty() || !input.acceleration.allFinite() ||
        !std::isfinite(input.externalTravel) || input.externalTravel < 0) return {};
    auto report = planSubsteps(input.seconds, input.externalTravel, links.size(), options);
    if (report.state != StepState::Planned) return report;

    // Estimate free motion with semi-implicit integration. Constraint corrections may increase actual travel.
    const double dv = input.acceleration.cast<double>().norm() * input.seconds;
    double travel = input.externalTravel;
    for (const auto& p : particles) {
        if (!p.position.allFinite() || !p.velocity.allFinite() ||
            !std::isfinite(p.inverseMass) || p.inverseMass < 0) return {};
        const double speed = p.velocity.cast<double>().norm() + (p.inverseMass > 0 ? dv : 0.);
        travel = (std::max)(travel, speed * input.seconds);
    }
    for (const auto& c : links) {
        if (c.a >= particles.size() || c.b >= particles.size() || c.a == c.b ||
            !std::isfinite(c.restLength) || c.restLength < 0 ||
            !std::isfinite(c.stiffness) || c.stiffness < 0) return {};
    }
    report = planSubsteps(input.seconds, travel, links.size(), options);
    if (report.state != StepState::Planned) return report;

    const float h = report.stepSeconds;
    pending_.assign(particles.begin(), particles.end());
    previous_.resize(particles.size());
    lambda_.resize(links.size());
    report.projections = 0;
    report.state = StepState::NumericalFailure;
    for (unsigned step = 0; step < report.substeps; ++step) {
        const float elapsed = input.seconds * (float(step + 1) / float(report.substeps));
        for (std::size_t i = 0; i < pending_.size(); ++i) {
            auto& p = pending_[i];
            previous_[i] = p.position;
            if (p.inverseMass == 0) {
                p.position = particles[i].position + p.velocity * elapsed;
            } else {
                p.velocity += input.acceleration * h;
                p.position += p.velocity * h;
            }
            if (!p.position.allFinite()) return report;
        }

        std::fill(lambda_.begin(), lambda_.end(), 0.f);
        for (unsigned pass = 0; pass < options.iterations && !links.empty(); ++pass) {
            for (std::size_t j = 0; j < links.size(); ++j) {
                const auto& c = links[j];
                auto& a = pending_[c.a];
                auto& b = pending_[c.b];
                Vec3 da, db;
                ++report.projections;
                if (!solveDistanceConstraint(a.position, a.inverseMass, b.position, b.inverseMass,
                        c.restLength, c.stiffness, h, lambda_[j], da, db)) return report;
                a.position += da;
                b.position += db;
            }
        }

        for (std::size_t i = 0; i < pending_.size(); ++i) {
            auto& p = pending_[i];
            if (p.inverseMass > 0) p.velocity = (p.position - previous_[i]) / h;
            if (!p.position.allFinite() || !p.velocity.allFinite()) return report;
        }
    }
    std::copy(pending_.begin(), pending_.end(), particles.begin());
    report.state = StepState::Advanced;
    return report;
}

} // namespace surface::experimental
