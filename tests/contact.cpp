#include <surface/surface.hpp>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace surface;

static void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Batch {
    unsigned calls{};
    bool accept{};
    float a{}, b{};
};

// Result views expire at callback return. Retain only the needed values.
static bool receive(void* context, std::span<const Result> results) {
    auto& batch = *static_cast<Batch*>(context);
    ++batch.calls;
    check(results.size() == 2, "expected a whole frame");
    unsigned seen = 0;
    for (const auto& result : results) {
        check(result.offsets.size() == 2, "unexpected output size");
        for (auto& offset : result.offsets)
            for (float v : offset.xyz) check(std::isfinite(v), "nonfinite offset");
        if (result.instance == 101) { batch.a = result.offsets[0].xyz[2]; seen |= 1; }
        if (result.instance == 202) { batch.b = result.offsets[0].xyz[2]; seen |= 2; }
    }
    check(seen == 3, "missing instance");
    return batch.accept;
}

int main() try {
    // Each side has one contact sample and one interior point connected by an edge constraint.
    Mesh mesh;
    mesh.attr = {Attr{.01f}, Attr{}};
    mesh.edges = {{0, 1}};
    const Shape shape = prepare(mesh);
    Simulation simulation;
    auto step = [&](Id session, Id tick, float z, bool accept = true) {
        // The surfaces overlap for z > 0 and separate for z < 0.
        const std::array p{Vec3{0, 0, z}, Vec3{0, 0, z - .03f}};
        const std::array q{-p[0], -p[1]};
        const std::array n{Vec3::UnitZ(), Vec3::UnitZ()};
        const std::array m{-n[0], -n[1]};
        const std::array poses{Pose{1, 101, shape, p, n}, Pose{2, 202, shape, q, m}};
        const Frame frame{session, tick, tick * 16'000'000, .016f};
        Batch batch{0, accept};
        const StepInfo info = simulation.step(frame, poses, receive, &batch);
        check(batch.calls == 1 && info.accepted == accept, "batch submission");
        if (z > 0) {
            check(info.contacts == 1 && info.activeEdges == 2, "contact or edge inactive");
            check(batch.a < 0 && batch.b > 0, "wrong direction");
            check(std::abs(batch.a + batch.b) < 1.e-7f, "asymmetric correction");
        } else {
            check(info.contacts == 0 && batch.a == 0 && batch.b == 0, "stale displacement");
        }
    };

    step(1, 1, -.01f);
    step(1, 2, .001f);
    step(1, 3, .001f, false);
    step(1, 4, -.01f); // Rejecting the batch must leave no rebound.
    step(1, 5, .001f);
    step(2, 1, -.01f); // A new session must discard old offsets even when it reuses the instance ID.

    mesh.edges = {{0, 2}};
    bool rejected = false;
    try { (void)prepare(mesh); }
    catch (const std::exception&) { rejected = true; }
    check(rejected, "invalid edge accepted");
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
