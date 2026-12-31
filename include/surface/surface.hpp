#pragma once

#include <surface/vec3.hpp>
#include <surface/modules.hpp>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace surface {
using Id = std::uint64_t;
using U = std::uint32_t;
inline constexpr U spokes = 24;

// Use meters for lengths and one world space for poses and normals. Surface supports ordinary contact alone.
// Socket enables primary ring fitting. Probe describes a contact shape with multiple cross sections.
enum class Role { Surface, Socket, Probe };
struct Attr {
    float radius{};              // Sampling radius along the normal. Zero disables ordinary contact.
    float inverseMass{1.f};      // Relative mobility in [0, 1]
    float dx{},dy{};             // Local direction on the primary ring
    float bx{},by{};             // Weights for fitting local axes to the current pose
    float special{};             // Primary ring boundary weight. On a probe, marks the active region for the same owner.
};
struct Edge { U a{},b{}; };
struct Face { U i[3]{}; };
struct Lift { U node{}, index[8]{}; float weight[8]{}; };
struct Cut { U a{},b{}; float t{}; };   // Interpolate along the edge from a to b.
struct Blend { std::uint16_t node[4]{}; std::uint8_t w[4]{}; }; // Weights sum to 255.
struct Pair { float x{},y{}; };

// Enable the secondary region independently. Output pairs map a slot to a local index in the concatenated ring and band.
struct SecondaryPatch {
    std::vector<U> ring,band,halo,guard;
    std::vector<Edge> output;
    std::vector<Pair> direction,fit; // Unit directions per ring vertex and frame weights per halo vertex
    std::vector<float> distance;     // Distance from each band vertex to the ring. -1 marks the closed interior.
    std::vector<float> weights;      // [band][ring], with each row summing to 1
    float span{};
};

// Prepare static topology once. Each node maps to one output slot by default. A sparse mapping is optional.
struct Mesh {
    Role role{Role::Surface};
    std::vector<Attr> attr;
    std::vector<Edge> edges;
    std::vector<Face> faces;
    std::vector<Lift> lift;
    std::vector<Cut> samples;    // Probe sections in axial order, each with an ordered set of `spokes` samples
    std::vector<U> slots;        // Node to output slot
    std::vector<Blend> transfer; // Output slot to weighted node combination
    std::vector<Edge> output;    // Primary ring pairs of output slot and node, including duplicate seam slots
    std::vector<float> exterior; // Zero at the primary ring, positive distance outside, -1 inside
    SecondaryPatch secondary;
};
struct Rig;
using Shape = std::shared_ptr<const Rig>;
[[nodiscard]] Shape prepare(Mesh mesh);

struct Frame {
    Id session{}, tick{}, capturedNs{}; // Start at 1. Change session when switching scenes.
    float dt{};                         // Seconds. Zero pauses simulation.
    Id budgetNs{};                      // Optional core time budget. Zero disables comparison.
};
struct Pose {
    Id owner{}, instance{};      // Nonzero IDs. Each instance ID must be unique within a frame.
    Shape shape;
    std::span<const Vec3> positions;
    std::span<const Vec3> normals; // Supply for ordinary contact points. Vector length encodes local scale.
    bool primaryOnly{};         // An explicit primary request prevents the secondary region from taking over.
};
// The host selects the instance pair and target region. Alignment defaults to off and makes no assumptions about intent.
enum class AlignmentRegion { None, Primary, Secondary };
// Approach permits a tip short of the plane. Tracking requires the axis segment to cross the plane.
// Inactive and Withdraw always return zero correction.
enum class AlignmentPhase { Inactive, Approach, Tracking, Withdraw };
enum class ProbeTip { Last, First };  // Section order in Mesh::samples
struct AlignmentRequest {
    AlignmentRegion region{};
    AlignmentPhase phase{};
    ProbeTip tip{ProbeTip::Last};
    // Use meters and radians. Guidance limits are independent of the allowed corrections.
    float captureRadius{};  // Positive upper bound on lateral axis error in the target plane
    float maxGap{};         // Maximum normal distance from the tip before crossing. Zero requires a crossing.
    float maxTilt{};        // Maximum angle between axis and normal, strictly between 0 and pi/2
    float maxShift{};       // Maximum lateral shift this frame. Zero disables translation.
    float maxTurn{};        // Maximum turn this frame. Zero disables rotation.
    float strength{1.f};    // In [0, 1]. Start from the current animation pose each frame to avoid accumulating corrections.
};
enum class AlignmentStatus {
    Inactive, Paused, InvalidInput, Unavailable, Degenerate, Ambiguous,
    WrongEnd, OutOfReach, TooOblique, OutsideRadius, Aligned, Blocked, Suggested
};
struct Alignment {
    Id session{}, tick{}, target{}, probe{};
    AlignmentRegion region{};
    AlignmentStatus status{};
    // Unprocessed metrics stay at zero. gap measures separation along the target normal and is zero at a crossing.
    float gap{}, tilt{}, lateralError{}, weight{};
    // Rotate about pivot using the right-hand rule in world space, then translate. Only Suggested can return nonzero corrections.
    Vec3 pivot{}, translation{}, rotationAxis{};
    float rotationRadians{};
    [[nodiscard]] Vec3 rotate(Vec3 direction) const noexcept;
    [[nodiscard]] Vec3 transformPoint(Vec3 position) const noexcept;
};

// Query before step. Read only current samples. No normals, mesh writes or pairing history are required.
// The host chooses how much to apply. Pass only the resulting poses and normals to step.
[[nodiscard]] Alignment suggestAlignment(const Frame& frame, const Pose& target,
                                         const Pose& probe, const AlignmentRequest& request) noexcept;
[[nodiscard]] Alignment suggestAlignment(Modules modules, const Frame& frame, const Pose& target,
                                         const Pose& probe, AlignmentRequest request) noexcept;
// Supply current target point indices in loop order. Estimate the center and normal using edge lengths as weights.
// Ordering must be explicit. A disabled ContourFit or invalid ring yields no correction.
[[nodiscard]] Alignment suggestContourAlignment(Modules modules, const Frame& frame,
    const Pose& target, const Pose& probe, AlignmentRequest request,
    std::span<const U> orderedRing) noexcept;

struct Offset { float xyz[3]{}; };
struct Result {
    Id instance{}, primaryProbe{}, secondaryProbe{}; // Zero means unmatched.
    std::span<const Offset> offsets; // Offsets in meters relative to this frame's uncorrected mesh
};
struct StepInfo {
    U contacts{}, activeEdges{}, primaryPoints{}, secondaryPoints{}, liftBlocks{};
    float maxDepth{}, maxOffset{};
    // Compare only primary observation points and the secondary ring. Zero comparedPoints means no comparable data.
    float maxSampledChange{};
    U comparedPoints{};
    // totalNs includes the solve and submission callback. The caller separately measures capture and subsequent display costs.
    Id detectNs{}, solveNs{}, totalNs{};
    bool overBudget{}, accepted{};
};

// The callback receives a full frame synchronously. Returning false discards the frame state so uncommitted history cannot carry over.
// Views expire when the callback returns. Advance each Simulation serially from one caller. Callbacks must not reenter it.
using Submit = bool (*)(void* context, std::span<const Result> results);
class Simulation {
public:
    Simulation();
    ~Simulation();
    Simulation(const Simulation&) = delete;
    Simulation& operator=(const Simulation&) = delete;
    // Only these four configuration methods may run concurrently with step. Apply a group of changes with one setModules call.
    void setModules(Modules modules) noexcept;
    void enable(Module module) noexcept;
    void disable(Module module) noexcept;
    [[nodiscard]] Modules modules() const noexcept;
    // For alignment or experimental calls on the same source frame, take one modules() snapshot and share it across all calls.
    [[nodiscard]] StepInfo stepWith(Modules snapshot, Frame frame, std::span<const Pose> poses,
                                    Submit submit, void* context = nullptr);
    [[nodiscard]] ModuleReport lastReport() const noexcept;
    // Supply all participants each time. Missing instances are removed automatically. Invalid input throws.
    [[nodiscard]] StepInfo step(Frame frame, std::span<const Pose> poses,
                                Submit submit, void* context = nullptr);
    void reset();
private:
    struct Impl;
    std::unique_ptr<Impl> state;
};
} // namespace surface
