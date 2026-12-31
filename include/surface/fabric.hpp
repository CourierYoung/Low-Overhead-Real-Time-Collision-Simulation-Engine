#pragma once
#include <surface/local_transfer.hpp>

namespace surface {

struct FabricTether {
    U vertex{}, anchor{}; // The host pose drives anchor. This module always pins it.
    float maxDistance{};   // Meters. Apply tension only beyond this distance.
};
struct FabricHinge {
    U i{}, j{}, k{}, m{}; // Faces (i,j,k) and (j,i,m) wind in opposite directions along the shared edge i to j.
};
struct FabricOptions {
    float maxCorrection{}; // Required limit in meters on each point's additional correction relative to its input offset this frame
    float stretch{1}, compression{1}, tether{1}, bend{1}; // Correction fraction per pass in [0, 1]. Zero disables the constraint.
    unsigned passes{2}; // 1 to 8
    std::size_t maxVertices{512}, maxConstraints{4096};
};
struct FabricBinding {
    std::size_t skippedEdges{}, skippedHinges{}; // Rest-pose degeneracies excluded from the index
};
enum class FabricState { Disabled, Invalid, BudgetLimit, Ready, Limited };
struct FabricReport {
    FabricState state{FabricState::Invalid};
    // Only Ready and Limited provide replacement offsets in active order. Limited indicates residual error or degeneracy.
    std::span<const VertexOffset> offsets{};
    std::size_t vertices{}, movable{}, changed{};
    std::size_t edges{}, tethers{}, hinges{}; // Distinct enabled constraints touching movable points
    std::size_t skipped{}; // Constraints with no valid direction or bend angle at final validation
    unsigned passes{};
    double maxCorrection{}, maxLengthError{}, maxTetherError{}; // Meters. Measure final errors only in enabled directions.
    double maxAngleError{}; // Absolute shortest angular difference in radians
};

// Project positions only for points explicitly allowed this frame. Do not advance time or retain velocities.
class Fabric {
public:
    // Supply rest and current positions in meters and each constraint once. Invalid indices or parameters throw std::invalid_argument.
    // Mobility weights range from 0 to 1 and default to 1. Anchors stay fixed regardless of weight.
    FabricBinding bind(std::span<const Vec3> rest, std::span<const Edge> edges,
        std::span<const FabricTether> tethers = {}, std::span<const FabricHinge> hinges = {},
        std::span<const float> inverseMass = {});

    // List each active vertex once. Start at positions plus input offsets. Unlisted vertices stay fixed at positions.
    // Listed fixed vertices retain their input offsets. Visit only constraints directly connected to movable vertices.
    // The budget caps active vertices and unique constraints per pass. Exceeding either cap yields no output. Reuse the view as active
    // until the next project or bind call invalidates it. Access each mesh instance from a single thread.
    [[nodiscard]] FabricReport project(Modules modules, std::span<const Vec3> positions,
        std::span<const VertexOffset> active, FabricOptions options);

private:
    struct Link { Edge edge; double length; };
    struct Fold { FabricHinge hinge; double sine, cosine; };
    struct Index {
        std::vector<std::size_t> starts;
        std::vector<U> neighbors, selected;
        std::vector<unsigned char> seen;
        template<class Nodes> void build(std::size_t vertices, std::size_t count, Nodes nodes);
        bool gather(U vertex, std::size_t& remaining);
        void reset() noexcept;
    };
    Index edgeIndex_, tetherIndex_, hingeIndex_;
    std::vector<Link> edges_;
    std::vector<FabricTether> tethers_;
    std::vector<Fold> hinges_;
    std::vector<float> massWeights_;
    std::vector<U> slots_;
    std::vector<VertexOffset> output_, inputCopy_;
    std::vector<Vec3d> correction_;
};

} // namespace surface
