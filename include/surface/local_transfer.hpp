#pragma once
#include <surface/surface.hpp>
#include <cstddef>
#include <limits>

namespace surface {

// The host updates generation on outfit or mesh changes and on instance ID reuse. All three identifiers start at 1.
struct TransferKey {
    Id session{},instance{},generation{};
    constexpr bool operator==(const TransferKey&) const = default;
};
struct TransferWeight { U control{},vertex{}; float weight{}; };
struct ControlOffset { U control{}; Vec3 delta{}; };
struct VertexOffset { U vertex{}; Vec3 delta{}; };
enum class TransferState { Ready, Disabled, Invalid, BudgetLimit };

struct TransferReport {
    TransferState state{TransferState::Invalid};
    TransferKey key{},previous{};
    // Remove this component's old contribution from previous, then replace the contribution for key. Never add to last frame's offsets.
    std::span<const VertexOffset> offsets; // Current nonzero offsets in meters
    std::span<const U> cleared;            // Vertices to clear. Indices belong only to previous.
    std::size_t visits{};                  // Number of active input reads and baked weight visits
};

// Keep one instance per visible target. Read Result in the submission callback if needed.
// Call finish after writeback. All views expire at finish. Advance from one thread.
class LocalTransfer {
public:
    // Supply weights in [0, 1]. For duplicate control point and vertex pairs, keep the largest weight.
    // Normalize only when a vertex's weights sum to more than 1 to preserve edge falloff.
    void bind(U controlCount,U vertexCount,std::span<const TransferWeight> weights);
    // Bake distances along rest mesh edges. Control point IDs are indices into controlVertices.
    // Supply only edges that may transmit offsets. Connect split seams explicitly. Spatial proximity cannot bridge layers.
    // Rebind after topology or rest size changes. Invalid bindings throw std::invalid_argument.
    void bindByEdges(std::span<const Vec3> rest,std::span<const Edge> edges,
                     std::span<const U> controlVertices,float radius);

    // Supply all active control points for the frame. Omitted points default to zero. Duplicates must agree on the offset.
    // maxVisits caps new work. Disabled, invalid or over-budget calls withdraw the entire batch without publishing partial deformation.
    // Clearing the last committed contribution costs no new visits. Call once even when disabled or out of contact.
    [[nodiscard]] TransferReport update(Modules modules,TransferKey key,
        std::span<const ControlOffset> active,
        std::size_t maxVisits=(std::numeric_limits<std::size_t>::max)());
    // Control point IDs map directly to Result::offsets slots. Read only entries listed in activeSlots.
    [[nodiscard]] TransferReport updateFromResult(Modules modules,TransferKey key,
        const Result& source,std::span<const U> activeSlots,
        std::size_t maxVisits=(std::numeric_limits<std::size_t>::max)());
    // accepted means the host applied both removals and new offsets. Rejection retains the last committed state.
    // Do not reenter update or rebind before finishing this batch.
    void finish(bool accepted) noexcept;

private:
    struct Target { U vertex; double weight; };
    struct Sum { U vertex; Vec3d delta; };
    std::vector<std::size_t> starts_;
    std::vector<Target> targets_;
    std::vector<U> lookup_;
    std::vector<ControlOffset> active_;
    std::vector<Sum> sums_;
    std::vector<VertexOffset> output_;
    std::vector<U> committed_,next_,cleared_;
    TransferKey prior_{},pending_{};
    bool rebound_{},staged_{};

    template<class Read>
    TransferReport collect(Modules,TransferKey,bool valid,std::size_t count,
                           std::size_t limit,Read read);
};

} // namespace surface
