#pragma once
#include <surface/local_transfer.hpp>

namespace surface {

struct Capsule {
    Vec3 start{}, end{}; // Coincident endpoints define a sphere.
    float radius{};
};
struct LocalFitOptions {
    float maxCorrection{}; // Required maximum additional correction per point relative to the input offset, in meters
    float clearance{};
    unsigned passes{2}; // 1 to 8
    std::size_t maxVertices{512}, maxFaces{2048};
    float minAreaRatio{.05f}; // Lower bound on the area ratio projected onto the original face normal
    // Optional direction in which to push a point or face exactly on the axis. The host derives it from the approach direction.
    // The default zero vector leaves the side unspecified. Express this vector in the same space as positions.
    Vec3 escapeDirection{};
    float allowedDepth{}; // Stop at this penetration tolerance in meters. Zero retains only numerical tolerance.
};
enum class FitState { Disabled, Invalid, BudgetLimit, Ready, Limited };
struct FitReport {
    FitState state{FitState::Invalid};
    // In active order, including input offsets. Replace existing offsets without adding them again. Valid only for Ready or Limited.
    std::span<const VertexOffset> offsets{};
    std::size_t vertices{}, faces{}, changed{};
    double depthBefore{}, depthAfter{}, maxCorrection{}; // Meters, including clearance, over the queried region only
    unsigned passes{};
    std::size_t faceQueries{}; // Includes initial checks, validation and retries. Excludes distant faces skipped by the search.
};

// Use one instance per topology and rebind when the mesh changes. Check only active vertices and adjacent faces each frame.
// Only vertices in active may move. Others stay fixed at positions. The returned view can serve as active for the next fit.
// That call invalidates the old view. Fitting successive shapes does not recheck earlier shapes.
class LocalFit {
public:
    // Out-of-range or repeated indices at bind time throw std::invalid_argument. Collapsed adjacent faces make fit return Invalid.
    void bind(U vertexCount, std::span<const Face> faces);
    [[nodiscard]] FitReport fit(Modules modules, std::span<const Vec3> positions,
        std::span<const VertexOffset> active, Capsule shape, LocalFitOptions options);
private:
    std::vector<Face> faces_;
    std::vector<std::size_t> starts_;
    std::vector<U> neighbors_, slot_, localFaces_;
    std::vector<unsigned char> seen_;
    std::vector<VertexOffset> output_, inputCopy_;
    std::vector<Vec3d> correction_, originalNormals_;
    void clearPatch() noexcept;
};

} // namespace surface
