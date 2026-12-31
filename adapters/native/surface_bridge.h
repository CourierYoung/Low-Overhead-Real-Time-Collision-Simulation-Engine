#pragma once
#include <stdint.h>

#if defined(_WIN32)
# if defined(SC_BUILD)
#  define SC_API __declspec(dllexport)
# else
#  define SC_API __declspec(dllimport)
# endif
# define SC_CALL __cdecl
#else
# define SC_API __attribute__((visibility("default")))
# define SC_CALL
#endif
#ifdef __cplusplus
extern "C" {
#endif

/* Serialize calls per instance. Use one host coordinate space for all vectors and host units for lengths and offsets.
   Unity uses meters and Unreal uses centimeters. Subtract a common origin before casting positions to float. Supply unit normals. */
typedef struct ScWorld ScWorld;
typedef struct ScVec { float x, y, z; } ScVec;
typedef struct ScNode { float radius, inverse_mass; } ScNode;
typedef struct ScEdge { uint32_t a, b; } ScEdge;
typedef struct ScStats {
    uint64_t detect_ns, solve_ns, total_ns;
    uint32_t contacts, active_edges;
    float max_depth, max_offset;
} ScStats;
enum { SC_ABI=1, SC_UNITY=1, SC_UNREAL=2 };
enum { SC_OK=0, SC_INVALID=1, SC_STATE=2, SC_UNKNOWN=3, SC_COUNT=4, SC_INTERNAL=5 };
enum {
    SC_SOFT=1, SC_SPREAD=2, SC_DAMPING=4, SC_DISTANCE=8,
    SC_PARALLEL=16, SC_TIMING=32, SC_SAMPLING=64, SC_DEFAULT_FLAGS=127
};
SC_API uint32_t SC_CALL sc_version(void);
SC_API ScWorld* SC_CALL sc_create(uint32_t coordinates);
SC_API void SC_CALL sc_destroy(ScWorld* world);
/* Reset keeps mesh bindings. Rebind after a model change. A new scene can use a new session. */
SC_API int SC_CALL sc_reset(ScWorld* world);
/* Rebinding an instance replaces its shape and clears registered faces. Use 1..65534 nodes, radii of 0..31 mm,
   and inverse_mass in [0,1]. Ordinary contact skips nodes with zero radius or zero inverse_mass. */
SC_API int SC_CALL sc_bind(ScWorld* world, uint64_t instance, const ScNode* nodes,
    uint32_t count, const ScEdge* edges, uint32_t edge_count);
SC_API int SC_CALL sc_unbind(ScWorld* world, uint64_t instance);
/* Stage each participant once per step. Staging copies the input.
   Ordinary contact requires different owners. Use nonzero session, tick and captured_ns values. Supply dt in seconds. */
SC_API int SC_CALL sc_stage(ScWorld* world, uint64_t owner, uint64_t instance,
    const ScVec* positions, const ScVec* normals, uint32_t count);
SC_API int SC_CALL sc_solve(ScWorld* world, uint64_t session, uint64_t tick, uint64_t captured_ns,
    float dt, uint32_t flags, ScStats* stats);
SC_API int SC_CALL sc_read(ScWorld* world, uint64_t instance, ScVec* offsets, uint32_t count);
/* Call finish(1) after reading and accepting the entire batch. On cancellation, rejection or error, finish(0) discards it and clears history.
   Use finish(0) to discard staged inputs before solving as well. The caller owns the writeback targets. */
SC_API int SC_CALL sc_finish(ScWorld* world, int accepted);
/* Optional local fitting leaves the sc_solve baseline unchanged. Register triangle faces by bound vertex index.
   Register at most 4 * node_count + 1024 faces. Register them again after rebinding.
   Inputs and outputs use host space. Results from this batch can feed another correction. */
typedef struct ScFace { uint32_t a, b, c; } ScFace;
typedef struct ScCapsule {
    ScVec start, end;
    float radius, max_correction;
    uint32_t passes, max_faces;
} ScCapsule;
typedef struct ScFit {
    uint32_t faces, changed;
    float before_depth, after_depth, max_correction;
} ScFit;
enum { SC_BUDGET=6 };
SC_API int SC_CALL sc_faces(ScWorld* world, uint64_t instance, const ScFace* faces, uint32_t count);
/* Call after a successful solve and before finish. Supply up to 4096 writable vertex indices in active.
   Pass the full mesh offsets from sc_read. Only active entries change in place. Other neighbors keep the supplied offsets.
   Check after_depth for residual penetration even on SC_OK. Failure leaves offsets unchanged. */
SC_API int SC_CALL sc_fit(ScWorld* world, uint64_t instance, const ScCapsule* capsule,
    const uint32_t* active, uint32_t active_count, ScVec* offsets, uint32_t count, ScFit* fit);
/* Optional secondary motion. Call per control point after solve and before finish. Supply inputs along host-local XYZ axes.
   Use host units for lengths, radians for axis-angle rotation vectors, and the corresponding units per second squared for accelerations.
   Repeated reads in a step apply force only once. Skipping a batch discards previous velocity. */
typedef struct ScChannel {
    float frequency_hz, damping_ratio;
    ScVec lower, upper, acceleration;
} ScChannel;
typedef struct ScDrive { ScChannel linear, angular; } ScDrive;
typedef struct ScMotion { ScVec translation, rotation, linear_velocity, angular_velocity; } ScMotion;
enum { SC_LINEAR=1, SC_ANGULAR=2 };
SC_API int SC_CALL sc_motion(ScWorld* world, uint64_t instance, uint64_t control,
    uint32_t flags, const ScDrive* drive, ScMotion* result);
#ifdef __cplusplus
}
#endif
