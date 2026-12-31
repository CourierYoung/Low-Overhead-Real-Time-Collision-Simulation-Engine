# Changelog

## 2026-12-31 - Initial source import (unreleased)

### Contact and deformation

- The C++20 core detects contacts, manages instances and frames, and submits results in a single batch. The default configuration preserves existing solver behavior. Start with `Modules::coreOnly()` to enable features individually.
- [Module settings](include/surface/modules.hpp) expose 30 switches, 17 enabled by default. The frame report distinguishes requested modules, modules whose dependencies are met, and modules that ran. Standalone operations return their own results.
- The library supports local measurements, contour fitting, offset transfer, local surface correction, and secondary translation and rotation. Bone chains, fabric constraints, and distance fields currently expose C++ APIs only.
- Enable pause retention explicitly to keep the preferred contact across a pause. [Curved paths, continuous collision detection, and adaptive substeps](experimental/) build as separate libraries. The host calls each one explicitly.

### Integration and builds

- The [host interface](include/surface/host.hpp) separates access to positions and normals from permission to write poses and offsets. The game supplies the current pose. The adapter applies each correction to the matching instance. After the host accepts a batch, verify that the renderer uses the corrected geometry.
- The [adapters](adapters/) include a native C API, C# bindings for Unity, and Unreal plugin source. Each game still needs its own data capture, writeback, and runtime validation.
- Build the core with CMake from the repository root. Set `SURFACE_BUILD_ADAPTERS=ON` to build the native bridge. On Windows x64 with MSVC, the install step stages files for both hosts. Build the three optional libraries separately from `experimental`.
