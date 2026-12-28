# Setuav Kernel

**Setuav Kernel** is a C++20 NURBS geometry kernel for the outer surfaces (Outer Mold Line, OML) of UAVs. It is the one place where Setuav Studio, and any tool that works on the same airframe, gets those surfaces from.

## Design Goals

- **Single geometric source of truth:** One NURBS representation feeds live 3D editing, analysis meshes, and downstream CAD tools without duplicate geometry formulas.
- **Zero-dependency C++20 core:** Fast compilation, deterministic behavior, no exceptions across core boundaries, and builds for Linux, Windows, and macOS.
- **Sharp scope boundaries:** Only curves, surfaces, tessellation, and the OML data contract. B-Rep booleans, shelling, and STEP export stay in downstream CAD tools (such as those on OpenCASCADE), and live preview booleans stay in Manifold.
- **Grown shape by shape:** An operation enters the kernel together with the first airframe shape that needs it, never ahead of it.

## Architecture

Layer 0, bodies through sections (fuselages, pods and booms), the Python binding and the adapter to OpenCASCADE are here; the other builders of Layer 1 follow.

### Layer 0 — Core (`setuav::core`)
General-purpose, zero-dependency C++20 NURBS library with no aerospace domain types:
- Math primitives (`Vec3`, `Result`/`Error`).
- NURBS curves and surfaces (evaluation, derivatives, analytical normals, pole limits).
- Interpolation and lofting through sections, with creases where a shape has them.
- Tessellation for live editing (smooth normals, feature wires, structured quad grids).
- Canonical OML contract (JSON metadata header + binary `float64` geometry buffers with persistent part IDs, crease tags, and joint definitions), see [docs/oml-contract.md](docs/oml-contract.md).

### Layer 1 — Airframe (`setuav::airframe`)
Parametric UAV outer-surface builders depending only on `setuav::core`:
- Airfoils (NACA, `.dat` import, trailing-edge and thickness/camber shaping).
- Multi-section lifting surfaces (`Corner` / `Smooth` transitions, control-surface boundaries).
- Fuselages (`Sections`, `Three Lines`, `Blended Wing`).
- Tip caps and guide-curve winglets.
- Root extensions (`Straight`, `Continuous`, `Blend`, `Tangent to Body`).
- Booms, pods, rolling-ball joint specs, and full airframe assembly into a single OML package.

### Bindings & Adapters
- **C++ (`CMake`):** Targets `setuav-kernel::core`, `setuav-kernel::airframe` and, with `SETUAV_KERNEL_OCCT`, `setuav-kernel::occt`.
- **Python (`bindings/python`):** `nanobind` + `scikit-build-core` extension for Setuav Studio and scripting.
- **CAD Adapters (`bindings/adapters/occt`):** Optional thin adapter mapping canonical NURBS patches directly to OpenCASCADE `Geom_BSplineSurface` without making the kernel depend on OCCT.

## Planned Layout

```text
setuav-kernel/
├── include/setuav/
│   ├── core/          # Layer 0 public C++20 headers
│   └── airframe/      # Layer 1 public C++20 headers
├── src/
│   ├── core/          # Layer 0 implementation
│   └── airframe/      # Layer 1 implementation
├── bindings/
│   ├── python/        # nanobind Python module
│   └── adapters/      # Optional downstream adapters (e.g. OCCT)
├── tests/
│   ├── cpp/           # Catch2 v3 unit & edge-case tests (ASan/UBSan)
│   ├── oracle/        # pytest + rhino3dm (OpenNURBS) mathematical oracle
│   └── conformance/   # Downstream B-Rep / tolerance conformance checks
├── docs/              # OML contract
└── .github/workflows/ # CI
```

## Verification Strategy

- **C++ unit tests:** Catch2 v3 with AddressSanitizer and UndefinedBehaviorSanitizer.
- **Mathematical oracle:** `rhino3dm` (OpenNURBS, MIT) in `pytest` as a dev-only reference for NURBS validity (`IsValid`), point/derivative/normal accuracy, and `.3dm` inspection.
- **Downstream conformance:** OpenCASCADE `BRepCheck` and surface-deviation verification against canonical OML exports.

## License

Copyright 2026 Setuav contributors.

Licensed under the Apache License, Version 2.0 (the "License"). You may obtain a copy of the License in the [LICENSE](LICENSE) file or at http://www.apache.org/licenses/LICENSE-2.0.
