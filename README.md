# Setuav Kernel

> Not released yet.

**Setuav Kernel** is a C++20 geometry kernel for the outer surfaces (Outer Mold Line, OML) of UAVs. It makes them as NURBS from the shapes that an aircraft is designed with, and hands them on in one file. [Setuav Studio](https://github.com/Setuav/Studio) takes all its surfaces from it: those on the screen, those that analyses mesh, and those that become solids.

It has no dependencies, throws no exceptions, and stays within a tolerance that you set (0.01 mm unless you say otherwise).

## Install

For Python 3.12 or newer, from this repository, with a C++20 compiler and CMake 3.24 or newer:

```bash
pip install .
```

## Use

```python
import setuav_kernel as kernel

IDENTITY = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]


def line(*points):
    """A line through points: how far along the body, the value there, and whether it is smooth."""
    return kernel.Line([kernel.LinePoint(*point) for point in points])


body = kernel.build_lines_body(
    "body", "fuselage", "fuselage", IDENTITY,
    top=line((0, 0, True), (200, 50, True), (600, 20, False)),
    bottom=line((0, 0, True), (200, -40, True), (600, 0, False)),
    side=line((0, 0, True), (250, 45, True), (600, 10, False)),
    waist=line((0, 50, False), (600, 50, False)),
    top_roundness=line((0, 100, False), (600, 100, False)),
    bottom_roundness=line((0, 100, False), (600, 60, False)),
    tolerance=0.01,
)  # A body 600 mm long with a round nose, in mm.

surface = body.patches[0].surface
places, normals, triangles = kernel.mesh(surface, *kernel.steps_within(surface, 0.1))

with open("body.soml", "wb") as file:
    file.write(kernel.write(kernel.Document(0.01, [body])))
```

In C++ add the sources with `add_subdirectory` and link `setuav-kernel::airframe`, or `setuav-kernel::core` to only read files and work on surfaces.

## What it makes

- **Bodies** through sections, between a top, a bottom and a side line, or blended into their wing, with round, pointed and flat ends.
- **Wings** through sections with corners, rounded corners or smooth transitions, of NACA airfoils or of points.
- **Tips and roots** that carry a wing on: round and sharp caps, raked tips and winglets along guide lines, and roots that run into a body or lie on its surface.
- **Roundings** where two parts meet, as a ball of a given radius leaves them that rolls along both.

A part comes with its patches, their shared edges and which of these are sharp, and a skeleton: the sections and lines that it was made along. A document holds the parts of an airframe, their mirror images and how they meet. [The OML contract](docs/oml-contract.md) describes its file, for programs that read it without the kernel.

Solids are not its work: booleans, shells and STEP files belong to a CAD kernel. An optional adapter turns a part into a solid of OpenCASCADE.

## Layout

| Folder | Content |
|---|---|
| `include/setuav/core`, `src/core` | Curves and surfaces, fitting, meshes, meetings of surfaces, the file. Knows nothing of aircraft. |
| `include/setuav/airframe`, `src/airframe` | Airfoils, wings, bodies, tips and roots, on top of `core` |
| `bindings/python` | The Python module |
| `bindings/adapters/occt` | The adapter to OpenCASCADE, with `-DSETUAV_KERNEL_OCCT=ON` |
| `tests/cpp`, `tests/oracle` | C++ tests, and tests against OpenNURBS |

## Develop

```bash
cmake --preset dev-asan && cmake --build --preset dev-asan
ctest --preset dev-asan --output-on-failure
uv sync --group dev && uv run pytest
```

The C++ tests run with sanitizers for memory and undefined behavior. The Python tests compare curves, surfaces and their derivatives with OpenNURBS.

## License

Copyright 2026 Setuav contributors.

Licensed under the Apache License, Version 2.0 (the "License"). You may obtain a copy of the License in the [LICENSE](LICENSE) file or at http://www.apache.org/licenses/LICENSE-2.0.
