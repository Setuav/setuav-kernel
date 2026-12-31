<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.png">
  <img alt="NURBS surfaces of aircraft: control points, a body, a winglet, a blended wing and its sections" src="assets/banner-light.png">
</picture>

# Setuav Kernel

A C++20 kernel for the outer surfaces of UAVs. It makes bodies, wings and everything between them as NURBS, and hands them on in one file. [Setuav Studio](https://github.com/Setuav/Studio) takes all its surfaces from it.

It has no dependencies and stays within a tolerance that you set.

## What it does

- **Bodies** through sections, drawn by their outlines, or blended into the wing
- **Wings** with corners, rounded corners or smooth transitions
- **Tips and roots**: round and sharp caps, raked tips, winglets, roots that run into a body or lie on it
- **Roundings** of a given radius where two parts meet
- **Cuts** by a plane, with the length and the area of each outline
- **Meshes** within a tolerance

It makes no solids: booleans, shells and STEP files are the work of a CAD kernel.

## Use

With Python 3.12 or newer:

```bash
pip install setuav-kernel
```

```python
import setuav_kernel as kernel

HERE = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]


def section(x, diameter):
    return kernel.BodySection((x, 0, 0), (0, 0, 0), kernel.Profile("circle", {"diameter": diameter}))


body = kernel.build_body(
    "body", "fuselage", "fuselage", HERE,
    [section(0, 60), section(200, 90), section(600, 40)],
    straight=False, front=kernel.BodyEnd(dome=1.0), rear=kernel.BodyEnd(), tolerance=0.01,
)  # In mm.

hull = kernel.Hull.of([(body, HERE)], tolerance=0.01, fineness=0.05)
(outline,) = kernel.cut(hull, (200, 0, 0), (1, 0, 0), tolerance=0.01)
print(outline.area)

with open("body.soml", "wb") as file:
    file.write(kernel.write(kernel.Document(0.01, [body])))
```

In C++, with a C++20 compiler and CMake 3.24 or newer, install the sources into a folder:

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release
cmake --build build/release --config Release
cmake --install build/release --prefix <folder>
```

```cmake
find_package(setuav-kernel 0.1 REQUIRED)  # With <folder> in CMAKE_PREFIX_PATH.
target_link_libraries(my_program PRIVATE setuav-kernel::airframe)
```

`add_subdirectory` with the sources gives the same targets, and it is the only way to the adapter to OpenCASCADE.

**[OML_CONTRACT.md](OML_CONTRACT.md)** describes the file, for programs that read it without the kernel.

## Known limits

- A rounding fails where a wing hardly reaches into its body.
- A cut fails where it goes through parts of one hull that run into each other. Cut each of them as a hull of its own.

Both say so with an error and give no wrong shape.

## Develop

```bash
cmake --preset dev-asan && cmake --build --preset dev-asan
ctest --preset dev-asan --output-on-failure
uv sync --group dev && uv run pytest
```

`src/core` holds curves, surfaces and what is done with them, and knows nothing of aircraft. `src/airframe` makes the parts of aircraft on top of it. `bindings` has the Python module and an optional adapter to OpenCASCADE. [CONTRIBUTING.md](CONTRIBUTING.md) says how to send a change, [CHANGELOG.md](CHANGELOG.md) what has changed.

## License

[Apache License 2.0](LICENSE). Copyright 2026 Setuav contributors.
