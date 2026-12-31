# Changelog

All notable changes to Setuav Kernel are documented in this file. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before 1.0 a new minor version may change what is there.

## [Unreleased]

The first version, 0.1.0.

### Added

- NURBS curves and surfaces, with interpolation, lofts and curves fitted within a tolerance.
- Bodies through sections, drawn by their outlines, or blended into the wing.
- Wings with corners, rounded corners or smooth transitions, from NACA airfoils or from points.
- Tips and roots: round and sharp caps, raked tips, winglets, and roots that run into a body or lie on it.
- Roundings of a given radius where two parts meet.
- Cuts by a plane, with the length and the area of each outline.
- Meshes within a tolerance.
- The `.soml` file, version 2 of the [OML contract](OML_CONTRACT.md).
- A Python module for Python 3.12 and newer, a CMake package, and an adapter to OpenCASCADE.
