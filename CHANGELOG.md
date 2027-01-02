# Changelog

All notable changes to Setuav Kernel are documented in this file. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before 1.0 a new minor version may change what is there.

## [0.2.4] - 2027-01-02

### Fixed

- A smooth body no longer swings out where its sections stand unevenly. Through circles of 20, 60, 120, 120 and 40 mm, the first four 40 mm apart and the last 780 mm behind them, it grew to 1469 mm; now it stays within 125 mm. It is drawn by the natural cubic spline, which bends the least of all smooth curves through the sections, so that every smooth body changes a little.
- A ball that does not fit at an end of a body, where that opens quickly, is made smaller. Before, building the body could take no end, until the memory was full.
- A body that is rounded at both ends no longer reads beyond its rows where the patch behind the front rounding needs more of them, which could end the program.
- Two rounded corners of a wing may meet in the middle of a section. Before, that could end the program.

## [0.2.3] - 2027-01-01

### Fixed

- A ball rolls around hulls as it did before 0.2.2, which refused some roundings with "It runs over an open end" though nothing is open there: 31 of 711 that were tried.

## [0.2.2] - 2027-01-01

### Fixed

- The search for the line where two hulls meet ends also where it passes near a corner at which two edges part at a small angle, such as the tip of a wing. Before, it could go back and forth there without an end, until the memory was full.

## [0.2.1] - 2026-12-31

### Fixed

- The lines where two hulls meet are found also where one has an edge as thin as the trailing edge of a wing. Before, that could fail with "It runs into a corner", depending on where exactly they cross.

## [0.2.0] - 2026-12-31

### Changed

- A fuselage, a pod and a boom are all of the kind `body`: the kind of a part says how its surface is made, and its component what it is in the project. This makes version 3 of the OML contract. Files of version 2 are refused.
- In Python `build_body`, `build_lines_body` and `Part.placed` no longer take a `kind`.

## [0.1.0] - 2026-12-31

The first version.

### Added

- NURBS curves and surfaces, with interpolation, lofts and curves fitted within a tolerance.
- Bodies through sections, drawn by their outlines, or blended into the wing.
- Wings with corners, rounded corners or smooth transitions, from NACA airfoils or from points.
- Tips and roots: round and sharp caps, raked tips, winglets, and roots that run into a body or lie on it.
- Roundings of a given radius where two parts meet.
- Cuts by a plane, with the length and the area of each outline.
- Meshes within a tolerance.
- The `.soml` file, version 2 of the OML contract.
- A Python module for Python 3.12 and newer, a CMake package, and an adapter to OpenCASCADE.
