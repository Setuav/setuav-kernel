#pragma once
// Triangles over a surface.
#include <array>
#include <cstdint>
#include <vector>

#include "setuav/core/surface.h"

namespace setuav::core {

// Where along `u` and `v` lines across a surface stand.
struct Steps {
  std::vector<double> u, v;
};

// The steps at which triangles stay within `tolerance` of `surface`, its ends and those of its
// polynomials among them. Two surfaces that share an edge need the same steps along it: take those
// of both together. Fails if the places are not known that closely, or if there would be more of
// them than a mesh can number.
Result<Steps> StepsWithin(const Surface& surface, double tolerance);

// Triangles that run counterclockwise seen from outside, with the surface's own normals.
struct Mesh {
  std::vector<Vec3> places, normals;
  std::vector<std::array<std::int32_t, 3>> triangles;
};

// The squares of `grid`, each cut along its shorter diagonal. One with an edge that is a point
// gives one triangle.
Mesh Triangulate(const Grid& grid);

}  // namespace setuav::core
