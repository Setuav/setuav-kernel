#pragma once
// Triangles over a surface.
#include <array>
#include <cstdint>
#include <vector>

#include "setuav/core/contract.h"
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

// Places on the patches of a part, in rows around it: all of them at the same steps, from its first
// patch on. A row that closes has its first place at its end again.
struct PartRows {
  std::vector<double> around;  // Of the places in a row: the number of the patch, and `u` in it.
  std::vector<double> along;   // Of the rows: the number of the patch, and `v` in it.
  std::vector<Vec3> places;
  std::vector<std::size_t> stations;  // The rows that the stations of the part stand at.
};

// Rows whose triangles stay within `tolerance` of the part. Fails like `StepsWithin`, and unless
// each patch has the others beside it and behind it whole.
Result<PartRows> RowsWithin(const Part& part, double tolerance);

}  // namespace setuav::core
