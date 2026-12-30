#pragma once
// What a plane cuts out of a hull.
#include <memory>
#include <vector>

#include "setuav/core/hull.h"
#include "setuav/core/result.h"
#include "setuav/core/vec.h"

namespace setuav::core {

// A line along which a plane cuts a hull, counterclockwise around what is inside of the hull, seen
// from where the plane's normal points. One that closes has its first place at its end again; one
// that does not ends at an edge that nothing goes on from.
struct Outline {
  std::vector<Vec3> places;
  bool closed = false;
  double length = 0.0;
  // What it goes around, less than 0 around a hollow: those of all outlines add up to the
  // section's. 0 of one that does not close.
  double area = 0.0;
};

// The outlines of `hull` in the plane through `place` that `normal` is square to. The lines between
// the places of an outline stay within `tolerance` of the hull. Where the plane only touches it
// there is none. Fails if one cannot be followed, as where parts of the hull run into each other.
Result<std::vector<Outline>> Cut(std::shared_ptr<const Hull> hull, Vec3 place, Vec3 normal,
                                 double tolerance);

}  // namespace setuav::core
