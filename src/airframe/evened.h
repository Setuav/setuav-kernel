#pragma once
// The outline of an airfoil near points that are not quite on one.
#include <span>
#include <vector>

#include "setuav/core/curve.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// A point of an outline over a chord of about 1: how far back and how far up it is, how far back
// its side ends, and the root of the share of that at which it lies, below 0 on the lower side.
struct Spot {
  double x, z, end, at;
};

// The height by that root, over a chord of 1, of the outline that begins and ends at the first and
// the last of `spots`, is no farther than `allowed` of its chord from any, and changes its bend as
// evenly as it then can: a cubic with the least square of its third derivative (as Reinsch,
// Smoothing by spline functions, 1967, has it with the second). A distance counts square to the
// outline, so that a point is as free along the chord as it is up, and the outline begins where
// that suits it best.
core::Result<core::Curve> EvenedOutline(std::vector<Spot> spots, double allowed);

}  // namespace setuav::airframe
