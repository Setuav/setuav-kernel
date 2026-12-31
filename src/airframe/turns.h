#pragma once
#include <vector>

#include "setuav/core/curve.h"

namespace setuav::airframe {

// Where a curve of degree 3 or less stops going along `way` between two of its knots: with these it
// is there that it is the farthest along it, and the least far.
std::vector<double> TurnsOf(const core::Curve& curve, core::Vec3 way);

}  // namespace setuav::airframe
