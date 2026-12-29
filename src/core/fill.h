#pragma once
// The surface within a border that bends as evenly as it can.
#include "setuav/core/result.h"
#include "setuav/core/surface.h"

namespace setuav::core {

// The surface that leaves all four edges of `strip` as that does, with the same first and second
// derivatives, and between them has the least change of its bend: the least integral of the square
// of how the mean bend, as a vector, changes (minimum variation: H. P. Moreton and C. H. Séquin,
// "Functional optimization for fair surface design", SIGGRAPH 1992). It is looked for
// with spans half as long each time, until all that follow would move no place by more than
// `tolerance`. The strip has degree 5 in `u`, 3 in `v` and no
// weights; within, it may be anything, but its two edges along `v` have to go the same way. Fails
// where they do not.
Result<Surface> Filled(const Surface& strip, double tolerance);

}  // namespace setuav::core
