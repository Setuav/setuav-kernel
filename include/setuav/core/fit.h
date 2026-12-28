#pragma once
// Curves and surfaces that run through given places.
#include <span>
#include <vector>

#include "setuav/core/curve.h"
#include "setuav/core/result.h"
#include "setuav/core/surface.h"

namespace setuav::core {

// The curve with `basis` that is at each of `places` at the one of `params` beside it. Fails
// unless there are as many as the basis has functions, and each of these has a place of its own.
Result<Curve> Interpolate(const Basis& basis, std::span<const double> params,
                          std::span<const Vec3> places);

// The surface through `sections`, each at the one of `at` beside it, with the basis `along`.
// Fails unless they all have the same basis and `at` suits `along` as for a curve.
Result<Surface> Loft(std::span<const Curve> sections, std::span<const double> at,
                     const Basis& along);

}  // namespace setuav::core
