#pragma once
// The polynomials of a spline by their blossoms.
#include <array>
#include <span>

#include "setuav/core/basis.h"

namespace setuav::core {

// The blossom at as many parameters `at` as the degree, of the polynomial over the knots number
// `span` and the next, which have to differ: symmetric in these, and the polynomial itself where
// all are the same. `points` are the control points from number `span - degree` that count there
// (Ramshaw, Blossoms are Polar Forms, Computer Aided Geometric Design 6, 1989).
template <class T>
T Blossom(const Basis& basis, int span, std::array<T, kMostDegree + 1> points,
          std::span<const double> at) {
  const int p = basis.degree();
  const auto& knots = basis.knots();
  for (int turn = 1; turn <= p; ++turn) {
    const double t = at[turn - 1];
    for (int n = p; n >= turn; --n) {
      const double low = knots[span - p + n], high = knots[span + 1 + n - turn];
      points[n] = (1.0 / (high - low)) * ((high - t) * points[n - 1] + (t - low) * points[n]);
    }
  }
  return points[p];
}

}  // namespace setuav::core
