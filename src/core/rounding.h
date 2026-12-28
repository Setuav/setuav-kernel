#pragma once
// The one place where the precision of `double` turns into a limit.
#include <limits>

namespace setuav::core {

// How far, as a share of its size, a number may be from the exact one after `count` operations
// that each round once: n u / (1 - n u), with u half the step from 1 to the next number (Higham,
// Accuracy and Stability of Numerical Algorithms, 2nd edition, lemma 3.1). For a sum it is a share
// of the sizes of its terms together.
constexpr double Rounding(int count) {
  const double all = count * (0.5 * std::numeric_limits<double>::epsilon());
  return all / (1.0 - all);
}

}  // namespace setuav::core
