#pragma once
// Where a function has a value.

namespace setuav::core {

// A value of a function, and its slope there.
struct Sloped {
  double value, slope;
};

// The place between `low` and `high` where `at`, which rises between them, is 0; the nearer end if
// it is nowhere. Newton's steps from `start` on, and half of what is left where one leads out of
// it, until no number is left between.
template <class Function>
double RootOf(const Function& at, double low, double high, double start) {
  if (!(at(low).value < 0.0)) return low;
  if (!(at(high).value > 0.0)) return high;
  double t = start;
  while (true) {
    const Sloped here = at(t);
    if (here.value == 0.0) return t;
    (here.value < 0.0 ? low : high) = t;
    double better = t - here.value / here.slope;
    if (better == t) return t;
    if (!(better > low && better < high)) better = 0.5 * (low + high);
    if (better == low || better == high) return t;
    t = better;
  }
}

}  // namespace setuav::core
