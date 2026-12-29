#include "turns.h"

#include <cmath>

namespace setuav::airframe {

using namespace core;

std::vector<double> TurnsOf(const Curve& curve, Vec3 way) {
  std::vector<double> turns;
  const std::vector<double> breaks = curve.basis().Breaks();
  for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
    const double from = breaks[i], all = breaks[i + 1] - from;
    // Its slope is a square function there, that three places tell. The knot at the end belongs to
    // the next function, whose slope there is the same where the curve has no corner.
    const auto slope = [&](double part) { return Dot(curve.At(from + part * all).first, way); };
    const double a = slope(0.0), b = slope(0.5), c = slope(1.0);
    const double square = 2.0 * (a - 2.0 * b + c), line = 4.0 * b - 3.0 * a - c;
    const double root = line * line - 4.0 * square * a;
    if (!(root >= 0.0)) continue;
    const double half = -0.5 * (line + std::copysign(std::sqrt(root), line));
    for (double part : {half / square, a / half}) {
      if (part > 0.0 && part < 1.0) turns.push_back(from + part * all);
    }
  }
  return turns;
}

}  // namespace setuav::airframe
