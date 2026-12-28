#include "setuav/core/curve.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <limits>

#include "shapes.h"

using namespace shapes;
using Catch::Matchers::WithinAbs;

TEST_CASE("A rational curve is an exact circle, with its derivatives") {
  const Curve circle = Circle(80.0);
  // Twice, as the points and the weights of the circle are rounded too.
  const Accuracy off = OffOf(circle);
  const double place = 2.0 * off.place, first = 2.0 * off.u;
  const double second = 2.0 * SecondOff(circle.basis(), 3, circle.points(), circle.weights());
  for (int i = 0; i <= 40; ++i) {
    const CurvePoint at = circle.At(i / 40.0);
    CHECK_THAT(Length(at.place), WithinAbs(80.0, place));
    // |C|^2 does not change along a circle: C . C' = 0, and once more C' . C' + C . C'' = 0.
    CHECK_THAT(Dot(at.place, at.first), WithinAbs(0.0, 80.0 * first + Length(at.first) * place));
    CHECK_THAT(
        Dot(at.first, at.first) + Dot(at.place, at.second),
        WithinAbs(0.0, 2.0 * Length(at.first) * first + 80.0 * second + Length(at.second) * place));
  }
}

TEST_CASE("A curve is the polynomial it is made from, with its derivatives") {
  for (int degree = 2; degree <= kMostDegree; ++degree) {
    std::vector<double> knots(degree + 1, 0.0);
    knots.insert(knots.end(), {0.4, 0.7, 1.9});
    knots.insert(knots.end(), degree + 1, 3.0);
    const Basis basis = *Basis::Make(degree, knots);
    std::vector<Vec3> points;
    for (int i = 0; i < basis.size(); ++i) {
      points.push_back(
          {PowerPoint(basis, 1, i), PowerPoint(basis, 2, i), PowerPoint(basis, degree, i)});
    }
    const Curve curve = *Curve::Make(basis, points);
    const Accuracy off = OffOf(curve);
    for (double t : {0.0, 0.1, 0.4, 0.55, 0.9, 1.9, 2.6, 3.0}) {
      const CurvePoint at = curve.At(t);
      const double p = degree;
      CHECK(Near(at.place, {t, t * t, std::pow(t, p)}, 2.0 * off.place));
      CHECK(Near(at.first, {1.0, 2.0 * t, p * std::pow(t, p - 1)}, 2.0 * off.u));
      CHECK(Near(at.second, {0.0, 2.0, p * (p - 1) * std::pow(t, p - 2)},
                 2.0 * SecondOff(basis, degree + 1, points, {})));
    }
  }
}

TEST_CASE("Points that do not fit are refused") {
  const Basis basis = *Basis::Make(1, {0, 0, 1, 1});
  const double none = std::numeric_limits<double>::quiet_NaN();
  CHECK(Curve::Make(basis, {{0, 0, 0}, {1, 0, 0}}));
  CHECK_FALSE(Curve::Make(basis, {{0, 0, 0}}));
  CHECK_FALSE(Curve::Make(basis, {{0, 0, 0}, {none, 0, 0}}));
  CHECK_FALSE(Curve::Make(basis, {{0, 0, 0}, {1, 0, 0}}, {1.0}));
  CHECK_FALSE(Curve::Make(basis, {{0, 0, 0}, {1, 0, 0}}, {1.0, 0.0}));
}
