#include "setuav/core/fit.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "shapes.h"

using namespace shapes;
using Catch::Matchers::WithinAbs;

TEST_CASE("An interpolated curve runs through its places") {
  for (int degree = 1; degree <= 5; ++degree) {
    std::vector<double> params;
    std::vector<Vec3> places;
    for (int i = 0; i < 60; ++i) {
      params.push_back(i + 0.4 * std::sin(1.7 * i));
      places.push_back({5.0 * i, 40.0 * std::sin(0.3 * i), std::cos(0.8 * i)});
    }
    const Curve curve = *Interpolate(*Basis::Through(degree, params), params, places);
    const double off = FitOff(curve.basis(), curve.points()) + OffOf(curve).place;
    for (int i = 0; i < 60; ++i) CHECK(Near(curve.At(params[i]).place, places[i], off));
  }
}

TEST_CASE("Interpolation gives a polynomial of its degree back") {
  const auto cubic = [](double t) { return Vec3{t, 2.0 * t * t - t, 0.5 * t * t * t - 3.0}; };
  const Basis basis = *Basis::Make(3, {0, 0, 0, 0, 1.1, 2.7, 4, 4, 4, 4});
  const std::vector<double> params = {0, 0.5, 1.4, 2.5, 3.2, 4};
  std::vector<Vec3> places;
  for (double t : params) places.push_back(cubic(t));
  const Curve curve = *Interpolate(basis, params, places);
  // The most that an error of 1 in the places can become: that of errors which take turns, as the
  // inverse of a totally positive matrix has signs like a chessboard.
  std::vector<Vec3> turns;
  for (std::size_t i = 0; i < params.size(); ++i) turns.push_back({i % 2 == 0 ? 1.0 : -1.0, 0, 0});
  const double grown = FarthestOf(Interpolate(basis, params, turns)->points());
  // Twice, as the places are rounded too.
  const double off = 2.0 * grown * FitOff(basis, curve.points()) + OffOf(curve).place;
  for (double t : {0.1, 0.9, 1.7, 2.9, 3.9}) CHECK(Near(curve.At(t).place, cubic(t), off));
}

TEST_CASE("Places that do not fit the knots are refused") {
  const Basis basis = *Basis::Make(2, {0, 0, 0, 0.5, 1, 1, 1});
  const std::vector<Vec3> places(4);
  CHECK(Interpolate(basis, std::vector<double>{0, 0.3, 0.6, 1}, places));
  CHECK_FALSE(Interpolate(basis, std::vector<double>{0, 0.6, 0.6, 1}, places));
  CHECK_FALSE(Interpolate(basis, std::vector<double>{0, 0.6, 0.3, 1}, places));
  CHECK_FALSE(Interpolate(basis, std::vector<double>{0, 0.5, 1}, std::vector<Vec3>(3)));
  CHECK_FALSE(Interpolate(basis, std::vector<double>{0, 0.3, 0.6, 1.2}, places));
  CHECK_FALSE(Interpolate(basis, std::vector<double>{0, 0.51, 0.6, 0.7}, std::vector<Vec3>(3)));
  const Basis uneven = *Basis::Make(1, {0, 0, 1, 2, 3, 3});
  CHECK_FALSE(Interpolate(uneven, std::vector<double>{0, 0.1, 0.2, 3}, places));
}

TEST_CASE("A loft runs through its sections, round ones staying round") {
  std::vector<Curve> sections;
  const std::vector<double> at = {0, 100, 180, 300, 420};
  const std::vector<double> radii = {10, 40, 45, 30, 5};
  for (std::size_t k = 0; k < at.size(); ++k) {
    const Curve circle = Circle(radii[k]);
    std::vector<Vec3> points;
    for (Vec3 p : circle.points()) points.push_back({at[k], -p.x, p.y});
    sections.push_back(*Curve::Make(circle.basis(), points, circle.weights()));
  }
  const Surface loft = *Loft(sections, at, *Basis::Through(3, at));
  const double off = FitOff(loft.v(), loft.points(), loft.weights()) + 2.0 * loft.off().place;
  for (std::size_t k = 0; k < at.size(); ++k) {
    for (double u : {0.0, 0.13, 0.5, 0.81}) {
      CHECK(Near(loft.At(u, at[k]).place, sections[k].At(u).place, off));
    }
  }
  // Between them too, as the weights are the same all along.
  const Vec3 a = loft.At(0.0, 140.0).place, b = loft.At(0.13, 140.0).place;
  CHECK_THAT(std::hypot(a.y, a.z), WithinAbs(std::hypot(b.y, b.z), 2.0 * off));

  CHECK_FALSE(Loft(sections, std::vector<double>{0, 1}, *Basis::Through(1, at)));
  sections[2] = *Curve::Make(*Basis::Make(1, {0, 0, 1, 1}), {{0, 0, 0}, {1, 0, 0}});
  CHECK_FALSE(Loft(sections, at, *Basis::Through(3, at)));
}
