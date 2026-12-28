#pragma once
// Shapes whose places and normals are known, and how far off double precision may leave them.
#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include "rounding.h"
#include "setuav/core/fit.h"

namespace shapes {

using namespace setuav::core;

inline constexpr double kPi = std::numbers::pi;

inline bool Near(Vec3 a, Vec3 b, double within) { return Length(a - b) <= within; }

// ---- How far off

// How far the places and derivatives of a curve may be from the exact ones: a surface that is the
// curve all along rounds the same way, and a little more.
inline Accuracy OffOf(const Curve& curve) {
  std::vector<Vec3> points = curve.points();
  std::vector<double> weights = curve.weights();
  points.insert(points.end(), curve.points().begin(), curve.points().end());
  weights.insert(weights.end(), curve.weights().begin(), curve.weights().end());
  return Surface::Make(curve.basis(), *Basis::Make(1, {0, 0, 1, 1}), points, weights)->off();
}

// The shortest way over `count` spans of the inner knots.
inline double ShortestOver(const Basis& basis, int count) {
  const auto& knots = basis.knots();
  double least = basis.last() - basis.first();
  for (int i = basis.degree() - count + 1; i < basis.size(); ++i) {
    if (knots[i + count] > knots[i]) least = std::min(least, knots[i + count] - knots[i]);
  }
  return least;
}

// The most that the first and the second derivatives of the functions add up to: differences of
// functions of one degree less, twice over for the second.
inline double SteepestOf(const Basis& basis) {
  return 2.0 * basis.degree() / ShortestOver(basis, basis.degree());
}
inline double SecondSteepestOf(const Basis& basis) {
  if (basis.degree() < 2) return 0.0;
  return SteepestOf(basis) * 2.0 * (basis.degree() - 1) / ShortestOver(basis, basis.degree() - 1);
}

inline double FarthestOf(const std::vector<Vec3>& points) {
  double farthest = 0.0;
  for (Vec3 point : points) farthest = std::max(farthest, Length(point));
  return farthest;
}

inline double UnevenOf(const std::vector<double>& weights) {
  if (weights.empty()) return 1.0;
  const auto [low, high] = std::minmax_element(weights.begin(), weights.end());
  return *high / *low;
}

// The same for the second derivative along `basis`, where the degrees of all bases are `degrees`
// together. The counts are those of surface.cpp, the terms those of the quotient.
inline double SecondOff(const Basis& basis, int degrees, const std::vector<Vec3>& points,
                        const std::vector<double>& weights) {
  const int plain = 7 * degrees + 2;
  const double second = SecondSteepestOf(basis), farthest = FarthestOf(points);
  if (weights.empty()) return Rounding(plain) * second * farthest;
  const double first = SteepestOf(basis), uneven = UnevenOf(weights);
  return Rounding(6 * plain + 13) * farthest * uneven *
         (2.0 * second + 4.0 * uneven * first * first);
}

// How far a unit normal may be off: a vector that is off by e turns by at most 2 e over its length.
inline double NormalOff(const Surface& surface, double u, double v) {
  const auto turned = [](Vec3 a, double off_a, Vec3 b, double off_b) {
    const double long_a = Length(a), long_b = Length(b);
    const double off =
        long_a * off_b + long_b * off_a + off_a * off_b + 2.0 * Rounding(2) * long_a * long_b;
    return 2.0 * off / Length(Cross(a, b)) + Rounding(4);
  };
  const SurfacePoint at = surface.At(u, v);
  const Accuracy& off = surface.off();
  if (Length(at.u) <= off.u) return turned(at.uv, off.uv, at.v, off.v);
  if (Length(at.v) <= off.v) return turned(at.u, off.u, at.uv, off.uv);
  return turned(at.u, off.u, at.v, off.v);
}

// How far an interpolated shape may miss its places. Elimination in a band of such matrices is as
// if their numbers were off by 3 (degree + 1) roundings (Higham, theorem 9.4; de Boor and Pinkus,
// Backward Error Analysis for Totally Positive Linear Systems, 1977), and the numbers themselves
// round 6 times for each degree. A rational one is a quotient of two such.
inline double FitOff(const Basis& along, const std::vector<Vec3>& points,
                     const std::vector<double>& weights = {}) {
  const int degree = along.degree();
  const double off = Rounding(3 * (degree + 1) + 6 * degree) * FarthestOf(points);
  return weights.empty() ? off : 2.0 * UnevenOf(weights) * off;
}

// ---- Shapes

// The control point number `i` of t^power over `basis`: the mean of all products of `power` of the
// knots that belong to it (the blossom of the power).
inline double PowerPoint(const Basis& basis, int power, int i) {
  std::vector<double> sums(power + 1, 0.0);  // Of all products of so many knots.
  sums[0] = 1.0;
  double ways = 1.0;
  for (int k = 1; k <= basis.degree(); ++k) {
    for (int n = std::min(k, power); n > 0; --n) sums[n] += basis.knots()[i + k] * sums[n - 1];
  }
  for (int n = 1; n <= power; ++n) ways = ways * (basis.degree() - n + 1) / n;
  return sums[power] / ways;
}

// The knots and weights of a full circle in four quarters.
inline Basis CircleBasis() {
  return *Basis::Make(2, {0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1});
}
inline std::vector<double> CircleWeights() {
  const double w = std::sqrt(0.5);
  return {1, w, 1, w, 1, w, 1, w, 1};
}
inline constexpr double kCircle[9][2] = {{1, 0},   {1, 1},  {0, 1},  {-1, 1}, {-1, 0},
                                         {-1, -1}, {0, -1}, {1, -1}, {1, 0}};

inline Curve Circle(double radius) {
  std::vector<Vec3> points;
  for (const auto& c : kCircle) points.push_back({radius * c[0], radius * c[1], 0.0});
  return *Curve::Make(CircleBasis(), points, CircleWeights());
}

// A sphere around `middle`, from its lowest to its highest point; its normals point outwards.
inline Surface Sphere(double radius, Vec3 middle = {}) {
  const double w = std::sqrt(0.5);
  const double half[5][3] = {{0, -1, 1}, {1, -1, w}, {1, 0, 1}, {1, 1, w}, {0, 1, 1}};
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (const auto& row : half) {
    for (int i = 0; i < 9; ++i) {
      points.push_back(middle +
                       radius * Vec3{row[0] * kCircle[i][0], row[0] * kCircle[i][1], row[1]});
      weights.push_back(row[2] * CircleWeights()[i]);
    }
  }
  return *Surface::Make(CircleBasis(), *Basis::Make(2, {0, 0, 0, 0.5, 0.5, 1, 1, 1}), points,
                        weights);
}

// A cone along z with its tip at the origin, open at its wide end.
inline Surface Cone(double radius, double length) {
  std::vector<Vec3> points(9, Vec3{});
  std::vector<double> weights = CircleWeights();
  for (const auto& c : kCircle) points.push_back({radius * c[0], radius * c[1], length});
  weights.insert(weights.end(), weights.begin(), weights.begin() + 9);
  return *Surface::Make(CircleBasis(), *Basis::Make(1, {0, 0, 1, 1}), points, weights);
}

// A round bar along z, open at both ends.
inline Surface Bar(double radius, double length) {
  std::vector<Vec3> points;
  std::vector<double> weights = CircleWeights();
  for (double z : {0.0, length}) {
    for (const auto& c : kCircle) points.push_back({radius * c[0], radius * c[1], z});
  }
  weights.insert(weights.end(), weights.begin(), weights.begin() + 9);
  return *Surface::Make(CircleBasis(), *Basis::Make(1, {0, 0, 1, 1}), points, weights);
}

// A quarter of a cone around z, rational, from its narrow to its wide end.
inline Surface Quarter() {
  const double w = std::sqrt(0.5);
  return *Surface::Make(
      *Basis::Make(2, {0, 0, 0, 1, 1, 1}), *Basis::Make(1, {0, 0, 1, 1}),
      {{20, 0, 0}, {20, 20, 0}, {0, 20, 0}, {50, 0, 90}, {50, 50, 90}, {0, 50, 90}},
      {1, w, 1, 1, w, 1});
}

// A tube around z that closes smoothly enough, from a point to its wide end.
inline Surface Tube() {
  std::vector<double> params, at = {0, 100, 250, 400};
  std::vector<Curve> sections;
  for (int i = 0; i <= 16; ++i) params.push_back(i / 16.0);
  const Basis around = *Basis::Through(3, params);
  for (double z : at) {
    std::vector<Vec3> places;
    for (int i = 0; i <= 16; ++i) {
      const double angle = 2.0 * kPi * (i % 16) / 16.0, radius = 3.0 * std::sqrt(z);
      places.push_back({radius * std::cos(angle), radius * std::sin(angle), z});
    }
    sections.push_back(*Interpolate(around, params, places));
  }
  return *Loft(sections, at, *Basis::Through(3, at));
}

// A cubic patch with a bend and a twist, 200 x 500 wide, in `rows` x `rows` polynomials.
inline Surface Wavy(int rows = 3) {
  std::vector<double> knots(4, 0.0);
  for (int i = 1; i < rows; ++i) knots.push_back(static_cast<double>(i) / rows);
  knots.insert(knots.end(), 4, 1.0);
  const Basis basis = *Basis::Make(3, knots);
  std::vector<Vec3> points;
  for (int j = 0; j < basis.size(); ++j) {
    for (int i = 0; i < basis.size(); ++i) {
      const double u = static_cast<double>(i) / (basis.size() - 1);
      const double v = static_cast<double>(j) / (basis.size() - 1);
      points.push_back(
          {200.0 * u, 500.0 * v, 40.0 * std::sin(3.0 * u) * std::cos(4.0 * v) + 60.0 * u * v});
    }
  }
  return *Surface::Make(basis, basis, points);
}

}  // namespace shapes
