#include "setuav/core/mesh.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>

#include "shapes.h"

using namespace shapes;

namespace {

// How far `p` is from `surface` at most: from the place there that steps along its derivatives
// lead to from `at`, as long as they lead nearer.
double Away(const Surface& surface, Vec3 p, Vec3 at) {
  double least = Length(p - surface.At(at.x, at.y).place);
  while (true) {
    const SurfacePoint on = surface.At(at.x, at.y);
    const double uu = Dot(on.u, on.u), uv = Dot(on.u, on.v), vv = Dot(on.v, on.v);
    const double u = Dot(p - on.place, on.u), v = Dot(p - on.place, on.v);
    const double room = uu * vv - uv * uv;
    const Vec3 next{
        std::clamp(at.x + (vv * u - uv * v) / room, surface.u().first(), surface.u().last()),
        std::clamp(at.y + (uu * v - uv * u) / room, surface.v().first(), surface.v().last()), 0.0};
    const double off = Length(p - surface.At(next.x, next.y).place);
    if (!(off < least)) return least;
    least = off;
    at = next;
  }
}

// How far the middles of the triangles and of their sides are from `surface`.
double Off(const Surface& surface, const Steps& steps) {
  const Mesh mesh = Triangulate(Sample(surface, steps.u, steps.v));
  double most = 0.0;
  const auto at = [&](std::int32_t k) {
    return Vec3{steps.u[k % steps.u.size()], steps.v[k / steps.u.size()], 0.0};
  };
  for (const auto& [a, b, c] : mesh.triangles) {
    const double shares[4][3] = {
        {1 / 3.0, 1 / 3.0, 1 / 3.0}, {0.5, 0.5, 0}, {0, 0.5, 0.5}, {0.5, 0, 0.5}};
    for (const auto& s : shares) {
      const Vec3 p = s[0] * mesh.places[a] + s[1] * mesh.places[b] + s[2] * mesh.places[c];
      const Vec3 q = s[0] * at(a) + s[1] * at(b) + s[2] * at(c);
      most = std::max(most, Away(surface, p, q));
    }
  }
  return most;
}

}  // namespace

TEST_CASE("Triangles stay as near to their surface as asked") {
  const Surface wavy = Wavy(3);
  std::vector<double> weights;
  for (std::size_t i = 0; i < wavy.points().size(); ++i) weights.push_back(1.0 + 0.5 * (i % 4));
  const Surface uneven = *Surface::Make(wavy.u(), wavy.v(), wavy.points(), weights);
  for (const Surface& surface :
       {Wavy(1), wavy, Wavy(6), uneven, Sphere(100.0), Quarter(), Bar(40.0, 600.0), Tube()}) {
    for (double tolerance : {1.0, 0.1}) {
      // Four places meet in a comparison: three corners, as one, and that on the surface.
      const double rounding =
          2.0 * surface.off().place + Rounding(4) * FarthestOf(surface.points());
      CHECK(Off(surface, *StepsWithin(surface, tolerance)) <= tolerance + rounding);
    }
  }
}

TEST_CASE("Where a surface bends alike all over it is cut no more than it has to be") {
  // The chord of a parabola h x^2 over the length 1/n is off by h / (4 n^2) in its middle.
  const Basis bent = *Basis::Make(2, {0, 0, 0, 1, 1, 1}), line = *Basis::Make(1, {0, 0, 1, 1});
  const double h = 50.0;
  const Surface sheet = *Surface::Make(
      bent, line, {{0, 0, 0}, {5, 0, 0}, {10, 0, h}, {0, 90, 0}, {5, 90, 0}, {10, 90, h}});
  for (double tolerance : {1.0, 0.1, 0.01}) {
    const Steps steps = *StepsWithin(sheet, tolerance);
    CHECK(steps.u.size() == std::ceil(std::sqrt(h / (4.0 * tolerance))) + 1);
    CHECK(steps.v.size() == 2);
  }
}

TEST_CASE("A flat patch takes two triangles, a twisted one more") {
  const Basis line = *Basis::Make(1, {0, 0, 1, 1});
  const Surface flat = *Surface::Make(line, line, {{0, 0, 0}, {9, 0, 0}, {0, 9, 0}, {9, 9, 0}});
  const Steps steps = *StepsWithin(flat, 0.01);
  CHECK(Triangulate(Sample(flat, steps.u, steps.v)).triangles.size() == 2);
  // Half a rectangle of a twist by h is off by h / 4 in the middle of its long side.
  const double h = 5.0, tolerance = 0.01;
  const Surface twisted = *Surface::Make(line, line, {{0, 0, 0}, {9, 0, 0}, {0, 9, 0}, {9, 9, h}});
  const Steps turned = *StepsWithin(twisted, tolerance);
  CHECK(Off(twisted, turned) <= tolerance);
  CHECK(turned.u.size() == std::ceil(std::sqrt(h / (4.0 * tolerance))) + 1);
  CHECK(turned.v.size() == turned.u.size());
}

TEST_CASE("A flat patch takes two triangles however unevenly it is given") {
  const Surface flat =
      *Surface::Make(*Basis::Make(1, {0, 0, 1, 1}), *Basis::Make(2, {0, 0, 0, 0.4, 1, 1, 1}),
                     {{0, 0, 0},
                      {9, 0, 0},
                      {-3, 20, 0},
                      {30, 20, 0},
                      {0, 30, 0},
                      {9, 30, 0},
                      {2, 90, 0},
                      {5, 90, 0}});
  const Steps steps = *StepsWithin(flat, 0.01);
  CHECK(Triangulate(Sample(flat, steps.u, steps.v)).triangles.size() == 4);
}

TEST_CASE("A round bar is cut around only") {
  const Steps steps = *StepsWithin(Bar(40.0, 600.0), 0.01);
  CHECK(steps.u.size() > 5);
  CHECK(steps.v.size() == 2);
}

TEST_CASE("A tolerance that cannot be kept is refused") {
  const Surface sphere = Sphere(100.0);
  CHECK_FALSE(StepsWithin(sphere, 0.0));
  CHECK_FALSE(StepsWithin(sphere, -1.0));
  CHECK_FALSE(StepsWithin(sphere, std::numeric_limits<double>::quiet_NaN()));
  CHECK_FALSE(StepsWithin(sphere, sphere.off().place));
  CHECK_FALSE(StepsWithin(sphere, 2.0 * sphere.off().place));  // Too many triangles.
}

TEST_CASE("The triangles of a sphere close it, face outwards and lose none of it") {
  const Surface sphere = Sphere(100.0);
  const double tolerance = 0.01;
  const Steps steps = *StepsWithin(sphere, tolerance);
  const Mesh mesh = Triangulate(Sample(sphere, steps.u, steps.v));
  double volume = 0.0;
  for (const auto& [a, b, c] : mesh.triangles) {
    const Vec3 &p = mesh.places[a], &q = mesh.places[b], &r = mesh.places[c];
    volume += Dot(p, Cross(q, r)) / 6.0;
    CHECK(Dot(Cross(q - p, r - p), mesh.normals[a]) > 0.0);
  }
  // At most the tolerance is lost, over the whole surface.
  CHECK(volume < 4.0 / 3.0 * kPi * 1e6);
  CHECK(volume >= 4.0 / 3.0 * kPi * 1e6 - tolerance * 4.0 * kPi * 1e4);
}

TEST_CASE("At a pole there is one triangle to a step, whatever the size and the place") {
  for (double radius : {1e-3, 1.0, 1e5}) {
    for (double away : {0.0, 1.0, 1e5}) {
      const Surface sphere = Sphere(radius, {away, -away, away});
      const Steps steps = *StepsWithin(sphere, 1e-3 * radius);
      const Mesh mesh = Triangulate(Sample(sphere, steps.u, steps.v));
      CHECK(mesh.triangles.size() == 2 * (steps.u.size() - 1) * (steps.v.size() - 2));
    }
  }
}

TEST_CASE("Steps go through the ends of the polynomials") {
  const Steps steps = *StepsWithin(Sphere(100.0), 0.05);
  for (double at : {0.0, 0.25, 0.5, 0.75, 1.0}) {
    CHECK(std::find(steps.u.begin(), steps.u.end(), at) != steps.u.end());
  }
  CHECK(std::is_sorted(steps.u.begin(), steps.u.end()));
}
