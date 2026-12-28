#include "setuav/core/surface.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "shapes.h"

using namespace shapes;
using Catch::Matchers::WithinAbs;

TEST_CASE("The normals of a sphere point away from its middle, at its poles too") {
  // Neither the size nor the place of a surface may change that.
  for (double radius : {1e-3, 1.0, 250.0, 1e5}) {
    const Surface sphere = Sphere(radius);
    for (int i = 0; i <= 12; ++i) {
      for (int j = 0; j <= 12; ++j) {
        const double u = i / 12.0, v = j / 12.0;
        const Vec3 place = sphere.At(u, v).place;
        // Twice, as the points and the weights of the sphere are rounded too.
        CHECK_THAT(Length(place), WithinAbs(radius, 2.0 * sphere.off().place));
        CHECK(Near(sphere.Normal(u, v), (1.0 / radius) * place,
                   2.0 * (NormalOff(sphere, u, v) + sphere.off().place / radius)));
      }
    }
  }
}

TEST_CASE("At the tip of a cone the normal is that of the line it is on") {
  const Surface cone = Cone(30.0, 40.0);
  for (double u : {0.0, 0.1, 0.25, 0.6, 1.0}) {
    const double off = 2.0 * NormalOff(cone, u, 0.0);
    CHECK(Near(cone.Normal(u, 0.0), cone.Normal(u, 0.5), off + 2.0 * NormalOff(cone, u, 0.5)));
    CHECK_THAT(cone.Normal(u, 0.0).z, WithinAbs(-0.6, off));
  }
}

TEST_CASE(
    "The limit at a point is the same whichever edge it is, first or last, of `u` or of `v`") {
  const Surface cone = Cone(30.0, 40.0);
  const int around = cone.u().size();
  const Basis line = cone.v();
  std::vector<Vec3> last, first_u(2 * around), last_u(2 * around);
  std::vector<double> weights_u(2 * around);
  for (int j = 1; j >= 0; --j) {
    for (int i = around - 1; i >= 0; --i) last.push_back(cone.points()[cone.Index(i, j)]);
  }
  for (int i = 0; i < around; ++i) {
    const int back = around - 1 - i;
    first_u[2 * i] = cone.points()[cone.Index(back, 0)];
    first_u[2 * i + 1] = cone.points()[cone.Index(back, 1)];
    last_u[2 * i] = cone.points()[cone.Index(i, 1)];
    last_u[2 * i + 1] = cone.points()[cone.Index(i, 0)];
    weights_u[2 * i] = weights_u[2 * i + 1] = CircleWeights()[i];
  }
  const Surface tip_last = *Surface::Make(cone.u(), line, last, cone.weights());
  const Surface tip_first_u = *Surface::Make(line, cone.u(), first_u, weights_u);
  const Surface tip_last_u = *Surface::Make(line, cone.u(), last_u, weights_u);
  for (double at : {0.0, 0.1, 0.25, 0.6, 1.0}) {
    const Vec3 normal = cone.Normal(at, 0.0);
    const double off = 4.0 * NormalOff(cone, at, 0.0);  // Two normals, with their data.
    CHECK(Near(tip_last.Normal(1.0 - at, 1.0), normal, off));
    CHECK(Near(tip_first_u.Normal(0.0, 1.0 - at), normal, off));
    CHECK(Near(tip_last_u.Normal(1.0, at), normal, off));
  }
}

TEST_CASE("A surface is the polynomial it is made from, with its derivatives") {
  const Basis u_basis = *Basis::Make(3, {0, 0, 0, 0, 0.3, 1.1, 2, 2, 2, 2});
  const Basis v_basis = *Basis::Make(5, {0, 0, 0, 0, 0, 0, 0.8, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5});
  std::vector<Vec3> points;
  for (int j = 0; j < v_basis.size(); ++j) {
    for (int i = 0; i < u_basis.size(); ++i) {
      points.push_back({PowerPoint(u_basis, 1, i) * PowerPoint(v_basis, 2, j),
                        PowerPoint(u_basis, 2, i) * PowerPoint(v_basis, 1, j),
                        PowerPoint(u_basis, 3, i) * PowerPoint(v_basis, 5, j)});
    }
  }
  const Surface surface = *Surface::Make(u_basis, v_basis, points);
  const Accuracy& off = surface.off();
  for (double u : {0.0, 0.2, 0.3, 0.9, 1.7, 2.0}) {
    for (double v : {0.0, 0.5, 0.8, 1.2, 1.5}) {
      const SurfacePoint at = surface.At(u, v);
      const auto pow = [](double t, int n) { return std::pow(t, n); };
      const double u3 = pow(u, 3), v5 = pow(v, 5), v4 = pow(v, 4);
      CHECK(Near(at.place, {u * v * v, u * u * v, u3 * v5}, 2.0 * off.place));
      CHECK(Near(at.u, {v * v, 2 * u * v, 3 * u * u * v5}, 2.0 * off.u));
      CHECK(Near(at.v, {2 * u * v, u * u, 5 * u3 * v4}, 2.0 * off.v));
      CHECK(Near(at.uv, {2 * v, 2 * u, 15 * u * u * v4}, 2.0 * off.uv));
      CHECK(Near(at.uu, {0, 2 * v, 6 * u * v5}, 2.0 * SecondOff(u_basis, 8, points, {})));
      CHECK(Near(at.vv, {2 * u, 0, 20 * u3 * pow(v, 3)}, 2.0 * SecondOff(v_basis, 8, points, {})));
    }
  }
}

TEST_CASE("Many places at once are the same as one by one") {
  const std::vector<double> u = {0.0, 0.2, 0.25, 0.9, 1.0}, v = {0.0, 0.5, 0.77, 1.0};
  for (const Surface& surface : {Wavy(), Sphere(100.0), Cone(30.0, 40.0)}) {
    const Grid grid = Sample(surface, u, v);
    REQUIRE(grid.places.size() == u.size() * v.size());
    for (std::size_t j = 0; j < v.size(); ++j) {
      for (std::size_t i = 0; i < u.size(); ++i) {
        const std::size_t at = j * u.size() + i;
        CHECK(Near(grid.places[at], surface.At(u[i], v[j]).place, 2.0 * grid.rounding));
        CHECK(Near(grid.normals[at], surface.Normal(u[i], v[j]),
                   2.0 * NormalOff(surface, u[i], v[j])));
      }
    }
  }
}

TEST_CASE("A grid knows how far its places may be off") {
  const Vec3 point{0.1, -700.3, 1234.5};
  for (int degree = 1; degree <= kMostDegree; ++degree) {
    std::vector<double> knots(degree + 1, 0.0), weights;
    knots.insert(knots.end(), {0.1, 0.3, 0.7});
    knots.insert(knots.end(), degree + 1, 1.0);
    const Basis basis = *Basis::Make(degree, knots);
    const std::size_t count = static_cast<std::size_t>(basis.size()) * basis.size();
    for (std::size_t i = 0; i < count; ++i) weights.push_back(1.0 + 0.37 * (i % 7));
    // All points are one, so every place has to be that one.
    for (const auto& w : {std::vector<double>(), weights}) {
      const Surface surface = *Surface::Make(basis, basis, std::vector<Vec3>(count, point), w);
      std::vector<double> at;
      for (int i = 0; i <= 50; ++i) at.push_back(i / 50.0);
      const Grid grid = Sample(surface, at, at);
      CHECK(grid.rounding > 0.0);
      for (Vec3 place : grid.places) CHECK(Length(place - point) <= grid.rounding);
    }
  }
}

TEST_CASE("A surface without a direction has no normal, but no wrong one either") {
  const Basis line = *Basis::Make(1, {0, 0, 1, 1});
  const Surface point = *Surface::Make(line, line, std::vector<Vec3>(4, Vec3{1, 2, 3}));
  CHECK(point.Normal(0.5, 0.5) == Vec3{});
  const Surface flat = *Surface::Make(line, line, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}});
  CHECK(flat.Normal(0.5, 0.5) == Vec3{});
}
