#include "setuav/core/cast.h"

#include <catch2/catch_test_macros.hpp>
#include <random>

#include "setuav/core/contract.h"
#include "setuav/core/hull.h"
#include "shapes.h"

using namespace shapes;

TEST_CASE("A line meets a sphere where it comes in and where it goes out") {
  const double radius = 50.0;
  const Surface sphere = Sphere(radius);
  const auto targets = Targets::Of({sphere}, 0.05);
  REQUIRE(targets);
  std::mt19937 random(1);
  std::uniform_real_distribution<double> any(-1.0, 1.0);
  int through = 0;
  for (int i = 0; i < 5000; ++i) {
    const Vec3 from{100.0 * any(random), 100.0 * any(random), 100.0 * any(random)};
    const Vec3 way{any(random), any(random), any(random)};
    const double start = Length(from), nearest = -Dot(from, way) / Dot(way, way);
    const double passes = Length(from + nearest * way);
    // One that only touches it may be missed.
    if (std::abs(passes - radius) < 1e-4 * radius || std::abs(start - radius) < 1e-4 * radius) {
      continue;
    }
    const std::size_t count = start < radius ? 1 : passes < radius && nearest > 0.0 ? 2 : 0;
    const std::vector<Hit> hits = targets->Meet(from, way);
    REQUIRE(hits.size() == count);
    through += count == 2;
    for (const Hit& hit : hits) {
      CHECK(std::abs(Length(hit.at.place) - radius) <= 2.0 * sphere.off().place);
      CHECK(Near(hit.at.place, from + hit.along * way, kOnePlace));
    }
    // It comes in before the nearest place and goes out behind it.
    if (count == 2) CHECK((hits[0].along < nearest && nearest < hits[1].along));
    if (count == 1) CHECK(nearest < hits[0].along);
  }
  CHECK(through > 100);
}

TEST_CASE("A place on an edge and at a pole is met once") {
  const auto targets = Targets::Of({Sphere(50.0)}, 0.05);
  REQUIRE(targets);
  for (Vec3 way : {Vec3{1, 0, 0}, Vec3{0, 0, 1}, Vec3{0, 0, -1}, Vec3{1, 0, 1}}) {
    const std::vector<Hit> hits = targets->Meet(-100.0 * way, way);
    REQUIRE(hits.size() == 2);
    CHECK(Near(hits[1].at.place, (50.0 / Length(way)) * way, 2.0 * kOnePlace));
  }
  const Box box = targets->Around();
  CHECK((box.low.x <= -50.0 && box.high.z >= 50.0));
}

TEST_CASE("There is nothing to meet without a surface") { CHECK_FALSE(Targets::Of({}, 0.05)); }

TEST_CASE("The nearest place of a surface counts each way as it is told to") {
  // A flat square across the plane z = x: seen from above, x counting more moves the nearest place.
  const auto line = Basis::Make(1, {0, 0, 1, 1});
  REQUIRE(line);
  auto surface = Surface::Make(*line, *line, {{0, 0, 0}, {10, 0, 10}, {0, 10, 0}, {10, 10, 10}});
  REQUIRE(surface);
  const Vec3 place{0, 5, 10}, counts{3, 1, 1};
  // Of 9 x^2 + (x - 10)^2 the least is at x = 1.
  auto targets = Targets::Of({*surface}, 0.01);
  REQUIRE(targets);
  CHECK(targets->Near(place, 9.4, counts).empty());
  const std::vector<Spot> near = targets->Near(place, 9.5, counts);
  REQUIRE(!near.empty());
  for (const Spot& spot : near) {
    const auto [u, v] = NearestOn(*surface, {spot.u, spot.v}, place, counts);
    CHECK(Length(surface->At(u, v).place - Vec3{1, 5, 1}) < 1e-9);
  }
}

TEST_CASE("The nearest place of a hollow is found from beside its middle") {
  // Seen from far above, the middle of a hollow is the farthest place around, and its ends are the
  // nearest ones.
  const auto bent = Basis::Make(2, {0, 0, 0, 1, 1, 1});
  const auto line = Basis::Make(1, {0, 0, 1, 1});
  REQUIRE((bent && line));
  const auto surface = Surface::Make(
      *bent, *line, {{-5, 0, 5}, {0, 0, -5}, {5, 0, 5}, {-5, 10, 5}, {0, 10, -5}, {5, 10, 5}});
  REQUIRE(surface);
  const Vec3 place{0, 4, 20};
  const auto [u, v] = NearestOn(*surface, {0.501, 0.9}, place);
  CHECK(u == 1.0);
  CHECK(std::abs(v - 0.4) < 1e-12);
  CHECK(NearestAlong(*surface, 2, 0.499, {0, 0, 20}) == 0.0);
}
