#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <memory>

#include "setuav/airframe/body.h"
#include "setuav/airframe/wing.h"
#include "setuav/core/mesh.h"
#include "setuav/core/rolling.h"
#include "shapes.h"

using namespace setuav::airframe;
using namespace shapes;

namespace {

constexpr double kTolerance = 0.01;
constexpr Matrix kHere = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};

Part Fuselage() {
  const auto at = [](double x, double diameter) {
    return BodySection{{x, 0, 0}, {}, {"circle", {{"diameter", diameter}}}};
  };
  const Body body{{at(0, 60), at(150, 100), at(400, 90), at(700, 40)}, false, {}, {}};
  auto part = BuildBody(body, kTolerance, "body");
  REQUIRE(part);
  return *std::move(part);
}

// A swept wing with a blunt trailing edge that starts inside of the fuselage.
Part Panel(double gap) {
  const Airfoil airfoil = Airfoil::Naca("2412")->Shaped(1.0, 1.0, gap);
  const Wing wing{{{{180, 10, 5}, {0, 3, 0}, 200, airfoil}, {{230, 500, 25}, {}, 120, airfoil}}};
  auto part = BuildWing(wing, kTolerance, "wing");
  REQUIRE(part);
  return *std::move(part);
}

// How far a place is from a hull.
double Off(const Hull& hull, Vec3 place) {
  double off = 1e9;
  for (const Spot& spot : hull.targets().Near(place, 0.5)) {
    const Surface& surface = hull.surface(spot.surface);
    const auto [u, v] = NearestOn(surface, {spot.u, spot.v}, place);
    off = std::min(off, Length(surface.At(u, v).place - place));
  }
  return off;
}

}  // namespace

TEST_CASE("A wing with a sharp trailing edge is rounded into a fuselage") {
  const double gap = GENERATE(0.0, 0.004);
  const double radius = GENERATE(3.0, 12.0);
  const Part body = Fuselage(), panel = Panel(gap);
  Matrix mirrored = kHere;
  mirrored[5] = -1.0;
  const Hull::Placed wings[] = {{panel, kHere}, {panel, mirrored}}, on[] = {{body, kHere}};
  auto wing = Hull::Of(wings, kTolerance, 0.05), host = Hull::Of(on, kTolerance, 0.05);
  REQUIRE(wing);
  REQUIRE(host);
  const auto first = std::make_shared<const Hull>(*std::move(wing));
  const auto second = std::make_shared<const Hull>(*std::move(host));
  const auto meeting = Meeting::Of(first, second, kTolerance);
  REQUIRE(meeting);
  REQUIRE(meeting->seams().size() == 2);
  const auto roundings = meeting->Round(radius, kTolerance, "joint");
  REQUIRE(roundings);
  REQUIRE(roundings->size() == 2);
  for (const Rolled& rounding : *roundings) {
    const auto rows = RowsWithin(rounding.part, 0.05);
    REQUIRE(rows);
    const std::size_t around = rows->around.size(), along = rows->along.size();
    REQUIRE(rows->places.size() == around * along);
    for (std::size_t j = 0; j < along; ++j) {
      CHECK(Off(*second, rows->places[j * around]) <= 2.0 * kTolerance);
      CHECK(Off(*first, rows->places[(j + 1) * around - 1]) <= 2.0 * kTolerance);
    }
    const double closing = rounding.part.patches[0].surface.off().place;
    for (std::size_t i = 0; i < around; ++i) {
      CHECK(Near(rows->places[i], rows->places[(along - 1) * around + i], 2.0 * closing));
    }
  }
}

TEST_CASE("The lines that a ball leaves around a sharp nose follow each other") {
  // A pod that narrows into the front of a swept wing.
  const Airfoil sharp = *Airfoil::Naca("2407");
  const Wing wing{{{{0, 0, 0}, {}, 300, sharp}, {{52.5, 490, 4}, {}, 195, sharp}}};
  const auto at = [](double x, double diameter) {
    return BodySection{{x, 107, 2}, {}, {"circle", {{"diameter", diameter}}}};
  };
  const Body pod{{at(-4, 38), at(46, 40), at(145, 2)}, false, {}, {}};
  const Part panel = *BuildWing(wing, kTolerance, "wing");
  const Part body = *BuildBody(pod, kTolerance, "body");
  const Hull::Placed one[] = {{body, kHere}}, on[] = {{panel, kHere}};
  const auto first = std::make_shared<const Hull>(*Hull::Of(one, kTolerance, 0.05));
  const auto second = std::make_shared<const Hull>(*Hull::Of(on, kTolerance, 0.05));
  const auto meeting = Meeting::Of(first, second, kTolerance);
  REQUIRE(meeting);
  const double radius = 10.0;
  const auto roundings = meeting->Round(radius, kTolerance, "joint");
  REQUIRE(roundings);
  REQUIRE(roundings->size() == 1);
  const Rolled& rounding = roundings->front();
  for (std::size_t n = 0; n < rounding.part.patches.size(); ++n) {
    // Where the ball turns around the sharp trailing edge its lines meet there.
    if (rounding.turns[n][0] || rounding.turns[n][1]) continue;
    const Surface& surface = rounding.part.patches[n].surface;
    for (int i = 0; i <= 2000; ++i) {
      const double v = surface.v().last() * i / 2000.0;
      const Vec3 from = surface.Normal(0.0, v), to = surface.Normal(1.0, v);
      const Vec3 across = Cross(from, to);
      for (double u : {0.25, 0.5, 0.75}) {
        // Its lines follow each other all the way across.
        CHECK(Dot(surface.At(u, v).v, across) * Dot(surface.At(0.0, v).v, across) > 0.0);
      }
    }
  }
}
