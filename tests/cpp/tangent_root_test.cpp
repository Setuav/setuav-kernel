// Roots tangent to a body, held against a tube.
#include "setuav/airframe/tangent_root.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>

#include "setuav/airframe/body.h"
#include "setuav/airframe/wing.h"

using namespace setuav;
using namespace setuav::core;
using airframe::Host;
using airframe::Reach;
using airframe::Standing;
using airframe::TangentRoot;

namespace {

constexpr double kTolerance = 0.01, kRadius = 50.0;
constexpr Matrix kHere{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};

std::shared_ptr<const Host> Tube(double diameter = 2.0 * kRadius) {
  const Profile circle{"circle", {{"diameter", diameter}}};
  const auto tube = airframe::BuildBody(
      {{{{0, 0, 0}, {}, circle}, {{600, 0, 0}, {}, circle}}, true, {}, {}}, kTolerance, "body");
  REQUIRE(tube);
  const auto host = Host::Of(std::vector{*tube}, 0.05);
  REQUIRE(host);
  return std::make_shared<const Host>(*host);
}

// A wing whose root is at `from`, in a tube around the x-axis or beside it.
Part WingFrom(double from, double to = 300.0, double x = 200.0) {
  const auto airfoil = airframe::Airfoil::Naca("2412");
  REQUIRE(airfoil);
  airframe::Wing wing;
  wing.sections = {{{x, from, 0}, {}, 120, *airfoil}, {{x + 20, to, 0}, {}, 80, *airfoil}};
  auto part = airframe::BuildWing(wing, kTolerance, "wing");
  if (!part) FAIL(part.error().message);
  return *std::move(part);
}

// How far the way of a curve that follows a circle with cubics, `kTolerance` off it at most, may
// turn from that of the circle. Between two knots h apart a cubic that keeps the places and the
// ways there is off by t^2 (h - t)^2 / 24 r^3, and its way by at most h^3 / 72 sqrt(3) r^3.
const double kTurned = [] {
  const double h = std::pow(384.0 * kTolerance * std::pow(kRadius, 3), 0.25);
  return std::pow(h / kRadius, 3) / (72.0 * std::sqrt(3.0));
}();

double FromAxis(Vec3 place) { return std::hypot(place.y, place.z); }

}  // namespace

TEST_CASE("A place on a tube is found by its length and its angle") {
  const auto tube = Tube();
  CHECK(std::abs(tube->start()) <= 1e-6);
  CHECK(std::abs(tube->end() - 600.0) <= 1e-6);
  for (double angle : {-3.0, -1.0, 0.0, 0.7, 2.0}) {
    const auto at = tube->At(250.0, angle);
    REQUIRE(at);
    const Vec3 out{0.0, std::cos(angle), std::sin(angle)};
    CHECK(Length(at->place - (Vec3{250.0, 0.0, 0.0} + kRadius * out)) <= kTolerance);
    CHECK(Length(at->normal - out) <= kTurned);
    CHECK(std::abs(*tube->AngleOf(at->place) - angle) <= kOnePlace);
    const Vec3 turning = tube->Turning(250.0, *at);
    CHECK(Length(turning - kRadius * Vec3{0.0, -out.z, out.y}) <= kRadius * kTurned + kTolerance);
  }
  CHECK(tube->Inside({300, 10, 20}));
  CHECK_FALSE(tube->Inside({300, 60, 0}));
  CHECK(tube->Inside({300, kRadius - 2.0 * kTolerance, 0.1}));  // Nearly on its side.
  CHECK_FALSE(tube->Inside({700, 0, 0}));
  CHECK(std::abs(*tube->Entry({300, 80, 0}, {0, -1, 0}) - 30.0) <= kTolerance);
  CHECK(tube->Entry({300, 20, 0}, {0, -1, 0}) == 0.0);
  CHECK_FALSE(tube->Entry({300, 80, 0}, {0, 1, 0}));
  CHECK_FALSE(tube->At(601.0, 0.0));
}

TEST_CASE("A root of a wing whose trailing edge opens does not cross itself there") {
  const auto tube = Tube();
  const auto naca = airframe::Airfoil::Naca("2412");
  REQUIRE(naca);
  // Closed where it begins: its sides run apart from there, and would cross on the way back.
  const double opening = naca->At(1.0).value - naca->At(-1.0).value;
  const airframe::Airfoil closed = naca->Shaped(1.0, 1.0, -opening);
  REQUIRE(std::abs(closed.At(1.0).value - closed.At(-1.0).value) <= kOnePlace);
  airframe::Wing shape;
  shape.sections = {{{200, 70, 0}, {}, 120, closed},
                    {{220, 300, 0}, {}, 80, closed.Shaped(1.0, 1.0, 0.02)}};
  const auto wing = airframe::BuildWing(shape, kTolerance, "wing");
  REQUIRE(wing);
  const auto on = Standing::Of(*wing, *tube, kHere, kTolerance);
  REQUIRE(on);
  const auto root = TangentRoot::Of(*wing, 70.0, tube, kHere, on->footprint(), {});
  REQUIRE(root);
  const auto part = root->Build({15, 40, 15, 12}, kTolerance, "root");
  REQUIRE(part);
  const Surface& skin = part->patches[0].surface;
  for (double v : {0.0, 0.02, 0.1, 0.3, 0.6, 1.0}) {
    for (double from = 0.04; from > 1e-4; from *= 0.5) {
      const Vec3 above = skin.At(1.0 - from, v).place, below = skin.At(from - 1.0, v).place;
      CHECK(above.z > below.z);
    }
  }
}

TEST_CASE("A root leaves its wing and lands on its body without a corner") {
  const auto tube = Tube();
  for (double from : {10.0, 70.0}) {
    const Part wing = WingFrom(from);
    const auto on = Standing::Of(wing, *tube, kHere, kTolerance);
    if (!on) FAIL("On its body: " << on.error().message);
    // Its section line lies in the middle of the tube.
    CHECK(on->clear() >= std::max(from, kRadius) - kTolerance);
    CHECK(on->clear() <= std::max(from, kRadius) + 2.0 * kTolerance);
    CHECK((on->footprint().front > 190.0 && on->footprint().rear < 325.0));
    CHECK((on->footprint().low < 0.0 && on->footprint().high > 0.0));
    const double begins = on->Outside(5.0);
    CHECK(begins >= on->clear());
    const auto root = TangentRoot::Of(wing, begins, tube, kHere, on->footprint(), {});
    if (!root) FAIL(root.error().message);
    const Reach reach{15, 40, 15, 12};
    const auto share = root->Share(reach);
    REQUIRE(share);
    CHECK(*share == 1.0);
    const auto part = root->Build(reach, kTolerance, "root");
    if (!part) FAIL(part.error().message);
    const Surface& skin = part->patches[0].surface;
    REQUIRE(skin.v().degree() == 5);
    REQUIRE(skin.v().size() == 6);
    const auto edge = airframe::EdgeOf(wing, begins);
    REQUIRE(edge);
    std::vector<double> all;
    for (int i = 0; i <= 200; ++i) all.push_back(0.01 * i - 1.0);
    const auto landing = root->Landing(reach, all);
    REQUIRE(landing);
    for (std::size_t i = 0; i < all.size(); ++i) {
      const SurfacePoint at = skin.At(all[i], 0.0), end = skin.At(all[i], 1.0);
      CHECK(std::abs(FromAxis(at.place) - kRadius) <= 2.0 * kTolerance);
      CHECK(Length(at.place - (*landing)[i]) <= kTolerance);
      // Both rows that its way leads between may be as far off as asked, and the way of the body is
      // taken from a circle by steps of 3 mm.
      const Vec3 out{0.0, at.place.y / kRadius, at.place.z / kRadius};
      const double held = Length(at.v) / 5.0;
      CHECK(std::abs(Dot(at.v, out)) / 5.0 <=
            2.0 * kTolerance + held * (kTurned + std::pow(3.0 / kRadius, 3) / 4.0));
      CHECK(Length(end.place - edge->section.At(all[i]).place) <= kOnePlace);
      const Vec3 way = edge->way.At(all[i]).place, on_way = end.v;
      CHECK(Dot(way, on_way) > 0.0);
      CHECK(Length(Cross(way, on_way)) / Length(way) <= 5.0 * 2.0 * kTolerance);
    }
    // To the front it spreads by nearly all of that, and as much to the rear.
    CHECK(skin.At(0.0, 0.0).place.x < on->footprint().front - 10.0);
    CHECK(skin.At(1.0, 0.0).place.x > on->footprint().rear + 30.0);
    Part placed = *part;
    placed.component = placed.id;
    placed.kind = "root";
    placed.matrix = kHere;
    const auto error = Check(Document{"test", kTolerance, {placed}, {}, {}});
    if (error) FAIL(error->message);
  }
}

TEST_CASE("A root that has no place on its body is refused") {
  const auto tube = Tube();
  const auto standing = [&](const Part& wing, const Host& body) {
    const auto on = Standing::Of(wing, body, kHere, kTolerance);
    return on ? std::string() : on.error().message;
  };
  CHECK(standing(WingFrom(10, 40), *tube).find("come out") != std::string::npos);
  CHECK(standing(WingFrom(300, 0), *tube).find("tip") != std::string::npos);
  CHECK(standing(WingFrom(70, 300, 700), *tube).find("all around") != std::string::npos);
  const Part wing = WingFrom(10);
  const auto on = Standing::Of(wing, *tube, kHere, kTolerance);
  REQUIRE(on);
  const airframe::Footprint own = on->footprint();
  const auto root = [&](std::vector<airframe::Footprint> others) {
    return TangentRoot::Of(wing, on->Outside(5.0), tube, kHere, own, others);
  };
  CHECK_FALSE(root({own}));
  // One behind it leaves it less room to the rear.
  const auto alone = root({}), before = root({{own.rear + 30, own.rear + 90, own.low, own.high}});
  REQUIRE((alone && before));
  CHECK(before->MostPulled()[1].most < alone->MostPulled()[1].most);
}
