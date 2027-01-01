#include "setuav/core/rolling.h"

#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>

#include "setuav/core/mesh.h"
#include "shapes.h"

using namespace shapes;

namespace {

constexpr double kTolerance = 0.01;
constexpr Matrix kHere = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};

// The four-sided face with its corners along `u` first; its normal is `u` across `v`.
Surface Face(Vec3 a, Vec3 along_u, Vec3 along_v) {
  const Basis straight = *Basis::Make(1, {0, 0, 1, 1});
  return *Surface::Make(straight, straight, {a, a + along_u, a + along_v, a + along_u + along_v});
}

std::shared_ptr<const Hull> HullOf(const std::vector<Surface>& surfaces, Matrix matrix = kHere) {
  Part part;
  part.id = "part";
  part.ends = {End::kOpen, End::kOpen};
  for (const Surface& surface : surfaces) {
    part.patches.push_back({"part/" + std::to_string(part.patches.size()), surface});
  }
  const Hull::Placed placed[] = {{part, matrix}};
  auto hull = Hull::Of(placed, kTolerance, 0.05);
  REQUIRE(hull);
  return std::make_shared<const Hull>(*std::move(hull));
}

// The hull of a surface whose ends along `v` are closed by planes.
std::shared_ptr<const Hull> FlatHullOf(const Surface& surface, Matrix matrix = kHere) {
  Part part;
  part.id = "part";
  part.ends = {End::kFlat, End::kFlat};
  part.patches.push_back({"part/0", surface});
  const Hull::Placed placed[] = {{part, matrix}};
  auto hull = Hull::Of(placed, kTolerance, 0.05);
  REQUIRE(hull);
  return std::make_shared<const Hull>(*std::move(hull));
}

double LengthOf(const Seam& seam) {
  double length = 0.0;
  for (std::size_t i = 1; i < seam.places.size(); ++i) {
    length += Length(seam.places[i] - seam.places[i - 1]);
  }
  return length;
}

// The sides of a box without a top and a bottom, 40 long, 10 wide and 60 high.
std::vector<Surface> Mast() {
  const Vec3 up{0, 0, 60};
  return {Face({-20, -5, -30}, {40, 0, 0}, up), Face({20, -5, -30}, {0, 10, 0}, up),
          Face({20, 5, -30}, {-40, 0, 0}, up), Face({-20, 5, -30}, {0, -10, 0}, up)};
}

// Calls `see(patch, u, v, place)` for places all over a rounding.
template <class See>
void AllOver(const Rolled& rounding, See see) {
  for (std::size_t n = 0; n < rounding.part.patches.size(); ++n) {
    const Surface& surface = rounding.part.patches[n].surface;
    const Steps steps = *StepsWithin(surface, 0.05);
    for (double u : steps.u) {
      for (double v : steps.v) see(n, u, v, surface.At(u, v).place);
    }
  }
}

// Whether the line across a rounding leaves one of its edges along a hull with this normal there.
// The first two of its points may each be off by `kTolerance`.
bool Leaves(const Surface& surface, double u, double v, Vec3 normal) {
  return std::abs(Dot(surface.At(u, v).u, normal)) <= 2.0 * surface.u().degree() * kTolerance;
}

}  // namespace

TEST_CASE("A ball rolls around where a bar comes out of a sphere") {
  const double ball = 50.0, bar = 12.0, radius = 7.0, height = 200.0;
  Matrix down = kHere;
  down[11] = -0.5 * height;
  const auto meeting =
      Meeting::Of(HullOf({Bar(bar, height)}, down), HullOf({Sphere(ball)}), kTolerance);
  REQUIRE(meeting);
  REQUIRE(meeting->seams().size() == 2);
  for (const Seam& seam : meeting->seams()) {
    CHECK(seam.closed);
    CHECK(seam.places.front() == seam.places.back());
    for (Vec3 place : seam.places) {
      CHECK(std::abs(std::hypot(place.x, place.y) - bar) <= 2.0 * kOnePlace);
      CHECK(std::abs(Length(place) - ball) <= 2.0 * kOnePlace);
    }
  }

  const auto roundings = meeting->Round(radius, kTolerance, "joint");
  REQUIRE(roundings);
  REQUIRE(roundings->size() == 2);
  // The centre of the ball runs around on a circle.
  const double around = bar + radius;
  const double up = std::sqrt((ball + radius) * (ball + radius) - around * around);
  for (const Rolled& rounding : *roundings) {
    CHECK(rounding.part.patches.size() == 1);
    AllOver(rounding, [&](std::size_t, double u, double, Vec3 place) {
      const double off = std::hypot(std::hypot(place.x, place.y) - around, std::abs(place.z) - up);
      CHECK(std::abs(off - radius) <= kTolerance + 2.0 * kOnePlace);
      CHECK(std::hypot(place.x, place.y) >= bar - kTolerance - 2.0 * kOnePlace);
      CHECK(Length(place) >= ball - kTolerance - 2.0 * kOnePlace);
      if (u == 0.0) CHECK(std::abs(Length(place) - ball) <= kTolerance + 2.0 * kOnePlace);
      if (u == 1.0) {
        CHECK(std::abs(std::hypot(place.x, place.y) - bar) <= kTolerance + 2.0 * kOnePlace);
      }
    });
    // Its normals point outwards: towards the ball.
    const Surface& surface = rounding.part.patches[0].surface;
    const Vec3 middle = surface.At(0.5, 0.0).place, normal = surface.Normal(0.5, 0.0);
    CHECK(normal.x * middle.x + normal.y * middle.y > 0.0);
    CHECK(normal.z * middle.z > 0.0);
    for (int i = 0; i <= 50; ++i) {
      const double v = surface.v().last() * i / 50.0;
      const Vec3 on_ball = surface.At(0.0, v).place, on_bar = surface.At(1.0, v).place;
      CHECK(Leaves(surface, 0.0, v, (1.0 / ball) * on_ball));
      CHECK(Leaves(surface, 1.0, v, {on_bar.x / bar, on_bar.y / bar, 0.0}));
    }
    const auto& points = surface.points();
    const std::size_t count = surface.u().size();
    CHECK(std::equal(points.begin(), points.begin() + count, points.end() - count));
  }
}

TEST_CASE("A ball turns around the sharp edges of a mast") {
  const double radius = 8.0;
  const auto ground = HullOf({Face({-100, -100, 0}, {200, 0, 0}, {0, 200, 0})});
  const auto meeting = Meeting::Of(HullOf(Mast()), ground, kTolerance);
  REQUIRE(meeting);
  REQUIRE(meeting->seams().size() == 1);
  const auto roundings = meeting->Round(radius, kTolerance, "joint");
  REQUIRE(roundings);
  REQUIRE(roundings->size() == 1);
  const Rolled& rounding = roundings->front();
  REQUIRE(rounding.part.patches.size() == 8);
  for (std::size_t n = 0; n < 8; ++n) {
    CHECK_FALSE(rounding.turns[n][0]);
    CHECK(rounding.turns[n][1] != rounding.turns[(n + 1) % 8][1]);
  }
  AllOver(rounding, [&](std::size_t, double, double, Vec3 place) {
    // The centre is as high as the ball is large, and that far from the mast.
    const double across = std::max(std::abs(place.x) - 20.0, 0.0);
    const double beside = std::max(std::abs(place.y) - 5.0, 0.0);
    const double off = std::hypot(std::hypot(across, beside) - radius, place.z - radius);
    CHECK(std::abs(off - radius) <= kTolerance + 2.0 * kOnePlace);
    CHECK(place.z >= -kTolerance);
  });
}

TEST_CASE("A rounding goes over a jump in how the ground bends") {
  // Flat ground that falls away from x = 0 on.
  const double falls = 0.01;
  const Basis across = *Basis::Make(2, {-100, -100, -100, 0, 100, 100, 100});
  const Basis along = *Basis::Make(1, {-100, -100, 100, 100});
  std::vector<Vec3> points;
  for (double y : {-100.0, 100.0}) {
    points.insert(points.end(), {{-100, y, 0}, {-50, y, 0}, {50, y, 0}, {100, y, -1e4 * falls}});
  }
  const auto ground = HullOf({*Surface::Make(across, along, std::move(points))});
  const double c = std::cos(1.0), t = std::sin(1.0);  // Turned, for its seam to be elsewhere.
  const Matrix down = {c, -t, 0, 0, t, c, 0, 0, 0, 0, 1, -75, 0, 0, 0, 1};
  const double bar = 20.0;
  const auto meeting = Meeting::Of(HullOf({Bar(bar, 150.0)}, down), ground, kTolerance);
  REQUIRE(meeting);
  const auto roundings = meeting->Round(5.0, kTolerance, "joint");
  REQUIRE(roundings);
  REQUIRE(roundings->front().part.patches.size() == 1);
  const Surface& surface = roundings->front().part.patches[0].surface;
  Vec3 last = surface.Normal(0.5, 0.0);
  double turned = 0.0;
  for (int i = 0; i <= 720; ++i) {
    const double v = surface.v().last() * i / 720.0;
    const Vec3 foot = surface.At(0.0, v).place, normal = surface.Normal(0.5, v);
    turned = std::max(turned, Length(Cross(last, normal)));
    last = normal;
    const double slope = foot.x > 0.0 ? 2.0 * falls * foot.x : 0.0;
    CHECK(Leaves(surface, 0.0, v, (1.0 / std::hypot(1.0, slope)) * Vec3{slope, 0.0, 1.0}));
  }
  // It turns evenly there too: half a degree of the way around at a time, and never twice of it.
  CHECK(turned < std::acos(-1.0) / 180.0);
}

TEST_CASE("A ball gets smaller near a place") {
  const double radius = 4.0;
  const Narrowing corner[] = {{{20, 5, 0}, 0.05, 30.0}};
  const Vec3 near{17, 8, 4};
  const BallSize there = SizeAt(radius, corner, near);
  CHECK(there.radius > 0.05);
  CHECK(there.radius < radius);
  for (const Vec3 way : {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}) {
    const double after = SizeAt(radius, corner, near + 1e-4 * way).radius;
    const double before = SizeAt(radius, corner, near - 1e-4 * way).radius;
    CHECK(std::abs((after - before) / 2e-4 - Dot(there.by, way)) < 1e-6);
  }
  CHECK(SizeAt(radius, corner, {-20, 5, 0}).radius == radius);

  const auto ground = HullOf({Face({-100, -100, 0}, {200, 0, 0}, {0, 200, 0})});
  const auto meeting = Meeting::Of(HullOf(Mast()), ground, kTolerance);
  REQUIRE(meeting);
  const std::vector<Narrowing> narrowings[] = {{corner[0]}};
  const auto roundings = meeting->Round(radius, kTolerance, "joint", narrowings);
  REQUIRE(roundings);
  REQUIRE(roundings->size() == 1);
  double least = radius, most = 0.0;
  for (const Patch& patch : roundings->front().part.patches) {
    const Steps steps = *StepsWithin(patch.surface, 0.05);
    for (double v : steps.v) {
      // The ball stands on the ground, as far from the mast.
      const Vec3 foot = patch.surface.At(0.0, v).place, side = patch.surface.At(1.0, v).place;
      const double size =
          std::hypot(std::max(std::abs(foot.x) - 20.0, 0.0), std::max(std::abs(foot.y) - 5.0, 0.0));
      const Vec3 centre{foot.x, foot.y, size};
      CHECK(std::abs(foot.z) <= kTolerance);
      CHECK(std::abs(size - SizeAt(radius, corner, centre).radius) <= 2.0 * kTolerance);
      CHECK(std::abs(Length(side - centre) - size) <= 3.0 * kTolerance);
      least = std::min(least, size);
      most = std::max(most, size);
    }
  }
  CHECK(least < 0.5);
  CHECK(std::abs(most - radius) <= kTolerance);

  const std::vector<Narrowing> sudden[] = {{{{20, 5, 0}, 0.05, 10.0}}};
  CHECK_FALSE(meeting->Round(radius, kTolerance, "joint", sudden));
  CHECK_FALSE(meeting->Round(radius, kTolerance, "joint", std::array<std::vector<Narrowing>, 2>{}));
}

TEST_CASE("A ball too large for a hollow touches both of its sides") {
  // Ground that rises to both sides of y = 0, with a bar through the bottom of it.
  const double rise = 0.2, radius = 8.0;
  const Vec3 along{200, 0, 0};
  const auto ground = HullOf({Face({-100, -100, 100 * rise}, along, {0, 100, -100 * rise}),
                              Face({-100, 0, 0}, along, {0, 100, 100 * rise})});
  const double c = std::cos(1.0), t = std::sin(1.0);  // Turned, for its seam to be elsewhere.
  const Matrix down = {c, -t, 0, 0, t, c, 0, 0, 0, 0, 1, -50, 0, 0, 0, 1};
  const auto meeting = Meeting::Of(HullOf({Bar(12.0, 150.0)}, down), ground, kTolerance);
  REQUIRE(meeting);
  REQUIRE(meeting->seams().size() == 1);
  const auto roundings = meeting->Round(radius, kTolerance, "joint");
  REQUIRE(roundings);
  REQUIRE(roundings->size() == 1);
  const double steep = std::hypot(1.0, rise);
  CHECK(roundings->front().part.patches.size() == 5);  // Two of them where it turns.
  AllOver(roundings->front(), [&](std::size_t, double, double, Vec3 place) {
    const double y = std::abs(place.y);
    CHECK((place.z - rise * y) / steep >= -kTolerance);
    CHECK(std::hypot(place.x, place.y) >= 12.0 - kTolerance);
    CHECK(std::hypot(place.x, place.y) <= 12.0 + radius + radius * rise / steep + kTolerance);
  });
}

TEST_CASE("A ball goes over joints of the ground") {
  // The mast stands across the joint, which goes past its longer sides aslant.
  const double radius = 8.0;
  const Vec3 along{4, 100, 0}, back{-200, 0, 0};
  const auto ground = [&](double slope, double apart) {
    const Vec3 at{-2, -50, 0}, up{0, 0, apart};
    return HullOf(
        {Face(at + back, -1.0 * back, along), Face(at + up, {200, 0, 200 * slope}, along)});
  };
  const auto see = [&](double slope, double apart, double tolerance) {
    INFO(slope << " " << apart);
    const auto meeting = Meeting::Of(HullOf(Mast()), ground(slope, apart), kTolerance);
    REQUIRE(meeting);
    REQUIRE(meeting->seams().size() == 1);
    const auto roundings = meeting->Round(radius, tolerance, "joint");
    REQUIRE(roundings);
    REQUIRE(roundings->size() == 1);
    AllOver(roundings->front(), [&](std::size_t, double, double, Vec3 place) {
      const double joint = -2.0 + 0.04 * (place.y + 50.0);
      const double level = place.x > joint ? (place.x - joint) * slope : 0.0;
      CHECK(place.z >= level - 3.0 * kTolerance);
      // The centre of the ball is no farther off than its radius.
      CHECK(place.z <=
            level + radius * (std::abs(slope) + std::hypot(1.0, slope)) + 3.0 * kTolerance);
    });
  };
  // It rises by more than the tolerance along the ball, which holds less than that of it.
  see(0.002, 0.0, kTolerance);
  see(0.02, 0.0, kTolerance);
  see(-0.002, 0.0, kTolerance);
  // Edges that are one are apart by as much as the hull allows, for a ball that is to land closer.
  for (double apart : {0.004, 0.015, -0.004, -0.015}) {
    see(0.0, apart, 0.1 * kTolerance);
    see(0.0001, apart, 0.1 * kTolerance);
  }
}

TEST_CASE("A ball comes upon an edge from the hollow beside it") {
  // The ground curls up by less than the tolerance towards its edge, more tightly than the ball
  // bends, and falls away behind that. The ball rolls out over it on one side of the mast and in on
  // the other one.
  const double radius = 8.0, wide = 0.2, high = 0.005;
  const Basis bent = *Basis::Make(2, {0, 0, 0, 1, 1, 1}), straight = *Basis::Make(1, {0, 0, 1, 1});
  std::vector<Vec3> points;
  for (double y : {-50.0, 50.0}) {
    for (Vec3 place : {Vec3{0, y, 0}, Vec3{0.5 * wide, y, 0}, Vec3{wide, y, high}}) {
      points.push_back(place);
    }
  }
  const Surface curl = *Surface::Make(bent, straight, points);
  const Vec3 along{0, 100, 0};
  const auto ground = HullOf({Face({-100, -50, 0}, {100, 0, 0}, along), curl,
                              Face({wide, -50, high}, {0, 0, -10 - high}, along),
                              Face({wide, -50, -10}, {-100 - wide, 0, 0}, along)});
  const auto meeting = Meeting::Of(HullOf(Mast()), ground, kTolerance);
  REQUIRE(meeting);
  REQUIRE(meeting->seams().size() == 1);
  const auto roundings = meeting->Round(radius, kTolerance, "joint");
  REQUIRE(roundings);
  REQUIRE(roundings->size() == 1);
  // All of it is outside of the ground, and it touches that along the edge.
  bool on_edge = false;
  AllOver(roundings->front(), [&](std::size_t, double, double, Vec3 place) {
    CHECK((place.z >= -2.0 * kTolerance || place.x >= wide - 2.0 * kTolerance ||
           place.z <= -10.0 + 2.0 * kTolerance));
    on_edge = on_edge || std::hypot(place.x - wide, place.z - high) <= kTolerance;
  });
  CHECK(on_edge);
}

TEST_CASE("A ball that would go back between the places that it touches is refused") {
  // Where a thin mast stands on a tube, the ball that comes along around the tube turns around both
  // at once: around the mast with the radii of both, and around the tube square to that. The line
  // between the two goes on as long as the squares of what it loses to them add up to less than 1.
  const double mast = 1.0, tube = 10.0;
  const Matrix across = {1, 0, 0, 0, 0, 0, -1, 40, 0, 1, 0, 0, 0, 0, 0, 1};
  const auto meeting =
      Meeting::Of(HullOf({Bar(mast, 40.0)}), HullOf({Bar(tube, 80.0)}, across), kTolerance);
  REQUIRE(meeting);
  const auto lost = [&](double radius) {
    return std::pow(radius / (radius + mast), 2) + std::pow(radius / (radius + tube), 2);
  };
  REQUIRE((lost(8.0) < 1.0 && 1.0 < lost(9.0)));
  CHECK(meeting->Round(8.0, kTolerance, "joint"));
  CHECK_FALSE(meeting->Round(9.0, kTolerance, "joint"));
}

TEST_CASE("An edge that starts beside another one at a small angle is not one with it") {
  // Both start at the same corner, and at the first place they are nearer than edges that are one
  // may be.
  const double angle = 0.1, near = 0.15;
  const Vec3 along{40, 0, 0}, aslant{40 * std::cos(angle), 40 * std::sin(angle), 0};
  const Surface ground = Face({}, along, {0, -40, 0});
  const auto apart = HullOf({ground, Face({}, aslant, {0, 40, 0})});
  REQUIRE(near * std::sin(angle) < apart->tolerance());
  for (double away : {near / 40, 0.5}) CHECK(!apart->Beyond({0, 2, away}));
  // One that is shorter goes with it as far as it goes.
  const auto joined = HullOf({ground, Face({}, {1, 0, 0}, {0, 40, 0})});
  CHECK(joined->Beyond({0, 2, near / 40}));
  CHECK(!joined->Beyond({0, 2, 0.5}));
}

TEST_CASE("An edge around a hull goes with the one beside it from any place on it") {
  // It is looked at far around from there too, where flat and sharp turns take turns.
  const Surface round = Bar(50.0, 80.0);
  std::vector<Vec3> points = round.points();
  for (Vec3& point : points) point.y *= 0.2;
  const Surface oval = *Surface::Make(round.u(), round.v(), points, round.weights());
  const auto joined = HullOf({oval, oval});
  const Basis& around = AlongOf(joined->surface(0), 2);
  for (int n = 0; n <= 100; ++n) {
    const double along = around.first() + 0.01 * n * (around.last() - around.first());
    CHECK(joined->Beyond({0, 2, along}));
  }
}

TEST_CASE("Hulls that stand face to face meet along the edge of the smaller face") {
  // Whichever way its end is rounded, that lies on the other one.
  const double thick = 20.0, thin = 6.0, length = 50.0;
  for (double off : {0.0, 0.5 * kOnePlace, -0.5 * kOnePlace}) {
    Matrix on = kHere;
    on[11] = length + off;
    const auto meeting =
        Meeting::Of(FlatHullOf(Bar(thin, length), on), FlatHullOf(Bar(thick, length)), kTolerance);
    REQUIRE(meeting);
    REQUIRE(meeting->seams().size() == 1);
    const Seam& seam = meeting->seams()[0];
    CHECK(seam.closed);
    CHECK(std::abs(LengthOf(seam) - 2.0 * kPi * thin) <= 0.01 * thin);
    for (Vec3 place : seam.places) {
      CHECK(std::abs(std::hypot(place.x, place.y) - thin) <= 2.0 * kOnePlace);
      CHECK(std::abs(place.z - length) <= 2.0 * kOnePlace);
    }
    CHECK(meeting->Round(2.0, kTolerance, "joint"));
  }
  // Where one goes on as the other one there is no line at all, but nothing wrong either.
  Matrix on = kHere;
  on[11] = length;
  CHECK(
      Meeting::Of(FlatHullOf(Bar(thick, length), on), FlatHullOf(Bar(thick, length)), kTolerance));
}

TEST_CASE("Hulls meet across the point that a surface closes to") {
  // The upper face of a box goes `off` beside the axis of a bar, whose ends close in its middle,
  // and beside the poles of a sphere.
  const double radius = 10.0, length = 60.0;
  for (double off : {0.0, 1e-9, 1e-7, 1e-6, 1e-5, 1e-3, 0.02, 1.0}) {
    CAPTURE(off);
    const auto level = HullOf({Face({-100, -100, 0}, {200, 0, 0}, {0, 200, 0})});
    const double half = std::sqrt(radius * radius - off * off);
    const Matrix lying = {0, 0, 1, -0.5 * length, 1, 0, 0, 0, 0, 1, 0, off, 0, 0, 0, 1};
    const auto bar = Meeting::Of(FlatHullOf(Bar(radius, length), lying), level, kTolerance);
    REQUIRE(bar);
    REQUIRE(bar->seams().size() == 1);
    CHECK(bar->seams()[0].closed);
    CHECK(std::abs(LengthOf(bar->seams()[0]) - 2.0 * (length + 2.0 * half)) <= 4.0 * kTolerance);

    const Matrix turned = {0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, off, 0, 0, 0, 1};
    const auto ball = Meeting::Of(HullOf({Sphere(radius)}, turned), level, kTolerance);
    REQUIRE(ball);
    REQUIRE(ball->seams().size() == 1);
    CHECK(ball->seams()[0].closed);
    CHECK(std::abs(LengthOf(ball->seams()[0]) - 2.0 * kPi * half) <= 0.01 * radius);
    for (Vec3 place : ball->seams()[0].places) {
      CHECK(std::abs(std::hypot(place.x, place.y) - half) <= 2.0 * kOnePlace);
    }
  }
}

TEST_CASE("Hulls meet around an edge thinner than the tolerance") {
  // A blade that is nowhere thicker than the tolerance over the last 0.5 mm before its edge.
  const Basis around = *Basis::Make(5, {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1});
  const Basis straight = *Basis::Make(1, {0, 0, 1, 1});
  std::vector<Vec3> poles;
  for (double z : {-200.0, 200.0}) {
    for (Vec3 pole : {Vec3{60, 0, z}, Vec3{40, -0.05, z}, Vec3{-80, -12, z}, Vec3{-80, 12, z},
                      Vec3{40, 0.05, z}, Vec3{60, 0, z}}) {
      poles.push_back(pole);
    }
  }
  const auto blade = HullOf({*Surface::Make(around, straight, poles)});
  for (int n = 0; n < 10; ++n) {
    CAPTURE(n);
    const auto meeting = Meeting::Of(blade, HullOf({Sphere(100.0 + 0.05 * n)}), kTolerance);
    REQUIRE(meeting);
    REQUIRE(meeting->seams().size() == 2);
    for (const Seam& seam : meeting->seams()) {
      CHECK(seam.closed);
      double low = 0.0, high = 0.0;
      for (Vec3 place : seam.places) {
        low = std::min(low, place.x);
        high = std::max(high, place.x);
      }
      CHECK(std::abs(high - 60.0) <= 2.0 * kOnePlace);
      CHECK(LengthOf(seam) >= 2.0 * (high - low));
    }
  }
}

TEST_CASE("What a ball cannot get around is refused") {
  const auto ground = HullOf({Face({-15, -100, 0}, {200, 0, 0}, {0, 200, 0})});
  const auto beside = Meeting::Of(HullOf(Mast()), ground, kTolerance);  // It ends under the mast.
  REQUIRE(beside);
  REQUIRE(beside->seams().size() == 1);
  CHECK_FALSE(beside->seams()[0].closed);
  CHECK_FALSE(beside->Round(3.0, kTolerance, "joint"));

  const auto near = HullOf({Face({-25, -100, 0}, {200, 0, 0}, {0, 200, 0})});
  const auto meeting = Meeting::Of(HullOf(Mast()), near, kTolerance);
  REQUIRE(meeting);
  CHECK(meeting->Round(4.0, kTolerance, "joint"));
  CHECK_FALSE(meeting->Round(6.0, kTolerance, "joint"));
  CHECK_FALSE(meeting->Round(0.0, kTolerance, "joint"));

  const auto apart = Meeting::Of(HullOf({Sphere(10.0, {0, 0, 50})}), ground, kTolerance);
  REQUIRE(apart);
  CHECK(apart->seams().empty());
}
