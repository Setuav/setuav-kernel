#include "setuav/core/rolling.h"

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
