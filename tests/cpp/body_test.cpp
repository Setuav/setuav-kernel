#include "setuav/airframe/body.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <cmath>
#include <random>

#include "setuav/core/mesh.h"
#include "shapes.h"

using namespace setuav::airframe;
using namespace shapes;

namespace {

constexpr double kTolerance = 0.01;

Profile Point() { return {"point", {}}; }
Profile Round(double diameter) { return {"circle", {{"diameter", diameter}}}; }
Profile Box(double width, double height, double radius) {
  return {"rectangle", {{"width", width}, {"height", height}, {"corner_radius", radius}}};
}
Profile Super(double width, double height, double top, double bottom) {
  return {"super_ellipse",
          {{"width", width}, {"height", height}, {"top_n", top}, {"bottom_n", bottom}}};
}
BodySection At(double x, Profile profile, double z = 0.0) {
  return {{x, 0.0, z}, {}, std::move(profile)};
}

double SizeOf(const Profile& profile, const std::string& name) {
  for (const auto& [own, value] : profile.sizes) {
    if (own == name) return value;
  }
  return 0.0;
}

// At least so far is a place in the plane of an outline from it, seen from its middle.
double LeastOff(const Profile& profile, double y, double z) {
  if (profile.shape == "circle")
    return std::abs(std::hypot(y, z) - 0.5 * SizeOf(profile, "diameter"));
  const double wide = 0.5 * SizeOf(profile, "width"), high = 0.5 * SizeOf(profile, "height");
  if (profile.shape == "rectangle") {
    const double radius = SizeOf(profile, "corner_radius");
    const double across = std::abs(y) - wide + radius, up = std::abs(z) - high + radius;
    return std::abs(std::hypot(std::max(across, 0.0), std::max(up, 0.0)) +
                    std::min(std::max(across, up), 0.0) - radius);
  }
  // A convex outline that holds a ball of radius r around its middle is r away from what is as
  // far from there again.
  const double n = SizeOf(profile, z > 0.0 ? "top_n" : "bottom_n");
  const double part =
      std::pow(std::pow(std::abs(y) / wide, n) + std::pow(std::abs(z) / high, n), 1.0 / n);
  const double corner = std::pow(2.0, -1.0 / n) * std::hypot(1.0 / wide, 1.0 / high);
  const double ball =
      std::min({wide, high, n < 2.0 ? 1.0 / std::hypot(1.0 / wide, 1.0 / high) : 1.0 / corner});
  return std::abs(part - 1.0) * std::min(ball, std::min(wide, high));
}

const Patch& PatchOf(const Part& part, const std::string& id) {
  return *std::find_if(part.patches.begin(), part.patches.end(),
                       [&](const Patch& patch) { return patch.id == id; });
}

std::vector<double> Places(const Basis& basis, int each) {
  std::vector<double> places;
  const std::vector<double> breaks = basis.Breaks();
  for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
    for (int k = 0; k < each; ++k) {
      places.push_back(breaks[i] + (breaks[i + 1] - breaks[i]) * k / each);
    }
  }
  places.push_back(breaks.back());
  return places;
}

Part Built(const Body& body) {
  auto built = BuildBody(body, kTolerance, "body");
  INFO((built ? "" : built.error().message));
  REQUIRE(built);
  Part part = *std::move(built);
  part.component = "body";
  part.kind = "body";
  const auto fault = Check(
      {.kernel = "0", .tolerance = kTolerance, .parts = {part}, .mirrored = {}, .joints = {}});
  INFO((fault ? fault->message : ""));
  REQUIRE_FALSE(fault);
  return part;
}

// What the patches of `part` enclose, by the flux of the place through them and through the planes
// across x that close its flat ends.
double VolumeOf(const Part& part) {
  double volume = 0.0;
  for (const Patch& patch : part.patches) {
    // Three places in each span, by the rule of Gauss and Legendre.
    const double place[3] = {-std::sqrt(0.6), 0.0, std::sqrt(0.6)},
                 weight[3] = {5.0 / 18, 8.0 / 18, 5.0 / 18};
    const std::vector<double> u = patch.surface.u().Breaks(), v = patch.surface.v().Breaks();
    for (std::size_t i = 0; i + 1 < u.size(); ++i) {
      for (std::size_t j = 0; j + 1 < v.size(); ++j) {
        for (int k = 0; k < 9; ++k) {
          const double across = u[i + 1] - u[i], along = v[j + 1] - v[j];
          const SurfacePoint at = patch.surface.At(u[i] + 0.5 * across * (1.0 + place[k % 3]),
                                                   v[j] + 0.5 * along * (1.0 + place[k / 3]));
          const Vec3 out = Cross(at.u, at.v);
          // Of y and z alone: planes across x add nothing.
          volume += 0.5 * weight[k % 3] * weight[k / 3] * across * along *
                    (at.place.y * out.y + at.place.z * out.z);
        }
      }
    }
  }
  return volume;
}

}  // namespace

TEST_CASE("A straight body between two equal circles is a tube", "[body]") {
  const Part part = Built({{At(0, Round(12)), At(500, Round(12))}, true, {}, {}});
  REQUIRE(part.patches.size() == 1);
  CHECK(part.ends[0] == End::kFlat);
  CHECK(part.ends[1] == End::kFlat);
  const Surface& skin = part.patches[0].surface;
  for (double u : Places(skin.u(), 8)) {
    for (double v : {0.0, 0.3, 1.0}) {
      const SurfacePoint at = skin.At(u, v);
      CHECK(std::abs(std::hypot(at.place.y, at.place.z) - 6.0) <= kTolerance);
      CHECK(std::abs(at.place.x - 500.0 * v) <= Rounding(8) * 500.0);
    }
  }
}

TEST_CASE("A skin passes through the sections of its body", "[body]") {
  const Body body = GENERATE(
      Body{{At(0, Round(40)), At(90, Round(60), 5), At(200, Round(30))}, false, {}, {}},
      Body{{At(0, Box(50, 40, 8)), At(100, Box(80, 60, 12), 4), At(220, Box(40, 40, 6))},
           false,
           {},
           {}},
      Body{{At(0, Round(30)), At(100, Box(80, 60, 10)), At(250, Super(60, 50, 3, 2.5))},
           false,
           {},
           {}},
      Body{{At(0, Super(77, 55, 3.2, 3.7)), At(130, Super(110, 75, 2.6, 4)),
            At(490, Super(20, 20, 2, 2))},
           false,
           {},
           {}},
      Body{{At(0, Super(50, 40, 1.5, 1.2)), At(100, Super(80, 60, 1, 1))}, false, {}, {}},
      Body{{At(0, Box(66, 66, 0)), At(50, Box(85, 85, 0)), At(90, Box(20, 30, 0))}, true, {}, {}});
  const Part part = Built(body);
  REQUIRE(part.skeleton.stations.size() == body.sections.size());
  for (std::size_t k = 0; k < body.sections.size(); ++k) {
    const Station& station = part.skeleton.stations[k];
    const std::string band = station.patch.substr(0, station.patch.rfind('/') + 1);
    double around = 0.0;
    for (const Patch& patch : part.patches) {
      if (patch.id.rfind(band, 0) != 0) continue;
      const std::vector<double> places = Places(patch.surface.u(), 8);
      for (double u : places) {
        const Vec3 at = patch.surface.At(u, station.v).place - body.sections[k].position;
        CHECK(LeastOff(body.sections[k].profile, at.y, at.z) <= kTolerance);
        CHECK(std::abs(at.x) <= kTolerance);
      }
      for (std::size_t i = 0; i + 1 < places.size(); ++i) {
        const Vec3 a = patch.surface.At(places[i], station.v).place - body.sections[k].position;
        const Vec3 b = patch.surface.At(places[i + 1], station.v).place - body.sections[k].position;
        around += std::atan2(a.y * b.z - a.z * b.y, a.y * b.y + a.z * b.z);
      }
    }
    // Once around, counter-clockwise as seen from behind.
    CHECK(std::abs(around - 2.0 * kPi) < kPi);
  }
}

TEST_CASE("How a body bends along its length has no steps at its sections", "[body]") {
  const Body body{{At(0, Round(40)), At(60, Super(90, 70, 2.5, 3)), At(150, Super(110, 80, 3, 2.2)),
                   At(300, Super(100, 90, 2.2, 2.5)), At(420, Round(60)), At(500, Round(30))},
                  false,
                  {},
                  {}};
  const auto part = BuildBody(body, kTolerance, "body");
  REQUIRE(part);
  for (const Patch& patch : part->patches) {
    const Surface& skin = patch.surface;
    REQUIRE(skin.v().degree() == 3);
    const std::vector<double> breaks = skin.v().Breaks();
    REQUIRE(breaks.size() == body.sections.size());
    // It does not bend where it ends; what rounding leaves is a share of the sums behind it.
    for (double end : {0.0, 1.0}) {
      CHECK(Length(skin.At(0.3, end).vv) <= 1e-9 * Length(skin.At(0.3, breaks[2]).vv));
    }
    for (std::size_t i = 1; i + 1 < breaks.size(); ++i) {
      const double step = 1e-6;
      const Vec3 before = skin.At(0.3, breaks[i] - step).vv,
                 after = skin.At(0.3, breaks[i] + step).vv;
      // It changes evenly on both sides, so over so short a way by as small a share of what it does
      // over a whole span.
      const Vec3 far = skin.At(0.3, breaks[i - 1]).vv - skin.At(0.3, breaks[i + 1]).vv;
      const double spans = std::min(breaks[i] - breaks[i - 1], breaks[i + 1] - breaks[i]);
      CHECK(Length(after - before) <= 10.0 * step / spans * (Length(far) + Length(before)));
    }
  }
}

TEST_CASE("A body does not swing out where its sections stand unevenly", "[body]") {
  const Part part = Built({{At(0, Round(20)), At(40, Round(60)), At(80, Round(120)),
                            At(120, Round(120)), At(900, Round(40))},
                           false,
                           {},
                           {}});
  for (const Patch& patch : part.patches) {
    for (double u : Places(patch.surface.u(), 4)) {
      for (double v : Places(patch.surface.v(), 16)) {
        const Vec3 at = patch.surface.At(u, v).place;
        CHECK(at.x >= -kTolerance);
        CHECK(at.x <= 900.0 + kTolerance);
        CHECK(std::hypot(at.y, at.z) >= 10.0 - kTolerance);  // Nor in, past its smallest section.
      }
    }
  }
}

TEST_CASE("A ball rounds the ends of a round body to a torus", "[body]") {
  const double ball = GENERATE(3.0, 10.0, 19.0);
  const Part part = Built({{At(0, Round(40)), At(100, Round(40))}, false, {{}, ball}, {{}, ball}});
  for (const char* id : {"body/front/0", "body/rear/0"}) {
    const Surface& edge = PatchOf(part, id).surface;
    for (double u : Places(edge.u(), 4)) {
      for (double v : Places(edge.v(), 4)) {
        const Vec3 at = edge.At(u, v).place;
        const double deep = std::min(at.x, 100.0 - at.x);
        CHECK(std::abs(std::hypot(std::hypot(at.y, at.z) - 20.0 + ball, deep - ball) - ball) <=
              kTolerance);
      }
    }
  }
}

TEST_CASE("A ball rounds the edges of a box, which meet in a mitre", "[body]") {
  const double ball = 6.0;
  const Part part = Built({{At(0, Box(60, 40, 0)), At(150, Box(60, 40, 0))}, true, {{}, ball}, {}});
  double deepest = 0.0;
  for (int strip = 0; strip < 4; ++strip) {
    const Surface& edge = PatchOf(part, "body/front/" + std::to_string(strip)).surface;
    for (double u : Places(edge.u(), 4)) {
      for (double v : Places(edge.v(), 4)) {
        const Vec3 at = edge.At(u, v).place;
        const double side = std::hypot(std::abs(at.y) - 30.0 + ball, at.x - ball);
        const double top = std::hypot(std::abs(at.z) - 20.0 + ball, at.x - ball);
        CHECK(std::min(std::abs(side - ball), std::abs(top - ball)) <= kTolerance);
        deepest = std::max(deepest, at.x);
      }
    }
    // On the mitre both are as near.
    for (double v : Places(edge.v(), 4)) {
      const Vec3 at = edge.At(0.0, v).place;
      CHECK(std::abs((30.0 - std::abs(at.y)) - (20.0 - std::abs(at.z))) <= kTolerance);
    }
  }
  CHECK(std::abs(deepest - ball) <= kTolerance);
}

TEST_CASE("A ball larger than the corners of a box turns them sharp towards its end", "[body]") {
  const double corner = 5.0, ball = GENERATE(5.2, 10.0, 19.0);
  const Part part =
      Built({{At(0, Box(60, 40, corner)), At(150, Box(60, 40, corner))}, true, {{}, ball}, {}});
  double sharpest = INFINITY;
  for (int strip = 0; strip < 8; ++strip) {
    const Surface& edge = PatchOf(part, "body/front/" + std::to_string(strip)).surface;
    for (double u : Places(edge.u(), 4)) {
      for (double v : Places(edge.v(), 4)) {
        const Vec3 at = edge.At(u, v).place;
        const double side = 30.0 - std::abs(at.y), top = 20.0 - std::abs(at.z);
        // How far in the outline lies there whose corners are as much tighter as it is farther in.
        double in = 0.0, beyond = ball;
        for (double middle = 0.5 * ball; in < middle && middle < beyond;
             middle = 0.5 * (in + beyond)) {
          const double radius = corner * (1.0 - middle / ball), reach = middle + radius;
          const bool outside =
              std::hypot(std::max(reach - side, 0.0), std::max(reach - top, 0.0)) > radius;
          (outside ? beyond : in) = middle;
        }
        CHECK(std::abs(std::hypot(ball - in, ball - at.x) - ball) <= kTolerance);
      }
    }
    const double length = Length(edge.At(1.0, 0.0).place - edge.At(0.0, 0.0).place);
    sharpest = std::min(sharpest, length);
  }
  CHECK(sharpest <= Rounding(8) * 60.0);  // The corners at the end.
}

TEST_CASE("A dome closes a skin at its tip without a sharp line", "[body]") {
  const double dome = GENERATE(0.6, 1.0, 1.4);
  // Seen from a tip that is off its middle, a hollow outline runs along the way to it somewhere.
  const double off_middle = GENERATE(0.0, -10.0, 10.0);
  const Profile outline =
      GENERATE(Round(1), Box(1, 1, 0.2), Super(1, 1, 0.9, 2), Super(1, 1, 0.4, 0.4));
  const auto large = [&](double size) {
    Profile sized = outline;
    for (auto& [name, value] : sized.sizes) {
      if (name != "top_n" && name != "bottom_n") value *= size;
    }
    return sized;
  };
  const Part part = Built({{At(0, Point(), off_middle), At(60, large(50)), At(200, large(60)),
                            At(300, Point(), off_middle)},
                           false,
                           {dome, 0.0},
                           {}});
  CHECK(part.ends[0] == End::kPoint);
  CHECK(part.ends[1] == End::kPoint);
  const auto strip = static_cast<std::size_t>(GENERATE(0, 1, 2, 3));
  if (strip * 3 >= part.patches.size()) return;
  const Surface &front = PatchOf(part, "body/front/" + std::to_string(strip)).surface,
                &skin = PatchOf(part, "body/skin/" + std::to_string(strip)).surface;
  for (double u : Places(front.u(), 4)) {
    CHECK(Length(front.At(u, 0.0).place - Vec3{0.0, 0.0, off_middle}) <= front.off().place);
    // Blunt at the tip.
    const SurfacePoint tip = front.At(u, 0.0);
    CHECK(std::abs(tip.v.x) <= front.off().v);
    const SurfacePoint before = front.At(u, 1.0), after = skin.At(u, 0.0);
    CHECK(Length(before.place - after.place) <= front.off().place + skin.off().place);
    const double off = Length(Cross(before.v, after.v)) / (Length(before.v) * Length(after.v));
    // A handle of the dome is off by a tolerance at most, over its length.
    CHECK(off <= 3.0 * 2.0 * kTolerance / Length(before.v) + skin.off().v / Length(after.v));
  }
  for (const SharedEdge& edge : part.edges) {
    const bool onwards = edge.between[1].find("/skin/") != std::string::npos;
    if (onwards && edge.between[0].find("/front/") != std::string::npos) CHECK_FALSE(edge.sharp);
  }
}

TEST_CASE("A section that caves in is drawn as its equation says", "[body]") {
  const double top = GENERATE(0.1, 0.5, 0.9, 0.99), bottom = GENERATE(0.5, 1.0, 2.0);
  // Among ovals, and where it faces the flats and corners of a box.
  const Profile other = GENERATE(Round(70), Box(80, 60, 12));
  const Profile hollow = Super(120, 100, top, bottom);
  const Part part = Built({{At(0, other), At(250, hollow), At(500, other)}, false, {}, {}});
  std::size_t strips = 0;
  for (const Station& station : part.skeleton.stations) {
    if (!station.position || station.position->x != 250.0) continue;
    for (const Patch& patch : part.patches) {
      if (patch.id.find("/skin/") == std::string::npos) continue;
      ++strips;
      for (double u : Places(patch.surface.u(), 4)) {
        const Vec3 place = patch.surface.At(u, station.v).place;
        const double y = std::abs(place.y), z = std::abs(place.z);
        // The outline goes by it within the tolerance if it does so on the way to the middle or
        // away from it: a place that much nearer to both axes lies inside, one farther outside.
        const auto near = [&](double n) {
          const auto inside = [&](double by) {
            return std::pow(std::max(y + by, 0.0) / 60.0, n) +
                       std::pow(std::max(z + by, 0.0) / 50.0, n) <=
                   1.0;
          };
          return inside(-kTolerance) && !inside(kTolerance);
        };
        const bool above = place.z > 0.0;
        CHECK((near(above ? top : bottom) || (z <= kTolerance && near(above ? bottom : top))));
      }
    }
  }
  CHECK(strips >= 4);
}

TEST_CASE("A ball rounds the ends of a body that caves in without leaving it", "[body]") {
  const double top = GENERATE(0.5, 0.7, 0.9, 0.99, 1.0), bottom = GENERATE(0.5, 0.99, 2.0);
  const double radius = GENERATE(3.0, 10.0, 40.0);
  const Profile end = Super(120, 100, top, bottom);
  const Part part = Built({{At(0, end), At(200, end), At(500, end)}, false, {{}, radius}, {}});
  for (const Patch& patch : part.patches) {
    for (double u : Places(patch.surface.u(), 2)) {
      for (double v : Places(patch.surface.v(), 2)) {
        const Vec3 place = patch.surface.At(u, v).place;
        CHECK(place.x >= -kTolerance);
        const double n = place.z > 0.0 ? top : bottom;
        const double y = std::max(std::abs(place.y) - 2.0 * kTolerance, 0.0) / 60.0,
                     z = std::max(std::abs(place.z) - 2.0 * kTolerance, 0.0) / 50.0;
        CHECK(std::pow(y, n) + std::pow(z, n) <= 1.0);
      }
    }
  }
}

TEST_CASE("The skin faces outwards and closes whichever way its sections are given", "[body]") {
  Body body{
      {At(0, Round(30)), At(60, Box(70, 50, 9)), At(200, Super(60, 60, 2, 3)), At(280, Point())},
      false,
      {{}, 4.0},
      {0.8, 0.0}};
  const Part part = Built(body);
  std::reverse(body.sections.begin(), body.sections.end());
  std::swap(body.front, body.rear);
  const Part turned = Built(body);
  CHECK(VolumeOf(part) > 0.0);
  REQUIRE(part.patches.size() == turned.patches.size());
  for (std::size_t i = 0; i < part.patches.size(); ++i) {
    CHECK(part.patches[i].id == turned.patches[i].id);
    CHECK(part.patches[i].surface.points().size() == turned.patches[i].surface.points().size());
  }
}

TEST_CASE("The flats of a box that narrows quickly do not cross", "[body]") {
  const Part part = Built({{At(0, Box(100, 100, 5)), At(40, Box(30, 30, 14.6)),
                            At(80, Box(100, 100, 5)), At(200, Box(90, 90, 40))},
                           false,
                           {},
                           {}});
  for (int strip = 0; strip < 8; strip += 2) {
    const Surface& flat = PatchOf(part, "body/skin/" + std::to_string(strip)).surface;
    const Vec3 way = flat.At(1.0, 0.0).place - flat.At(0.0, 0.0).place;
    for (double v : Places(flat.v(), 16)) {
      const Vec3 across = flat.At(1.0, v).place - flat.At(0.0, v).place;
      CHECK(Dot(across, way) >= -kTolerance * Length(way));
    }
  }
}

TEST_CASE("Bodies of any outlines build a surface that the contract holds", "[body]") {
  std::mt19937 random(7);
  const auto between = [&](double low, double high) {
    return std::uniform_real_distribution<double>(low, high)(random);
  };
  const auto any = [&](int kind) -> Profile {
    const double wide = between(10, 120), high = between(10, 120);
    const double radius = between(0.0, 0.5) * std::min(wide, high);
    switch (kind) {
      case 0:
        return Round(wide);
      case 1:
        return Box(wide, high, radius);
      case 2:
        return Super(wide, high, between(0.1, 8.0), between(0.1, 8.0));
      case 3:
        return {"ellipse", {{"width", wide}, {"height", high}}};
      case 4:
        return {"triangle",
                {{"base_width", wide}, {"height", high}, {"corner_radius", 0.2 * radius}}};
      default:
        return {"trapezoid",
                {{"top_width", wide},
                 {"bottom_width", 0.7 * wide},
                 {"height", high},
                 {"corner_radius", 0.4 * radius}}};
    }
  };
  for (int n = 0; n < 200; ++n) {
    const bool mixed = n % 2 == 0;
    const int count = 2 + n % 4, kind = n % 6;
    Body body;
    double x = 0.0;
    for (int i = 0; i < count; ++i) {
      body.sections.push_back({{x, between(-5, 5), between(-10, 10)},
                               {between(-5, 5), between(-15, 15), between(-15, 15)},
                               any(mixed ? static_cast<int>(between(0, 6)) : kind)});
      x += between(60, 300);
    }
    body.straight = n % 5 == 0;
    if (n % 3 == 0) body.front.rounding = between(0.5, 30);
    if (n % 7 == 0) body.rear.rounding = between(0.5, 30);
    if (count > 2 && n % 4 == 1) body.sections.back().profile = Point();
    if (count > 2 && n % 8 == 1) body.rear.dome = between(0.3, 1.5);
    INFO("body " << n);
    Built(body);
  }
}

TEST_CASE("A ball that does not fit between two sections is made smaller", "[body]") {
  // The body opens or turns so quickly behind its ends that the ball leaps along the skin.
  const auto triangle = [](double base, double height, double radius) -> Profile {
    return {"triangle_down", {{"base_width", base}, {"height", height}, {"corner_radius", radius}}};
  };
  const auto trapezoid = [](double top, double bottom, double height, double radius) -> Profile {
    return {"trapezoid",
            {{"top_width", top},
             {"bottom_width", bottom},
             {"height", height},
             {"corner_radius", radius}}};
  };
  const std::vector<BodySection> shapes[] = {
      {At(0, Super(57.6, 49.6, 2, 2)), At(12, trapezoid(98.7, 141, 113, 0), -20),
       At(212, Super(131, 86, 2, 2), -20), At(302, Super(140, 92, 2, 2), -20),
       At(314, trapezoid(28.28, 40.4, 30.4, 5), 10)},
      {At(0, Super(42.4, 54.4, 2, 2), 30), At(25, Box(147, 106, 5), 30),
       At(115, Super(139, 138, 4, 4), 10), At(140, Super(141, 110, 4, 4)),
       At(152, triangle(38.8, 41.2, 15))},
      {At(0, Super(56.8, 56, 2, 2)), At(25, Round(130), -20), At(37, Super(131, 85, 2.5, 2.5)),
       At(537, Super(153, 85, 2, 2), -20), At(577, Super(151, 75, 4, 4), 30),
       At(667, triangle(57.2, 38.8, 15))}};
  for (const auto& sections : shapes) Built({sections, false, {{}, 15.0}, {{}, 15.0}});
}

TEST_CASE("The rows of a body go through all of its patches and its sections", "[body]") {
  const Body body{
      {At(0, Round(40)), At(60, Box(70, 50, 9), 3), At(200, Super(60, 60, 2, 3)), At(280, Point())},
      false,
      {{}, 4.0},
      {0.8, 0.0}};
  const Part part = Built(body);
  const double tolerance = GENERATE(0.5, 0.05);
  const auto rows = RowsWithin(part, tolerance);
  REQUIRE(rows);
  const std::size_t across = rows->around.size(), along = rows->along.size();
  REQUIRE(rows->places.size() == across * along);
  CHECK(std::is_sorted(rows->around.begin(), rows->around.end()));
  CHECK(std::is_sorted(rows->along.begin(), rows->along.end()));
  CHECK(rows->around.back() == 8.0);
  CHECK(rows->along.back() == 4.0);  // The rounded front and what leads on, the skin, the dome.
  double inside = 0.0, area = 0.0;
  for (std::size_t j = 0; j < along; ++j) {
    const auto row = rows->places.begin() + static_cast<std::ptrdiff_t>(j * across);
    CHECK(row[0] == row[across - 1]);
    if (j + 1 == along) continue;
    for (std::size_t i = 0; i + 1 < across; ++i) {
      const Vec3 a = row[i], b = row[i + 1], c = row[across + i + 1], d = row[across + i];
      const Vec3 twice = Cross(b - a, c - a) + Cross(c - a, d - a);
      const Vec3 middle = 0.25 * (a + b + c + d);
      inside += 0.25 * (middle.y * twice.y + middle.z * twice.z);
      area += 0.5 * (Length(Cross(b - a, c - a)) + Length(Cross(c - a, d - a)));
    }
  }
  CHECK(std::abs(inside - VolumeOf(part)) <= tolerance * area);
  REQUIRE(rows->stations.size() == body.sections.size());
  for (std::size_t k = 1; k + 1 < body.sections.size(); ++k) {
    const Vec3 off = rows->places[rows->stations[k] * across] - body.sections[k].position;
    CHECK(LeastOff(body.sections[k].profile, off.y, off.z) <= kTolerance);
  }
  // Without the edge that joins two patches there are no rows.
  Part torn = part;
  torn.edges.erase(torn.edges.begin() + 1);
  CHECK_FALSE(RowsWithin(torn, tolerance));
}

TEST_CASE("A body that encloses nothing is refused", "[body]") {
  const auto refused = [](std::vector<BodySection> sections, double tolerance = kTolerance) {
    return !BuildBody({std::move(sections), false, {}, {}}, tolerance, "body");
  };
  CHECK(refused({}));
  CHECK(refused({At(0, Round(10))}));
  CHECK(refused({At(0, Point()), At(10, Point())}));
  CHECK(refused({At(0, Round(10)), At(10, Point()), At(20, Round(10))}));
  CHECK(refused({At(0, Round(10)), At(0, Round(20))}));
  CHECK(refused({At(0, Round(10)), At(10, Round(-1))}));
  CHECK(refused({At(0, Round(10)), At(10, Round(std::nan("")))}));
  CHECK(refused({At(0, Round(10)), At(10, {"cloud", {}})}));
  CHECK(refused({At(0, Round(10)), At(10, Round(10))}, 0.0));
}
