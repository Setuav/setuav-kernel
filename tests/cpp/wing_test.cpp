// Lifting surfaces and their tips, held against the sections they are drawn through.
#include "setuav/airframe/wing.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>

#include "rounding.h"
#include "setuav/core/mesh.h"

using namespace setuav;
using namespace setuav::core;
using airframe::Airfoil;
using airframe::Wing;
using airframe::WingSection;

namespace {

constexpr double kTolerance = 0.01;
constexpr double kTurn = std::numbers::pi / 180.0;

Airfoil Naca(const char* code) {
  const auto airfoil = Airfoil::Naca(code);
  REQUIRE(airfoil);
  return *airfoil;
}

// Where a section has the place `s` of its airfoil: turned about x, then y, then z.
Vec3 PlaceOn(const WingSection& section, double pivot, double height, double s) {
  const double about = pivot * section.chord;
  Vec3 p{s * s * section.chord - about, 0.0, height * section.chord};
  const Vec3 turn = kTurn * section.rotation;
  p = {p.x, -std::sin(turn.x) * p.z, std::cos(turn.x) * p.z};
  p = {std::cos(turn.y) * p.x + std::sin(turn.y) * p.z, p.y,
       std::cos(turn.y) * p.z - std::sin(turn.y) * p.x};
  p = {std::cos(turn.z) * p.x - std::sin(turn.z) * p.y,
       std::sin(turn.z) * p.x + std::cos(turn.z) * p.y, p.z};
  return section.position + Vec3{about, 0.0, 0.0} + p;
}
Vec3 PlaceOn(const Wing& wing, std::size_t section, double s) {
  const WingSection& own = wing.sections[section];
  return PlaceOn(own, wing.pivot, own.airfoil.At(s).value, s);
}

Part Built(const Wing& wing) {
  auto built = airframe::BuildWing(wing, kTolerance, "wing");
  if (!built) FAIL(built.error().message);
  Part part = *std::move(built);
  part.component = "wing";
  part.kind = "lifting_surface";
  part.matrix = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
  return part;
}

Vec3 At(const Part& part, double u, double v) {
  for (const Patch& patch : part.patches) {
    const Surface& surface = patch.surface;
    if (surface.u().first() < 0.0 && v <= surface.v().last()) return surface.At(u, v).place;
  }
  FAIL("Beside the wing");
  return {};
}

void CheckContract(std::vector<Part> parts) {
  for (std::size_t i = 1; i < parts.size(); ++i) {
    parts[i].component = parts[i].id;
    parts[i].kind = "tip";
    parts[i].matrix = parts[0].matrix;
  }
  Document document{"test", kTolerance, std::move(parts), {}, {}};
  const auto error = Check(document);
  if (error) FAIL(error->message);
}

// The normals point out of a closed shape around `middle`.
void CheckOutward(const Part& part, double at) {
  for (const Patch& patch : part.patches) {
    const Surface& surface = patch.surface;
    const Basis &u = surface.u(), &v = surface.v();
    const double along = v.first() + at * (v.last() - v.first());
    const auto of = [&](double share) { return u.first() + share * (u.last() - u.first()); };
    const Vec3 middle =
        0.25 * (surface.At(of(0.1), along).place + surface.At(of(0.35), along).place +
                surface.At(of(0.65), along).place + surface.At(of(0.9), along).place);
    for (double share : {0.1, 0.9}) {
      const Vec3 out = surface.At(of(share), along).place - middle;
      if (patch.id.find("skin") != std::string::npos) {
        CHECK(Dot(surface.Normal(of(share), along), out) > 0.0);
      } else {
        CHECK(surface.Normal(of(share), along).x > 0.0);
      }
    }
  }
}

Wing Tapered(double side = 1.0) {
  return {{{{0, 0, 0}, {0, 2, 0}, 300, Naca("2412")},
           {{60, side * 700, 30}, {side * 5, -1, 0}, 150, Naca("0009")}},
          0.25,
          std::nullopt};
}

}  // namespace

TEST_CASE("A NACA airfoil has its thickness square to its mean line") {
  const double thickness = 0.12, camber = 0.04, place = 0.4;
  const Airfoil airfoil = Naca("4412");
  // The foremost point of the outline, which the chord begins at, and how long it is.
  const auto outline = [&](double x, double side) {
    const double part = x < place ? place : 1.0 - place;
    const double mean = camber - camber * std::pow((x - place) / part, 2);
    const double slope = -2.0 * camber * (x - place) / (part * part);
    const double half = 5.0 * thickness *
                        (0.2969 * std::sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x * x * x -
                         0.1015 * x * x * x * x);
    const double out = side * half / std::hypot(1.0, slope);
    return Vec3{x - out * slope, mean + out, 0.0};
  };
  double nose = 0.0;
  for (int i = 0; i <= 100000; ++i) nose = std::min(nose, outline(1e-8 * i, 1.0).x);
  const double length = std::min(outline(1.0, 1.0).x, outline(1.0, -1.0).x) - nose;
  for (double side : {-1.0, 1.0}) {
    for (double x : {0.001, 0.05, 0.3, 0.5, 0.7, 0.99}) {
      const Vec3 at = outline(x, side);
      const double s = side * std::sqrt((at.x - nose) / length);
      // The steps to the foremost point are 1e-8 of the chord.
      CHECK(std::abs(airfoil.At(s).value - at.y / length) <= 1e-8);
      const double step = 1e-5;  // Its square is what the difference leaves out.
      const double way = (airfoil.At(s + step).value - airfoil.At(s - step).value) / (2.0 * step);
      CHECK(std::abs(airfoil.At(s).along - way) <= 1e-7);
    }
  }
  // Report 460 gives the radius of the nose as 1.1019 t², in four digits after the point.
  const double way = Naca("0012").At(0.0).along;
  CHECK(std::abs(0.5 * way * way - 1.1019 * thickness * thickness) <= 0.5e-4 * thickness);
}

TEST_CASE("A NACA mean line of five digits has the lift of its code, and reflexed no moment") {
  // Thin airfoil theory: the lift where the flow runs straight onto the nose, and the moment
  // around the quarter of the chord. With a thickness of 1 % the middle is the mean line.
  const auto lift_and_moment = [](const char* code) {
    const Airfoil airfoil = Naca(code);
    const int steps = 4000;
    double lift = 0.0, moment = 0.0;
    for (int i = 0; i < steps; ++i) {
      const double angle = std::numbers::pi * (i + 0.5) / steps, s = std::sin(0.5 * angle);
      const double slope = (airfoil.At(s).along - airfoil.At(-s).along) / (4.0 * s);
      lift += 2.0 * slope * std::cos(angle) * std::numbers::pi / steps;
      moment += 0.5 * slope * (std::cos(2.0 * angle) - std::cos(angle)) * std::numbers::pi / steps;
    }
    return std::array{lift, moment};
  };
  // The tables of Reports 537 and 610 give three or four digits.
  const auto standard = lift_and_moment("23001"), doubled = lift_and_moment("43001");
  const auto reflexed = lift_and_moment("23101");
  CHECK(std::abs(standard[0] - 0.3) <= 0.005);
  CHECK(std::abs(doubled[0] - 0.6) <= 0.01);
  CHECK(std::abs(reflexed[0] - 0.3) <= 0.005);
  CHECK(std::abs(reflexed[1]) <= 0.002);
  CHECK(standard[1] < -0.01);
}

TEST_CASE("A NACA code that is none is refused") {
  for (const char* code : {"241", "24a2", "2012", "23312", "20112", "26012", "21112"}) {
    CHECK_FALSE(Airfoil::Naca(code));
  }
  CHECK(Airfoil::Naca("23112"));
}

TEST_CASE("An airfoil follows its points, from whichever side they start") {
  std::vector<std::array<double, 2>> points;
  const Airfoil naca = Naca("2412");
  for (int i = 20; i >= -20; --i) {
    const double s = i / 20.0;
    points.push_back({2.0 * s * s + 1.0, 2.0 * naca.At(s).value});
  }
  const auto one = Airfoil::Through(points);
  std::reverse(points.begin(), points.end());
  const auto other = Airfoil::Through(points);
  REQUIRE((one && other));
  CHECK(*one == *other);
  double off = 0.0;
  for (int i = -200; i <= 200; ++i) {
    off = std::max(off, std::abs(one->At(i / 200.0).value - naca.At(i / 200.0).value));
  }
  CHECK(off <= 1e-4);  // What 41 points tell of it.

  // The line that closes its trailing edge is none of its sides.
  points.insert(points.begin(), {3.0, 0.0});
  points.push_back({3.0, 0.0});
  const auto closed = Airfoil::Through(points);
  REQUIRE(closed);
  CHECK(std::abs(closed->At(0.9).value - one->At(0.9).value) <= Rounding(100));
  CHECK_FALSE(Airfoil::Through(std::vector<std::array<double, 2>>(5, {0.0, 0.0})));
}

TEST_CASE("An airfoil does not ripple with the last digit of its points") {
  const Airfoil naca = Naca("2412");
  std::vector<std::array<double, 2>> points;
  const auto rounded = [](double x) { return std::round(1e4 * x) / 1e4; };
  for (int i = 35; i >= -35; --i) {
    const double s = i / 35.0;
    points.push_back({rounded(s * s), rounded(naca.At(s).value)});
  }
  const auto airfoil = Airfoil::Through(points);
  REQUIRE(airfoil);

  // It bends most at one place of the nose, and less and less from there on.
  const auto bend = [&](double s) {
    const double step = 1e-3, way = airfoil->At(s).along;
    const double turn = (airfoil->At(s + step).along - airfoil->At(s - step).along) / (2.0 * step);
    return std::abs(2.0 * s * turn - 2.0 * way) / std::pow(std::hypot(2.0 * s, way), 3.0);
  };
  int turns = 0;
  for (int i = -200; i <= 200; ++i) {
    const double s = 1e-3 * i;
    turns += bend(s) > bend(s - 1e-3) && bend(s) >= bend(s + 1e-3);
  }
  CHECK(turns == 1);

  // It is no farther from any point than it may be.
  double most = 0.0;
  for (const auto& [x, z] : points) {
    double off = 1.0;
    for (int i = -20000; i <= 20000; ++i) {
      const double s = 5e-5 * i;
      off = std::min(off, std::hypot(s * s - x, airfoil->At(s).value - z));
    }
    most = std::max(most, off);
  }
  CHECK(most <=
        2.0 *
            setuav::airframe::kBeside);  // Its chord may begin that much before the foremost point.
}

TEST_CASE("The nose of an airfoil bends one way wherever its points lie") {
  const Airfoil naca = Naca("2412");
  for (double beside : {0.02, 0.25, 0.5, 0.98}) {
    std::vector<std::array<double, 2>> points;
    for (int i = 40; i >= -41; --i) {
      const double s = std::clamp((i + beside) / 40.0, -1.0, 1.0);
      // As the files have them, with five digits after the point.
      points.push_back({std::round(1e5 * s * s) / 1e5, std::round(1e5 * naca.At(s).value) / 1e5});
    }
    const auto airfoil = Airfoil::Through(points);
    REQUIRE(airfoil);
    const auto place = [&](int i) {
      const double s = 1e-3 * i;
      return Vec3{s * s, airfoil->At(s).value, 0.0};
    };
    bool one_way = true;
    for (int i = -100; i < 100; ++i) {
      const Vec3 before = place(i) - place(i - 1), after = place(i + 1) - place(i);
      one_way = one_way && Cross(before, after).z < 0.0;
    }
    CAPTURE(beside);
    CHECK(one_way);
  }
}

TEST_CASE("An airfoil is made thicker, more cambered and blunter") {
  const Airfoil plain = Naca("2412"), shaped = plain.Shaped(1.5, 0.5, 0.004);
  for (double s : {0.0, 0.3, 0.8, 1.0}) {
    const double up = plain.At(s).value, down = plain.At(-s).value;
    const double up_now = shaped.At(s).value, down_now = shaped.At(-s).value;
    CHECK(std::abs(up_now - down_now - 1.5 * (up - down) - 0.004 * s * s) <= Rounding(20));
    CHECK(std::abs(up_now + down_now - 0.5 * (up + down)) <= Rounding(20));
  }
}

TEST_CASE("Between two sections a wing is straight") {
  for (double side : {1.0, -1.0}) {
    const Wing wing = Tapered(side);
    const Part part = Built(wing);
    CHECK(part.patches.size() == 2);
    double off = 0.0;
    for (int i = -40; i <= 40; ++i) {
      const double u = i / 40.0;
      const Vec3 a = PlaceOn(wing, 0, side * u), b = PlaceOn(wing, 1, side * u);
      for (double way : {0.0, 0.37, 1.0}) {
        off = std::max(off, Length(At(part, u, 700.0 * way) - (a + way * (b - a))));
      }
    }
    CHECK(off <= kTolerance);
    CheckOutward(part, 0.5);
    CheckContract({part});
    CHECK(part.skeleton.stations.size() == 2);
  }
}

TEST_CASE("A corner is rounded over its reach, and a smooth section passed in a curve") {
  Wing wing = Tapered();
  wing.sections.insert(wing.sections.begin() + 1,
                       WingSection{{10, 300, 0}, {0, 1, 0}, 260, Naca("2412"), false, 20.0});
  const Part rounded = Built(wing);
  CHECK(rounded.patches.size() == 6);
  for (const SharedEdge& edge : rounded.edges) {
    CHECK(edge.sharp == (edge.between[0].ends_with("u1")));
  }
  // It leaves the straight way in its direction and passes the corner by a quarter of the leap.
  for (double u : {-0.7, 0.0, 0.4}) {
    const Vec3 a = PlaceOn(wing, 0, u), b = PlaceOn(wing, 1, u), c = PlaceOn(wing, 2, u);
    const Vec3 before = 1.0 / 300.0 * (b - a), after = 1.0 / 400.0 * (c - b);
    CHECK(Length(At(rounded, u, 280.0) - (b - 20.0 * before)) <= kTolerance);
    CHECK(Length(At(rounded, u, 300.0) - (b + 5.0 * (after - before))) <= kTolerance);
  }
  CheckContract({rounded});

  wing.sections[1].rounding = 0.0;
  const Part sharp = Built(wing);
  CHECK(sharp.patches.size() == 4);
  CHECK(std::count_if(sharp.edges.begin(), sharp.edges.end(),
                      [](const SharedEdge& edge) { return edge.sharp; }) == 6);

  wing.sections[1].smooth = true;
  for (const char* code : {"2412", "0009"}) {
    wing.sections[2].airfoil = Naca(code);
    const Part smooth = Built(wing);
    // Where the airfoil starts to change it has an edge.
    CHECK(smooth.patches.size() == (code[0] == '2' ? 2 : 4));
    CHECK(Length(At(smooth, 0.5, 300.0) - PlaceOn(wing, 1, 0.5)) <= kTolerance);
    CheckContract({smooth});
  }
}

TEST_CASE("Two rounded corners may meet in the middle of a section") {
  // 30 mm apart, then by lengths that `double` does not have: nothing but rounding is between them.
  for (double apart : {30.0, 0.3, 33.3}) {
    for (double rounding : {20.0, 0.5 * apart}) {
      Wing wing = Tapered();
      const WingSection corner{{10, 100.1, 0}, {0, 1, 0}, 260, Naca("2412"), false, rounding};
      WingSection next = corner;
      next.position = {30, 100.1 + apart, 15};
      wing.sections.insert(wing.sections.begin() + 1, {corner, next});
      const Part part = Built(wing);
      CHECK(part.patches.size() == 8);
      CheckContract({part});
      for (const Patch& patch : part.patches) {
        CHECK(patch.surface.v().first() < patch.surface.v().last());
      }
    }
  }
}

TEST_CASE("A wing begins further out as it is there") {
  Wing wing = Tapered();
  const Part whole = Built(wing);
  wing.begins = 120.0;
  const Part rest = Built(wing);
  CHECK(rest.patches[0].surface.v().first() == 120.0);
  CHECK(rest.skeleton.stations.size() == 1);
  for (double u : {-1.0, -0.2, 0.6}) {
    CHECK(Length(At(rest, u, 120.0) - At(whole, u, 120.0)) <= Rounding(100) * 700.0);
  }
}

TEST_CASE("A wing whose edges cross is refused") {
  Wing wing = Tapered();
  wing.sections.insert(wing.sections.begin() + 1,
                       WingSection{{0, 300, 0}, {}, 0.0, Naca("2412"), false, 0.0});
  CHECK_FALSE(airframe::BuildWing(wing, kTolerance, "wing"));
  wing.sections[1].chord = 200.0;
  wing.sections[1].position.y = 900.0;
  CHECK_FALSE(airframe::BuildWing(wing, kTolerance, "wing"));
}

TEST_CASE("A tip is carried on from the edge of its wing") {
  const Wing wing = Tapered();
  const Part part = Built(wing);
  const auto axis = [&](double x, double z) {
    const WingSection& last = wing.sections.back();
    const double h = z / last.chord, s = std::sqrt(x / last.chord);
    return PlaceOn(last, wing.pivot, h, s);
  };
  const Vec3 nose = axis(0, 0), chord = axis(150, 0) - nose, up = axis(0, 150) - nose;
  const Basis cubic = *Basis::Make(3, {0, 0, 0, 0, 1, 1, 1, 1});
  const Vec3 out{0, 60, 0}, back{90, 0, 0};
  const auto line = [&](Vec3 a, Vec3 b, Vec3 c, Vec3 d) {
    return *Curve::Make(cubic, {a, b, c, d});
  };
  const airframe::Guides guides{
      line(nose, nose + 0.5 * out, nose + out + 0.4 * back, nose + out + back),
      line(nose + chord, nose + chord + 0.5 * out, nose + chord + out, nose + chord + out),
      line(up, up, 0.8 * up, 0.4 * up)};
  const auto tip = airframe::BuildCarriedTip(part, guides, "tip");
  REQUIRE(tip);
  const Surface &skin = part.patches[0].surface, &on = tip->patches[0].surface;
  CHECK(on.u() == skin.u());
  for (int i = 0; i < on.u().size(); ++i) {
    CHECK(on.points()[on.Index(i, 0)] == skin.points()[skin.Index(i, skin.v().size() - 1)]);
  }
  CheckOutward(*tip, 0.5);
  CheckContract({part, *tip});
  // Where it ends its section is that of the wing between the guides.
  const Vec3 at = guides.leading.At(1.0).place, to = guides.trailing.At(1.0).place;
  const double s = 0.6, height = wing.sections.back().airfoil.At(s).value;
  const Vec3 want = at + (s * s) * (to - at) + height * guides.height.At(1.0).place;
  CHECK(Length(on.At(s, 1.0).place - want) <= kTolerance);

  airframe::Guides beside = guides;
  beside.leading = line(nose + 0.001 * out, nose, nose, nose);
  CHECK_FALSE(airframe::BuildCarriedTip(part, beside, "tip"));
}

TEST_CASE("A root is carried from where it closes to the edge of its wing") {
  const Wing wing = Tapered();
  const Part part = Built(wing);
  const auto axis = [&](double x, double z) {
    const WingSection& first = wing.sections.front();
    const double chord = first.chord;
    return PlaceOn(first, wing.pivot, z / chord, std::sqrt(x / chord));
  };
  const double size = wing.sections.front().chord;
  const Vec3 nose = axis(0, 0), chord = axis(size, 0) - nose, up = axis(0, size) - nose;
  const Vec3 in{0, -40, 0}, ahead{-20, 0, 0};
  const auto line = [](double from, double to, Vec3 a, Vec3 b) {
    return *Curve::Make(*Basis::Make(1, {from, from, to, to}), {a, b});
  };
  const std::vector<airframe::Guides> guides{
      {line(0, 1, nose + 2.0 * in + ahead, nose + in + ahead),
       line(0, 1, nose + chord + 2.0 * in, nose + chord + in), line(0, 1, up, up)},
      {line(1, 2, nose + in + ahead, nose), line(1, 2, nose + chord + in, nose + chord),
       line(1, 2, up, up)}};
  const auto root = airframe::BuildCarriedRoot(part, guides, "root");
  if (!root) FAIL(root.error().message);
  REQUIRE(root->patches.size() == part.patches.size() * 2);
  const Surface& skin = part.patches[0].surface;
  const auto last = std::find_if(root->patches.rbegin(), root->patches.rend(),
                                 [](const Patch& p) { return p.surface.u().first() < 0.0; });
  const Surface& on = last->surface;
  CHECK(on.u() == skin.u());
  for (int i = 0; i < on.u().size(); ++i) {
    CHECK(on.points()[on.Index(i, on.v().size() - 1)] == skin.points()[skin.Index(i, 0)]);
  }
  CheckOutward(*root, 0.5);
  CheckContract({part, *root});
  CHECK(root->skeleton.lines.front().second.At(1.0).place == nose + in + ahead);

  std::vector<airframe::Guides> apart = guides;
  apart[0].height = line(0, 1, up, 1.1 * up);
  CHECK_FALSE(airframe::BuildCarriedRoot(part, apart, "root"));
  CHECK_FALSE(airframe::BuildCarriedRoot(part, {}, "root"));
}

TEST_CASE("Tips and roots leave a wing without a corner where its airfoil changes") {
  Wing wing;
  wing.sections = {{{0, 100, 0}, {}, 250.0, Naca("4415")},
                   {{30, 500, 20}, {}, 150.0, Naca("0009")}};
  const Part part = Built(wing);
  const Surface& skin = part.patches[0].surface;
  // Guides that go on as the edges of the wing do, their heights as long as at its end.
  const auto guides = [&](std::size_t n, double from, double to) {
    const WingSection &a = wing.sections[0], &b = wing.sections[1];
    const auto line = [&](Vec3 first, Vec3 last) {
      const auto at = [&](double y) { return first + (y - 100.0) / 400.0 * (last - first); };
      const double third = (to - from) / 3.0;
      return *Curve::Make(*Basis::Make(3, {0, 0, 0, 0, 1, 1, 1, 1}),
                          {at(from), at(from + third), at(to - third), at(to)});
    };
    const Vec3 up{0, 0, wing.sections[n].chord};
    return airframe::Guides{
        line(a.position, b.position),
        line(a.position + Vec3{a.chord, 0, 0}, b.position + Vec3{b.chord, 0, 0}), line(up, up)};
  };
  const auto tip = airframe::BuildCarriedTip(part, guides(1, 500, 560), "tip");
  const auto root = airframe::BuildCarriedRoot(part, std::array{guides(0, 20, 100)}, "root");
  REQUIRE(tip);
  REQUIRE(root);
  for (int i = 1; i < 40; ++i) {
    const double u = -1.0 + i / 20.0;
    const auto apart = [](Vec3 a, Vec3 b) { return Length(Cross(a, b)); };
    // An open trailing edge stays as far open: there half of what it opens by along the wing is
    // left, 0.0105 of the thickness on each side.
    const double opens = 0.0105 * (0.15 * 250.0 - 0.09 * 150.0) / 400.0 * std::abs(u * u * u);
    CHECK(apart(tip->patches[0].surface.Normal(u, 0.0), skin.Normal(u, 500.0)) <=
          opens + kTolerance / 60.0);
    CHECK(apart(root->patches[0].surface.Normal(u, 1.0), skin.Normal(u, 100.0)) <=
          opens + kTolerance / 60.0);
  }
}

TEST_CASE("A cap closes the end of a wing over its edge") {
  for (double side : {1.0, -1.0}) {
    Wing wing = Tapered(side);
    wing.sections.back().rotation = {};
    const Part part = Built(wing);
    const WingSection& last = wing.sections.back();
    const Vec3 to_nose{4, side * 20, 0}, to_tail{-6, side * 20, 0};
    double most = 0.0;
    for (int i = 0; i <= 10000; ++i) most = std::max(most, last.airfoil.At(i / 10000.0).value);
    for (bool round : {true, false}) {
      const auto cap = airframe::BuildCap(part, {to_nose, to_tail, round}, kTolerance, "cap");
      if (!cap) FAIL(cap.error().message);
      CHECK(cap->patches.size() == (round ? 2 : 4));
      double off = 0.0;
      for (int i = 0; i <= 20; ++i) {
        const double s = i / 20.0, high = last.airfoil.At(s).value * last.chord;
        const Vec3 middle = last.position + Vec3{s * s * last.chord, 0.0, 0.0};
        const Vec3 way = high / (most * last.chord) * (to_nose + (s * s) * (to_tail - to_nose));
        for (double v : {0.0, 0.2, 0.5, 0.8, 1.0}) {
          const double turn = std::numbers::pi * v;
          const double outward = round ? std::sin(turn) : 1.0 - std::abs(2.0 * v - 1.0);
          const double up = side * (round ? std::cos(turn) : 1.0 - 2.0 * v);
          const Vec3 want = middle + outward * way + Vec3{0.0, 0.0, up * high};
          const Patch& patch = cap->patches[round || v <= 0.5 ? 0 : 2];
          off = std::max(off, Length(patch.surface.At(s, round ? v : 2.0 * v).place - want));
        }
      }
      CHECK(off <= 2.0 * kTolerance);  // It starts at the wing, which may be as far off.
      CheckOutward(*cap, 0.3);
      CheckContract({part, *cap});
    }
  }
}

TEST_CASE("The patches of a wing and its tips are cut into rows") {
  const Part part = Built(Tapered());
  const auto rows = RowsWithin(part, 0.05);
  REQUIRE(rows);
  CHECK(rows->stations.size() == 2);
}
