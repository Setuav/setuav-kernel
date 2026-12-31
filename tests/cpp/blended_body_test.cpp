// A body that a wing widens into, held against its own definition and against its wing.
#include "setuav/airframe/blended_body.h"

#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "setuav/airframe/wing.h"
#include "shapes.h"

using namespace setuav;
using namespace setuav::core;
using airframe::BlendedBody;

namespace {

constexpr double kTolerance = 0.01;

Line Through(std::vector<LinePoint> points) {
  auto line = Line::Make(std::move(points));
  REQUIRE(line);
  return *std::move(line);
}

Part Wing() {
  const auto root = airframe::Airfoil::Naca("2415"), tip = airframe::Airfoil::Naca("0012");
  REQUIRE((root && tip));
  const airframe::Wing wing{{{{100, 0, 5}, {4, 3, 0}, 320, *root},
                             {{160, 300, 20}, {4, 1, 0}, 220, *root, true},
                             {{260, 800, 50}, {4, -2, 0}, 120, *tip}},
                            0.25,
                            std::nullopt};
  auto part = airframe::BuildWing(wing, kTolerance, "wing");
  if (!part) FAIL(part.error().message);
  return *std::move(part);
}

// A body from 0 to 500 mm, 250 mm out to each side.
BlendedBody Body(const Part& wing, bool round_tail, bool cut_nose, bool corner) {
  auto edge = airframe::EdgeOf(wing, 250.0);
  if (!edge) FAIL(edge.error().message);
  const Vec3 nose = edge->section.At(0.0).place, on = edge->way.At(0.0).place;
  const auto ends = [&](const Curve& of) { return 0.5 * (of.At(-1.0).place + of.At(1.0).place); };
  const Vec3 tail = ends(edge->section), off = ends(edge->way);
  // Where the section leans the edges are not quite 250 mm out, but go as far on.
  const Arm in{-80, -80 * on.x / on.y * nose.y / 250}, level{80, 0};
  const Arm out{-80, -80 * off.x / off.y * tail.y / 250};
  return {
      Through({{0, cut_nose ? 12.0 : 2.0, !cut_nose}, {180, 60, !corner}, {500, 4, round_tail}}),
      Through({{0, cut_nose ? -9.0 : 2.0, !cut_nose}, {150, -45}, {500, 4, round_tail}}),
      Through({{0, 0, false, std::nullopt, level}, {120, 40}, {250, nose.x, false, in}}),
      Through({{0, 500, false, std::nullopt, level}, {250, tail.x, false, out}}),
      60.0,
      40.0,
      *std::move(edge)};
}

const Surface& Named(const Part& part, const std::string& id) {
  const auto found = std::find_if(part.patches.begin(), part.patches.end(),
                                  [&](const Patch& patch) { return patch.id == id; });
  REQUIRE(found != part.patches.end());
  return found->surface;
}

}  // namespace

TEST_CASE("A blended body is as near to its shape as asked and ends as its wing begins") {
  const Part wing = Wing();
  for (int kind = 0; kind < 8; ++kind) {
    const bool round = kind & 1, cut = kind & 2, corner = kind & 4;
    CAPTURE(round, cut, corner);
    const BlendedBody body = Body(wing, round, cut, corner);
    const auto part = airframe::BuildBlendedBody(body, kTolerance, "body");
    if (!part) FAIL(part.error().message);
    CHECK(part->patches.size() == 3u + cut + corner);
    double most = 0.0, apart = 0.0;
    for (const Patch& patch : part->patches) {
      const Surface& skin = patch.surface;
      if (patch.id == "body/trailing" || patch.id == "body/leading") continue;
      const std::vector<double> u = skin.u().Breaks(), v = skin.v().Breaks();
      for (std::size_t j = 0; j + 1 < v.size(); ++j) {
        if (v[j] < 0.0) continue;
        for (std::size_t i = 0; i + 1 < u.size(); ++i) {
          for (double part_of : {0.15, 0.6}) {
            const double s = u[i] + part_of * (u[i + 1] - u[i]);
            const double out = v[j] + part_of * (v[j + 1] - v[j]);
            const auto exact = airframe::PlacesOn(body, std::array{s}, std::array{out});
            REQUIRE(exact);
            most = std::max(most, Length(skin.At(s, out).place - exact->front()));
            const Vec3 here = skin.At(s, out).place, other = skin.At(s, -out).place;
            apart = std::max(
                apart, Length(other - Vec3{here.x, -here.y, here.z}) - 2.0 * skin.off().place);
          }
        }
      }
      // It goes on into the wing's own surface: over the whole way out their directions would not
      // lead as far apart as is allowed. At a knot both follow the shape itself.
      const double at = u[u.size() / 2], its = round ? at * std::sqrt(2.0 - at * at) : at;
      const Surface& own = Named(wing, "wing/skin_0");
      CHECK(Length(skin.At(at, 250.0).place - own.At(its, 250.0).place) <=
            (round ? kTolerance : skin.off().place + own.off().place));
      if (!round) {  // Whose edge is the wing's only as near as asked, its ways around too.
        const Vec3 square = Cross(body.wing.section.At(at).first, body.wing.way.At(at).place);
        const Vec3 here = skin.Normal(at, 250.0);
        CHECK(250.0 * Length(Cross(here, square)) <= kTolerance * Length(square));
        CHECK(Dot(here, own.Normal(at, 250.0)) > 0.0);
      }
      CHECK(std::abs(skin.Normal(at, 0.0).y) <= shapes::NormalOff(skin, at, 0.0));
    }
    CHECK(most <= kTolerance);
    // What is asked for around the middle is there.
    const std::array lengths{0.0, 90.0, 180.0, 500.0};
    const auto around = airframe::AroundTo(body, lengths);
    REQUIRE(around);
    const auto middle = airframe::PlacesOn(body, *around, std::array{0.0});
    REQUIRE(middle);
    for (std::size_t i = 0; i < lengths.size(); ++i) {
      CHECK(std::abs((*middle)[i].x - lengths[i]) <= kTolerance);
      CHECK(std::abs((*middle)[i].z - body.top.At(lengths[i])) <= kTolerance);
    }
    CHECK(apart <= 0.0);
  }
}

TEST_CASE("A blended body with corners in its edges has a line across it there") {
  const Part wing = Wing();
  BlendedBody body = Body(wing, true, false, false);
  std::vector<LinePoint> points = body.front.points();
  points[0].after.reset();
  points[1].smooth = false;
  body.front = Through(points);
  const auto part = airframe::BuildBlendedBody(body, kTolerance, "body");
  if (!part) FAIL(part.error().message);
  CHECK(Named(*part, "body/skin_0/0").v().Breaks().back() == -120.0);
  CHECK(Named(*part, "body/skin_2/1").v().Breaks().back() == 120.0);
  CHECK(part->skeleton.stations.size() == 5);
  Document document{"test", kTolerance, {*part, wing}, {}, {}};
  for (Part& each : document.parts) {
    each.component = each.id;
    each.kind = "fuselage";
    each.matrix = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
  }
  const auto error = Check(document);
  if (error) FAIL(error->message);
}

TEST_CASE("A blended body whose lines or edges cross is refused") {
  const Part wing = Wing();
  BlendedBody body = Body(wing, true, false, false);
  body.top = Through({{0, 2}, {180, -80}, {500, 4}});
  auto part = airframe::BuildBlendedBody(body, kTolerance, "body");
  REQUIRE(!part);
  CHECK(part.error().message.starts_with("The top line is not over the bottom line at "));
  body = Body(wing, true, false, false);
  std::vector<LinePoint> points = body.front.points();
  points[1].value = 600.0;
  body.front = Through(points);
  part = airframe::BuildBlendedBody(body, kTolerance, "body");
  REQUIRE(!part);
  CHECK(part.error().message.starts_with("The edges of the body cross on its way to the wing"));
}
