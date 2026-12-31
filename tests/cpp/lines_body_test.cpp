// Bodies drawn by their outlines, held against the shape that these define.
#include "setuav/airframe/lines_body.h"

#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>

#include "rounding.h"
#include "setuav/core/mesh.h"

using namespace setuav;
using namespace setuav::core;
using airframe::LinesBody;

namespace {

constexpr double kTolerance = 0.01;

Line Through(std::vector<LinePoint> points) {
  auto line = Line::Make(std::move(points));
  REQUIRE(line);
  return *std::move(line);
}

Line Roundness(std::vector<LinePoint> points) {
  auto line = airframe::RoundnessLine(std::move(points));
  REQUIRE(line);
  return *std::move(line);
}

Line Waist(std::vector<LinePoint> points) {
  auto line = airframe::WaistLine(std::move(points));
  REQUIRE(line);
  return *std::move(line);
}

// How far a place is from a quarter of a super-ellipse whose sides cave in. These get as thin as
// can be at its corners, so the first order does not do there: it is the nearest place, by thirds.
double OffHollow(double width, double height, double n, double y, double z) {
  const auto away = [&](double share) {
    return std::hypot(width * std::pow(share, 1.0 / n) - y,
                      height * std::pow(1.0 - share, 1.0 / n) - z);
  };
  constexpr int kSteps = 200;
  int nearest = 0;
  for (int i = 1; i <= kSteps; ++i) {
    if (away(1.0 * i / kSteps) < away(1.0 * nearest / kSteps)) nearest = i;
  }
  double low = std::max(nearest - 1.0, 0.0) / kSteps,
         high = std::min(nearest + 1.0, 200.0) / kSteps;
  for (int i = 0; i < 40; ++i) {
    const double third = (high - low) / 3.0;
    if (away(low + third) < away(high - third)) {
      high -= third;
    } else {
      low += third;
    }
  }
  return away(0.5 * (low + high));
}

// How far a place is from the outline of `body` where that is, to the first order.
double Off(const LinesBody& body, Vec3 at) {
  const double top = body.top.At(at.x), bottom = body.bottom.At(at.x);
  const double width = body.side.At(at.x), share = body.waist.At(at.x) / 100.0;
  const double up = at.z - bottom - share * (top - bottom);
  const double height = (up > 0.0 ? 1.0 - share : share) * (top - bottom);
  const Line& roundness = up > 0.0 ? body.top_roundness : body.bottom_roundness;
  const double y = std::abs(at.y) / width, z = std::abs(up) / height;
  const double most = std::max(y, z), n = airframe::ExponentOf(roundness.At(at.x));
  if (n < 1.0) return OffHollow(width, height, n, std::abs(at.y), std::abs(up));
  if (std::isinf(n)) {
    const double beside = std::max(std::abs(at.y) - width, 0.0);
    const double above = std::max(std::abs(up) - height, 0.0);
    const double inside = std::min(width - std::abs(at.y), height - std::abs(up));
    return beside > 0.0 || above > 0.0 ? std::hypot(beside, above) : inside;
  }
  const double size = most * std::pow(1.0 + std::pow(std::min(y, z) / most, n), 1.0 / n);
  const double by_y = std::pow(y / size, n - 1.0) / width;
  const double by_z = std::pow(z / size, n - 1.0) / height;
  return std::abs(size - 1.0) / std::hypot(by_y, by_z);
}

// The same to the outlines beside it too: near a round end a place is far from its own one, but not
// from the body.
double OffAround(const LinesBody& body, Vec3 at) {
  double least = Off(body, at);
  for (int step = -10; step <= 10 && !(least <= kTolerance); ++step) {
    const double aside = 0.1 * step * kTolerance;
    least = std::min(least, std::hypot(aside, Off(body, {at.x + aside, at.y, at.z})));
  }
  return least;
}

// The most that any place between the knots of a part is off.
double MostOff(const LinesBody& body, const Part& part) {
  double most = 0.0;
  for (const Patch& patch : part.patches) {
    const std::vector<double> u = patch.surface.u().Breaks(), v = patch.surface.v().Breaks();
    for (std::size_t j = 0; j + 1 < v.size(); ++j) {
      for (std::size_t i = 0; i + 1 < u.size(); ++i) {
        for (double a : {0.1, 0.4, 0.8}) {
          for (double b : {0.15, 0.6, 0.9}) {
            const Vec3 at =
                patch.surface.At(u[i] + a * (u[i + 1] - u[i]), v[j] + b * (v[j + 1] - v[j])).place;
            most = std::max(most, OffAround(body, at));
          }
        }
      }
    }
  }
  return most;
}

LinesBody Pod(double top, double bottom, bool round, double waist = 50.0) {
  return {Through({{0, round ? -8.0 : 20.0, true}, {200, 36.5}, {540, 14, false}}),
          Through({{0, round ? -8.0 : -30.0, true}, {200, -38.6}, {540, -6, false}}),
          Through({{0, round ? 0.0 : 25.0, true}, {150, 50}, {300, 55}, {540, 10, false}}),
          Waist({{0, 50, false}, {200, waist}, {540, 50, false}}),
          Roundness({{0, 67, false}, {200, top}, {540, 100, false}}),
          Roundness({{0, 58, false}, {200, bottom}, {540, 100, false}})};
}

}  // namespace

TEST_CASE("Roundness goes from a box over an ellipse to a diamond") {
  CHECK(airframe::ExponentOf(0.0) == std::numeric_limits<double>::infinity());
  CHECK(airframe::ExponentOf(0.0) > airframe::ExponentOf(1.0));
  // Three steps lead to the corner and three on from there. The logarithm between them, 0.35,
  // has less than three times the share of what the first ones round.
  CHECK(std::abs(airframe::ExponentOf(100.0) - 2.0) <= 2.0 * Rounding(12));
}

TEST_CASE("A body follows its lines as closely as asked") {
  for (bool round : {false, true}) {
    for (const auto& [top, bottom] :
         {std::pair(82.0, 56.0), {10.0, 1.0}, {0.0, 0.0}, {0.0, 100.0}, {170.0, 120.0}}) {
      CAPTURE(round);
      CAPTURE(top);
      CAPTURE(bottom);
      const LinesBody body = Pod(top, bottom, round);
      const auto part = airframe::BuildLinesBody(body, kTolerance, "pod");
      if (!part) FAIL(part.error().message);
      CHECK(MostOff(body, *part) <= kTolerance);
      CHECK(part->ends[0] == (round ? End::kPoint : End::kFlat));
      CHECK(part->ends[1] == End::kFlat);
      const auto rows = RowsWithin(*part, kTolerance);
      if (!rows) FAIL(rows.error().message);
      CHECK(rows->stations.size() == 3);
      CHECK(rows->places.size() == rows->around.size() * rows->along.size());
    }
  }
}

TEST_CASE("A body is the widest where it is told to be, and its sides cave in") {
  for (bool round : {false, true}) {
    for (const auto& [top, bottom, waist] : {std::array{82.0, 56.0, 25.0},
                                             {100.0, 100.0, 95.0},
                                             {0.0, 100.0, 5.0},
                                             {250.0, 100.0, 50.0},
                                             {250.0, 250.0, 50.0},
                                             {200.0, 0.0, 30.0},
                                             {170.8, 250.0, 70.0}}) {
      CAPTURE(round);
      CAPTURE(top);
      CAPTURE(bottom);
      CAPTURE(waist);
      const LinesBody body = Pod(top, bottom, round, waist);
      const auto part = airframe::BuildLinesBody(body, kTolerance, "pod");
      if (!part) FAIL(part.error().message);
      CHECK(MostOff(body, *part) <= kTolerance);
      Document document;
      document.kernel = "test";
      document.tolerance = kTolerance;
      document.parts = {*part};
      document.parts[0].component = "pod";
      document.parts[0].kind = "body";
      document.parts[0].matrix = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
      const auto trouble = Check(document);
      if (trouble) FAIL(trouble->message);
      const auto rows = RowsWithin(*part, kTolerance);
      if (!rows) FAIL(rows.error().message);
      CHECK(rows->stations.size() == 3);
    }
  }
}

TEST_CASE("Sides cave in only beside a section that does") {
  const auto most = [](double middle) {
    const Line line = Roundness({{0, 100, false}, {100, 165}, {160, middle}, {540, 20, false}});
    double most = 0.0;
    for (double x = 0.0; x <= 540.0; x += 1.0) most = std::max(most, line.At(x));
    return most;
  };
  CHECK(most(170.0) <= 170.0 + 1e-9);
  CHECK(most(200.0) > 199.0);
}

TEST_CASE("Only an edge along which the sides cave in is sharp") {
  const LinesBody lines = Pod(250.0, 100.0, false);
  const auto part = airframe::BuildLinesBody(lines, kTolerance, "pod");
  if (!part) FAIL(part.error().message);
  int sharp = 0;
  for (const SharedEdge& edge : part->edges) sharp += edge.sharp;
  CHECK(part->patches.size() ==
        9);           // It caves in between two bands that do not, in three strips each.
  CHECK(sharp == 9);  // And in those beside it these edges come to be so.
  const auto widest = airframe::BuildLinesBody(Pod(82.0, 56.0, false, 25.0), kTolerance, "pod");
  if (!widest) FAIL(widest.error().message);
  CHECK(widest->patches.size() == 2);
  for (const SharedEdge& edge : widest->edges) CHECK_FALSE(edge.sharp);
}

TEST_CASE("A body whose lines meet between its ends is refused") {
  LinesBody body = Pod(82.0, 56.0, true);
  body.top = Through({{0, -8}, {200, -40}, {540, 14, false}});
  const auto part = airframe::BuildLinesBody(body, kTolerance, "pod");
  REQUIRE(!part);
  CHECK(part.error().message.starts_with("The top line is not over the bottom line at "));
}

TEST_CASE("An arm that is given shapes the body, and a square one ends a patch smoothly") {
  LinesBody body = Pod(82.0, 56.0, true);
  body.top = Through({{0, -8},
                      {200, 36.5, true, std::nullopt, Arm{120, 15}},
                      {400, 60, true, Arm{0, -10}},
                      {540, 14, false}});
  const auto part = airframe::BuildLinesBody(body, kTolerance, "pod");
  if (!part) FAIL(part.error().message);
  CHECK(MostOff(body, *part) <= kTolerance);
  REQUIRE(part->patches.size() == 2);
  for (const SharedEdge& edge : part->edges) CHECK(!edge.sharp);
}
