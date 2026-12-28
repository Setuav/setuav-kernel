#include "setuav/core/line.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <limits>
#include <random>

#include "shapes.h"

using namespace shapes;
using Catch::Matchers::WithinAbs;

namespace {

// How far a value of `line` may be off. Finding the place on a piece and the value there round no
// more than 10 times each, and none of the terms is larger than the values and the arms are. A
// place that is off by its rounding has the value beside it.
double Off(const Line& line, double x, double off_x = 0.0) {
  double largest = 0.0;
  const auto& points = line.points();
  for (std::size_t i = 0; i < points.size(); ++i) {
    largest = std::max(largest, std::abs(points[i].value));
    for (const auto& arm : {line.Before(i), line.After(i)}) {
      if (arm) largest = std::max(largest, std::abs(arm->value));
    }
  }
  off_x += Rounding(10) * std::max(std::abs(points.front().x), std::abs(points.back().x));
  // Four of them: the value of the point, that of the next one twice, and an arm.
  return Rounding(10) * 4.0 * largest + std::abs(line.At(x + off_x) - line.At(x - off_x));
}

double SlopeOf(std::optional<Arm> arm) { return arm->value / arm->x; }

}  // namespace

TEST_CASE("A line runs through its points and hardly past them") {
  std::mt19937 random(7);
  std::uniform_real_distribution<double> step(5.0, 200.0), value(-80.0, 80.0);
  for (int run = 0; run < 200; ++run) {
    std::vector<LinePoint> points;
    double x = 0.0;
    for (int i = 0; i < 2 + run % 7; ++i) {
      points.push_back(
          {.x = x += step(random), .value = value(random), .smooth = random() % 4 > 0});
    }
    const Line line = *Line::Make(points);
    for (std::size_t i = 0; i + 1 < points.size(); ++i) {
      const auto [low, high] = std::minmax(points[i].value, points[i + 1].value);
      CHECK(line.At(points[i].x) == points[i].value);
      for (int k = 0; k <= 20; ++k) {
        const double x = points[i].x + (points[i + 1].x - points[i].x) * k / 20.0;
        // The farthest it goes is from a square end over a high that it passes as steeply as it
        // may: (5 t - 3 t^3) / 2 at its highest, where t^2 = 5 / 9.
        const double past = (5.0 * std::sqrt(5.0) / 9.0 - 1.0) * (high - low) + Off(line, x);
        CHECK(line.At(x) >= low - past);
        CHECK(line.At(x) <= high + past);
      }
    }
    CHECK(line.At(points.front().x - 10.0) == points.front().value);
    CHECK(line.At(points.back().x + 10.0) == points.back().value);
  }
}

TEST_CASE("Within a rise a line only rises, and between points of one value it is straight") {
  const Line line =
      *Line::Make({{0, 0}, {10, 1}, {20, 60}, {200, 61}, {210, 90}, {300, 90}, {340, 95}});
  for (double x = 0.5; x < 340.0; x += 0.5) {
    CHECK(line.At(x) >= line.At(x - 0.5) - Off(line, x) - Off(line, x - 0.5));
  }
  CHECK(line.At(250.0) == 90.0);
}

TEST_CASE("A smooth end is square to the length, as an ellipse") {
  const Line line = *Line::Make({{0, 0}, {100, 40}, {300, 0}});
  CHECK(line.After(0)->x == 0.0);
  CHECK(line.After(0)->value > 0.0);
  CHECK(line.Before(2)->x == 0.0);
  // There the value is a sum of x^(1/2) and x^(3/2): over the root of x it is a straight line.
  const auto over_root = [&](double x) { return line.At(x) / std::sqrt(x); };
  CHECK_THAT(over_root(4.0) - 2.0 * over_root(8.0) + over_root(12.0),
             WithinAbs(0.0, Off(line, 4.0) + 2.0 * Off(line, 8.0) + Off(line, 12.0)));
  const Line one = *Line::Make({{0, 0}, {100, 40}});                // Cannot be so at both ends.
  CHECK_THAT(one.At(25.0), WithinAbs(10.0, 2.0 * Off(one, 25.0)));  // Twice, for its slopes.
}

TEST_CASE("A corner is one, and a smooth point is none") {
  const Line line =
      *Line::Make({{0, 0, false}, {100, 40, false}, {200, 45}, {300, 90, true}, {400, 100, false}});
  const double before = SlopeOf(line.Before(1)), after = SlopeOf(line.After(1));
  CHECK_THAT(before, WithinAbs(0.4, Rounding(10)));  // Straight, between two corners.
  CHECK(after < before);
  // An arm is made from the slope with three roundings.
  for (std::size_t i : {2, 3}) {
    const double slope = SlopeOf(line.After(i));
    CHECK_THAT(SlopeOf(line.Before(i)), WithinAbs(slope, 2.0 * Rounding(4) * std::abs(slope)));
  }
}

TEST_CASE("An arm that is given holds the line, and the other side goes on from it") {
  std::vector<LinePoint> points = {{0, 0, false}, {100, 40}, {200, 45}, {300, 0, false}};
  points[1].after = Arm{50.0, -10.0};
  const Line line = *Line::Make(points);
  CHECK(line.After(1) == Arm{50.0, -10.0});
  CHECK_THAT(SlopeOf(line.Before(1)), WithinAbs(-0.2, Rounding(4)));

  points[1].before = Arm{-20.0, -30.0};  // Both of them: a corner, if they are not in one line.
  const Line both = *Line::Make(points);
  CHECK(both.Before(1) == Arm{-20.0, -30.0});
  CHECK(both.After(1) == Arm{50.0, -10.0});
}

TEST_CASE("The arms a line finds are the line: given to it, they change nothing") {
  std::vector<LinePoint> points = {{0, 0}, {80, 40}, {170, 60, false}, {260, 20}, {400, 5}};
  const Line line = *Line::Make(points);
  for (std::size_t i = 0; i < points.size(); ++i) {
    points[i].before = line.Before(i);
    points[i].after = line.After(i);
  }
  const Line held = *Line::Make(points);
  for (int x = 0; x <= 400; ++x) CHECK(held.At(x) == line.At(x));
}

TEST_CASE("An arm square to the length turns the line that way") {
  std::vector<LinePoint> points = {{0, 0, false}, {100, 40}, {200, 45, false}};
  points[1].before = Arm{0.0, -20.0};
  const Line line = *Line::Make(points);
  CHECK(line.After(1) == Arm{0.0, 20.0});
  const Curve curve = line.AsCurve();
  CHECK(std::abs(curve.At(100.0).first.x) <= OffOf(curve).u);
  CHECK(curve.At(100.0).first.y > 0.0);
}

TEST_CASE("An arm at a round end that is square too keeps it round, and makes it fuller") {
  std::vector<LinePoint> points = {{0, 0}, {100, 40}, {200, 45, false}};
  const Line free = *Line::Make(points);
  points[0].after = Arm{0.0, 1.5 * free.After(0)->value};
  const Line fuller = *Line::Make(points);
  CHECK(fuller.Square(0));
  CHECK_FALSE(fuller.Square(1));
  CHECK(fuller.Before(1)->x == free.Before(1)->x);
  CHECK(fuller.At(10.0) > free.At(10.0));
}

TEST_CASE("A line passes with a parameter as its length runs") {
  const Line line = *Line::Make({{0, 0}, {100, 40, false}, {200, 45, false}});
  // Where the length stands still at the round end, x = t^2 there.
  const auto x = [](double t) { return Pace{t * t, 2.0 * t, 2.0}; };
  const double step = 1.0 / (1 << 20);
  for (double t : {0.0, 0.5, 5.0, 9.0}) {
    CAPTURE(t);
    const double ahead = line.At(x(t + step).x), here = line.At(x(t).x);
    // Half the second derivative, no more than 10 here, times the step; and what rounding leaves.
    CHECK_THAT(line.At(x(t), false).along,
               WithinAbs((ahead - here) / step, 10.0 * step + 2.0 * Off(line, t * t) / step));
  }
  CHECK(line.At(Pace{100.0}, true).along != line.At(Pace{100.0}, false).along);
  CHECK_FALSE(std::isfinite(line.At(Pace{0.0}, false).along));
}

TEST_CASE("A line never turns back, however far its arms reach") {
  std::mt19937 random(11);
  std::uniform_real_distribution<double> share(0.0, 1.0), value(-500.0, 500.0);
  for (int run = 0; run < 300; ++run) {
    std::vector<LinePoint> points = {{0, value(random)}, {100, value(random)}};
    points[0].after = Arm{100.0 * std::round(4.0 * share(random)) / 4.0, value(random)};
    points[1].before = Arm{-100.0 * std::round(4.0 * share(random)) / 4.0, value(random)};
    const Line line = *Line::Make(points);
    const Curve curve = line.AsCurve();
    const double off = OffOf(curve).place;
    double last = 0.0;
    for (int k = 0; k <= 50; ++k) {
      const Vec3 at = curve.At(2.0 * k).place;
      CHECK(at.x >= last - 2.0 * off);
      last = at.x;
      CHECK_THAT(line.At(at.x), WithinAbs(at.y, off + Off(line, at.x, off)));
    }
  }
}

TEST_CASE("Points that make no line are refused") {
  const double none = std::numeric_limits<double>::quiet_NaN();
  CHECK_FALSE(Line::Make({{0, 0}}));
  CHECK_FALSE(Line::Make({{0, 0}, {0, 1}}));
  CHECK_FALSE(Line::Make({{0, 0}, {1, none}}));
  CHECK_FALSE(Line::Make({{0, 0, true, Arm{-1, 0}}, {10, 0}}));
  CHECK_FALSE(Line::Make({{0, 0, true, {}, Arm{11, 0}}, {10, 0}}));
  CHECK_FALSE(Line::Make({{0, 0, true, {}, Arm{-1, 0}}, {10, 0}}));
  CHECK_FALSE(Line::Make({{0, 0, true, {}, Arm{none, 0}}, {10, 0}}));
  CHECK_FALSE(Line::Make({{0, 0, true, {}, Arm{1, none}}, {10, 0}}));
  CHECK_FALSE(Line::Make({{0, 0, true, {}, Arm{}}, {10, 0}}));
}
