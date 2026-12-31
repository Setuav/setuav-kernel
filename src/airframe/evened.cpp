#include "evened.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>

#include "../core/rounding.h"
#include "setuav/core/fit.h"

namespace setuav::airframe {
namespace {

using namespace core;

constexpr int kDegree = 3, kWide = kDegree + 1;
using Row = std::array<double, kWide>;

// The least squares of rows that each have some numbers side by side, one in a last column of all
// of them, and what they are to give. They come in the order of their first number and are turned
// into a triangle one by one (Lawson and Hanson, Solving Least Squares Problems, chapter 27).
class Triangle {
 public:
  explicit Triangle(int columns) : lines_(columns) {}

  void Take(int first, Row row, double last, double gives) {
    if (first < 0) {  // The first of its numbers belongs to a column that is left out.
      std::shift_left(row.begin(), row.end(), -first);
      std::fill(row.end() + first, row.end(), 0.0);
      first = 0;
    }
    const int count = static_cast<int>(lines_.size());
    for (int k = 0; k < kWide && first + k < count; ++k)
      lines_[first + k].square += row[k] * row[k];
    last_square_ += last * last;
    for (int i = first; i < count; ++i) {
      if (std::all_of(row.begin(), row.end(), [](double x) { return x == 0.0; })) break;
      if (row[0] != 0.0) Turn(lines_[i], row, last, gives);
      std::shift_left(row.begin(), row.end(), 1);
      row.back() = 0.0;
    }
    Row none{};
    none[0] = last;
    double nothing = 0.0;
    if (last != 0.0) Turn(corner_, none, nothing, gives);
    ++rows_;
  }

  // What each column counts, the last one behind the others; none where the rows do not tell.
  std::vector<double> Solved() const {
    const int count = static_cast<int>(lines_.size());
    const double rounds = Rounding(kWide * rows_);
    std::vector<double> x(count + 1, 0.0);
    if (std::abs(corner_.row[0]) > rounds * std::sqrt(last_square_)) {
      x[count] = corner_.gives / corner_.row[0];
    }
    for (int i = count - 1; i >= 0; --i) {
      if (!(std::abs(lines_[i].row[0]) > rounds * std::sqrt(lines_[i].square))) return {};
      double left = lines_[i].gives - lines_[i].last * x[count];
      for (int k = 1; k < kWide && i + k < count; ++k) left -= lines_[i].row[k] * x[i + k];
      x[i] = left / lines_[i].row[0];
    }
    return x;
  }

  // How much smaller that makes the sum of the squares.
  double Gain() const {
    double gain = corner_.gives * corner_.gives;
    for (const Line& line : lines_) gain += line.gives * line.gives;
    return gain;
  }

 private:
  struct Line {
    Row row{};
    double last = 0.0, gives = 0.0;
    double square = 0.0;  // Of the numbers that came in its column.
  };

  static void Turn(Line& line, Row& row, double& last, double& gives) {
    const double long_side = std::hypot(line.row[0], row[0]);
    const double cosine = line.row[0] / long_side, sine = row[0] / long_side;
    const auto turn = [&](double& up, double& down) {
      const double was = up;
      up = cosine * was + sine * down;
      down = cosine * down - sine * was;
    };
    for (int k = 0; k < kWide; ++k) turn(line.row[k], row[k]);
    turn(line.last, last);
    turn(line.gives, gives);
  }

  std::vector<Line> lines_;
  Line corner_;
  double last_square_ = 0.0;
  int rows_ = 0;
};

class Evening {
 public:
  Evening(Basis basis, std::vector<Spot> spots)
      : basis_(std::move(basis)), spots_(std::move(spots)) {
    for (std::size_t i = 1; i < spots_.size(); ++i) {
      // The third derivative is the same all over a span.
      const double from = spots_[i - 1].at, all = spots_[i].at - from;
      const BasisRow before = basis_.At(from + 0.25 * all, 2),
                     after = basis_.At(from + 0.75 * all, 2);
      Row row;
      for (int k = 0; k < kWide; ++k) {
        row[k] = std::sqrt(all) * (after.value[2][k] - before.value[2][k]) / (0.5 * all);
      }
      changes_.push_back({before.first, row});
    }
  }

  // An outline, and the points beside it: how far square to it, the way that goes, and how much of
  // a way along it counts too, where it bends around the point.
  struct State {
    std::vector<double> heights;  // Its control points.
    double front;
    std::vector<double> at, off = {}, back = {}, up = {}, slides = {};
    double most = 0.0, squares = 0.0, uneven = 0.0;
  };

  // The outline with `heights` from `front` on, its places near the points looked for from `at` on.
  State Look(std::vector<double> heights, double front, std::vector<double> at) const {
    State state{std::move(heights), front, std::move(at)};
    const std::size_t count = spots_.size();
    state.off.assign(count, 0.0);
    state.back.assign(count, 0.0);
    state.up.assign(count, 0.0);
    state.slides.assign(count, 0.0);
    for (std::size_t i = 1; i + 1 < count; ++i) {
      const Spot& spot = spots_[i];
      double& s = state.at[i];
      double x, z, x_way, z_way, z_bend, before = std::numeric_limits<double>::infinity();
      while (true) {
        const BasisRow row = basis_.At(s, 2);
        z = -spot.z;
        z_way = z_bend = 0.0;
        for (int k = 0; k < kWide; ++k) {
          z += row.value[0][k] * state.heights[row.first + k];
          z_way += row.value[1][k] * state.heights[row.first + k];
          z_bend += row.value[2][k] * state.heights[row.first + k];
        }
        x = front + (spot.end - front) * s * s - spot.x;
        x_way = 2.0 * (spot.end - front) * s;
        const double square = x_way * x_way + z_way * z_way;
        const double step = square > 0.0 ? (x * x_way + z * z_way) / square : 0.0;
        // A shorter one is lost in the numbers of a way that is 1 long.
        if (!(std::abs(step) < before) || std::abs(step) <= Rounding(1)) break;
        before = std::abs(step);
        s = std::clamp(s - step, -1.0, 1.0);
      }
      const double way = std::hypot(x_way, z_way);
      if (way > 0.0) {
        state.back[i] = -z_way / way;
        state.up[i] = x_way / way;
      }
      state.off[i] = state.back[i] * x + state.up[i] * z;
      const double turns = x * 2.0 * (spot.end - front) + z * z_bend;
      if (turns > 0.0) state.slides[i] = std::sqrt(turns / (way * way + turns));
      state.most = std::max(state.most, std::hypot(x, z));
      state.squares += x * x + z * z;
    }
    for (const auto& [first, row] : changes_) {
      double change = 0.0;
      for (int k = 0; k < kWide; ++k) change += row[k] * state.heights[first + k];
      state.uneven += change * change;
    }
    return state;
  }

  // The best outline where the squares of its third derivative count `share`, from `state` on:
  // steps as long as they gain more than is lost in rounding, and less of one where all of it leads
  // away. A step sees a distance as it is near the point, bend of the outline included (Wang,
  // Pottmann and Liu, Fitting B-spline curves to point clouds by curvature-based squared distance
  // minimization, 2006).
  State Settled(State state, double share) const {
    const auto cost = [&](const State& of) { return of.squares + share * of.uneven; };
    while (true) {
      Triangle triangle(basis_.size() - 2);
      std::size_t next = 1;
      for (const auto& [first, row] : changes_) {
        for (; next + 1 < spots_.size() && basis_.At(state.at[next]).first <= first; ++next) {
          TakeSpot(state, next, triangle);
        }
        Row own;
        double change = 0.0;
        for (int k = 0; k < kWide; ++k) {
          own[k] = std::sqrt(share) * row[k];
          change -= own[k] * state.heights[first + k];
        }
        triangle.Take(first - 1, own, 0.0, change);
      }
      for (; next + 1 < spots_.size(); ++next) TakeSpot(state, next, triangle);
      const std::vector<double> step = triangle.Solved();
      if (step.empty()) return state;
      const double gain = triangle.Gain();
      const double rounds = Rounding(kWide * static_cast<int>(spots_.size() + changes_.size()));
      std::optional<State> better;
      for (double part = 1.0; gain * part * (2.0 - part) > rounds * cost(state); part *= 0.5) {
        std::vector<double> heights = state.heights;
        for (std::size_t i = 1; i + 1 < heights.size(); ++i) heights[i] += part * step[i - 1];
        State there = Look(std::move(heights), state.front + part * step.back(), state.at);
        if (cost(there) < cost(state)) {
          better = std::move(there);
          break;
        }
      }
      if (!better) return state;
      state = *std::move(better);
    }
  }

  // The share at which both sorts of squares count alike.
  double Alike() const {
    double places = 0.0, changes = 0.0;
    for (const Spot& spot : spots_) {
      const BasisRow row = basis_.At(spot.at);
      for (int k = 0; k < kWide; ++k) places += row.value[0][k] * row.value[0][k];
    }
    for (const auto& change : changes_) {
      for (double x : change.second) changes += x * x;
    }
    return places / changes;
  }

 private:
  void TakeSpot(const State& state, std::size_t i, Triangle& triangle) const {
    const BasisRow row = basis_.At(state.at[i]);
    Row own;
    for (int k = 0; k < kWide; ++k) own[k] = state.up[i] * row.value[0][k];
    const double rest = 1.0 - state.at[i] * state.at[i];
    triangle.Take(row.first - 1, own, state.back[i] * rest, -state.off[i]);
    if (state.slides[i] == 0.0) return;
    for (int k = 0; k < kWide; ++k) own[k] = -state.slides[i] * state.back[i] * row.value[0][k];
    triangle.Take(row.first - 1, own, state.slides[i] * state.up[i] * rest, 0.0);
  }

  Basis basis_;
  std::vector<Spot> spots_;
  std::vector<std::pair<int, Row>> changes_;  // How the third derivative comes from the heights.
};

}  // namespace

Result<Curve> EvenedOutline(std::vector<Spot> spots, double allowed) {
  // The one through every point is where it starts from.
  std::vector<double> at;
  std::vector<Vec3> places;
  for (const Spot& spot : spots) {
    at.push_back(spot.at);
    places.push_back({0.0, spot.z, 0.0});
  }
  const int count = static_cast<int>(at.size());
  const auto through = Basis::Through(std::min(kDegree, count - 1), at);
  if (!through) return through.error();
  const auto plain = Interpolate(*through, at, places);
  if (!plain) return plain.error();
  std::vector<double> knots(kDegree, at.front());
  knots.insert(knots.end(), at.begin(), at.end());
  knots.insert(knots.end(), kDegree, at.back());
  const auto basis = Basis::Make(kDegree, std::move(knots));
  if (!basis) return basis.error();
  std::vector<Condition> conditions{{at.front(), 0}, {at.front(), 1}};
  for (int i = 1; i + 1 < count; ++i) conditions.push_back({at[i], 0});
  conditions.insert(conditions.end(), {{at.back(), 1}, {at.back(), 0}});
  places.insert(places.begin() + 1, plain->At(at.front()).first);
  places.insert(places.end() - 1, plain->At(at.back()).first);
  const auto start = Interpolate(*basis, conditions, places);
  if (!start) return start.error();
  std::vector<double> heights;
  for (const Vec3& point : start->points()) heights.push_back(point.y);

  const Evening evening(*basis, std::move(spots));
  Evening::State outline = evening.Look(std::move(heights), 0.0, std::move(at));
  const auto is_near = [&](const Evening::State& state) {
    return state.most <= allowed * (1.0 - state.front);
  };
  double share = evening.Alike();
  Evening::State next = evening.Settled(outline, share);
  while (!is_near(next) && share > 0.0) {
    share *= 0.5;
    next = evening.Settled(outline, share);
  }
  while (is_near(next) && std::isfinite(share)) {
    outline = std::move(next);
    share *= 2.0;
    next = evening.Settled(outline, share);
  }
  std::vector<Vec3> points;
  for (double height : outline.heights)
    points.push_back({0.0, height / (1.0 - outline.front), 0.0});
  return Curve::Make(*basis, std::move(points));
}

}  // namespace setuav::airframe
