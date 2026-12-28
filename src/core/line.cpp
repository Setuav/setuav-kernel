#include "setuav/core/line.h"

#include <algorithm>
#include <cmath>
#include <map>

namespace setuav::core {
namespace {

// How a piece without arms of its own runs: like any other, or square out of the first or into
// the last point of the line.
enum class Shape { kPlain, kOpening, kClosing };

// A cubic piece only rises, or only falls, if at both ends it is no steeper than this many times
// the straight line between them (Fritsch and Carlson, Monotone Piecewise Cubic Interpolation,
// SIAM Journal on Numerical Analysis 17, 1980).
constexpr double kSteepest = 3.0;

// The second derivative at an end of a piece: so much of the slope at its first point, so much of
// that at its last one, and a rest.
struct Bend {
  double first, last, rest;
};

// Finds the slopes of a line at its points.
class Slopes {
 public:
  explicit Slopes(const std::vector<LinePoint>& points) {
    const std::size_t pieces = points.size() - 1;
    for (std::size_t i = 0; i < pieces; ++i) {
      lengths_.push_back(points[i + 1].x - points[i].x);
      ways_.push_back((points[i + 1].value - points[i].value) / lengths_[i]);
    }
    shapes_.assign(pieces, Shape::kPlain);
    // An arm that is square too only says how full the round end is.
    const auto square = [](const std::optional<Arm>& arm) { return !arm || arm->x == 0.0; };
    const bool square_start = points.front().smooth && square(points.front().after);
    const bool square_end = points.back().smooth && square(points.back().before);
    // One piece cannot be square to both its points.
    if (square_start && !(pieces == 1 && square_end)) shapes_.front() = Shape::kOpening;
    if (square_end && !(pieces == 1 && square_start)) shapes_.back() = Shape::kClosing;
  }

  Shape shape(std::size_t piece) const { return shapes_[piece]; }

  // The slopes from point `first` to `last` of a smooth stretch between them, with those that are
  // given at these two.
  std::vector<double> Between(std::size_t first, std::size_t last, std::optional<double> at_first,
                              std::optional<double> at_last) const {
    std::map<std::size_t, double> held;
    if (at_first) held[first] = *at_first;
    if (at_last) held[last] = *at_last;
    while (true) {
      std::vector<double> slopes = Solved(first, last, held);
      double past = 0.0;  // A point that is held never is over again, so this ends.
      std::optional<std::pair<std::size_t, double>> worst;
      for (std::size_t point = first + 1; point < last; ++point) {
        const auto [low, high] = RangeAt(point);
        const double slope = slopes[point - first];
        const double allowed = std::clamp(slope, low, high);
        const double over = std::abs(slope - allowed) * (lengths_[point - 1] + lengths_[point]);
        if (over > past) {
          past = over;
          worst = {point, allowed};
        }
      }
      if (!worst) return slopes;
      held[worst->first] = worst->second;
    }
  }

 private:
  // The slopes that a point between two pieces may have.
  std::pair<double, double> RangeAt(std::size_t point) const {
    const double before = ways_[point - 1], after = ways_[point];
    // Over a high or a low the line bends one way, so its slope there is between those of the
    // straight lines to both sides. It is no steeper than the flatter one: next to a level piece
    // it is level too, and that one stays straight.
    if (before * after <= 0.0) {
      const double most = std::min(std::abs(before), std::abs(after));
      return {-most, most};
    }
    // A square piece sets out steeper than the straight line, so it has to end no steeper than
    // that. The steeper it ended, the sharper its round end would get.
    const auto steepest = [&](std::size_t piece) {
      const double way = std::abs(ways_[piece]);
      return shapes_[piece] == Shape::kPlain ? kSteepest * way : way;
    };
    const double most = std::min(steepest(point - 1), steepest(point));
    return before > 0.0 ? std::pair(0.0, most) : std::pair(-most, 0.0);
  }

  // The slopes that leave no jump in the second derivative at the points from `first` to `last`,
  // and none of it at these two, but the `held` ones. The rows have three terms at most, the
  // middle one the largest.
  std::vector<double> Solved(std::size_t first, std::size_t last,
                             const std::map<std::size_t, double>& held) const {
    const std::size_t count = last - first + 1;
    std::vector<double> below(count, 0.0), middle(count, 0.0), above(count, 0.0), rest(count, 0.0);
    for (std::size_t row = 0; row < count; ++row) {
      const std::size_t point = first + row;
      if (const auto slope = held.find(point); slope != held.end()) {
        middle[row] = 1.0;
        rest[row] = slope->second;
        continue;
      }
      if (row > 0 && shapes_[point - 1] != Shape::kClosing) {
        const Bend before = AtEnd(point - 1);
        below[row] += before.first;
        middle[row] += before.last;
        rest[row] -= before.rest;
      }
      if (row + 1 < count && shapes_[point] != Shape::kOpening) {
        const Bend after = AtStart(point);
        middle[row] -= after.first;
        above[row] -= after.last;
        rest[row] += after.rest;
      }
      if (middle[row] == 0.0) middle[row] = 1.0;  // Square to the length: no slope to find.
    }
    for (std::size_t row = 1; row < count; ++row) {
      const double share = below[row] / middle[row - 1];
      middle[row] -= share * above[row - 1];
      rest[row] -= share * rest[row - 1];
    }
    for (std::size_t row = count; row-- > 0;) {
      const double next = row + 1 < count ? above[row] * rest[row + 1] : 0.0;
      rest[row] = (rest[row] - next) / middle[row];
    }
    return rest;
  }

  Bend AtStart(std::size_t piece) const {
    const double length = lengths_[piece], way = ways_[piece];
    if (shapes_[piece] == Shape::kClosing) return {-1.0 / length, 0.0, 0.75 * way / length};
    return {-4.0 / length, -2.0 / length, 6.0 * way / length};
  }

  Bend AtEnd(std::size_t piece) const {
    const double length = lengths_[piece], way = ways_[piece];
    if (shapes_[piece] == Shape::kOpening) return {0.0, 1.0 / length, -0.75 * way / length};
    return {2.0 / length, 4.0 / length, -6.0 * way / length};
  }

  std::vector<double> lengths_, ways_;
  std::vector<Shape> shapes_;
};

// The direction of `arm`; none for one that is square to the length or has no length.
std::optional<double> SlopeOf(const std::optional<Arm>& arm) {
  if (!arm || arm->x == 0.0) return std::nullopt;
  return arm->value / arm->x;
}

// The arm that goes on from `arm` on the other side of a smooth point, `reach` along the length.
Arm GoingOn(const Arm& arm, double reach) {
  if (arm.x == 0.0) return {0.0, -arm.value};
  return {reach, reach * arm.value / arm.x};
}

std::optional<Error> Check(const std::vector<LinePoint>& points) {
  if (points.size() < 2) return Error{"A line has two points at least"};
  for (std::size_t i = 0; i < points.size(); ++i) {
    const LinePoint& point = points[i];
    const std::string name = "Point " + std::to_string(i + 1);
    if (!std::isfinite(point.x) || !std::isfinite(point.value)) return Error{name + " is no place"};
    if (i > 0 && !(points[i - 1].x < point.x)) {
      return Error{name + " is not behind the one before it"};
    }
    if ((i == 0 && point.before) || (i + 1 == points.size() && point.after)) {
      return Error{name + " has an arm where the line ends"};
    }
    // Not so written as to let through what is no number.
    if (point.before && !(point.before->x <= 0.0 && point.before->x >= points[i - 1].x - point.x &&
                          std::isfinite(point.before->value))) {
      return Error{name + " has an arm that does not end between it and the one before"};
    }
    for (const std::optional<Arm>& arm : {point.before, point.after}) {
      if (arm && *arm == Arm{}) return Error{name + " has an arm without a length"};
    }
    if (point.after && !(point.after->x >= 0.0 && point.after->x <= points[i + 1].x - point.x &&
                         std::isfinite(point.after->value))) {
      return Error{name + " has an arm that does not end between it and the next one"};
    }
  }
  return std::nullopt;
}

}  // namespace

Result<Line> Line::Make(std::vector<LinePoint> points) {
  if (auto error = Check(points)) return *error;
  const Slopes slopes(points);
  const std::size_t last = points.size() - 1;
  // An arm that is given ends a stretch like a corner does: the line there is as the arm says.
  const auto ends_stretch = [&](std::size_t i) {
    return i == last || !points[i].smooth || points[i].before || points[i].after;
  };
  // The slope a stretch has to have at a point on the side of `own`.
  const auto given = [&](std::size_t i, const std::optional<Arm>& own,
                         const std::optional<Arm>& other) {
    return own ? SlopeOf(own) : points[i].smooth ? SlopeOf(other) : std::nullopt;
  };
  std::vector<Piece> pieces;
  for (std::size_t first = 0; first < last;) {
    std::size_t end = first + 1;
    while (!ends_stretch(end)) ++end;
    const std::vector<double> found =
        slopes.Between(first, end, given(first, points[first].after, points[first].before),
                       given(end, points[end].before, points[end].after));
    for (std::size_t i = first; i < end; ++i) {
      const LinePoint &a = points[i], &b = points[i + 1];
      const double length = b.x - a.x, rise = b.value - a.value, third = length / 3.0;
      const double start = found[i - first] * length, stop = found[i + 1 - first] * length;
      Piece piece;
      switch (slopes.shape(i)) {
        case Shape::kPlain:
          piece = {{third, start / 3.0}, {-third, -stop / 3.0}};
          break;
        case Shape::kOpening:
          piece = {{0.0, (1.5 * rise - stop) / 3.0}, {-2.0 * third, -2.0 * stop / 3.0}};
          break;
        case Shape::kClosing:
          piece = {{2.0 * third, 2.0 * start / 3.0}, {0.0, -(1.5 * rise - start) / 3.0}};
          break;
      }
      if (a.after) {
        piece.start = *a.after;
      } else if (a.smooth && a.before) {
        piece.start = GoingOn(*a.before, third);
      }
      if (b.before) {
        piece.end = *b.before;
      } else if (b.smooth && b.after) {
        piece.end = GoingOn(*b.after, -third);
      }
      pieces.push_back(piece);
    }
    first = end;
  }
  return Line(std::move(points), std::move(pieces));
}

std::optional<Arm> Line::Before(std::size_t point) const {
  if (point == 0 || point >= points_.size()) return std::nullopt;
  return pieces_[point - 1].end;
}

std::optional<Arm> Line::After(std::size_t point) const {
  if (point >= pieces_.size()) return std::nullopt;
  return pieces_[point].start;
}

namespace {

// A cubic from 0 on with the control points `one`, `two` and `three`, or its derivatives. From its
// start on, so that nothing gets lost near it.
double CubicAt(double one, double two, double three, double t) {
  const double s = 1.0 - t;
  return t * (3.0 * s * s * one + t * (3.0 * s * two + t * three));
}
double CubicWay(double one, double two, double three, double t) {
  const double s = 1.0 - t;
  return 3.0 * (s * s * one + 2.0 * s * t * (two - one) + t * t * (three - two));
}
double CubicBend(double one, double two, double three, double t) {
  return 6.0 * ((1.0 - t) * (two - 2.0 * one) + t * (three - 2.0 * two + one));
}

}  // namespace

double Line::Within(std::size_t piece, double x) const {
  const double length = points_[piece + 1].x - points_[piece].x, want = x - points_[piece].x;
  if (!(want > 0.0)) return 0.0;
  if (want >= length) return 1.0;
  const double one = pieces_[piece].start.x, two = length + pieces_[piece].end.x;
  // Newton's steps, and half of what is left where one leads out of it, until no number is left
  // between.
  double low = 0.0, high = 1.0, t = want / length;
  while (true) {
    const double off = CubicAt(one, two, length, t) - want;
    if (off == 0.0) break;
    (off < 0.0 ? low : high) = t;
    double better = t - off / CubicWay(one, two, length, t);
    if (better == t) break;
    if (!(better > low && better < high)) better = 0.5 * (low + high);
    if (better == low || better == high) break;
    t = better;
  }
  return t;
}

double Line::At(double x) const { return At(Pace{x}, false).value; }

Passing Line::At(const Pace& pace, bool before) const {
  if (pace.x < points_.front().x) return {points_.front().value, 0.0};
  if (pace.x > points_.back().x) return {points_.back().value, 0.0};
  const auto next = std::upper_bound(points_.begin(), points_.end(), pace.x,
                                     [](double x, const LinePoint& p) { return x < p.x; });
  std::size_t i = std::min<std::size_t>(next - points_.begin(), points_.size() - 1) - 1;
  if (before && i > 0 && pace.x == points_[i].x) --i;
  const LinePoint &a = points_[i], &b = points_[i + 1];
  const Piece& piece = pieces_[i];
  const double t = Within(i, pace.x);
  const double length = b.x - a.x, rise = b.value - a.value;
  const double one = piece.start.x, two = length + piece.end.x;
  const double up = piece.start.value, over = rise + piece.end.value;
  const double value = t == 1.0 ? b.value : a.value + CubicAt(up, over, rise, t);
  const double way = CubicWay(one, two, length, t), climbs = CubicWay(up, over, rise, t);
  // Where both stand still, the one runs with the root of the other.
  if (way == 0.0 && pace.first == 0.0) {
    return {value, climbs * std::sqrt(pace.second / CubicBend(one, two, length, t))};
  }
  return {value, pace.first == 0.0 ? 0.0 : climbs / way * pace.first};
}

bool Line::Square(std::size_t point) const {
  const auto before = Before(point), after = After(point);
  return (before && before->x == 0.0) || (after && after->x == 0.0);
}

Curve Line::AsCurve() const {
  std::vector<double> knots(1, points_.front().x);
  std::vector<Vec3> places{{points_.front().x, points_.front().value, 0.0}};
  for (std::size_t i = 0; i < points_.size(); ++i) knots.insert(knots.end(), 3, points_[i].x);
  knots.push_back(points_.back().x);
  for (std::size_t i = 0; i < pieces_.size(); ++i) {
    const LinePoint &a = points_[i], &b = points_[i + 1];
    places.push_back({a.x + pieces_[i].start.x, a.value + pieces_[i].start.value, 0.0});
    places.push_back({b.x + pieces_[i].end.x, b.value + pieces_[i].end.value, 0.0});
    places.push_back({b.x, b.value, 0.0});
  }
  // Points that `Make` let through always give a curve.
  return *Curve::Make(*Basis::Make(3, std::move(knots)), std::move(places));
}

}  // namespace setuav::core
