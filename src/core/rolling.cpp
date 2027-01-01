#include "setuav/core/rolling.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <set>
#include <tuple>
#include <utility>

#include "setuav/core/fit.h"

namespace setuav::core {
namespace {

const Error kTooLarge{"The radius is too large there"};
const Error kOpen{"It runs over an open end"};
const Error kCorner{"It runs into a corner"};
const Error kTouching{"The hulls only touch there"};
const Error kNoRadius{"There is no such radius"};
const Error kTooSudden{"It gets smaller too suddenly"};

constexpr double kEndless = std::numeric_limits<double>::infinity();

Vec3 Unit(Vec3 a) { return (1.0 / Length(a)) * a; }

// How far a place is from the line between two others.
double AwayFrom(Vec3 from, Vec3 to, Vec3 place) {
  const Vec3 way = to - from;
  const double square = Dot(way, way);
  const double part = square > 0.0 ? std::clamp(Dot(place - from, way) / square, 0.0, 1.0) : 0.0;
  return Length(place - from - part * way);
}

// ---- What a ball touches

// A place of a hull that a ball touches: on a surface, by its `u` and `v`; or on a sharp edge, by
// how far along it is, and by the share of the turn from its surface to the one beyond that the
// ball has made.
struct Touch {
  std::size_t surface = 0;
  double at[2] = {};
  int side = -1;    // The edge of the surface, if it is one.
  Rim beyond = {};  // The same place on the surface beyond it.

  bool OnEdge() const { return side >= 0; }
  bool IsLike(const Touch& other) const { return surface == other.surface && side == other.side; }
};

// The place and the way out of the hull there, by both numbers of the touch.
using Contact = FacePoint;

// How a hull turns at an edge: from the normal of the one surface towards the way that leaves it.
struct Turn {
  Vec3 from, to, from_by, to_by;
  double angle, angle_by;  // Above 0 where the edge stands out.
};

Turn TurnAt(const RimPoint& rim, int side, const RimPoint& beyond) {
  const double length = Length(rim.way);
  const Vec3 along = (1.0 / length) * rim.way;
  const Vec3 along_by = (1.0 / length) * (rim.bend - Dot(rim.bend, along) * along);
  // Seen from outside the surface lies to the left of its last `u` and of its first `v`.
  const double out = side == 1 || side == 2 ? 1.0 : -1.0;
  Turn turn{rim.normal,  out * Cross(along, rim.normal),
            rim.turning, out * (Cross(along_by, rim.normal) + Cross(along, rim.turning)),
            0.0,         0.0};
  const double pace = Dot(rim.way, beyond.way) / Dot(beyond.way, beyond.way);
  const Vec3 other = beyond.normal, other_by = pace * beyond.turning;
  const double x = Dot(other, turn.from), y = Dot(other, turn.to);
  const double x_by = Dot(other_by, turn.from) + Dot(other, turn.from_by);
  const double y_by = Dot(other_by, turn.to) + Dot(other, turn.to_by);
  turn.angle = std::atan2(y, x);
  turn.angle_by = (x * y_by - y * x_by) / (x * x + y * y);
  return turn;
}

Turn TurnOver(const Hull& hull, const Rim& rim, const Rim& beyond) {
  return TurnAt(AtRim(hull.surface(rim.surface), rim.side, rim.along), rim.side,
                AtRim(hull.surface(beyond.surface), beyond.side, beyond.along));
}

Contact Look(const Hull& hull, Touch& touch) {
  const Surface& surface = hull.surface(touch.surface);
  if (!touch.OnEdge()) return AtFace(surface, touch.at[0], touch.at[1]);
  const Basis& basis = AlongOf(surface, touch.side);
  const double along = std::clamp(touch.at[0], basis.first(), basis.last());
  const RimPoint rim = AtRim(surface, touch.side, along);
  Rim& beyond = touch.beyond;
  const Surface& other = hull.surface(beyond.surface);
  beyond.along = NearestAlong(other, beyond.side, beyond.along, rim.place);
  const Turn turn = TurnAt(rim, touch.side, AtRim(other, beyond.side, beyond.along));
  const double share = touch.at[1], angle = share * turn.angle;
  const double cosine = std::cos(angle), sine = std::sin(angle);
  const Vec3 onwards = cosine * turn.to - sine * turn.from;
  Contact contact{rim.place,
                  cosine * turn.from + sine * turn.to,
                  {rim.way, {}},
                  {cosine * turn.from_by + sine * turn.to_by + (share * turn.angle_by) * onwards,
                   turn.angle * onwards}};
  // Beside the edge it goes on straight.
  contact.place += (touch.at[0] - along) * contact.place_by[0];
  contact.normal += (touch.at[0] - along) * contact.normal_by[0];
  return contact;
}

// From where to where a number of a touch may go.
std::array<double, 2> Room(const Hull& hull, const Touch& touch, int number) {
  if (touch.OnEdge() && number == 1) return {0.0, 1.0};
  const Surface& surface = hull.surface(touch.surface);
  const Basis& basis = touch.OnEdge() ? AlongOf(surface, touch.side)
                       : number == 0  ? surface.u()
                                      : surface.v();
  return {basis.first(), basis.last()};
}

// The edge at which the room of a number of a touch ends, the first or the last. What is on an edge
// comes to where that one starts or ends.
Rim EndOf(const Hull& hull, const Touch& touch, int number, bool first) {
  const int last = first ? 0 : 1;
  if (!touch.OnEdge()) return {touch.surface, 2 * number + last, touch.at[1 - number]};
  return {touch.surface, (touch.side < 2 ? 2 : 0) + last,
          AcrossAt(hull.surface(touch.surface), touch.side)};
}

// The touch on the surface at `rim`, and which of its numbers is at an end there.
std::pair<Touch, int> OnSurface(const Hull& hull, const Rim& rim) {
  const double across = AcrossAt(hull.surface(rim.surface), rim.side);
  if (rim.side < 2) return {{rim.surface, {across, rim.along}}, 0};
  return {{rim.surface, {rim.along, across}}, 1};
}

bool IsFirst(const std::array<double, 2>& room, double at) { return at - room[0] < room[1] - at; }

// The steps by `u` and `v` that lead along `way` on a surface.
std::array<double, 2> StepsAlong(const FacePoint& at, Vec3 way) {
  const Vec3 &u = at.place_by[0], &v = at.place_by[1];
  const double uu = Dot(u, u), uv = Dot(u, v), vv = Dot(v, v), per = 1.0 / (uu * vv - uv * uv);
  return {per * (vv * Dot(way, u) - uv * Dot(way, v)), per * (uu * Dot(way, v) - uv * Dot(way, u))};
}

// ---- The ball

using Four = std::array<double, 4>;

// The numbers that make `columns` add up to `sum`, by elimination; not finite where they do not
// reach it.
Four Solved(std::array<Four, 4> columns, Four sum) {
  Four size;
  for (int k = 0; k < 4; ++k) {
    double most = 0.0;
    for (double number : columns[k]) most = std::max(most, std::abs(number));
    size[k] = 1.0 / most;
    for (double& number : columns[k]) number *= size[k];
  }
  for (int step = 0; step < 4; ++step) {
    int best = step;
    for (int row = step + 1; row < 4; ++row) {
      if (std::abs(columns[step][row]) > std::abs(columns[step][best])) best = row;
    }
    for (Four& column : columns) std::swap(column[step], column[best]);
    std::swap(sum[step], sum[best]);
    for (int row = step + 1; row < 4; ++row) {
      const double share = columns[step][row] / columns[step][step];
      for (int k = step + 1; k < 4; ++k) columns[k][row] -= share * columns[k][step];
      sum[row] -= share * sum[step];
    }
  }
  for (int step = 3; step >= 0; --step) {
    for (int k = step + 1; k < 4; ++k) sum[step] -= columns[k][step] * sum[k];
    sum[step] /= columns[step][step];
  }
  for (int k = 0; k < 4; ++k) sum[k] *= size[k];
  return sum;
}

bool AreFinite(const Four& numbers) {
  return std::all_of(numbers.begin(), numbers.end(), [](double n) { return std::isfinite(n); });
}

// A ball that touches two hulls from outside. One without a size is a place where they meet.
struct Ball {
  double grown = 0.0;  // The share of what it is to have that its radius has.
  double radius = 0.0;
  Touch touch[2];
  Contact at[2];
  Vec3 centre;
  // How the radius changes with where the hulls have its centre for a radius that stays, and with
  // that share.
  Vec3 radius_by;
  double radius_by_grown = 0.0;

  double& Number(int k) { return touch[k / 2].at[k % 2]; }
  double Number(int k) const { return touch[k / 2].at[k % 2]; }
  // Its centre as a hull has it, and how that moves by a number for a radius that stays.
  Vec3 CentreOf(int n) const { return at[n].place + radius * at[n].normal; }
  Vec3 OwnBy(int k) const {
    return at[k / 2].place_by[k % 2] + radius * at[k / 2].normal_by[k % 2];
  }
  double RadiusBy(int k) const { return Dot(radius_by, OwnBy(k)); }
  Vec3 Out() const { return 0.5 * (at[0].normal + at[1].normal); }
  // How far the first hull has its centre from where the second one has it, by a number.
  Vec3 ApartBy(int k) const {
    return (k < 2 ? 1.0 : -1.0) * OwnBy(k) + RadiusBy(k) * (at[0].normal - at[1].normal);
  }
  double RadiusBy(const Four& by) const {
    return by[0] * RadiusBy(0) + by[1] * RadiusBy(1) + by[2] * RadiusBy(2) + by[3] * RadiusBy(3);
  }
  Vec3 CentreBy(int k) const { return 0.5 * OwnBy(k) + RadiusBy(k) * Out(); }
  Vec3 CentreBy(const Four& by) const {
    return by[0] * CentreBy(0) + by[1] * CentreBy(1) + by[2] * CentreBy(2) + by[3] * CentreBy(3);
  }
  Vec3 PlaceBy(int n, const Four& by) const {
    return by[2 * n] * at[n].place_by[0] + by[2 * n + 1] * at[n].place_by[1];
  }
  Vec3 NormalBy(int n, const Four& by) const {
    return by[2 * n] * at[n].normal_by[0] + by[2 * n + 1] * at[n].normal_by[1];
  }
  // The way along the seam.
  Vec3 Way() const { return Unit(Cross(at[0].normal, at[1].normal)); }
};

// What holds a ball besides the hulls: its numbers stay in the plane through `at` that `by` is
// square to.
struct Hold {
  Four by, at;
};
// Its centre does not leave the plane square to `way`, as far as that is straight for its numbers.
Hold Across(const Ball& ball, Vec3 way) {
  Hold hold;
  for (int k = 0; k < 4; ++k) {
    hold.by[k] = Dot(ball.CentreBy(k), way);
    hold.at[k] = ball.Number(k);
  }
  return hold;
}
// One of its numbers stays as it is.
Hold Fixed(const Ball& ball, int k) {
  Hold hold{};
  hold.by[k] = 1.0;
  hold.at[k] = ball.Number(k);
  return hold;
}

// How the numbers of a ball change with what is off by `by`: how far its centres are apart, and
// what holds it.
Four Change(const Ball& ball, const Hold& hold, const Four& by) {
  std::array<Four, 4> columns;
  for (int k = 0; k < 4; ++k) {
    const Vec3 way = ball.ApartBy(k);
    columns[k] = {way.x, way.y, way.z, hold.by[k]};
  }
  return Solved(columns, by);
}

// How they change for each mm that it rolls along a way.
Four Rolling(const Ball& ball, Vec3 way) {
  // What leaves the centres together, by Cramer's rule: it is there even where they do not get on.
  const Vec3 a = ball.ApartBy(0), b = ball.ApartBy(1), c = ball.ApartBy(2), d = ball.ApartBy(3);
  const Vec3 first = Cross(a, b), second = Cross(c, d);
  Four by{Dot(b, second), -Dot(a, second), Dot(d, first), -Dot(c, first)};
  const double pace = Dot(ball.CentreBy(by), way);
  for (double& number : by) number /= pace;
  return by;
}

// The hulls that balls lie on, and how large these are.
class Table {
 public:
  Table(const std::array<std::shared_ptr<const Hull>, 2>& hulls, double tolerance,
        double radius = 0.0, std::span<const Narrowing> narrowings = {})
      : hulls_{hulls[0].get(), hulls[1].get()},
        tolerance_(tolerance),
        radius_(radius),
        narrowings_(narrowings) {}

  const Hull& hull(int n) const { return *hulls_[n]; }
  double tolerance() const { return tolerance_; }

  void Look(Ball& ball) const {
    for (int n : {0, 1}) ball.at[n] = core::Look(*hulls_[n], ball.touch[n]);
    Size(ball);
    ball.centre = 0.5 * (ball.CentreOf(0) + ball.CentreOf(1));
  }

  // The place of a hull, by its number, that a ball holds the most; none if it holds none by more
  // than `within`.
  struct Obstacle {
    int hull;
    Touch touch;
  };
  std::optional<Obstacle> Struck(const Ball& ball, double within) const;
  // Whether a ball holds a place of a hull, which moves along with it as long as it does.
  bool Holds(const Ball& ball, Obstacle& obstacle) const;
  // What a ball comes to with its number `k` at an end of a surface, if that turns there: the edge
  // where it falls away, and the surface beyond where that rises.
  std::optional<Obstacle> Beyond(const Ball& ball, int k) const;

  bool Settle(Ball& ball, const Hold& hold) const;
  std::optional<double> Left(const Ball& ball, int k) const;
  std::optional<Error> Pass(Ball& ball, int k) const;
  bool Slip(Ball& ball, int k) const;

  // Whether the hulls only touch where a ball without a size is: either is known within
  // `kOnePlace`, so the line where they cross within that over the sine of their angle. There it is
  // not known within the tolerance.
  bool OnlyTouch(const Ball& ball) const {
    return ball.radius == 0.0 &&
           Length(Cross(ball.at[0].normal, ball.at[1].normal)) * tolerance_ <= 2.0 * kOnePlace;
  }
  // The end of a number of the ball at which the surface closes to a point, if that is beside the
  // straight way of `ahead` from where the ball touches it.
  std::optional<double> PointBeside(const Ball& ball, int k, Vec3 ahead = {}) const;
  bool AnyPointBeside(const Ball& ball, Vec3 ahead = {}) const;
  // Whether its number `k`, which has come to an end of its room, has come to such a point.
  bool AtPoint(const Ball& ball, int k) const {
    const Touch& touch = ball.touch[k / 2];
    const Hull& hull = *hulls_[k / 2];
    const bool first = IsFirst(Room(hull, touch, k % 2), touch.at[k % 2]);
    return !touch.OnEdge() && hull.IsPoint(touch.surface, EndOf(hull, touch, k % 2, first).side);
  }
  // The ball without a size at about `to`, wherever that is on the hulls, if it comes there from
  // `ball` over a point that a surface closes to: beside one its numbers say nothing about the way.
  std::optional<Ball> Over(const Ball& ball, Vec3 way, double far) const;

 private:
  void Size(Ball& ball) const;
  // The place of a surface of a hull beside `spot` that is the nearest to a ball, and how far that
  // is from its centre.
  std::pair<Touch, double> NearestBeside(const Ball& ball, const Hull& hull,
                                         const Touch& spot) const;

  std::array<const Hull*, 2> hulls_;
  double tolerance_;
  double radius_;
  std::span<const Narrowing> narrowings_;
};

// How large the ball is depends on where its centre is, and that on how large it is. As the one
// changes by less than the other there is one such radius, and each of Newton's steps to it is
// shorter than the last until they are what `double` rounds.
void Table::Size(Ball& ball) const {
  if (narrowings_.empty()) {
    ball.radius = ball.grown * radius_;
    ball.radius_by_grown = radius_;
    return;
  }
  const Vec3 middle = 0.5 * (ball.at[0].place + ball.at[1].place), out = ball.Out();
  for (double last = kEndless;;) {
    const BallSize there = SizeAt(radius_, narrowings_, middle + ball.radius * out);
    const Vec3 by = ball.grown * there.by;
    const double per = 1.0 / (1.0 - Dot(by, out));
    const double step = per * (ball.grown * there.radius - ball.radius);
    ball.radius_by = (0.5 * per) * by;
    ball.radius_by_grown = per * there.radius;
    if (!(std::abs(step) < last)) break;
    ball.radius += step;
    last = std::abs(step);
  }
}

// Newton's steps until the ball touches both hulls, within `kOnePlace`. The first may lead
// anywhere; from there on each leaves less than half of what was off, or there is no such ball.
bool Table::Settle(Ball& ball, const Hold& hold) const {
  const auto off_of = [&](const Ball& b) {
    const Vec3 apart = b.CentreOf(1) - b.CentreOf(0);
    double held = 0.0;
    for (int k = 0; k < 4; ++k) held += hold.by[k] * (hold.at[k] - b.Number(k));
    return Four{apart.x, apart.y, apart.z, held};
  };
  const auto length = [](const Four& f) { return std::hypot(std::hypot(f[0], f[1], f[2]), f[3]); };
  Four off = off_of(ball);
  double left = length(off);
  for (bool first = true; left > 0.0; first = false) {
    const Four step = Change(ball, hold, off);
    if (!AreFinite(step)) return false;
    Ball next = ball;
    for (int k = 0; k < 4; ++k) next.Number(k) += step[k];
    Look(next);
    const Four after = off_of(next);
    const double far = length(after);
    if (!std::isfinite(far)) return false;
    const bool comes_nearer = far < 0.5 * left;
    if (first || far < left) {
      ball = next;
      off = after;
      left = far;
    }
    if (!first && !comes_nearer) break;
  }
  return left <= kOnePlace;
}

// The end of its room that a number of the ball has left by more than `kOnePlace`.
std::optional<double> Table::Left(const Ball& ball, int k) const {
  const auto [low, high] = Room(*hulls_[k / 2], ball.touch[k / 2], k % 2);
  const double at = ball.Number(k), end = std::clamp(at, low, high);
  if (std::abs(at - end) * Length(ball.OwnBy(k)) <= kOnePlace) return std::nullopt;
  return end;
}

// Has the ball, a number of which is at an end of its room, touch what lies beyond that.
std::optional<Error> Table::Pass(Ball& ball, int k) const {
  const Hull& hull = *hulls_[k / 2];
  Touch& touch = ball.touch[k / 2];
  int number = k % 2;
  const bool first = IsFirst(Room(hull, touch, number), touch.at[number]);
  if (touch.OnEdge() && number == 1) {
    const Rim rim = first ? Rim{touch.surface, touch.side, touch.at[0]} : touch.beyond;
    std::tie(touch, number) = OnSurface(hull, rim);
  } else {
    const Rim rim = EndOf(hull, touch, number, first);
    const auto beyond = hull.Beyond(rim);
    if (!beyond) return kOpen;
    if (touch.OnEdge()) {
      // The surface goes on there with another one, and its edge with an edge of that.
      const auto [next, across] = OnSurface(hull, *beyond);
      const int along = 1 - across;
      const Rim edge = EndOf(hull, next, along, IsFirst(Room(hull, next, along), next.at[along]));
      const auto other = hull.Beyond(edge);
      if (!other) return kOpen;
      touch = {edge.surface, {edge.along, touch.at[1]}, edge.side, *other};
    } else {
      const double angle = TurnOver(hull, rim, *beyond).angle;
      if (std::abs(angle) * ball.radius <= tolerance_) {
        std::tie(touch, number) = OnSurface(hull, *beyond);
      } else if (angle > 0.0) {
        touch = {rim.surface, {rim.along, 0.0}, rim.side, *beyond};
        number = 1;
      } else {
        return kCorner;
      }
    }
  }
  const Vec3 centre = ball.centre;
  Look(ball);
  if (!Settle(ball, Fixed(ball, k / 2 * 2 + number))) return kTooLarge;
  // The places of two edges that are one may be apart, and what turns by less than the tolerance
  // may move it by that. Where it comes to them aslant that takes it farther along its way.
  const Vec3 way = ball.Way(), off = ball.centre - centre;
  if (!(Length(off - Dot(off, way) * way) <= hull.tolerance() + tolerance_)) return kCorner;
  return std::nullopt;
}

// Has the ball, a number of which has left its room, touch the surface that goes on smoothly there.
bool Table::Slip(Ball& ball, int k) const {
  const Hull& hull = *hulls_[k / 2];
  Touch& touch = ball.touch[k / 2];
  const auto end = Left(ball, k);
  if (!end || touch.OnEdge()) return false;
  const Vec3 left = (ball.Number(k) - *end) * ball.at[k / 2].place_by[k % 2];
  const Rim rim = EndOf(hull, touch, k % 2, IsFirst(Room(hull, touch, k % 2), *end));
  const auto beyond = hull.Beyond(rim);
  if (!beyond) return false;
  if (!(std::abs(TurnOver(hull, rim, *beyond).angle) * ball.radius <= tolerance_)) return false;
  touch = OnSurface(hull, *beyond).first;
  const FacePoint at = AtFace(hull.surface(touch.surface), touch.at[0], touch.at[1]);
  const auto [u, v] = StepsAlong(at, left);
  touch.at[0] += u;
  touch.at[1] += v;
  Look(ball);
  return IsFinite(ball.centre);
}

std::optional<double> Table::PointBeside(const Ball& ball, int k, Vec3 ahead) const {
  const Touch& touch = ball.touch[k / 2];
  if (touch.OnEdge()) return std::nullopt;
  const Hull& hull = *hulls_[k / 2];
  const auto room = Room(hull, touch, k % 2);
  const Vec3 from = ball.at[k / 2].place;
  for (bool first : {true, false}) {
    const Rim end = EndOf(hull, touch, k % 2, first);
    if (!hull.IsPoint(touch.surface, end.side)) continue;
    const Surface& surface = hull.surface(touch.surface);
    const double across = AcrossAt(surface, end.side);
    const Vec3 point =
        (end.side < 2 ? surface.At(across, end.along) : surface.At(end.along, across)).place;
    if (AwayFrom(from, from + ahead, point) <= tolerance_) return room[first ? 0 : 1];
  }
  return std::nullopt;
}

bool Table::AnyPointBeside(const Ball& ball, Vec3 ahead) const {
  bool any = false;
  for (int k = 0; k < 4; ++k) any = any || PointBeside(ball, k, ahead);
  return any;
}

std::optional<Ball> Table::Over(const Ball& ball, Vec3 way, double far) const {
  const Vec3 to = ball.centre + far * way;
  if (ball.radius > 0.0 || !AnyPointBeside(ball, far * way)) return std::nullopt;
  Ball next = ball;
  for (int n : {0, 1}) {
    const Hull& hull = *hulls_[n];
    double nearest = kEndless;
    for (const Spot& spot : hull.targets().Near(to, tolerance_ + hull.fineness())) {
      const Surface& surface = hull.surface(spot.surface);
      const auto [u, v] = NearestOn(surface, {spot.u, spot.v}, to);
      const double away = Length(surface.At(u, v).place - to);
      if (!(away < nearest)) continue;
      nearest = away;
      next.touch[n] = {spot.surface, {u, v}};
    }
    if (!(nearest <= tolerance_)) return std::nullopt;
  }
  Look(next);
  if (!Settle(next, Across(next, way)) || !(Length(next.centre - to) <= tolerance_)) {
    return std::nullopt;
  }
  for (int k = 0; k < 4; ++k) {
    if (Left(next, k)) return std::nullopt;
  }
  return next;
}

std::pair<Touch, double> Table::NearestBeside(const Ball& ball, const Hull& hull,
                                              const Touch& spot) const {
  const Surface& surface = hull.surface(spot.surface);
  const auto [u, v] = NearestOn(surface, {spot.at[0], spot.at[1]}, ball.centre);
  const Vec3 out = ball.centre - surface.At(u, v).place;
  const double far = Length(out);
  // Beside its normal there is an edge that stands out.
  const Vec3 normal = surface.Normal(u, v);
  if (std::atan2(Length(Cross(normal, out)), Dot(normal, out)) * ball.radius > tolerance_) {
    for (int side = 0; side < 4; ++side) {
      if ((side < 2 ? u : v) != AcrossAt(surface, side)) continue;
      const Rim rim{spot.surface, side, side < 2 ? v : u};
      const auto beyond = hull.Beyond(rim);
      if (!beyond) continue;
      const Turn turn = TurnOver(hull, rim, *beyond);
      const double share = std::atan2(Dot(out, turn.to), Dot(out, turn.from)) / turn.angle;
      if (!(turn.angle > 0.0 && share >= 0.0 && share <= 1.0)) continue;
      return {{rim.surface, {rim.along, share}, side, *beyond}, far};
    }
  }
  return {{spot.surface, {u, v}}, far};
}

std::optional<Table::Obstacle> Table::Struck(const Ball& ball, double within) const {
  std::optional<Obstacle> struck;
  double nearest = ball.radius - within;
  for (int n : {0, 1}) {
    const Hull& hull = *hulls_[n];
    for (const Spot& spot : hull.targets().Near(ball.centre, ball.radius + hull.fineness())) {
      const auto [touch, far] = NearestBeside(ball, hull, {spot.surface, {spot.u, spot.v}});
      if (!(far < nearest)) continue;
      nearest = far;
      struck = Obstacle{n, touch};
    }
  }
  return struck;
}

bool Table::Holds(const Ball& ball, Obstacle& obstacle) const {
  const Hull& hull = *hulls_[obstacle.hull];
  const Touch& last = obstacle.touch;
  std::pair<Touch, double> found;
  if (last.OnEdge()) {
    // It may have been on either side of the edge before.
    found = NearestBeside(ball, hull, OnSurface(hull, {last.surface, last.side, last.at[0]}).first);
    const auto other = NearestBeside(ball, hull, OnSurface(hull, last.beyond).first);
    if (other.second < found.second) found = other;
  } else {
    found = NearestBeside(ball, hull, last);
  }
  if (!(found.second < ball.radius - 2.0 * kOnePlace)) return false;
  obstacle.touch = found.first;
  return true;
}

std::optional<Table::Obstacle> Table::Beyond(const Ball& ball, int k) const {
  const Touch& touch = ball.touch[k / 2];
  if (touch.OnEdge()) return std::nullopt;
  const Hull& hull = *hulls_[k / 2];
  const bool first = IsFirst(Room(hull, touch, k % 2), touch.at[k % 2]);
  const Rim rim = EndOf(hull, touch, k % 2, first);
  const auto beyond = hull.Beyond(rim);
  if (!beyond) return std::nullopt;
  const double angle = TurnOver(hull, rim, *beyond).angle;
  if (std::abs(angle) * ball.radius <= tolerance_) return std::nullopt;
  if (angle < 0.0) return Obstacle{k / 2, OnSurface(hull, *beyond).first};
  return Obstacle{k / 2, {rim.surface, {rim.along, 0.0}, rim.side, *beyond}};
}

// ---- Its way

// How far a ball is from where one that rolled a way of `far` from `from` on was expected.
double OffTheWay(const Ball& from, const Four& by, Vec3 centre, double far, const Ball& to) {
  double off = Length(to.centre - centre);
  for (int n : {0, 1}) {
    off = std::max(off, Length(to.at[n].place - from.at[n].place - far * from.PlaceBy(n, by)));
  }
  return off;
}

// Balls one after the other that touch the same; or two in the same place, the second of which
// touches one of the hulls elsewhere.
struct Stretch {
  std::vector<Ball> balls;
  std::optional<int> turns = std::nullopt;  // The number of that hull.
};

// Whether a line ends where that stops it.
bool Ends(const Error& error) {
  return error.message == kOpen.message || error.message == kTouching.message;
}

struct Trip {
  std::vector<Stretch> stretches;
  std::optional<Error> stopped;  // Why it does not come back to its start.
};

// Between two of its stretches there may be a way as well, over a point.
bool Passes(const Trip& trip, Vec3 place, double within) {
  const Ball* last = trip.stopped ? nullptr : &trip.stretches.back().balls.back();
  for (const Stretch& stretch : trip.stretches) {
    for (const Ball& ball : stretch.balls) {
      if (last && AwayFrom(last->centre, ball.centre, place) <= within) return true;
      last = &ball;
    }
  }
  return false;
}

// Takes the ball at the end of a trip back to where it came upon an obstacle, and has it go on from
// there touching that.
std::optional<Error> TurnTo(const Table& table, Trip& trip, Table::Obstacle obstacle,
                            double ahead) {
  std::vector<Stretch>& stretches = trip.stretches;
  Ball ball = stretches.back().balls.back();
  while (table.Holds(stretches.back().balls.back(), obstacle)) {
    std::vector<Ball>& balls = stretches.back().balls;
    ball = balls.back();
    balls.pop_back();
    if (!balls.empty() && !stretches.back().turns) continue;
    stretches.pop_back();
    if (stretches.empty()) return kTooLarge;
  }
  const Ball last = stretches.back().balls.back();
  const Vec3 on = ball.centre - last.centre;
  const double far = Length(on);
  if (far > kOnePlace && ball.touch[0].IsLike(last.touch[0]) &&
      ball.touch[1].IsLike(last.touch[1])) {
    // Between the last ball that is clear of it and the first one that is not, by halves.
    const Ball first = ball;
    double low = 0.0, high = 1.0;
    while ((high - low) * far > kOnePlace) {
      const double part = 0.5 * (low + high);
      Ball half = last;
      for (int k = 0; k < 4; ++k) half.Number(k) += part * (first.Number(k) - last.Number(k));
      table.Look(half);
      if (!table.Settle(half, Across(half, (1.0 / far) * on))) return kTooLarge;
      if (table.Holds(half, obstacle)) {
        ball = half;
        high = part;
      } else {
        low = part;
      }
    }
    stretches.back().balls.push_back(ball);
  }
  Ball turned = ball;
  turned.touch[obstacle.hull] = obstacle.touch;
  table.Look(turned);
  if (!table.Settle(turned, Across(turned, ball.Way()))) return kTooLarge;
  if (!(Length(turned.centre - ball.centre) <= table.tolerance())) return kTooLarge;
  // It gets stuck if going on leads back into what it has touched.
  if (!(ahead * Dot(turned.Way(), ball.at[obstacle.hull].normal) > 0.0)) return kTooLarge;
  stretches.push_back({{ball, turned}, obstacle.hull});
  stretches.push_back({{turned}});
  return std::nullopt;
}

// Whether a ball that has come to touch something else at the end of that would leave it there
// again: in a hollow narrower than the ball, going on takes the place that it touches back.
bool GoesBack(const Table& table, const Ball& ball, int hull, Vec3 way) {
  const Four by = Rolling(ball, way);
  for (int number : {0, 1}) {
    const auto [low, high] = Room(table.hull(hull), ball.touch[hull], number);
    const double at = ball.touch[hull].at[number], on = by[2 * hull + number];
    if ((at == low && on < 0.0) || (at == high && on > 0.0)) return true;
  }
  return false;
}

// Has a stretch that has come to an edge end where its ball has come upon that before.
bool EndBefore(const Table& table, std::vector<Ball>& balls, Table::Obstacle& edge, Vec3 way) {
  if (balls.size() < 2) return false;
  const Ball last = balls.back(), from = balls[balls.size() - 2];
  const double far = Length(last.centre - from.centre);
  for (double left = 1.0; left * far > kOnePlace; left *= 0.5) {
    Ball ball = last;
    for (int k = 0; k < 4; ++k) ball.Number(k) -= left * (last.Number(k) - from.Number(k));
    table.Look(ball);
    if (!table.Settle(ball, Across(ball, way)) || !table.Holds(ball, edge)) continue;
    balls.back() = ball;
    return true;
  }
  return false;
}

// Has a stretch end where `next`, which touches something else, goes on.
bool EndAt(const Table& table, std::vector<Ball>& balls, const Ball& next, Vec3 way) {
  Ball end = balls.back();
  const double on = Dot(next.centre - end.centre, way);
  if (std::abs(on) <= kOnePlace) return true;
  const Four by = Rolling(end, way);
  for (int k = 0; k < 4; ++k) end.Number(k) += on * by[k];
  table.Look(end);
  if (!table.Settle(end, Across(end, way))) return false;
  while (balls.size() > 1 && !(Dot(end.centre - balls.back().centre, way) > 0.0)) balls.pop_back();
  balls.push_back(end);
  return true;
}

// Rolls a ball on from `start`, back to there or until it cannot go on; `ahead` is 1 or -1. Each
// step is as long as the ball gets, straight on, to where it is expected.
Trip Follow(const Table& table, const Ball& start, double ahead) {
  const double tolerance = table.tolerance();
  // What it holds by less may be the other side of a joint: two edges that are one may be so far
  // from each other.
  const double grazes = std::max({tolerance, table.hull(0).tolerance(), table.hull(1).tolerance()});
  Trip trip{{{{start}}}, std::nullopt};
  Ball ball = start;
  const Box box = table.hull(0).targets().Around();
  double far = Length(box.high - box.low);
  // A place that it has been at and whether it has left that. Beside its start there is one that
  // moves up each time the way has doubled: it finds a way that goes around without coming back to
  // its start (R. P. Brent, "An improved Monte Carlo factorization algorithm", BIT 20, 1980).
  struct Mark {
    Ball ball;
    bool left = false;
  };
  Mark begin{start}, later{start};
  std::size_t steps = 0, moves_up = 1;
  double since = 0.0;  // How far it has gone since it was at the later one.
  const auto alike = [](const Ball& a, const Ball& b) {
    return a.touch[0].IsLike(b.touch[0]) && a.touch[1].IsLike(b.touch[1]);
  };
  const auto is_at = [&](const Ball& was, const Ball& now) {
    bool like = alike(now, was);
    for (int k = 0; k < 4; ++k) {
      const double moved = (now.Number(k) - was.Number(k)) * Length(now.OwnBy(k));
      like = like && std::abs(moved) <= 2.0 * kOnePlace;
    }
    return like;
  };
  const auto comes_to = [&](const Mark& mark, const Ball& next) {
    // At a thin edge the other side is as near, but there it goes back.
    return mark.left && (alike(ball, mark.ball) || alike(next, mark.ball)) &&
           Dot(ball.Way(), mark.ball.Way()) > 0.0 &&
           AwayFrom(ball.centre, next.centre, mark.ball.centre) <= tolerance;
  };
  std::vector<Ball> without_way;  // As it has been since it last moved.
  std::vector<Ball> turned;       // As it has gone on from what it has come upon.
  while (true) {
    if (table.OnlyTouch(ball)) {
      trip.stopped = kTouching;
      return trip;
    }
    const Vec3 way = ahead * ball.Way();
    const Four by = Rolling(ball, way);
    Ball next;
    double off = 0.0;
    std::optional<int> leaves;
    std::optional<Table::Obstacle> struck;
    std::optional<Ball> over;
    for (bool first = true;; first = false) {
      if (!AreFinite(by) || far <= kOnePlace) {
        trip.stopped = kTooLarge;
        return trip;
      }
      const Vec3 centre = ball.centre + far * ball.CentreBy(by);
      next = ball;
      for (int k = 0; k < 4; ++k) next.Number(k) += far * by[k];
      table.Look(next);
      bool found = table.Settle(next, Across(next, way));
      off = found ? OffTheWay(ball, by, centre, far, next) : kEndless;
      found = off <= tolerance;
      // The first of the ends that it has come to on the way.
      leaves = std::nullopt;
      double nearest = kEndless;
      const Ball beyond = next;
      for (int k = 0; k < 4 && found; ++k) {
        const auto end = table.Left(beyond, k);
        if (!end) continue;
        const double part = (*end - ball.Number(k)) / (beyond.Number(k) - ball.Number(k));
        Ball there = ball;
        for (int i = 0; i < 4; ++i) there.Number(i) += part * (beyond.Number(i) - ball.Number(i));
        there.Number(k) = *end;
        table.Look(there);
        found = !table.AtPoint(there, k) && table.Settle(there, Fixed(there, k));
        const double along = Dot(there.centre - ball.centre, way);
        if (!found || !(along < nearest)) continue;
        nearest = along;
        leaves = k;
        next = there;
      }
      if (found) break;
      if ((over = table.Over(ball, way, far))) {
        next = *over;
        off = Length(next.centre - ball.centre - far * way);
        leaves = std::nullopt;
        break;
      }
      // In a hollow too narrow for it a ball that touches the bottom gets stuck: it has come upon
      // the other side of that before, if ever so little.
      if (first && ball.radius > 0.0) struck = table.Struck(ball, 2.0 * kOnePlace);
      if (struck) break;
      far *= 0.5;
    }
    if (!struck) {
      if (over) trip.stretches.emplace_back();  // On the other side it touches something else.
      if (comes_to(begin, next)) {
        trip.stretches.back().balls.push_back(start);
        break;
      }
      since += Length(next.centre - ball.centre);
      // It may go around so near to that as never to leave it.
      if (comes_to(later, next) || (since > 2.0 * kOnePlace && is_at(later.ball, next))) {
        trip.stopped = kCorner;
        return trip;
      }
      if (Length(next.centre - ball.centre) > kOnePlace) without_way.clear();
      trip.stretches.back().balls.push_back(next);
      for (Mark* mark : {&begin, &later}) {
        mark->left = mark->left || Length(next.centre - mark->ball.centre) > 2.0 * tolerance;
      }
      ball = next;
      if (++steps == moves_up) {
        later = {ball};
        since = 0.0;
        moves_up *= 2;
      }
      if (ball.radius > 0.0) struck = table.Struck(ball, grazes);
    }
    Ball passed = ball;
    std::optional<Error> stopped;
    if (leaves && !struck) {
      stopped = table.Pass(passed, *leaves);
      const auto beyond = ball.radius > 0.0 ? table.Beyond(ball, *leaves) : std::nullopt;
      if (beyond && !beyond->touch.OnEdge()) {
        struck = beyond;  // It rises there.
      } else if (!stopped && ball.radius > 0.0 && GoesBack(table, passed, *leaves / 2, way)) {
        // It has come upon the edge before, or from there upon the other side of the hollow.
        if (!beyond) {
          struck = table.Struck(ball, 2.0 * kOnePlace);
        } else if (auto edge = *beyond; EndBefore(table, trip.stretches.back().balls, edge, way)) {
          struck = edge;
        }
      }
    }
    if (struck) {
      trip.stopped = TurnTo(table, trip, *struck, ahead);
      if (trip.stopped) return trip;
      ball = trip.stretches.back().balls.back();
      // It gets nowhere if it turns to the same once more.
      if (std::any_of(turned.begin(), turned.end(), [&](const Ball& was) {
            return alike(ball, was) && Length(ball.centre - was.centre) <= tolerance &&
                   Length(ball.at[0].place - was.at[0].place) <= tolerance &&
                   Length(ball.at[1].place - was.at[1].place) <= tolerance;
          })) {
        trip.stopped = kTooLarge;
        return trip;
      }
      turned.push_back(ball);
      continue;
    }
    if (!leaves) {
      // It bends away with the square of the step.
      if (off <= 0.25 * tolerance) far *= 2.0;
      continue;
    }
    ball = passed;
    trip.stopped = stopped;
    if (!trip.stopped && !EndAt(table, trip.stretches.back().balls, ball, way)) {
      trip.stopped = kCorner;
    }
    const bool again = std::any_of(without_way.begin(), without_way.end(),
                                   [&](const Ball& was) { return is_at(was, ball); });
    if (again && !trip.stopped) trip.stopped = kCorner;
    if (trip.stopped) return trip;
    without_way.push_back(ball);
    trip.stretches.push_back({{ball}});
  }
  // It has started anywhere: the last stretch goes on with the first one.
  if (trip.stretches.size() > 1) {
    std::vector<Ball>& last = trip.stretches.back().balls;
    std::vector<Ball>& first = trip.stretches.front().balls;
    last.insert(last.end(), first.begin() + 1, first.end());
    first = std::move(last);
    trip.stretches.pop_back();
  }
  return trip;
}

// The next place where two hulls meet from one beside a point that a surface closes to, farther off
// than the tolerance. The way there is that beside the point.
std::optional<Ball> AwayFromPoint(const Table& table, const Ball& ball) {
  Ball beside = ball;
  for (int k = 0; k < 4; ++k) {
    const auto end = table.PointBeside(ball, k);
    if (!end) continue;
    const auto [low, high] = Room(table.hull(k / 2), ball.touch[k / 2], k % 2);
    const double in = table.tolerance() / Length(ball.at[k / 2].place_by[k % 2]);
    beside.Number(k) = *end == low ? std::min(low + in, high) : std::max(high - in, low);
  }
  table.Look(beside);
  if (table.OnlyTouch(beside)) return std::nullopt;
  const Box box = table.hull(0).targets().Around();
  const Vec3 way = beside.Way();
  for (double far = Length(box.high - box.low); far > 2.0 * table.tolerance(); far *= 0.5) {
    if (const auto over = table.Over(ball, way, far)) return over;
  }
  return std::nullopt;
}

// Lets a ball without a size grow where it is, along the plane that is square to its way.
std::optional<Ball> Grown(const Table& table, Ball ball) {
  const Vec3 way = ball.Way();
  double more = 1.0;
  while (ball.grown < 1.0) {
    more = std::min(more, 1.0 - ball.grown);
    if (ball.grown + more == ball.grown) return std::nullopt;
    const Vec3 apart = ball.radius_by_grown * (ball.at[1].normal - ball.at[0].normal);
    const Vec3 both = ball.radius_by_grown * ball.Out();
    const Four by = Change(ball, Across(ball, way), {apart.x, apart.y, apart.z, -Dot(both, way)});
    if (!AreFinite(by)) return std::nullopt;
    const Vec3 centre = both + ball.CentreBy(by);
    Ball next = ball;
    next.grown += more;
    for (int k = 0; k < 4; ++k) next.Number(k) += more * by[k];
    table.Look(next);
    const double off = table.Settle(next, Across(next, way))
                           ? OffTheWay(ball, by, ball.centre + more * centre, more, next)
                           : kEndless;
    if (!(off <= table.tolerance())) {
      more *= 0.5;
      continue;
    }
    for (int k = 0; k < 4; ++k) {
      if (!table.Left(next, k)) continue;
      if (!table.Slip(next, k) || !table.Settle(next, Across(next, way))) return std::nullopt;
    }
    ball = next;
    if (off <= 0.25 * table.tolerance()) more *= 2.0;
  }
  for (int k = 0; k < 4; ++k) {
    if (table.Left(ball, k)) return std::nullopt;
  }
  if (table.Struck(ball, 2.0 * kOnePlace)) return std::nullopt;
  return ball;
}

// ---- What it leaves

// Where a ball is, the ways from there to the places where it touches the second hull and the first
// one, of length 1, and how all of these move; and how large it is.
struct Arc {
  Vec3 centre, centre_by, second, first, second_by, first_by;
  double radius, radius_by;
};

// Balls all along a stretch.
class Way {
 public:
  Way(const Table& table, const std::vector<Ball>& balls) : table_(table), balls_(balls) {
    for (std::size_t i = 0; i < balls_.size(); ++i) {
      const Ball& ball = balls_[i];
      onwards_.push_back(Rolling(ball, ball.Way()));
      // It counts how far the ball goes together with both places that it touches: at an edge one
      // of these may stay, and beside it the ball may.
      const double pace = Length(ball.CentreBy(onwards_[i]), ball.PlaceBy(0, onwards_[i]),
                                 ball.PlaceBy(1, onwards_[i]));
      for (double& number : onwards_[i]) number /= pace;
      if (i == 0) continue;
      const Ball& last = balls_[i - 1];
      at_.push_back(at_.back() + Length(ball.centre - last.centre,
                                        ball.at[0].place - last.at[0].place,
                                        ball.at[1].place - last.at[1].place));
    }
  }

  double length() const { return at_.back(); }

  std::optional<Arc> At(double at) const {
    const auto after = std::upper_bound(at_.begin() + 1, at_.end() - 1, at);
    const std::size_t i = static_cast<std::size_t>(after - at_.begin()) - 1;
    const double length = at_[i + 1] - at_[i], s = (at - at_[i]) / length;
    // The cubic polynomial with these ends and these slopes there.
    const Ball &a = balls_[i], &b = balls_[i + 1];
    Ball ball = a;
    Four by;
    for (int k = 0; k < 4; ++k) {
      const double from = onwards_[i][k], to = onwards_[i + 1][k];
      const double way = (b.Number(k) - a.Number(k)) / length;
      ball.Number(k) +=
          length * s * (from + s * (3.0 * way - 2.0 * from - to + s * (from + to - 2.0 * way)));
      by[k] = from + s * (2.0 * (3.0 * way - 2.0 * from - to) + 3.0 * s * (from + to - 2.0 * way));
    }
    table_.Look(ball);
    // It stays square to how it moves, all three places of it together.
    Hold hold;
    const Vec3 centre = ball.CentreBy(by), places[] = {ball.PlaceBy(0, by), ball.PlaceBy(1, by)};
    double pace = 0.0;
    for (int k = 0; k < 4; ++k) {
      hold.by[k] =
          Dot(ball.CentreBy(k), centre) + Dot(ball.at[k / 2].place_by[k % 2], places[k / 2]);
      hold.at[k] = ball.Number(k);
      pace += hold.by[k] * by[k];
    }
    if (!table_.Settle(ball, hold)) return std::nullopt;
    by = Change(ball, hold, {0.0, 0.0, 0.0, pace});
    return Arc{ball.centre,           ball.CentreBy(by),     -ball.at[1].normal, -ball.at[0].normal,
               -ball.NormalBy(1, by), -ball.NormalBy(0, by), ball.radius,        ball.RadiusBy(by)};
  }

 private:
  static double Length(Vec3 a, Vec3 b, Vec3 c) {
    return std::hypot(core::Length(a), core::Length(b), core::Length(c));
  }

  const Table& table_;
  const std::vector<Ball>& balls_;
  std::vector<double> at_{0.0};
  std::vector<Four> onwards_;
};

// The same for a ball that turns on the spot between two places of a hull.
class Turning {
 public:
  explicit Turning(const Stretch& stretch) : ball_(stretch.balls[0]), hull_(*stretch.turns) {
    const Vec3 from = ball_.at[hull_].normal, to = stretch.balls[1].at[hull_].normal;
    const Vec3 across = Cross(from, to);
    angle_ = std::atan2(Length(across), Dot(from, to));
    aside_ = Unit(Cross(across, from));
  }

  double length() const { return ball_.radius * angle_; }

  std::optional<Arc> At(double at) const {
    const double angle = at / ball_.radius;
    const Vec3 from = ball_.at[hull_].normal;
    const Vec3 normal = std::cos(angle) * from + std::sin(angle) * aside_;
    const Vec3 by = (1.0 / ball_.radius) * (std::cos(angle) * aside_ - std::sin(angle) * from);
    Arc arc{ball_.centre, {}, -ball_.at[1].normal, -ball_.at[0].normal, {}, {}, ball_.radius, 0.0};
    (hull_ == 1 ? arc.second : arc.first) = -normal;
    (hull_ == 1 ? arc.second_by : arc.first_by) = -by;
    return arc;
  }

 private:
  const Ball& ball_;
  int hull_;
  double angle_;
  Vec3 aside_;
};

// How much of its pace the slowest place between the two that a ball touches keeps, against its
// centre. Below 0 the ball goes back there while it goes on: its line runs over the ones before.
double SlowestPace(const Arc& arc) {
  const Vec3 &a = arc.second, &b = arc.first;
  const double cosine = Dot(a, b), sine = Length(Cross(a, b));
  Vec3 way = (1.0 / sine) * Cross(a, b);
  if (Dot(way, arc.centre_by) < 0.0) way = -way;
  // Square to the line a place in the direction (sin(angle - s) a + sin(s) b) / sine goes slower by
  // as much of each of these.
  const double from = -arc.radius * Dot(arc.second_by, way);
  const double to = -arc.radius * Dot(arc.first_by, way);
  const bool between = to > from * cosine && from > to * cosine;
  const double slower =
      between ? std::hypot(from, (to - from * cosine) / sine) : std::max(from, to);
  return Dot(arc.centre_by, way) - slower;
}

// The line that a ball leaves between the two places that it touches, from the second hull to the
// first: a circle to the last digit, as a rational curve of degree 4. With `e` for the way out from
// its centre in the complex plane, that is z^2 / |z|^2, z being a quadratic polynomial that turns
// by half of the angle. It goes around almost evenly, and its weights stay above 0.7 up to half a
// turn.
constexpr int kAround = 4;
using Weights = std::array<double, kAround + 1>;
struct Line {
  // Each point times its weight, seen from an `origin`, and how all of it moves.
  std::array<Moving, kAround + 1> points;
  Weights weights, weights_by;

  Line(const Arc& arc, Vec3 origin) {
    const Vec3 &a = arc.second, &b = arc.first, &a_by = arc.second_by, &b_by = arc.first_by;
    const double sine = Length(Cross(a, b));
    const double angle = std::atan2(sine, Dot(a, b));
    const double angle_by = -(Dot(a_by, b) + Dot(a, b_by)) / sine;
    const Moving middle = Turned(a + b, a_by + b_by), aside = Turned(b - a, b_by - a_by);
    // z goes from (c, -s) by (inner, 0) to (c, s), at its ends as fast as in the mean.
    const double part = 0.25 * angle, part_by = 0.25 * angle_by;
    const double c = std::cos(part), s = std::sin(part), c2 = std::cos(2.0 * part);
    const double s2 = std::sin(2.0 * part);
    const double inner = part / s, inner_by = part_by * (s - part * c) / (s * s);
    const double turned = inner_by * c - inner * s * part_by, both = inner * inner_by;
    weights = {1.0, inner * c, (c2 + 2.0 * inner * inner) / 3.0, inner * c, 1.0};
    weights_by = {0.0, turned, (-2.0 * s2 * part_by + 4.0 * both) / 3.0, turned, 0.0};
    const double x[] = {c2, inner * c, (1.0 + 2.0 * inner * inner) / 3.0};
    const double x_by[] = {-2.0 * s2 * part_by, turned, 4.0 * both / 3.0};
    const double y[] = {s2, inner * s, 0.0};
    const double y_by[] = {2.0 * c2 * part_by, inner_by * s + inner * c * part_by, 0.0};
    const Vec3 centre = arc.centre - origin;
    for (int i = 0; i <= kAround; ++i) {
      const int k = std::min(i, kAround - i);
      const double side = 2 * i < kAround ? -1.0 : 1.0;
      const Vec3 out = x[k] * middle.place + (side * y[k]) * aside.place;
      const Vec3 out_by = x_by[k] * middle.place + x[k] * middle.along +
                          (side * y_by[k]) * aside.place + (side * y[k]) * aside.along;
      points[i] = {weights[i] * centre + arc.radius * out,
                   weights_by[i] * centre + weights[i] * arc.centre_by + arc.radius_by * out +
                       arc.radius * out_by};
    }
  }

 private:
  // The direction of `a`, and how it turns.
  static Moving Turned(Vec3 a, Vec3 a_by) {
    const double per = 1.0 / Length(a);
    const Vec3 way = per * a;
    return {way, per * (a_by - Dot(a_by, way) * way)};
  }
};

// The strip that balls leave all along a `length`; `rolls` if they touch surfaces and no edges.
template <class Path>
Result<Surface> StripOf(const Path& path, bool rolls, double tolerance) {
  const double length = path.length();
  const std::optional<Arc> first = path.At(0.0);
  if (!first) return kTooLarge;
  // Its points are seen from its start: what a weight is off counts as often as they are far.
  const Vec3 origin = first->centre;
  bool goes_back = false;
  constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
  // The weights go with the points, two different ones for each line, and count like a place.
  const auto rows = [&](double at, std::span<Moving> all) {
    const Vec3 none{kNone, kNone, kNone};
    std::fill(all.begin(), all.end(), Moving{none, none});
    const std::optional<Arc> arc = path.At(at);
    if (!arc) return;
    // What goes back by less than the tolerance all along does not count.
    goes_back = goes_back || (rolls && SlowestPace(*arc) * length < -tolerance);
    const Line line(*arc, origin);
    std::copy(line.points.begin(), line.points.end(), all.begin());
    all.back() = {{line.weights[1], line.weights[2], 0.0},
                  {line.weights_by[1], line.weights_by[2], 0.0}};
  };
  // The weights of a place add up to 0.8 at least, so two halves of 0.4 stay within the tolerance.
  std::vector<double> tolerances(kAround + 1, 0.4 * tolerance);
  tolerances.push_back(0.4 * tolerance / (length + first->radius));
  const auto curves = FitTogether(rows, tolerances, {0.0, length});
  if (goes_back) return kTooLarge;
  if (!curves) return curves.error();
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (std::size_t j = 0; j < curves->front().points().size(); ++j) {
    const Vec3 of = curves->back().points()[j];
    const Weights own = {1.0, of.x, of.y, of.x, 1.0};
    for (int i = 0; i <= kAround; ++i) {
      points.push_back(origin + (1.0 / own[i]) * (*curves)[i].points()[j]);
      weights.push_back(own[i]);
    }
  }
  const auto around = Basis::Make(kAround, {0, 0, 0, 0, 0, 1, 1, 1, 1, 1});
  if (!around) return around.error();
  return Surface::Make(*around, curves->front().basis(), std::move(points), std::move(weights));
}

// The parts of `hull`, the first or the second one, that `trip` touches.
std::vector<std::size_t> PartsOn(const Hull& hull, int number, const Trip& trip) {
  std::set<std::size_t> found;
  for (const Stretch& stretch : trip.stretches) {
    for (const Ball& ball : stretch.balls) found.insert(hull.PartOf(ball.touch[number].surface));
  }
  return {found.begin(), found.end()};
}

Result<Rolled> Leave(const Table& table, const Trip& trip, const std::string& id) {
  Rolled rounding;
  std::vector<Surface> surfaces;
  const auto add = [&](const auto& path, std::array<bool, 2> turns,
                       bool rolls) -> std::optional<Error> {
    if (!(path.length() > kOnePlace)) return std::nullopt;
    auto strip = StripOf(path, rolls, table.tolerance());
    if (!strip) return kTooLarge;
    surfaces.push_back(*std::move(strip));
    rounding.turns.push_back(turns);
    return std::nullopt;
  };
  for (const Stretch& stretch : trip.stretches) {
    const std::vector<Ball>& balls = stretch.balls;
    std::optional<Error> error;
    if (stretch.turns) {
      error = add(Turning(stretch), {false, false}, false);
    } else if (balls.size() > 1) {
      const std::array<bool, 2> turns{balls[0].touch[1].OnEdge(), balls[0].touch[0].OnEdge()};
      error = add(Way(table, balls), turns, !turns[0] && !turns[1]);
    }
    if (error) return *error;
  }
  if (surfaces.empty()) return kTooLarge;
  // Each one starts where the one before it ends, to the last digit.
  for (std::size_t n = 0; n < surfaces.size(); ++n) {
    const Surface& after = surfaces[(n + 1) % surfaces.size()];
    std::vector<Vec3> points = surfaces[n].points();
    std::vector<double> weights = surfaces[n].weights();
    std::copy_n(after.points().begin(), kAround + 1, points.end() - (kAround + 1));
    std::copy_n(after.weights().begin(), kAround + 1, weights.end() - (kAround + 1));
    auto closing =
        Surface::Make(surfaces[n].u(), surfaces[n].v(), std::move(points), std::move(weights));
    if (!closing) return closing.error();
    surfaces[n] = *std::move(closing);
  }

  Part& part = rounding.part;
  part.id = id;
  part.ends = {End::kJoined, End::kJoined};
  for (std::size_t n = 0; n < surfaces.size(); ++n) {
    part.patches.push_back({id + "/skin/" + std::to_string(n), std::move(surfaces[n])});
  }
  for (std::size_t n = 0; n < part.patches.size(); ++n) {
    const Patch& next = part.patches[(n + 1) % part.patches.size()];
    part.edges.push_back({{part.patches[n].id + ":v1", next.id + ":v0"}, false});
  }
  return rounding;
}

}  // namespace

BallSize SizeAt(double radius, std::span<const Narrowing> narrowings, Vec3 centre) {
  BallSize size{radius, {}};
  for (const Narrowing& near : narrowings) {
    const Vec3 way = centre - near.place;
    const double far = Length(way);
    if (!(far < near.reach)) continue;
    // It gets to all of its radius without a jump in how the line of it bends: 1 - (1 - s)^3.
    const double least = near.least / radius, left = 1.0 - far / near.reach;
    const double share = 1.0 - (1.0 - least) * left * left * left;
    const double share_by = 3.0 * (1.0 - least) * left * left / near.reach;
    size.by = share * size.by;
    if (far > 0.0) size.by += (size.radius * share_by / far) * way;
    size.radius *= share;
  }
  return size;
}

Result<Meeting> Meeting::Of(std::shared_ptr<const Hull> first, std::shared_ptr<const Hull> second,
                            double tolerance) {
  Meeting meeting(std::move(first), std::move(second));
  const Table table(meeting.hulls_, tolerance);
  std::vector<Trip> trips;
  const auto known = [&](const Ball& ball) {
    return std::any_of(trips.begin(), trips.end(), [&](const Trip& trip) {
      return Passes(trip, ball.centre, 2.0 * tolerance);
    });
  };
  for (const Crossing& crossing : table.hull(0).targets().Cross(table.hull(1).targets())) {
    Ball ball;
    ball.touch[0] = {crossing.first.surface, {crossing.first.u, crossing.first.v}};
    ball.touch[1] = {crossing.second.surface, {crossing.second.u, crossing.second.v}};
    table.Look(ball);
    // Two triangles may cross where the surfaces do not, and those beside them where they do.
    if (table.AnyPointBeside(ball)) {
      ball.centre = 0.5 * (ball.at[0].place + ball.at[1].place);  // There may be no normal there.
      const auto away = known(ball) ? std::nullopt : AwayFromPoint(table, ball);
      if (!away) continue;
      ball = *away;
    } else if (table.OnlyTouch(ball) || !table.Settle(ball, Across(ball, ball.Way()))) {
      continue;
    }
    if (table.OnlyTouch(ball)) continue;
    bool inside = true;
    for (int k = 0; k < 4; ++k) inside = inside && !table.Left(ball, k);
    if (!inside) continue;
    if (known(ball)) continue;
    Trip trip = Follow(table, ball, 1.0);
    if (trip.stopped && !Ends(*trip.stopped)) return *trip.stopped;
    if (trip.stopped) {
      Trip back = Follow(table, ball, -1.0);
      if (!back.stopped || !Ends(*back.stopped)) {
        return back.stopped.value_or(kCorner);
      }
      for (Stretch& stretch : back.stretches) {
        std::reverse(stretch.balls.begin(), stretch.balls.end());
      }
      std::reverse(back.stretches.begin(), back.stretches.end());
      back.stretches.insert(back.stretches.end(), trip.stretches.begin(), trip.stretches.end());
      back.stopped = kOpen;
      trip = std::move(back);
    }
    trips.push_back(std::move(trip));
  }
  for (const Trip& trip : trips) {
    Seam seam{{}, {}, !trip.stopped};
    for (int n : {0, 1}) seam.on[n] = PartsOn(*meeting.hulls_[n], n, trip);
    std::vector<Start> starts;
    for (const Stretch& stretch : trip.stretches) {
      const Ball* last = nullptr;
      for (const Ball& ball : stretch.balls) {
        if (last) {
          Start start{{ball.touch[0].surface, ball.touch[1].surface}, {}};
          for (int k = 0; k < 4; ++k) start.numbers[k] = 0.5 * (last->Number(k) + ball.Number(k));
          starts.push_back(start);
        }
        last = &ball;
        if (!seam.places.empty() && Length(ball.centre - seam.places.back()) <= kOnePlace) continue;
        seam.places.push_back(ball.centre);
        seam.outs.push_back({ball.at[0].normal, ball.at[1].normal});
      }
    }
    if (seam.closed) {
      // It may close over a point.
      if (Length(seam.places.front() - seam.places.back()) > kOnePlace) {
        seam.places.push_back(seam.places.front());
        seam.outs.push_back(seam.outs.front());
      }
      // Rounding may leave it a little beside the place that it set out from.
      seam.places.back() = seam.places.front();
    }
    meeting.seams_.push_back(std::move(seam));
    meeting.starts_.push_back(std::move(starts));
  }
  return meeting;
}

Result<std::vector<Rolled>> Meeting::Round(
    double radius, double tolerance, const std::string& id,
    std::span<const std::vector<Narrowing>> narrowings) const {
  if (!(radius > 0.0)) return kNoRadius;
  if (!narrowings.empty() && narrowings.size() != seams_.size()) {
    return Error{"There are narrowings of other seams"};
  }
  std::vector<Table> tables;
  std::vector<std::pair<std::size_t, Trip>> trips;
  for (std::size_t s = 0; s < seams_.size(); ++s) {
    if (!seams_[s].closed) return kOpen;
    std::span<const Narrowing> near;
    if (!narrowings.empty()) near = narrowings[s];
    for (const Narrowing& narrowing : near) {
      if (!(narrowing.least > 0.0 && narrowing.least <= radius)) return kNoRadius;
      // One that grew by more than it moves could have several sizes where it is.
      if (!(3.0 * (radius - narrowing.least) < narrowing.reach)) return kTooSudden;
    }
    const Table& table = tables.emplace_back(hulls_, tolerance, radius, near);
    // From the middle on, and then between those that were tried: beside an edge or where the hulls
    // bend a ball may not find its way.
    const std::vector<Start>& starts = starts_[s];
    std::optional<Ball> ball;
    for (std::size_t step = std::bit_ceil(starts.size() + 1); step > 1 && !ball; step /= 2) {
      for (std::size_t i = step / 2; i <= starts.size() && !ball; i += step) {
        Ball small;
        for (int n : {0, 1}) small.touch[n].surface = starts[i - 1].surface[n];
        for (int k = 0; k < 4; ++k) small.Number(k) = starts[i - 1].numbers[k];
        table.Look(small);
        if (table.Settle(small, Across(small, small.Way()))) ball = Grown(table, small);
      }
    }
    if (!ball) return kTooLarge;
    if (std::any_of(trips.begin(), trips.end(), [&](const auto& trip) {
          return Passes(trip.second, ball->centre, 2.0 * tolerance);
        })) {
      continue;
    }
    Trip trip = Follow(table, *ball, 1.0);
    if (trip.stopped) return *trip.stopped;
    trips.emplace_back(s, std::move(trip));
  }
  std::vector<Rolled> roundings;
  for (const auto& [s, trip] : trips) {
    auto rounding = Leave(tables[s], trip, id + "/" + std::to_string(roundings.size() + 1));
    if (!rounding) return rounding.error();
    roundings.push_back(*std::move(rounding));
    for (int n : {0, 1}) roundings.back().on[n] = PartsOn(*hulls_[n], n, trip);
  }
  return roundings;
}

}  // namespace setuav::core
