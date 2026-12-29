#include "setuav/core/rolling.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <tuple>
#include <utility>

#include "fill.h"
#include "setuav/core/fit.h"

namespace setuav::core {
namespace {

const Error kTooLarge{"The radius is too large there"};
const Error kOpen{"It runs over an open end"};
const Error kCorner{"It runs into a corner"};
const Error kNoRadius{"There is no such radius"};
const Error kTooSudden{"It gets smaller too suddenly"};

constexpr double kEndless = std::numeric_limits<double>::infinity();

Vec3 Unit(Vec3 a) { return (1.0 / Length(a)) * a; }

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

// How a surface bends along a `way` of length 1 on it: above 0 towards its normal.
double BendAlong(const FacePoint& at, Vec3 way) {
  const auto [u, v] = StepsAlong(at, way);
  return -Dot(u * at.normal_by[0] + v * at.normal_by[1], way);
}

// The same for a hull where it is touched. On a sharp edge it goes over from what the one surface
// has to what the other one has, as the ball turns.
double BendAt(const Hull& hull, const Touch& touch, const Contact& contact, Vec3 way) {
  if (!touch.OnEdge()) return BendAlong(contact, way);
  const Vec3 edge = Unit(contact.place_by[0]);
  const double along = Dot(way, edge), aside = Dot(way, Cross(contact.normal, edge));
  double bends[2];
  for (int n : {0, 1}) {
    const Rim rim = n == 0 ? Rim{touch.surface, touch.side, touch.at[0]} : touch.beyond;
    const Touch on = OnSurface(hull, rim).first;
    const FacePoint face = AtFace(hull.surface(on.surface), on.at[0], on.at[1]);
    bends[n] = BendAlong(face, along * edge + aside * Cross(face.normal, edge));
  }
  return bends[0] + touch.at[1] * (bends[1] - bends[0]);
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
  Vec3 CentreBy(int k) const { return 0.5 * OwnBy(k) + RadiusBy(k) * Out(); }
  Vec3 CentreBy(const Four& by) const {
    return by[0] * CentreBy(0) + by[1] * CentreBy(1) + by[2] * CentreBy(2) + by[3] * CentreBy(3);
  }
  Vec3 PlaceBy(int n, const Four& by) const {
    return by[2 * n] * at[n].place_by[0] + by[2 * n + 1] * at[n].place_by[1];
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

  bool Settle(Ball& ball, const Hold& hold) const;
  std::optional<double> Left(const Ball& ball, int k) const;
  std::optional<Error> Pass(Ball& ball, int k) const;
  bool Slip(Ball& ball, int k) const;

 private:
  void Size(Ball& ball) const;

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
  // The places of two edges that are one may be twice the tolerance apart, and what turns by less
  // than that may move it by once more.
  if (!(Length(ball.centre - centre) <= 3.0 * tolerance_)) return kCorner;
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

std::optional<Table::Obstacle> Table::Struck(const Ball& ball, double within) const {
  std::optional<Obstacle> struck;
  double nearest = ball.radius - within;
  for (int n : {0, 1}) {
    const Hull& hull = *hulls_[n];
    for (const Spot& spot : hull.targets().Near(ball.centre, ball.radius + hull.fineness())) {
      const Surface& surface = hull.surface(spot.surface);
      const auto [u, v] = NearestOn(surface, {spot.u, spot.v}, ball.centre);
      const Vec3 out = ball.centre - surface.At(u, v).place;
      const double far = Length(out);
      if (!(far < nearest)) continue;
      nearest = far;
      struck = Obstacle{n, {spot.surface, {u, v}}};
      // Beside its normal there is an edge that stands out.
      const auto out_of = [&](Vec3 normal) {
        return std::atan2(Length(Cross(normal, out)), Dot(normal, out));
      };
      if (out_of(surface.Normal(u, v)) * ball.radius <= tolerance_) continue;
      for (int side = 0; side < 4; ++side) {
        if ((side < 2 ? u : v) != AcrossAt(surface, side)) continue;
        const Rim rim{spot.surface, side, side < 2 ? v : u};
        const auto beyond = hull.Beyond(rim);
        if (!beyond) continue;
        const Turn turn = TurnOver(hull, rim, *beyond);
        const double share = std::atan2(Dot(out, turn.to), Dot(out, turn.from)) / turn.angle;
        if (!(turn.angle > 0.0 && share >= 0.0 && share <= 1.0)) continue;
        struck->touch = {rim.surface, {rim.along, share}, side, *beyond};
        break;
      }
    }
  }
  return struck;
}

bool Table::Holds(const Ball& ball, Obstacle& obstacle) const {
  Touch touch = obstacle.touch;
  const Surface& surface = hulls_[obstacle.hull]->surface(touch.surface);
  Vec3 place;
  if (touch.OnEdge()) {
    touch.at[0] = NearestAlong(surface, touch.side, touch.at[0], ball.centre);
    place = AtRim(surface, touch.side, touch.at[0]).place;
  } else {
    const auto [u, v] = NearestOn(surface, {touch.at[0], touch.at[1]}, ball.centre);
    touch.at[0] = u;
    touch.at[1] = v;
    place = surface.At(u, v).place;
  }
  if (!(Length(ball.centre - place) < ball.radius - 2.0 * kOnePlace)) return false;
  obstacle.touch = touch;
  return true;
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

struct Trip {
  std::vector<Stretch> stretches;
  std::optional<Error> stopped;  // Why it does not come back to its start.
};

double AwayFrom(Vec3 from, Vec3 to, Vec3 place) {
  const Vec3 way = to - from;
  const double square = Dot(way, way);
  const double part = square > 0.0 ? std::clamp(Dot(place - from, way) / square, 0.0, 1.0) : 0.0;
  return Length(place - from - part * way);
}

bool Passes(const Trip& trip, Vec3 place, double within) {
  for (const Stretch& stretch : trip.stretches) {
    const std::vector<Ball>& balls = stretch.balls;
    for (std::size_t i = 0; i + 1 < balls.size(); ++i) {
      if (AwayFrom(balls[i].centre, balls[i + 1].centre, place) <= within) return true;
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

// Rolls a ball on from `start`, back to there or until it cannot go on; `ahead` is 1 or -1. Each
// step is as long as the ball gets, straight on, to where it is expected.
Trip Follow(const Table& table, const Ball& start, double ahead) {
  const double tolerance = table.tolerance();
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
  const auto comes_to = [&](const Mark& mark, const Ball& next) {
    return mark.left && ball.touch[0].IsLike(mark.ball.touch[0]) &&
           ball.touch[1].IsLike(mark.ball.touch[1]) &&
           AwayFrom(ball.centre, next.centre, mark.ball.centre) <= tolerance;
  };
  std::vector<Ball> without_way;  // As it has been since it last moved.
  while (true) {
    const Vec3 way = ahead * ball.Way();
    const Four by = Rolling(ball, way);
    Ball next;
    double off = 0.0;
    std::optional<int> leaves;
    std::optional<Table::Obstacle> struck;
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
        found = table.Settle(there, Fixed(there, k));
        const double along = Dot(there.centre - ball.centre, way);
        if (!found || !(along < nearest)) continue;
        nearest = along;
        leaves = k;
        next = there;
      }
      if (found) break;
      // In a hollow too narrow for it a ball that touches the bottom gets stuck: it has come upon
      // the other side of that before, if ever so little.
      if (first && ball.radius > 0.0) struck = table.Struck(ball, 2.0 * kOnePlace);
      if (struck) break;
      far *= 0.5;
    }
    if (!struck) {
      if (comes_to(begin, next)) {
        trip.stretches.back().balls.push_back(start);
        break;
      }
      if (comes_to(later, next)) {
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
        moves_up *= 2;
      }
      if (ball.radius > 0.0) struck = table.Struck(ball, tolerance);
    }
    if (struck) {
      trip.stopped = TurnTo(table, trip, *struck, ahead);
      if (trip.stopped) return trip;
      ball = trip.stretches.back().balls.back();
      continue;
    }
    if (!leaves) {
      // It bends away with the square of the step.
      if (off <= 0.25 * tolerance) far *= 2.0;
      continue;
    }
    trip.stopped = table.Pass(ball, *leaves);
    const bool again = std::any_of(without_way.begin(), without_way.end(), [&](const Ball& was) {
      bool like = ball.touch[0].IsLike(was.touch[0]) && ball.touch[1].IsLike(was.touch[1]);
      for (int k = 0; k < 4; ++k) {
        const double moved = (ball.Number(k) - was.Number(k)) * Length(ball.OwnBy(k));
        like = like && std::abs(moved) <= 2.0 * kOnePlace;
      }
      return like;
    });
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

// Where a ball touches both hulls, the normals there, how each hull bends on the way to the other
// place, above 0 towards its normal, and how far the slowest place between them on the ball goes
// while its centre goes a mm. For a ball that turns around an edge that is the edge itself, where
// the lines meet and do not get in each other's way: it counts as 1.
struct Reach {
  double radius;
  Vec3 place[2], normal[2];
  double bend[2];
  double pace;

  double angle() const {
    return std::atan2(Length(Cross(normal[0], normal[1])), Dot(normal[0], normal[1]));
  }
  // Around on the ball.
  double length() const { return radius * angle(); }
  // The way from there to the other place, square to the normal.
  Vec3 Leaving(int n) const { return Unit(Dot(normal[0], normal[1]) * normal[n] - normal[1 - n]); }
};

// The pace of the slowest place between those that a ball touches, by how much slower than its
// centre these two go and the angle between them. The place in a direction `n` is slower by the
// radius times how the way of the centre bends towards `n`, so that along the arc this is a sine.
double SlowestPace(double first, double second, double angle) {
  const double c = std::cos(angle);
  const bool between = second > first * c && first > second * c;
  const double slower =
      between ? std::hypot(first, (second - first * c) / std::sin(angle)) : std::max(first, second);
  return std::clamp(1.0 - slower, 0.0, 1.0);
}

// The lines that balls leave all along a stretch.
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

  std::optional<Reach> At(double at) const {
    const auto ball = BallAt(at);
    if (!ball) return std::nullopt;
    Reach reach{ball->radius,
                {ball->at[0].place, ball->at[1].place},
                {ball->at[0].normal, ball->at[1].normal},
                {},
                0.0};
    const Vec3 way = ball->Way();
    const Four by = Rolling(*ball, way);
    double slower[2];
    for (int n : {0, 1}) {
      reach.bend[n] = BendAt(table_.hull(n), ball->touch[n], ball->at[n], reach.Leaving(n));
      slower[n] = 1.0 - Dot(ball->PlaceBy(n, by), way);
    }
    const bool turns = ball->touch[0].OnEdge() || ball->touch[1].OnEdge();
    reach.pace = turns ? 1.0 : SlowestPace(slower[0], slower[1], reach.angle());
    return reach;
  }

 private:
  std::optional<Ball> BallAt(double at) const {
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
    for (int k = 0; k < 4; ++k) {
      hold.by[k] =
          Dot(ball.CentreBy(k), centre) + Dot(ball.at[k / 2].place_by[k % 2], places[k / 2]);
      hold.at[k] = ball.Number(k);
    }
    if (!table_.Settle(ball, hold)) return std::nullopt;
    return ball;
  }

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
  Turning(const Table& table, const Stretch& stretch)
      : table_(table), balls_(stretch.balls), hull_(*stretch.turns) {
    const Vec3 from = balls_[0].at[hull_].normal, to = balls_[1].at[hull_].normal;
    const Vec3 across = Cross(from, to);
    angle_ = std::atan2(Length(across), Dot(from, to));
    aside_ = Unit(Cross(across, from));
  }

  double length() const { return balls_[0].radius * angle_; }

  std::optional<Reach> At(double at) const {
    const Ball& ball = balls_[0];
    const int other = 1 - hull_;
    const double angle = at / ball.radius;
    Reach reach{ball.radius,
                {ball.at[0].place, ball.at[1].place},
                {ball.at[0].normal, ball.at[1].normal},
                {},
                1.0};
    // Between the two places it goes over from how the hull bends at the one to that at the other.
    double bends[2];
    for (int n : {0, 1}) {
      reach.normal[hull_] = balls_[n].at[hull_].normal;
      bends[n] = BendAt(table_.hull(hull_), balls_[n].touch[hull_], balls_[n].at[hull_],
                        reach.Leaving(hull_));
    }
    reach.bend[hull_] = bends[0] + angle / angle_ * (bends[1] - bends[0]);
    const Vec3 normal = std::cos(angle) * ball.at[hull_].normal + std::sin(angle) * aside_;
    reach.normal[hull_] = normal;
    reach.place[hull_] = ball.centre - ball.radius * normal;
    reach.bend[other] =
        BendAt(table_.hull(other), ball.touch[other], ball.at[other], reach.Leaving(other));
    return reach;
  }

 private:
  const Table& table_;
  const std::vector<Ball>& balls_;
  int hull_;
  double angle_;
  Vec3 aside_;
};

// The line across a rounding, from the second hull to the first one, as a Bézier curve.
using Line = std::array<Vec3, 6>;

// The lines all the way around, in bands one behind the other.
class Loop {
 public:
  template <class Path>
  void Add(Path path, bool on_faces) {
    const double length = path.length();
    bands_.push_back(
        {length_, length, on_faces, [path = std::move(path)](double at) { return path.At(at); }});
    length_ += length;
  }

  std::size_t size() const { return bands_.size(); }

  // Looks how the hulls bend all the way around, at places an eighth of the width of the rounding
  // apart: the weights with which they count in a mean add up to the same within 1e-4 then,
  // wherever that is taken.
  bool Survey() {
    std::vector<Pace> paces;
    for (const Band& band : bands_) {
      auto here = band.at(0.0);
      for (double at = 0.0; here && at < band.length;) {
        const double step = std::min(0.125 * here->length(), band.length - at);
        if (!(at + step > at)) return false;
        const double middle = at + 0.5 * step;
        here = band.at(middle);
        if (!here) break;
        // One that bends away more than the ball does is followed as far as that.
        const double own = 1.0 / here->radius;
        const auto [first, second] = here->bend;
        bends_.push_back(
            {band.start + middle, step, {std::max(first, -own), std::max(second, -own)}});
        paces.push_back({here->pace, own, WideAt(*here)});
        at += step;
      }
      if (!here) return false;
    }
    nearer_ = bends_;
    for (std::size_t i = 0; i < bends_.size(); ++i) {
      double slowest = kEndless, fastest = 0.0;
      Around(bends_[i].at, paces[i].wide, [&](std::size_t near, double) {
        slowest = std::min(slowest, paces[near].pace);
        fastest = std::max(fastest, paces[near].pace);
      });
      const double share = fastest > 0.0 ? slowest / fastest : 0.0;
      for (double& bend : nearer_[i].of) bend = paces[i].own + share * (bend - paces[i].own);
      // More of the way is lost to the turn there than is left of it.
      if (!(paces[i].pace < 0.5 * fastest)) continue;
      const double from = bends_[i].at - paces[i].wide, to = bends_[i].at + paces[i].wide;
      if (!crowds_.empty() && from <= crowds_.back().to) {
        crowds_.back().to = to;
      } else {
        crowds_.push_back({from, to});
      }
    }
    return true;
  }

  // A surface of the rounding, and the band in which it starts.
  struct Piece {
    Surface surface;
    std::size_t band;
    bool crowded;
  };

  // The surfaces all the way around. Where the ball all but stops to turn its lines crowd together,
  // and those that lie farther in than it does run over each other: there one of its own fills the
  // gap, over all bands that it takes, and leaves the hulls and the lines beside it as these do.
  // Beside a jump in how a hull bends there may be none that is smooth. `nearer`, the lines instead
  // follow the hulls only by the share that the slowest place of the ball has of the pace of the
  // fastest one within the width of the rounding, and for the rest the ball.
  Result<std::vector<Piece>> Fitted(double tolerance, bool nearer) {
    if (nearer) {
      bends_ = nearer_;
      crowds_.clear();
    }
    std::vector<Piece> pieces;
    for (std::size_t n = 0; n < bands_.size(); ++n) {
      if (auto error = Fit(n, tolerance, pieces)) return *error;
    }
    const auto goes_on = [&](std::size_t i) {
      return pieces[i].crowded && pieces[(i + pieces.size() - 1) % pieces.size()].crowded;
    };
    std::size_t start = 0;
    while (start < pieces.size() && goes_on(start)) ++start;
    std::rotate(pieces.begin(), pieces.begin() + (start % pieces.size()), pieces.end());
    std::vector<Piece> joined;
    for (const Piece& piece : pieces) {
      if (!joined.empty() && piece.crowded && joined.back().crowded) {
        auto both = Joined(joined.back().surface, piece.surface);
        if (!both) return both.error();
        joined.back().surface = *std::move(both);
      } else {
        joined.push_back(piece);
      }
    }
    for (Piece& piece : joined) {
      if (!piece.crowded) continue;
      auto filled = Filled(piece.surface, tolerance);
      if (!filled) return filled.error();
      piece.surface = *std::move(filled);
    }
    return joined;
  }

 private:
  // Two strips one behind the other as one.
  static Result<Surface> Joined(const Surface& first, const Surface& second) {
    const Basis &from = first.v(), &to = second.v();
    std::vector<double> knots(from.knots().begin(), from.knots().end() - 1);
    for (auto knot = to.knots().begin() + to.degree() + 1; knot != to.knots().end(); ++knot) {
      knots.push_back(from.last() + (*knot - to.first()));
    }
    auto along = Basis::Make(from.degree(), std::move(knots));
    if (!along) return along.error();
    std::vector<Vec3> points = first.points();
    points.insert(points.end(), second.points().begin() + second.u().size(), second.points().end());
    return Surface::Make(first.u(), *std::move(along), std::move(points));
  }

  // Adds the strips of a band, those where the ball all but stops on their own.
  std::optional<Error> Fit(std::size_t n, double tolerance, std::vector<Piece>& pieces) const {
    const Band& band = bands_[n];
    constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
    const auto rows = [&](double at, std::span<Moving> all) {
      const auto line = At(band, at);
      const auto by = at == 0.0 || at == band.length ? PaceAt(band, at) : std::nullopt;
      const Vec3 none{kNone, kNone, kNone};
      for (std::size_t i = 0; i < all.size(); ++i) {
        all[i] = {line ? (*line)[i] : none, by ? (*by)[i] : none};
      }
    };
    std::vector<double> breaks{0.0};
    std::vector<bool> crowded;
    const auto until = [&](double at, bool is) {
      if (!(at > breaks.back())) return;
      breaks.push_back(at);
      crowded.push_back(is);
    };
    for (double around : {-length_, 0.0, length_}) {
      for (const Crowd& crowd : crowds_) {
        until(std::min(crowd.from + around - band.start, band.length), false);
        until(std::min(crowd.to + around - band.start, band.length), band.on_faces);
      }
    }
    until(band.length, false);
    const auto curves = FitTogether(rows, std::vector<double>(6, tolerance), breaks);
    if (!curves) return curves.error();
    std::vector<Vec3> points;
    for (std::size_t j = 0; j < curves->front().points().size(); ++j) {
      for (const Curve& curve : *curves) points.push_back(curve.points()[j]);
    }
    const auto across = Basis::Make(5, {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1});
    if (!across) return across.error();
    const auto strip = Surface::Make(*across, curves->front().basis(), std::move(points));
    if (!strip) return strip.error();
    for (std::size_t i = 0; i < crowded.size(); ++i) {
      auto surface = Between(*strip, breaks[i], breaks[i + 1]);
      if (!surface) return surface.error();
      pieces.push_back({*std::move(surface), n, crowded[i]});
    }
    return std::nullopt;
  }

  struct Band {
    double start, length;
    bool on_faces;  // Whether the ball rolls along there and touches no sharp edge.
    std::function<std::optional<Reach>(double)> at;
  };
  // How both hulls bend at a place of the loop, which stands for a `step` of it.
  struct Bend {
    double at, step, of[2];
  };
  // The pace of the ball there, how it bends itself, and how far to both sides hulls count.
  struct Pace {
    double pace, own, wide;
  };
  // Where the ball all but stops to turn, as around a sharp nose, and the width of the rounding to
  // both sides of that.
  struct Crowd {
    double from, to;
  };

  double WideAt(const Reach& reach) const { return std::min(reach.length(), 0.5 * length_); }

  // All bends less than `wide` from a place of the loop, by their number and how far they are.
  template <class Each>
  void Around(double at, double wide, Each each) const {
    for (double middle : {at - length_, at, at + length_}) {
      auto bend = std::lower_bound(bends_.begin(), bends_.end(), middle - wide,
                                   [](const Bend& b, double least) { return b.at < least; });
      for (; bend != bends_.end() && bend->at < middle + wide; ++bend) {
        each(static_cast<std::size_t>(bend - bends_.begin()), bend->at - middle);
      }
    }
  }

  // The line at a place of a band. It leaves both hulls as they bend, at the pace at which it would
  // go around on the ball. What counts is how they bend in the mean as far to both sides as it is
  // long: so it has no jump where they do. The weight has two derivatives without one.
  std::optional<Line> At(const Band& band, double at) const {
    const auto reach = band.at(at);
    if (!reach) return std::nullopt;
    const double length = reach->length(), wide = WideAt(*reach);
    double sum = 0.0, bends[2] = {};
    Around(band.start + at, wide, [&](std::size_t i, double off) {
      const double far = off / wide, left = 1.0 - far * far;
      const double weight = bends_[i].step * left * left * left;
      sum += weight;
      for (int n : {0, 1}) bends[n] += weight * bends_[i].of[n];
    });
    Line line;
    for (int n : {0, 1}) {
      const Vec3 way = length * reach->Leaving(n);
      const Vec3 turning = (length * length * bends[n] / sum) * reach->normal[n];
      const auto from = [&](int i) -> Vec3& { return line[n == 1 ? i : 5 - i]; };
      // Its place there, and its first and second derivative.
      from(0) = reach->place[n];
      from(1) = reach->place[n] + 0.2 * way;
      from(2) = reach->place[n] + 0.4 * way + 0.05 * turning;
    }
    return line;
  }

  // How the line changes along a band at one of its ends, from three places there. The step is the
  // one that leaves the least error (Press et al., Numerical Recipes, 3rd edition, 5.7).
  std::optional<Line> PaceAt(const Band& band, double at) const {
    const double step =
        (at > 0.0 ? -1.0 : 1.0) * band.length * std::cbrt(std::numeric_limits<double>::epsilon());
    const auto here = At(band, at), next = At(band, at + step), third = At(band, at + 2.0 * step);
    if (!here || !next || !third) return std::nullopt;
    Line by;
    for (int i = 0; i < 6; ++i) {
      by[i] = (0.5 / step) * (4.0 * (*next)[i] - 3.0 * (*here)[i] - (*third)[i]);
    }
    return by;
  }

  std::vector<Band> bands_;
  double length_ = 0.0;
  std::vector<Bend> bends_;   // In their order.
  std::vector<Bend> nearer_;  // The same nearer to the ball, where its lines crowd together.
  std::vector<Crowd> crowds_;
};

Result<Rolled> Leave(const Table& table, const Trip& trip, const std::string& id, bool nearer) {
  Rolled rounding;
  Loop loop;
  std::vector<std::array<bool, 2>> all_turns;
  const auto add = [&](auto path, std::array<bool, 2> turns, bool on_faces) {
    if (!(path.length() > kOnePlace)) return;
    all_turns.push_back(turns);
    loop.Add(std::move(path), on_faces);
  };
  for (const Stretch& stretch : trip.stretches) {
    const std::vector<Ball>& balls = stretch.balls;
    if (stretch.turns) {
      add(Turning(table, stretch), {false, false}, false);
    } else if (balls.size() > 1) {
      const std::array<bool, 2> turns{balls[0].touch[1].OnEdge(), balls[0].touch[0].OnEdge()};
      add(Way(table, balls), turns, !turns[0] && !turns[1]);
    }
  }
  if (loop.size() == 0 || !loop.Survey()) return kTooLarge;
  const auto fitted = loop.Fitted(table.tolerance(), nearer);
  if (!fitted) return kTooLarge;
  std::vector<Surface> surfaces;
  for (const Loop::Piece& piece : *fitted) {
    surfaces.push_back(piece.surface);
    rounding.turns.push_back(all_turns[piece.band]);
  }
  // Each one starts where the one before it ends, to the last digit.
  for (std::size_t n = 0; n < surfaces.size(); ++n) {
    const Surface& after = surfaces[(n + 1) % surfaces.size()];
    if (after.u() != surfaces[n].u()) continue;
    const std::vector<Vec3>& next = after.points();
    std::vector<Vec3> points = surfaces[n].points();
    std::copy_n(next.begin(), 6, points.end() - 6);
    auto closing = Surface::Make(surfaces[n].u(), surfaces[n].v(), std::move(points));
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
  for (const Crossing& crossing : table.hull(0).targets().Cross(table.hull(1).targets())) {
    Ball ball;
    ball.touch[0] = {crossing.first.surface, {crossing.first.u, crossing.first.v}};
    ball.touch[1] = {crossing.second.surface, {crossing.second.u, crossing.second.v}};
    table.Look(ball);
    // Two triangles may cross where the surfaces do not, and those beside them where they do.
    if (!table.Settle(ball, Across(ball, ball.Way()))) continue;
    bool inside = true;
    for (int k = 0; k < 4; ++k) inside = inside && !table.Left(ball, k);
    if (!inside) continue;
    if (std::any_of(trips.begin(), trips.end(),
                    [&](const Trip& trip) { return Passes(trip, ball.centre, 2.0 * tolerance); })) {
      continue;
    }
    Trip trip = Follow(table, ball, 1.0);
    if (trip.stopped && trip.stopped->message != kOpen.message) return *trip.stopped;
    if (trip.stopped) {
      Trip back = Follow(table, ball, -1.0);
      if (!back.stopped || back.stopped->message != kOpen.message) {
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
  // All in the same way: those on both sides of an aircraft are alike.
  const auto leave = [&](bool nearer) -> Result<std::vector<Rolled>> {
    std::vector<Rolled> roundings;
    for (const auto& [s, trip] : trips) {
      const std::string own = id + "/" + std::to_string(roundings.size() + 1);
      auto rounding = Leave(tables[s], trip, own, nearer);
      if (!rounding) return rounding.error();
      roundings.push_back(*std::move(rounding));
    }
    return roundings;
  };
  auto roundings = leave(false);
  return roundings ? std::move(roundings) : leave(true);
}

}  // namespace setuav::core
