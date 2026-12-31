#include "setuav/airframe/tangent_root.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

#include "../core/placed.h"
#include "carried.h"
#include "setuav/core/fit.h"

namespace setuav::airframe {
namespace {

using namespace core;

// What shapes the root, as it was before there was a kernel.
//
// How much of the body ahead of and behind the wing it may take, and how much of the space between
// two roots that follow each other: the front one spreads to the rear more.
constexpr double kRoom = 0.65, kRoomBehind = 0.7, kRoomAhead = 0.25;
// How much of the angle between two roots side by side each may take, and the most of it.
constexpr double kRoomBeside = 0.45, kMostBeside = 1.3;
// How far it goes with a change that would lead out of its room: the power that this is held with,
// and from how many times the room on it hardly goes on.
constexpr double kHeldPower = 4.0, kFull = 1.5;
// From where to where along the section, from its front to its rear, the spread to the front fades
// out, that beside it does, and that to the rear comes in.
constexpr double kFrontEnds = 0.45, kBesideFades = 0.35, kRearStarts = 0.25;
// How many of the places around the spread is evened out over, and how many times that to each side
// is looked at; and from which part of the way to the trailing edge on it is as it was.
constexpr double kEven = 64.0 / 36.0, kEvenEnds = 2.5, kEdgeStarts = 0.85;
// The steps along the body by which its direction and its bend are taken: mm, and of its radius.
constexpr double kStep = 3.0, kStepOfRadius = 0.15;
// How long the skin holds the directions it starts and ends with: of the way between its ends; and
// no longer than this part of the radius that the body bends with, or of the way back.
constexpr double kHold = 0.17, kHoldOfBend = 0.5;
// What it is looked at for folds by: rows from the body to the wing, and the least width, in mm.
constexpr int kLooked = 32;
constexpr double kNoWidth = 0.02;
// How many times what it reaches is halved to find how far it can.
constexpr int kHalvings = 5;

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
constexpr Vec3 kUnknown{kNone, kNone, kNone};
constexpr Vec3 kBack{1.0, 0.0, 0.0};
constexpr double kTurn = 2.0 * std::numbers::pi;

const char* const kDoesNotMeet = "The wing's root does not run into the body all around";

// `a` with a length of 1; 0 if it has none.
Vec3 Unit(Vec3 a) {
  const double length = Length(a);
  return length > 0.0 ? (1.0 / length) * a : Vec3{};
}

// From 0 to 1 along with `share`, without a jump in its bend.
double Eased(double share) {
  const double s = std::clamp(share, 0.0, 1.0);
  return s * s * s * (10.0 - 15.0 * s + 6.0 * s * s);
}

// `change` brought within `room` without a corner.
double Held(double change, double room) {
  if (!(room > 0.0)) return 0.0;
  return change / std::pow(1.0 + std::pow(std::abs(change) / room, kHeldPower), 1.0 / kHeldPower);
}

// Up the trailing edge from 1, where the skin ends, to 2, where it starts.
Vec3 On(const Curve& curve, double u) {
  if (u <= 1.0) return curve.At(u).place;
  const Vec3 from = curve.points().back(), to = curve.points().front();
  return u == 2.0 ? to : from + (u - 1.0) * (to - from);
}

// `angle` a whole number of turns on, as near to `other` as can be.
double NextTo(double other, double angle) {
  return angle + kTurn * std::round((other - angle) / kTurn);
}

// The stretch of `body` that a root at `own` may take beside those at `others`.
Result<Footprint> RoomFor(const Footprint& own, const Host& body,
                          std::span<const Footprint> others) {
  Footprint room{own.front - kRoom * (own.front - body.start()),
                 own.rear + kRoom * (body.end() - own.rear), own.low - kMostBeside,
                 own.high + kMostBeside};
  const auto turned = [](double angle) { return angle - kTurn * std::floor(angle / kTurn); };
  for (const Footprint& other : others) {
    if (other.front >= own.rear) {
      room.rear = std::min(room.rear, own.rear + kRoomBehind * (other.front - own.rear));
    } else if (other.rear <= own.front) {
      room.front = std::max(room.front, own.front - kRoomAhead * (own.front - other.rear));
    } else {
      const double over = turned(other.low - own.high), under = turned(own.low - other.high);
      if (over + under > kTurn) return Error{"The roots of two wings meet on the body"};
      room.high = std::min(room.high, own.high + kRoomBeside * over);
      room.low = std::max(room.low, own.low - kRoomBeside * under);
    }
  }
  return room;
}

}  // namespace

// ---- The wing on its body

// The `u` of the places around a section, `upper` being that of the trailing edge of its upper
// side.
std::array<double, TangentRoot::kRing> TangentRoot::Around(double upper) {
  std::array<double, kRing> around{};
  for (int i = 0; i < kRing; ++i) {
    const int from = std::max(std::abs(i - kNose) - 1, 0);  // The nose.
    const double root = std::sin(0.5 * std::numbers::pi * from / (kSide - 1));
    around[i] = (i < kNose ? upper : -upper) * root;
  }
  return around;
}

// Where the wing, run straight on from its section `edge`, meets the body.
Result<std::vector<TangentRoot::Root>> TangentRoot::MeetingOf(const WingEdge& edge,
                                                              const Host& body,
                                                              const Matrix& to_body) {
  std::vector<Root> ring;
  const double upper = edge.way.At(0.0).place.y < 0.0 ? -1.0 : 1.0;
  for (double u : Around(upper)) {
    Root root{};
    root.u = u;
    const Vec3 outer = PlacedBy(to_body, edge.section.At(u).place);
    const Vec3 inward = -Unit(TurnedBy(to_body, edge.way.At(u).place));
    const auto way = body.Entry(outer, inward);
    if (!way) return Error{kDoesNotMeet};
    root.way = *way;
    root.place = outer + *way * inward;
    const auto angle = body.AngleOf(root.place);
    if (!angle) return Error{kDoesNotMeet};
    root.x = root.place.x;
    root.angle = ring.empty() ? *angle : NextTo(ring.back().angle, *angle);
    ring.push_back(root);
  }
  return ring;
}

Result<Standing> Standing::Of(const Part& wing, const Host& body, const Matrix& to_body,
                              double tolerance) {
  std::optional<double> first, last;
  for (const Patch& patch : wing.patches) {
    if (patch.surface.u().first() != -1.0) continue;
    if (!first) first = patch.surface.v().first();
    last = patch.surface.v().last();
  }
  if (!first) return Error{wing.id + " is no lifting surface"};
  const auto comes_in = [&](double v) {
    const WingEdge edge = *EdgeOf(wing, v);
    const auto around = TangentRoot::Around(1.0);
    return std::any_of(around.begin(), around.end(), [&](double u) {
      return body.Inside(PlacedBy(to_body, edge.section.At(u).place));
    });
  };
  Standing standing;
  standing.tip_ = *last;
  standing.clear_ = *first;
  // The last of some places along it that is not clear of the body, and then between that and the
  // next one.
  constexpr int kPlaces = 32;
  const auto at = [&](int i) { return *first + (*last - *first) * i / kPlaces; };
  int within = kPlaces;
  while (within >= 0 && !comes_in(at(within))) --within;
  if (within == kPlaces) {
    return Error{comes_in(at(0)) ? "The wing does not come out of the body"
                                 : "The wing meets the body with its tip, not with its root"};
  }
  if (within >= 0) {
    double inner = at(within), outer = at(within + 1);
    while (outer - inner > tolerance) {
      const double middle = 0.5 * (inner + outer);
      (comes_in(middle) ? inner : outer) = middle;
    }
    standing.clear_ = outer;
  }
  const auto ring = TangentRoot::MeetingOf(*EdgeOf(wing, standing.clear_), body, to_body);
  if (!ring) return ring.error();
  const auto range = [&](auto of) {
    const auto [least, most] = std::minmax_element(
        ring->begin(), ring->end(), [&](const auto& a, const auto& b) { return a.*of < b.*of; });
    return std::pair((*least).*of, (*most).*of);
  };
  const auto [front, rear] = range(&TangentRoot::Root::x);
  const auto [low, high] = range(&TangentRoot::Root::angle);
  standing.footprint_ = {front, rear, low, high};
  standing.gap_ = range(&TangentRoot::Root::way).first;
  return standing;
}

double Standing::Outside(double distance) const {
  return clear_ + std::min(std::max(distance - gap_, 0.0), 0.5 * (tip_ - clear_));
}

// ---- The root

Result<TangentRoot> TangentRoot::Of(const Part& wing, double begins,
                                    std::shared_ptr<const Host> body, const Matrix& to_body,
                                    const Footprint& own, std::span<const Footprint> others) {
  auto edge = EdgeOf(wing, begins);
  if (!edge) return edge.error();
  auto room = RoomFor(own, *body, others);
  if (!room) return room.error();
  auto ring = MeetingOf(*edge, *body, to_body);
  if (!ring) return ring.error();
  double mean = 0.0;
  for (const Root& root : *ring) mean += root.angle / kRing;
  const double turned = NextTo(0.5 * (room->low + room->high), mean) - mean;
  for (Root& root : *ring) {
    root.angle += turned;
    const auto on = body->At(root.x, root.angle);
    if (!on) return Error{kDoesNotMeet};
    root.normal = on->normal;
    root.turning = body->Turning(root.x, *on);
  }
  TangentRoot root(*std::move(edge), std::move(body), to_body, *room);
  root.ring_ = *std::move(ring);
  return root;
}

// The way that each place of the root line spreads over the body, mm.
std::array<Vec3, TangentRoot::kRing> TangentRoot::SpreadOf(const Reach& reach) const {
  const auto by_x = [](const Root& a, const Root& b) { return a.x < b.x; };
  const auto [front, rear] = std::minmax_element(ring_.begin(), ring_.end(), by_x);
  const auto nose = static_cast<int>(front - ring_.begin());
  const double length = rear->x - front->x;
  // Which way around the body the line runs, to tell outside from inside.
  double area = 0.0;
  for (int i = 0; i < kRing; ++i) {
    const Root &here = ring_[i], &next = ring_[(i + 1) % kRing];
    area += here.x * next.angle - next.x * here.angle;
  }
  const double outside = area < 0.0 ? -1.0 : 1.0;
  std::array<Vec3, kRing> raw, spread;
  for (int i = 0; i < kRing; ++i) {
    const double share = length > 0.0 ? (ring_[i].x - front->x) / length : 0.0;
    const double back = reach.rear * Eased((share - kRearStarts) / (1.0 - kRearStarts)) -
                        reach.front * (1.0 - Eased(share / kFrontEnds));
    raw[i] = back * kBack;
    if (i == 0 || i + 1 == kRing) continue;  // The trailing edge spreads along the body only.
    const Vec3 along = ring_[i + 1].place - ring_[i - 1].place;
    const double beside = (i <= nose ? reach.top : reach.bottom) *
                          (1.0 - Eased((share - kBesideFades) / (1.0 - kBesideFades)));
    raw[i] += (outside * beside) * Unit(Cross(ring_[i].normal, along));
  }
  const int around = static_cast<int>(std::ceil(kEvenEnds * kEven));
  for (int i = 0; i < kRing; ++i) {
    double all = 0.0;
    for (int k = -around; k <= around; ++k) {
      const double weight = std::exp(-0.5 * (k / kEven) * (k / kEven));
      all += weight;
      spread[i] += weight * raw[std::clamp(i + k, 0, kRing - 1)];
    }
    const double from_nose = std::abs(i - nose) / static_cast<double>(std::max(nose, 1));
    const double as_it_was = Eased((from_nose - kEdgeStarts) / (1.0 - kEdgeStarts));
    spread[i] = ((1.0 - as_it_was) / all) * spread[i] + as_it_was * raw[i <= nose ? 0 : kRing - 1];
  }
  return spread;
}

Result<TangentRoot::Lines> TangentRoot::LinesOf(const Reach& reach) const {
  const std::array<Vec3, kRing> spread = SpreadOf(reach);
  std::vector<double> at;
  std::vector<Vec3> to, by;
  for (int n = 0; n < kRing; ++n) {
    const int i = upper() > 0.0 ? kRing - 1 - n : n;  // As `u` grows.
    if (std::abs(i - kNose) == 1) continue;
    const Root& root = ring_[i];
    const double square = Dot(root.turning, root.turning);
    const double along = spread[i].x;
    const double onward = square > 0.0 ? Dot(spread[i], root.turning) / square : 0.0;
    by.push_back({Held(along, along < 0.0 ? root.x - room_.front : room_.rear - root.x),
                  Held(onward, onward < 0.0 ? root.angle - room_.low : room_.high - root.angle),
                  0.0});
    to.push_back(Vec3{root.x, root.angle, 0.0} + by.back());
    const auto landed = LandedAt(to.back(), by.back());
    if (!landed) return Error{"The body is open where the wing's root would land"};
    const Vec3 outer = PlacedBy(to_body_, edge_.section.At(root.u).place);
    const double bend = Length(landed->bend);
    const double most = bend > 0.0 ? std::min(1.0 / bend, landed->back) : landed->back;
    to.back().z = std::min(kHold * Length(outer - landed->place), kHoldOfBend * most);
    at.push_back(root.u);
  }
  const auto basis = Basis::Through(3, at);
  if (!basis) return basis.error();
  auto to_line = Interpolate(*basis, at, to);
  if (!to_line) return to_line.error();
  auto by_line = Interpolate(*basis, at, by);
  if (!by_line) return by_line.error();
  return Lines{*std::move(to_line), *std::move(by_line)};
}

// The straight way back on the unrolled body, by three places on it.
std::optional<TangentRoot::Landed> TangentRoot::LandedAt(Vec3 to, Vec3 by) const {
  const auto here = body_->At(to.x, to.y);
  if (!here) return std::nullopt;
  const double back = std::hypot(by.x, here->radius * by.y);
  if (!(back > 0.0)) return Landed{here->place, {}, {}, 0.0};
  const double step = std::min(kStep, kStepOfRadius * here->radius), per = step / back;
  const auto near = body_->At(to.x - per * by.x, to.y - per * by.y);
  const auto far = body_->At(to.x - 2.0 * per * by.x, to.y - 2.0 * per * by.y);
  if (!near || !far) return std::nullopt;
  const Vec3 slope = (0.5 / step) * (4.0 * near->place - far->place - 3.0 * here->place);
  const Vec3 bend = (1.0 / (step * step)) * (far->place - 2.0 * near->place + here->place);
  const double speed = Length(slope);
  if (!(speed > 0.0)) return Landed{here->place, {}, {}, back};
  const Vec3 way = (1.0 / speed) * slope, own = (1.0 / (speed * speed)) * bend;
  return Landed{here->place, way, own - Dot(own, way) * way, back};
}

std::optional<TangentRoot::Rows> TangentRoot::RowsAt(const Lines& lines, double u) const {
  const Vec3 to = On(lines.to, u), outer = On(edge_.section, u);
  const auto landed = LandedAt(to, On(lines.by, u));
  if (!landed) return std::nullopt;
  const Matrix from_body = Undoing(to_body_);
  const Vec3 start = PlacedBy(from_body, landed->place);
  const Vec3 way = TurnedBy(from_body, landed->way), bend = TurnedBy(from_body, landed->bend);
  const Vec3 inward = -Unit(On(edge_.way, u));
  const double held = to.z, hold = kHold * Length(outer - start);
  // The last point of the body's half makes a curve of degree five bend as the body does.
  return Rows{start,
              start + held * way,
              start + (2.0 * held) * way + (1.25 * held * held) * bend,
              outer + (2.0 * hold) * inward,
              outer + hold * inward,
              outer};
}

Result<bool> TangentRoot::Folds(const Reach& reach) const {
  const auto lines = LinesOf(reach);
  if (!lines) return lines.error();
  std::vector<std::array<Vec3, kLooked>> strips;
  for (const Root& root : ring_) {
    const auto rows = RowsAt(*lines, root.u);
    if (!rows) return Error{"The body is open where the wing's root would land"};
    strips.emplace_back();
    for (int j = 0; j < kLooked; ++j) {
      const double t = 0.5 * (1.0 - std::cos(std::numbers::pi * j / (kLooked - 1))), s = 1.0 - t;
      Rows left = *rows;  // De Casteljau.
      for (std::size_t count = left.size() - 1; count > 0; --count) {
        for (std::size_t k = 0; k < count; ++k) left[k] = s * left[k] + t * left[k + 1];
      }
      strips.back()[j] = left[0];
    }
  }
  for (std::size_t i = 0; i + 1 < strips.size(); ++i) {
    Vec3 before;
    bool was_wide = false;
    for (int j = 0; j + 1 < kLooked; ++j) {
      const Vec3 across = strips[i + 1][j] - strips[i][j];
      const Vec3 normal = Cross(strips[i][j + 1] - strips[i][j], across);
      const bool wide = Length(across) > kNoWidth;
      if (wide && was_wide && Dot(normal, before) < 0.0) return true;
      before = normal;
      was_wide = wide;
    }
  }
  return false;
}

Result<double> TangentRoot::Share(const Reach& reach) const {
  const auto folds = [&](double share) {
    return Folds(
        {share * reach.front, share * reach.rear, share * reach.top, share * reach.bottom});
  };
  const auto all = folds(1.0);
  if (!all) return all.error();
  if (!*all) return 1.0;
  double low = 0.0, high = 1.0;
  for (int i = 0; i < kHalvings; ++i) {
    const double middle = 0.5 * (low + high);
    const auto found = folds(middle);
    if (!found) return found.error();
    (*found ? high : low) = middle;
  }
  if (low == 0.0) return Error{"The wing's root is too thick for the body to land on"};
  return low;
}

Result<std::vector<Vec3>> TangentRoot::Landing(const Reach& reach,
                                               std::span<const double> u) const {
  const auto lines = LinesOf(reach);
  if (!lines) return lines.error();
  const Matrix from_body = Undoing(to_body_);
  std::vector<Vec3> places;
  for (double at : u) {
    const Vec3 to = On(lines->to, at);
    const auto on = body_->At(to.x, to.y);
    if (!on) return Error{"The body is open where the wing's root would land"};
    places.push_back(PlacedBy(from_body, on->place));
  }
  return places;
}

std::array<TangentRoot::Pulled, 4> TangentRoot::MostPulled() const {
  const auto by_x = [](const Root& a, const Root& b) { return a.x < b.x; };
  const auto [front, rear] = std::minmax_element(ring_.begin(), ring_.end(), by_x);
  const double beside = front->x + kBesideFades * (rear->x - front->x);
  const auto nearer = [&](const Root& a, const Root& b) {
    return std::abs(a.x - beside) < std::abs(b.x - beside);
  };
  const Root &nose = *front, &tail = ring_.front(),
             &top = *std::min_element(ring_.begin(), front, nearer),
             &bottom = *std::min_element(front, ring_.end(), nearer);
  const auto around = [&](const Root& root) {
    const auto on = body_->At(root.x, root.angle);
    const double left = std::min(root.angle - room_.low, room_.high - root.angle);
    return on ? kFull * on->radius * left : 0.0;
  };
  return {{{nose.u, kFull * (nose.x - room_.front)},
           {tail.u, kFull * (room_.rear - tail.x)},
           {top.u, around(top)},
           {bottom.u, around(bottom)}}};
}

Result<Part> TangentRoot::Build(const Reach& reach, double tolerance, const std::string& id) const {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  const auto lines = LinesOf(reach);
  if (!lines) return lines.error();
  constexpr std::size_t kRows = std::tuple_size_v<Rows>;
  const auto fit = [&](std::vector<double> breaks) {
    return FitTogether(
        [&](double u, std::span<Moving> all) {
          const auto rows = RowsAt(*lines, u);
          for (std::size_t k = 0; k < all.size(); ++k) {
            all[k] = {rows ? (*rows)[k] : kUnknown, kUnknown};
          }
        },
        std::vector<double>(kRows, tolerance), std::move(breaks));
  };
  const Basis along = *Basis::Make(5, {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1});
  const auto patch = [&](const std::string& name, const Basis& across,
                         const std::vector<std::vector<Vec3>>& rows) {
    std::vector<Vec3> points;
    for (const std::vector<Vec3>& row : rows) points.insert(points.end(), row.begin(), row.end());
    // As many points as the bases ask for, all of them made here.
    return Patch{name, *Surface::Make(across, along, std::move(points))};
  };
  const auto rows_of = [](const std::vector<Curve>& curves) {
    std::vector<std::vector<Vec3>> rows;
    for (const Curve& curve : curves) rows.push_back(curve.points());
    return rows;
  };

  const auto skin = fit(edge_.section.basis().Breaks());
  if (!skin) return skin.error();
  std::vector<std::vector<Vec3>> rows = rows_of(*skin);
  const std::vector<Vec3>& section = edge_.section.points();
  const bool open = section.front() != section.back();
  Part part;
  part.id = id;
  part.ends = {End::kJoined, End::kJoined};
  std::vector<Vec3> front, rear;
  for (std::size_t k = 0; k < rows.size(); ++k) {
    if (!open) rows[k].back() = rows[k].front();
    front.push_back((*skin)[k].At(0.0).place);
    rear.push_back(0.5 * (rows[k].front() + rows[k].back()));
  }
  const std::string name = id + "/skin", edge = id + "/trailing";
  part.patches.push_back(patch(name, skin->front().basis(), rows));
  if (open) {
    const auto wall = fit({1.0, 2.0});
    if (!wall) return wall.error();
    std::vector<std::vector<Vec3>> up = rows_of(*wall);
    for (std::size_t k = 0; k < up.size(); ++k) {
      up[k].front() = rows[k].back();
      up[k].back() = rows[k].front();
    }
    part.patches.push_back(patch(edge, wall->front().basis(), up));
    part.edges = {{{name + ":u1", edge + ":u0"}, true}, {{edge + ":u1", name + ":u0"}, true}};
  } else {
    part.edges = {{{name + ":u1", name + ":u0"}, true}};
  }
  part.skeleton.lines = {{"leading_edge", *Curve::Make(along, std::move(front))},
                         {"trailing_edge", *Curve::Make(along, std::move(rear))}};
  return part;
}

}  // namespace setuav::airframe
