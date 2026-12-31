#include "setuav/airframe/lines_body.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

#include "../core/root.h"
#include "../core/rounding.h"
#include "course.h"
#include "outline.h"
#include "setuav/core/fit.h"

namespace setuav::airframe {
namespace {

using namespace core;

// How far in the corner of an ellipse lies from that of the box around it, on the way to the
// middle.
constexpr double kEllipseCorner = 1.0 - 0.5 * std::numbers::sqrt2;

// How far out a corner lies on the way from the middle to that of the box.
double CornerOf(double roundness) { return 1.0 - kEllipseCorner * roundness / 100.0; }

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
constexpr Vec3 kUnknown{kNone, kNone, kNone};

// A value over the length, and how it changes along `v`.
struct Moved {
  double value, along;
};

// The super-ellipse of an exponent that changes along `v`, in the direction `way` seen from its
// middle, for one as wide as high of half size 1: how far out it is there, how that changes with
// the direction as this turns by `turn`, along `v`, and both.
struct Reach {
  double out, u, v, uv;
};

Reach ReachOf(Planar way, Planar turn, Moved roundness, bool flat) {
  // It is one over the farther of both sides and a power of the share that the nearer one has of
  // it, so nothing gets too large. At the very corner a `flat` one goes on from it across the body.
  const bool beside =
      std::abs(way.y) > std::abs(way.z) || (std::abs(way.y) == std::abs(way.z) && !flat);
  const double most = std::max(std::abs(way.y), std::abs(way.z));
  const double grows =
      beside ? std::copysign(1.0, way.y) * turn.y : std::copysign(1.0, way.z) * turn.z;
  const double corner = CornerOf(roundness.value);
  if (corner == 1.0) {
    // A box. Its corners start to be round at once, which no number says.
    const double none = roundness.along == 0.0 ? 0.0 : kNone;
    return {1.0 / most, -grows / (most * most), none, none};
  }
  const double n = ExponentOf(roundness.value);
  const double least = beside ? std::abs(way.z) : std::abs(way.y);
  const double shrinks =
      beside ? std::copysign(1.0, way.z) * turn.z : std::copysign(1.0, way.y) * turn.y;
  const double share = least / most, log = share > 0.0 ? std::log(share) : 0.0;
  const double before = std::pow(share, n - 1.0), power = std::pow(share, n), sum = 1.0 + power;
  const double out = 1.0 / (most * std::pow(sum, 1.0 / n));
  // How the logarithm of what the reach is one over changes with the direction, and with `n`.
  const double turned = (grows + before * shrinks) / (most * sum);
  const double by_n = std::log(sum) / (n * n) - power * log / (n * sum);
  const double turned_by_n = log * (before * shrinks - power * grows) / (most * sum * sum);
  // From n = -ln 2 / ln(corner).
  const double logged = std::log(corner);
  const double n_along =
      std::numbers::ln2 / (corner * logged * logged) * (-kEllipseCorner / 100.0) * roundness.along;
  return {out, -out * turned, out * by_n * n_along, -out * (by_n * turned + turned_by_n) * n_along};
}

// A place of a section around its middle, for one as wide as high of half size 1, and how it moves
// along `u`, along `v` and by both.
struct Around {
  Planar place, u, v, uv;
};

// The same super-ellipse where it caves in, with an exponent up to 1. Seen from its middle it would
// leave its corners on the axes at a speed that has no end, so its places are those that face the
// straight line between these: that has a share of each axis, to which the exponent belongs.
Around Hollow(Planar way, Planar turn, Moved roundness) {
  const double y = std::abs(way.y), z = std::abs(way.z), both = y + z;
  const double turned =
      (std::copysign(1.0, way.y) * turn.y * z - std::copysign(1.0, way.z) * turn.z * y) /
      (both * both);
  // One over the exponent, from n = -ln 2 / ln(corner).
  const double corner = CornerOf(roundness.value), power = -std::log2(corner);
  const double more = kEllipseCorner / 100.0 * roundness.along / (corner * std::numbers::ln2);
  struct Side {
    double at, u, v, uv;
  };
  const auto side = [&](double share, double by) {
    const double log = share > 0.0 ? std::log(share) : 0.0;
    const double at = std::pow(share, power), steep = std::pow(share, power - 1.0);
    return Side{at, power * steep * by, at * log * more, steep * by * (1.0 + power * log) * more};
  };
  const Side a = side(y / both, turned), b = side(z / both, -turned);
  const double to_y = std::copysign(1.0, way.y), to_z = std::copysign(1.0, way.z);
  return {{to_y * a.at, to_z * b.at},
          {to_y * a.u, to_z * b.u},
          {to_y * a.v, to_z * b.v},
          {to_y * a.uv, to_z * b.uv}};
}

Around Bulging(Planar way, Planar turn, Moved roundness, bool flat) {
  const Reach reach = ReachOf(way, turn, roundness, flat);
  return {reach.out * way, reach.out * turn + reach.u * way, reach.v * way,
          reach.v * turn + reach.uv * way};
}

// The roundness of a diamond, and a round number next to it: its sides cave in only where one of
// the sections beside says so.
constexpr double kDiamond = 50.0 / kEllipseCorner;
constexpr double kStraight = 170.0;

// Where `line` goes through `value`.
std::vector<double> Crossings(const Line& line, double value) {
  std::vector<double> found;
  const std::vector<LinePoint>& points = line.points();
  for (std::size_t i = 0; i + 1 < points.size(); ++i) {
    const Arm after = *line.After(i), before = *line.Before(i + 1);
    const double x[] = {points[i].x, points[i].x + after.x, points[i + 1].x + before.x,
                        points[i + 1].x};
    const double y[] = {points[i].value - value, points[i].value + after.value - value,
                        points[i + 1].value + before.value - value, points[i + 1].value - value};
    const auto at = [](const double (&of)[4], double t) {
      const double s = 1.0 - t;
      return Sloped{s * s * s * of[0] + 3.0 * s * t * (s * of[1] + t * of[2]) + t * t * t * of[3],
                    3.0 * (s * s * (of[1] - of[0]) + 2.0 * s * t * (of[2] - of[1]) +
                           t * t * (of[3] - of[2]))};
    };
    // It turns where its slope, a s² + 2 b s t + c t², is 0; between those it rises or falls.
    const double a = y[1] - y[0], b = y[2] - y[1], c = y[3] - y[2];
    std::vector<double> turns{0.0};
    if (const double root = b * b - a * c; root > 0.0) {
      const double far = -(b + std::copysign(std::sqrt(root), b));
      for (const auto& [s, t] : {std::pair(far, a), std::pair(c, far)}) {
        if (s * t > 0.0) turns.push_back(t / (s + t));
      }
    }
    turns.push_back(1.0);
    std::sort(turns.begin(), turns.end());
    for (std::size_t n = 0; n + 1 < turns.size(); ++n) {
      const double from = at(y, turns[n]).value, to = at(y, turns[n + 1]).value;
      if (!(from * to < 0.0)) continue;
      const double way = from < 0.0 ? 1.0 : -1.0;
      const auto rising = [&](double t) {
        const Sloped here = at(y, t);
        return Sloped{way * here.value, way * here.slope};
      };
      found.push_back(
          at(x, RootOf(rising, turns[n], turns[n + 1], 0.5 * (turns[n] + turns[n + 1]))).value);
    }
  }
  return found;
}

// The width, the heights over and under where it is that wide, and the corners of a body where its
// length is at some pace.
struct Cross {
  double x, x_along;
  Moved half_width, over, under, waist, top_roundness, bottom_roundness;
};

class Builder {
 public:
  Builder(const LinesBody& body, double tolerance, const std::string& id)
      : lines_{&body.top,   &body.bottom,        &body.side,
               &body.waist, &body.top_roundness, &body.bottom_roundness},
        body_(body),
        tolerance_(tolerance) {
    part_.id = id;
  }

  Result<Part> Build() {
    if (auto error = Divide()) return *error;
    const std::vector<Band>& bands = course_.bands();
    auto patches = FitPatches(
        strips_, bands, [this](std::size_t band, double v) { return At(band, v); }, tolerance_);
    if (closed_) return *closed_;
    if (!patches) return patches.error();
    for (std::size_t i = 0; i < patches->size(); ++i) {
      part_.patches.push_back(
          {PatchOf(i / strips_.size(), i % strips_.size()), std::move((*patches)[i])});
    }
    for (std::size_t band = 0; band < bands.size(); ++band) {
      for (std::size_t strip = 0; strip < strips_.size(); ++strip) {
        const std::size_t before = (strip + strips_.size() - 1) % strips_.size();
        part_.edges.push_back(
            {{PatchOf(band, before) + ":u1", PatchOf(band, strip) + ":u0"}, IsSharp(band, strip)});
        if (band == 0) continue;
        part_.edges.push_back({{PatchOf(band - 1, strip) + ":v1", PatchOf(band, strip) + ":v0"},
                               course_.Sharp(band)});
      }
    }
    part_.ends = {EndAt(body_.top.points().front().x), EndAt(body_.top.points().back().x)};
    for (const LinePoint& point : body_.top_roundness.points()) Stand(point.x);
    // Seen from the side the first two, the last one from above.
    const std::pair<const char*, const Line*> names[] = {
        {"top", &body_.top}, {"bottom", &body_.bottom}, {"side", &body_.side}};
    for (const auto& [name, line] : names) {
      const Curve curve = line->AsCurve();
      std::vector<Vec3> points = curve.points();
      if (line != &body_.side) {
        for (Vec3& point : points) point = {point.x, 0.0, point.y};
      }
      part_.skeleton.lines.emplace_back(name, *Curve::Make(curve.basis(), std::move(points)));
    }
    return std::move(part_);
  }

 private:
  // The bands along the lines, which end where the sides start to cave in, and the strips.
  std::optional<Error> Divide() {
    std::vector<double> cuts;
    std::array<std::vector<double>, 2> crossings;  // Of the lower and of the upper sides.
    for (int half : {0, 1}) {
      crossings[half] = Crossings(half ? body_.top_roundness : body_.bottom_roundness, kDiamond);
      for (double x : crossings[half]) {
        const auto beside = [&](double other) { return std::abs(x - other) <= tolerance_; };
        bool known = std::any_of(cuts.begin(), cuts.end(), beside);
        for (const Line* line : lines_) {
          known = known || std::any_of(line->points().begin(), line->points().end(),
                                       [&](const LinePoint& point) { return beside(point.x); });
        }
        if (!known) cuts.push_back(x);
      }
    }
    auto course = Course::Along(lines_, cuts);
    if (!course) return course.error();
    course_ = *std::move(course);
    for (const Line* of_section : {lines_[3], lines_[4], lines_[5]}) {
      for (std::size_t i = 0; i < of_section->points().size(); ++i) {
        if (of_section->Square(i)) return Error{"The sections of a body change at once"};
      }
    }
    bool hollow_above = false, hollow_below = false;
    for (std::size_t band = 0; band < course_.bands().size(); ++band) {
      const std::vector<double>& at = course_.bands()[band].at;
      const Course::Place middle = course_.At(band, 0.5 * (at.front() + at.back()));
      const auto hollow = [&](const Line& roundness) {
        return middle.On(roundness).value > kDiamond;
      };
      hollow_.push_back({hollow(body_.bottom_roundness), hollow(body_.top_roundness)});
      // Up to where they start to do so their corners get as sharp as can be.
      const double from = course_.At(band, at.front()).pace.x,
                   to = course_.At(band, at.back()).pace.x;
      const auto comes_to = [&](int half) {
        return hollow_.back()[half] || std::any_of(crossings[half].begin(), crossings[half].end(),
                                                   [&](double x) { return x >= from && x <= to; });
      };
      sharp_.push_back({comes_to(0), comes_to(1)});
      hollow_below = hollow_below || hollow_.back()[0];
      hollow_above = hollow_above || hollow_.back()[1];
    }
    // A line stays between its control points.
    const auto any = [](const Line& line, auto is) {
      const std::vector<Vec3> points = line.AsCurve().points();
      return std::any_of(points.begin(), points.end(), [&](Vec3 point) { return is(point.y); });
    };
    const auto box = [&](const Line& roundness) {
      return any(roundness, [](double value) { return value <= 0.0; });
    };
    const bool box_above = box(body_.top_roundness), box_below = box(body_.bottom_roundness);
    // Around it `u` counts the quarters from the bottom on, so the corners of a box are halfway in
    // these. Those of sides that cave in are where they start, and so is the widest place, beside
    // which `u` runs at two speeds unless that is halfway up.
    const bool beside = hollow_above || hollow_below ||
                        any(body_.waist, [](double value) { return value != 50.0; });
    std::vector<double> cut_at;
    const auto cut = [&](double at, bool is) {
      if (is) cut_at.push_back(at);
    };
    cut(0.0, hollow_below);
    cut(0.5, box_below);
    cut(1.0, beside);
    cut(1.5, box_above);
    cut(2.0, hollow_above);
    cut(2.5, box_above);
    cut(3.0, beside);
    cut(3.5, box_below);
    if (cut_at.empty()) cut_at.push_back(0.0);
    for (std::size_t i = 0; i < cut_at.size(); ++i) {
      const double from = cut_at[i], to = i + 1 < cut_at.size() ? cut_at[i + 1] : cut_at[0] + 4.0;
      std::vector<double> strip{from};
      for (double quarter = std::floor(from) + 1.0; quarter < to; ++quarter)
        strip.push_back(quarter);
      strip.push_back(to);
      strips_.push_back(std::move(strip));
    }
    return std::nullopt;
  }

  // Whether a strip starts at a sharp corner in a band.
  bool IsSharp(std::size_t band, std::size_t strip) const {
    const double at = strips_[strip % strips_.size()].front();
    if (at != std::floor(at)) return true;
    const auto [below, above] = sharp_[band];
    return at == 0.0 ? below : at == 2.0 ? above : below || above;
  }

  Cross CrossAt(std::size_t band, double v) const {
    const Course::Place place = course_.At(band, v);
    const auto at = [&](const Line& line) {
      const Passing passing = place.On(line);
      return Moved{passing.value, passing.along};
    };
    const Moved top = at(body_.top), bottom = at(body_.bottom), waist = at(body_.waist);
    const double height = top.value - bottom.value, higher = top.along - bottom.along;
    const auto part = [&](double share, double grows) {
      return Moved{share * height, share * higher + grows * height};
    };
    const Moved under = part(waist.value / 100.0, waist.along / 100.0);
    return {place.pace.x,
            place.pace.first,
            at(body_.side),
            part(1.0 - waist.value / 100.0, -waist.along / 100.0),
            under,
            {bottom.value + under.value, bottom.along + under.along},
            at(body_.top_roundness),
            at(body_.bottom_roundness)};
  }

  Section At(std::size_t band, double v) {
    const Cross here = CrossAt(band, v);
    if (v != course_.bands().front().at.front() && v != course_.bands().back().at.back() &&
        !closed_) {
      const std::string place = " at " + Text(here.x) + " mm";
      if (!(here.over.value > 0.0 && here.under.value > 0.0)) {
        closed_ = Error{"The top line is not over the bottom line" + place};
      } else if (!(here.half_width.value > 0.0)) {
        closed_ = Error{"The side line leaves the body no width" + place};
      }
    }
    return [here, band, this](std::size_t strip, double u) {
      const double quarter = std::min(std::floor(u), std::ceil(strips_[strip].back()) - 1.0);
      const auto [way, turn] = InQuarter(static_cast<int>(quarter), u - quarter);
      const bool above = std::fmod(quarter, 4.0) == 1.0 || std::fmod(quarter, 4.0) == 2.0;
      const double start = strips_[strip].front();
      const Moved roundness = above ? here.top_roundness : here.bottom_roundness;
      const Around at = hollow_[band][above]
                            ? Hollow(way, turn, roundness)
                            : Bulging(way, turn, roundness, start == 1.5 || start == 3.5);
      const auto [width, wider] = here.half_width;
      const auto [height, higher] = above ? here.over : here.under;
      SurfacePoint point;
      point.place = {here.x, width * at.place.y, here.waist.value + height * at.place.z};
      point.u = {0.0, width * at.u.y, height * at.u.z};
      point.v = {here.x_along, wider * at.place.y + width * at.v.y,
                 here.waist.along + higher * at.place.z + height * at.v.z};
      point.uv = {0.0, wider * at.u.y + width * at.uv.y, higher * at.u.z + height * at.uv.z};
      // The way on from a corner leaps where that starts to be round, so it is not asked for.
      if ((u == start && IsSharp(band, strip)) ||
          (u == strips_[strip].back() && IsSharp(band, strip + 1))) {
        point.u = point.uv = kUnknown;
      }
      return point;
    };
  }

  static std::string Text(double number) {
    char text[32];
    std::snprintf(text, sizeof text, "%.4g", number);
    return text;
  }

  std::string PatchOf(std::size_t band, std::size_t strip) const {
    const std::string name = course_.bands().size() == 1 ? "skin" : "skin_" + std::to_string(band);
    return part_.id + "/" + name + "/" + std::to_string(strip);
  }

  End EndAt(double x) const {
    const bool is_point = body_.side.At(x) == 0.0 && body_.top.At(x) == body_.bottom.At(x);
    return is_point ? End::kPoint : End::kFlat;
  }

  void Stand(double x) {
    const auto [band, v] = course_.Of(x);
    core::Station station;
    station.patch = PatchOf(band, 0);
    station.v = v;
    station.position = {x, 0.0, 0.5 * (body_.top.At(x) + body_.bottom.At(x))};
    part_.skeleton.stations.push_back(std::move(station));
  }

  const Line* lines_[6];
  const LinesBody& body_;
  double tolerance_;
  Part part_;
  Course course_;
  std::vector<std::vector<double>> strips_;
  std::vector<std::array<bool, 2>>
      hollow_;  // Whether the lower and the upper sides cave in, by band.
  std::vector<std::array<bool, 2>>
      sharp_;                    // Whether they come to that, so their corners are sharp.
  std::optional<Error> closed_;  // Where the lines enclose nothing.
};

// A line through `points` that stays between `low` and `high`, and up to `bend` between two that
// are no higher than that.
Result<Line> Held(std::vector<LinePoint> points, double low, double bend, double high) {
  for (LinePoint& point : points) point.value = std::clamp(point.value, low, high);
  const auto free = Line::Make(points);
  if (!free) return free;
  std::vector<LinePoint> held = points;
  for (std::size_t i = 0; i < points.size(); ++i) {
    const LinePoint& point = points[i];
    const std::optional<Arm> before = free->Before(i), after = free->After(i);
    // The share of its way that an arm may go.
    const auto share = [&](const std::optional<Arm>& arm, std::size_t next) {
      if (!arm) return 1.0;
      const double most = std::max(point.value, points[next].value) > bend ? high : bend;
      const double end = point.value + arm->value;
      const double kept = std::clamp(end, low, most);
      return kept == end ? 1.0 : (kept - point.value) / arm->value;
    };
    const double most = std::min(share(before, i - 1), share(after, i + 1));
    if (most == 1.0) continue;
    if (before) held[i].before = Arm{before->x, most * before->value};
    if (after) held[i].after = Arm{after->x, most * after->value};
  }
  return Line::Make(std::move(held));
}

// Whether a line stays between two values.
bool IsHeld(const Line& line, double low, double high) {
  // It does between its control points; an arm held at a limit rounds four times.
  const std::vector<Vec3> points = line.AsCurve().points();
  const double lost = Rounding(4) * high;
  return std::all_of(points.begin(), points.end(),
                     [&](Vec3 point) { return point.y >= low - lost && point.y <= high + lost; });
}

}  // namespace

double ExponentOf(double roundness) {
  return std::numbers::ln2 / std::abs(std::log(CornerOf(roundness)));
}

Result<Line> RoundnessLine(std::vector<LinePoint> points) {
  return Held(std::move(points), 0.0, kStraight, kMostRound);
}

Result<Line> WaistLine(std::vector<LinePoint> points) {
  return Held(std::move(points), kLowestWaist, kHighestWaist, kHighestWaist);
}

Result<Part> BuildLinesBody(const LinesBody& body, double tolerance, const std::string& id) {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  if (!IsHeld(body.top_roundness, 0.0, kMostRound) ||
      !IsHeld(body.bottom_roundness, 0.0, kMostRound)) {
    return Error{"The corners of a body are not that round"};
  }
  if (!IsHeld(body.waist, kLowestWaist, kHighestWaist)) {
    return Error{"A body is the widest between its top and its bottom line"};
  }
  return Builder(body, tolerance, id).Build();
}

}  // namespace setuav::airframe
