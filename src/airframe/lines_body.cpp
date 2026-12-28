#include "setuav/airframe/lines_body.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <numbers>
#include <set>
#include <utility>
#include <vector>

#include "../core/rounding.h"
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
  const double before = std::pow(share, n - 1.0), power = share * before, sum = 1.0 + power;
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

// The width, the height and the corners of a body where its length is at some pace.
struct Cross {
  double x, x_along;
  Moved half_width, half_height, middle, top_roundness, bottom_roundness;
};

// Between two stations of a body: its length runs evenly at an end, or stands still there where one
// of the lines is square.
struct Span {
  double start, end;  // Of the length.
  bool square_start, square_end;
  double from, to;  // Of `v`.

  Pace At(double v) const {
    const double length = end - start, all = to - from, t = (v - from) / all;
    if (v == from) return {start, square_start ? 0.0 : 1.0, Bend(0.0)};
    if (v == to) return {end, square_end ? 0.0 : 1.0, Bend(1.0)};
    const double first = square_start ? 0.0 : all, last = square_end ? 0.0 : all;
    const double cube = first + last - 2.0 * length, square = 3.0 * length - 2.0 * first - last;
    return {start + t * (first + t * (square + t * cube)),
            (first + t * (2.0 * square + 3.0 * t * cube)) / all, Bend(t)};
  }

 private:
  double Bend(double t) const {
    const double length = end - start, all = to - from;
    const double first = square_start ? 0.0 : all, last = square_end ? 0.0 : all;
    const double cube = first + last - 2.0 * length, square = 3.0 * length - 2.0 * first - last;
    return (2.0 * square + 6.0 * t * cube) / (all * all);
  }
};

class Builder {
 public:
  Builder(const LinesBody& body, double tolerance, const std::string& id)
      : lines_{&body.top, &body.bottom, &body.side, &body.top_roundness, &body.bottom_roundness},
        body_(body),
        tolerance_(tolerance) {
    part_.id = id;
  }

  Result<Part> Build() {
    if (auto error = Divide()) return *error;
    auto patches = FitPatches(
        strips_, bands_, [this](std::size_t band, double v) { return At(band, v); }, tolerance_);
    if (closed_) return *closed_;
    if (!patches) return patches.error();
    for (std::size_t i = 0; i < patches->size(); ++i) {
      part_.patches.push_back(
          {PatchOf(i / strips_.size(), i % strips_.size()), std::move((*patches)[i])});
    }
    for (std::size_t band = 0; band < bands_.size(); ++band) {
      for (std::size_t strip = 0; strip < strips_.size(); ++strip) {
        const std::size_t before = (strip + strips_.size() - 1) % strips_.size();
        part_.edges.push_back(
            {{PatchOf(band, before) + ":u1", PatchOf(band, strip) + ":u0"}, strips_.size() > 1});
        if (band == 0) continue;
        part_.edges.push_back(
            {{PatchOf(band - 1, strip) + ":v1", PatchOf(band, strip) + ":v0"}, sharp_[band]});
      }
    }
    part_.ends = {EndAt(spans_.front().start), EndAt(spans_.back().end)};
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
  // The stations, where a line has a point; the bands, which end where a line has a corner or is
  // square; and the strips, which end at corners that are sharp somewhere.
  std::optional<Error> Divide() {
    std::set<double> stations, corners, square;
    for (const Line* line : lines_) {
      const std::vector<LinePoint>& points = line->points();
      if (points.front().x != lines_[0]->points().front().x ||
          points.back().x != lines_[0]->points().back().x) {
        return Error{"The lines of a body start and end at the same places"};
      }
      const bool is_outline = line != lines_[3] && line != lines_[4];
      for (std::size_t i = 0; i < points.size(); ++i) {
        stations.insert(points[i].x);
        const bool is_end = i == 0 || i + 1 == points.size();
        if (!points[i].smooth && !is_end) corners.insert(points[i].x);
        if (line->Square(i)) {
          if (!is_outline) return Error{"The roundness of a body changes at once"};
          square.insert(points[i].x);
        }
      }
    }
    double v = *stations.begin();
    for (auto next = stations.begin(); std::next(next) != stations.end(); ++next) {
      const double start = *next, end = *std::next(next);
      const bool from = square.contains(start), to = square.contains(end);
      // It runs evenly at a plain end, and from standing still to that takes twice as long.
      const double after = v + (from || to ? 2.0 : 1.0) * (end - start);
      if (spans_.empty() || corners.contains(start) || from) {
        bands_.push_back({{v}});
        sharp_.push_back(corners.contains(start));
      }
      bands_.back().at.push_back(after);
      spans_.push_back({start, end, from, to, v, after});
      v = after;
    }
    const auto sharp = [](const Line& roundness) {
      // A line stays between its control points.
      const std::vector<Vec3> points = roundness.AsCurve().points();
      return std::any_of(points.begin(), points.end(), [](Vec3 point) { return point.y <= 0.0; });
    };
    // Around it `u` counts the quarters from the bottom on, so the corners are halfway in these.
    std::vector<double> cuts;
    if (sharp(body_.bottom_roundness)) cuts.push_back(0.5);
    if (sharp(body_.top_roundness)) cuts.insert(cuts.end(), {1.5, 2.5});
    if (sharp(body_.bottom_roundness)) cuts.push_back(3.5);
    if (cuts.empty()) cuts.push_back(0.0);
    for (std::size_t i = 0; i < cuts.size(); ++i) {
      const double from = cuts[i], to = i + 1 < cuts.size() ? cuts[i + 1] : cuts[0] + 4.0;
      std::vector<double> strip{from};
      for (double quarter = std::floor(from) + 1.0; quarter < to; ++quarter)
        strip.push_back(quarter);
      strip.push_back(to);
      strips_.push_back(std::move(strip));
    }
    return std::nullopt;
  }

  Cross CrossAt(std::size_t band, double v) const {
    const auto own = std::find_if(spans_.begin(), spans_.end(), [&](const Span& span) {
      return v < span.to || (v == span.to && v == bands_[band].at.back());
    });
    const Pace pace = own->At(v);
    const auto at = [&](const Line& line) {
      const Passing passing = line.At(pace, v == own->to);
      return Moved{passing.value, passing.along};
    };
    const Moved top = at(body_.top), bottom = at(body_.bottom);
    return {pace.x,
            pace.first,
            at(body_.side),
            {0.5 * (top.value - bottom.value), 0.5 * (top.along - bottom.along)},
            {0.5 * (top.value + bottom.value), 0.5 * (top.along + bottom.along)},
            at(body_.top_roundness),
            at(body_.bottom_roundness)};
  }

  Section At(std::size_t band, double v) {
    const Cross here = CrossAt(band, v);
    if (v != bands_.front().at.front() && v != bands_.back().at.back() && !closed_) {
      const std::string place = " at " + Text(here.x) + " mm";
      if (!(here.half_height.value > 0.0)) {
        closed_ = Error{"The top line is not over the bottom line" + place};
      } else if (!(here.half_width.value > 0.0)) {
        closed_ = Error{"The side line leaves the body no width" + place};
      }
    }
    return [here, this](std::size_t strip, double u) {
      const double quarter = std::min(std::floor(u), std::ceil(strips_[strip].back()) - 1.0);
      const auto [way, turn] = InQuarter(static_cast<int>(quarter), u - quarter);
      const bool above = std::fmod(quarter, 4.0) == 1.0 || std::fmod(quarter, 4.0) == 2.0;
      const double start = strips_[strip].front();
      const Reach reach = ReachOf(way, turn, above ? here.top_roundness : here.bottom_roundness,
                                  start == 1.5 || start == 3.5);
      const Planar place = reach.out * way;
      const Planar around = reach.out * turn + reach.u * way;
      const Planar along = reach.v * way;
      const Planar both = reach.v * turn + reach.uv * way;
      const auto [width, wider] = here.half_width;
      const auto [height, higher] = here.half_height;
      SurfacePoint point;
      point.place = {here.x, width * place.y, here.middle.value + height * place.z};
      point.u = {0.0, width * around.y, height * around.z};
      point.v = {here.x_along, wider * place.y + width * along.y,
                 here.middle.along + higher * place.z + height * along.z};
      point.uv = {0.0, wider * around.y + width * both.y, higher * around.z + height * both.z};
      // The way on from a corner leaps where that starts to be round, so it is not asked for.
      if (strips_.size() > 1 && (u == start || u == strips_[strip].back())) {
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
    const std::string name = bands_.size() == 1 ? "skin" : "skin_" + std::to_string(band);
    return part_.id + "/" + name + "/" + std::to_string(strip);
  }

  End EndAt(double x) const {
    const bool is_point = body_.side.At(x) == 0.0 && body_.top.At(x) == body_.bottom.At(x);
    return is_point ? End::kPoint : End::kFlat;
  }

  void Stand(double x) {
    const auto span =
        std::find_if(spans_.begin(), spans_.end(), [&](const Span& own) { return x <= own.end; });
    const double v = x == span->start ? span->from : span->to;
    std::size_t band = 0;
    while (v > bands_[band].at.back()) ++band;
    core::Station station;
    station.patch = PatchOf(band, 0);
    station.v = v;
    station.position = {x, 0.0, 0.5 * (body_.top.At(x) + body_.bottom.At(x))};
    part_.skeleton.stations.push_back(std::move(station));
  }

  const Line* lines_[5];
  const LinesBody& body_;
  double tolerance_;
  Part part_;
  std::vector<Span> spans_;
  std::vector<Band> bands_;
  std::vector<bool> sharp_;  // Whether a line has a corner where a band starts.
  std::vector<std::vector<double>> strips_;
  std::optional<Error> closed_;  // Where the lines enclose nothing.
};

}  // namespace

double ExponentOf(double roundness) {
  return std::numbers::ln2 / std::abs(std::log(CornerOf(roundness)));
}

Result<Line> RoundnessLine(std::vector<LinePoint> points) {
  for (LinePoint& point : points) point.value = std::clamp(point.value, 0.0, kMostRound);
  const auto free = Line::Make(points);
  if (!free) return free;
  for (std::size_t i = 0; i < points.size(); ++i) {
    LinePoint& point = points[i];
    std::optional<Arm> before = free->Before(i), after = free->After(i);
    // The share of its way that an arm may go.
    const auto share = [&](const std::optional<Arm>& arm) {
      if (!arm) return 1.0;
      const double end = point.value + arm->value;
      const double held = std::clamp(end, 0.0, kMostRound);
      return held == end ? 1.0 : (held - point.value) / arm->value;
    };
    const double most = std::min(share(before), share(after));
    if (most == 1.0) continue;
    if (before) point.before = Arm{before->x, most * before->value};
    if (after) point.after = Arm{after->x, most * after->value};
  }
  return Line::Make(std::move(points));
}

Result<Part> BuildLinesBody(const LinesBody& body, double tolerance, const std::string& id) {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  for (const Line* roundness : {&body.top_roundness, &body.bottom_roundness}) {
    // A line stays between its control points; an arm held at a limit rounds four times.
    const Curve curve = roundness->AsCurve();
    const double lost = Rounding(4) * kMostRound;
    for (Vec3 point : curve.points()) {
      if (point.y < -lost || point.y > kMostRound + lost) {
        return Error{"The corners of a body are no rounder than those of a diamond"};
      }
    }
  }
  return Builder(body, tolerance, id).Build();
}

}  // namespace setuav::airframe
