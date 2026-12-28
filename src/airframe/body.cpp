#include "setuav/airframe/body.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

#include "../core/blossom.h"
#include "ending.h"
#include "outline.h"
#include "setuav/core/fit.h"
#include "skin.h"

namespace setuav::airframe {
namespace {

using namespace core;

// What a body looks like where its sections do not say it. These values are the shape itself, and
// follow from nothing else.
//
// Where a pointed end takes its extra sections, on the way from its tip to the next section.
constexpr std::array kDomeSections{0.20, 0.45, 0.72}, kSharpSections{0.25, 0.55, 0.80};
// How fast a dome of fullness 1 opens at its tip, against a cone, and how full it is at least.
constexpr double kDomeOpening = 1.65, kLeastFull = 0.05;
// How large an extra section is at least, against the one it is made from.
constexpr double kSmallest = 0.05;
// How much of its sides the corners of a section between two others take at most.
constexpr double kMostOfSide = 0.49;
// How often it takes more sections where it folds; what still folds after that is left.
constexpr int kUnfoldings = 4;
// How much of a flat end, and of the length of the body, a ball takes at most.
constexpr double kMostOfEnd = 0.98, kMostOfLength = 0.49;
// By which power of the distance a dome loses what a corner in its rim changes.
constexpr int kCornerFades = 4;

// A section that the skin runs through.
struct Station {
  BodySection section;
  std::optional<std::size_t> own;  // Its number among those of the body, if it is one of them.
};

std::vector<BodySection> SectionsOf(const std::vector<Station>& stations) {
  std::vector<BodySection> sections;
  for (const Station& station : stations) sections.push_back(station.section);
  return sections;
}

// Where and how large a body is between its sections: on a cubic spline through them, which opens
// from the tip of a dome by its fullness.
struct Placing {
  std::vector<double> at;  // Of the sections.
  Curve place, size;

  static Result<Placing> Of(const Body& body, const std::vector<Outline>& outlines) {
    const std::size_t count = body.sections.size();
    std::vector<double> at{0.0};
    std::vector<Vec3> places, sizes;
    for (std::size_t i = 0; i < count; ++i) {
      places.push_back(body.sections[i].position);
      sizes.push_back({outlines[i].width, outlines[i].height, 0.0});
      if (i == 0) continue;
      const double gap = Length(places[i] - places[i - 1]);
      if (!(gap > 0.0)) return Error{"Two sections of a body stand at one place"};
      at.push_back(at.back() + gap);
    }
    // Without a dome it does not bend at the end.
    const auto domed = [&](const BodyEnd& end, std::size_t i) {
      return end.dome && outlines[i].edges.empty();
    };
    const auto opening = [&](const BodyEnd& end, std::size_t i, std::size_t next) {
      if (!domed(end, i)) return Vec3{};
      return kDomeOpening * std::max(*end.dome, kLeastFull) / (at[next] - at[i]) * sizes[next];
    };
    const std::size_t last = count - 1;
    std::vector<Condition> conditions{{at[0], 0}, {at[0], domed(body.front, 0) ? 1 : 2}};
    for (std::size_t i = 1; i < last; ++i) conditions.push_back({at[i], 0});
    conditions.push_back({at[last], domed(body.rear, last) ? 1 : 2});
    conditions.push_back({at[last], 0});
    std::vector<double> knots(3, at[0]);
    knots.insert(knots.end(), at.begin(), at.end());
    knots.insert(knots.end(), 3, at[last]);
    const auto basis = Basis::Make(3, std::move(knots));
    if (!basis) return basis.error();
    const auto through = [&](std::vector<Vec3> values, Vec3 first, Vec3 end) {
      values.insert(values.begin() + 1, first);
      values.insert(values.end() - 1, end);
      return Interpolate(*basis, conditions, values);
    };
    auto place = through(places, {}, {});
    auto size = through(sizes, opening(body.front, 0, 1), opening(body.rear, last, last - 1));
    if (!place) return place.error();
    if (!size) return size.error();
    return Placing{std::move(at), *std::move(place), *std::move(size)};
  }

  // Where it is a part of the way from a section to the next.
  double From(std::size_t section, double part) const {
    return at[section] + part * (at[section + 1] - at[section]);
  }
};

// A section as `like`, where and as large as the body is there.
Station Resized(const BodySection& like, const Outline& outline, const Placing& placing,
                double at) {
  const Vec3 size = placing.size.At(at).place;
  return {{placing.place.At(at).place, like.rotation,
           Scaled(like.profile, std::max(size.x / outline.width, kSmallest),
                  std::max(size.y / outline.height, kSmallest))},
          std::nullopt};
}

// A rectangle with rounded corners, or a circle: a square of nothing but corners.
struct Box {
  double width, height, radius;
};

std::optional<Box> BoxOf(const Profile& profile) {
  if (profile.shape == "circle") {
    const double across = SizeOf(profile, "diameter");
    return Box{across, across, 0.5 * across};
  }
  const double radius = SizeOf(profile, "corner_radius");
  if (profile.shape != "rectangle" || !(radius > 0.0)) return std::nullopt;
  return Box{SizeOf(profile, "width"), SizeOf(profile, "height"), radius};
}

// The rounded rectangle halfway between two sections, its corners no rounder than leaves its flats
// halfway between theirs.
Station Halfway(const BodySection& before, const BodySection& after, const Body& body,
                const Placing& placing) {
  const double x = 0.5 * (before.position.x + after.position.x);
  std::size_t own = 0;
  while (own + 2 < body.sections.size() && body.sections[own + 1].position.x < x) ++own;
  const double from = body.sections[own].position.x, to = body.sections[own + 1].position.x;
  const double at = placing.From(own, (x - from) / (to - from));
  const Vec3 size = placing.size.At(at).place;
  const Box a = *BoxOf(before.profile), b = *BoxOf(after.profile);
  const double flat_across = 0.5 * (a.width + b.width) - a.radius - b.radius;
  const double flat_up = 0.5 * (a.height + b.height) - a.radius - b.radius;
  const double radius =
      std::min({0.5 * (a.radius + b.radius), 0.5 * (size.x - flat_across), 0.5 * (size.y - flat_up),
                kMostOfSide * size.x, kMostOfSide * size.y});
  return {{placing.place.At(at).place,
           0.5 * (before.rotation + after.rotation),
           {"rectangle",
            {{"width", size.x}, {"height", size.y}, {"corner_radius", std::max(radius, 0.0)}}}},
          std::nullopt};
}

// Where along a smooth skin its strips turn back on themselves the furthest, if by more than
// `tolerance`: one that narrows quickly runs past nothing, and those beside it cross.
std::vector<double> Folds(const Skin& skin, double tolerance) {
  const Run& run = skin.runs()[0];
  const auto& knots = run.along->knots();
  std::vector<double> folds;
  for (std::size_t strip = 0; strip < skin.strips(); ++strip) {
    Vec3 widest;
    for (std::size_t k = 0; k < run.count; ++k) {
      const Vec3 across = skin.On(k, strip, 1.0).place - skin.On(k, strip, 0.0).place;
      if (Length(across) > Length(widest)) widest = across;
    }
    if (!(Length(widest) > tolerance)) continue;
    const Vec3 way = Unit(widest);
    const Rib from = skin.RibAt(run, strip, 0.0), to = skin.RibAt(run, strip, 1.0);
    double least = -tolerance;
    std::optional<double> where;
    for (int span = 2; span < run.along->size(); ++span) {
      const double start = knots[span], end = knots[span + 1];
      if (start == end) continue;
      std::array<double, kMostDegree + 1> wide{};
      for (int i = 0; i <= 2; ++i) {
        wide[i] = Dot(to.points[span - 2 + i] - from.points[span - 2 + i], way);
      }
      const double a = Blossom(*run.along, span, wide, std::array{start, start});
      const double b = Blossom(*run.along, span, wide, std::array{start, end});
      const double c = Blossom(*run.along, span, wide, std::array{end, end});
      // The least of a (1 - s)^2 + 2 b s (1 - s) + c s^2.
      const double bend = a - 2.0 * b + c;
      const double s = bend > 0.0 ? std::clamp((a - b) / bend, 0.0, 1.0) : a < c ? 0.0 : 1.0;
      const double value = a + s * (2.0 * (b - a) + s * bend);
      if (value < least) {
        least = value;
        where = start + s * (end - start);
      }
    }
    if (where) folds.push_back(*where);
  }
  return folds;
}

struct Shell {
  Skin skin;
  std::vector<Station> stations;            // The sections of the skin.
  std::optional<Vec3> front_tip, rear_tip;  // Of the domes that close it.
};

// The skin through the sections of `body` and through more of them where it needs those: towards a
// pointed end, and between two rounded rectangles where it would fold on itself.
Result<Shell> ShellOf(const Body& body, double tolerance) {
  const std::size_t count = body.sections.size(), last = count - 1;
  if (count < 2) return Error{"A body has two sections at least"};
  std::vector<Station> stations;
  std::vector<Outline> outlines;
  for (std::size_t i = 0; i < count; ++i) {
    const Profile& profile = body.sections[i].profile;
    auto outline = OutlineOf(profile);
    if (!outline) return outline.error();
    if (i > 0 && i < last && outline->edges.empty()) {
      return Error{"Only the first and the last section of a body may be a point"};
    }
    stations.push_back({body.sections[i], i});
    outlines.push_back(*std::move(outline));
  }
  const bool front = outlines[0].edges.empty(), rear = outlines[last].edges.empty();
  if (count == 2 && front && rear) return Error{"No section of a body has a size"};
  if (body.straight || (count == 2 && !front && !rear)) {
    auto skin = Skin::Through(body.sections, true, tolerance);
    if (!skin) return skin.error();
    return Shell{*std::move(skin), std::move(stations), {}, {}};
  }

  std::optional<Placing> placing;
  const auto place = [&]() -> std::optional<Error> {
    if (placing) return std::nullopt;
    auto made = Placing::Of(body, outlines);
    if (!made) return made.error();
    placing = *std::move(made);
    return std::nullopt;
  };
  if (front || rear) {
    if (auto error = place()) return *error;
  }
  std::optional<Vec3> front_tip, rear_tip;
  // The skin ends in an opening where a dome closes it.
  if (rear) {
    std::vector<Station> extra;
    for (double part : body.rear.dome ? kDomeSections : kSharpSections) {
      extra.insert(extra.begin(), Resized(body.sections[last - 1], outlines[last - 1], *placing,
                                          placing->From(last - 1, 1.0 - part)));
    }
    if (body.rear.dome) {
      rear_tip = body.sections[last].position;
      stations.pop_back();
      stations.insert(stations.end(), extra.begin(), extra.end());
    } else {
      stations.insert(stations.end() - 1, extra.begin(), extra.end());
    }
  }
  if (front) {
    std::vector<Station> extra;
    for (double part : body.front.dome ? kDomeSections : kSharpSections) {
      extra.push_back(Resized(body.sections[1], outlines[1], *placing, placing->From(0, part)));
    }
    stations.insert(stations.begin() + 1, extra.begin(), extra.end());
    if (body.front.dome) {
      front_tip = body.sections[0].position;
      stations.erase(stations.begin());
    }
  }

  for (int round = 0;; ++round) {
    auto skin = Skin::Through(SectionsOf(stations), false, tolerance);
    if (!skin) return skin.error();
    const std::vector<double> folds = stations.size() > 2 && round < kUnfoldings
                                          ? Folds(*skin, tolerance)
                                          : std::vector<double>();
    std::vector<Station> more;
    for (std::size_t i = 0; i < stations.size(); ++i) {
      more.push_back(stations[i]);
      if (folds.empty() || i + 1 == stations.size()) continue;
      const BodySection &a = stations[i].section, &b = stations[i + 1].section;
      const std::vector<double>& at = skin->runs()[0].at;
      const bool boxes = BoxOf(a.profile) && BoxOf(b.profile) &&
                         !(a.profile.shape == "circle" && b.profile.shape == "circle");
      const bool folded = std::any_of(folds.begin(), folds.end(),
                                      [&](double v) { return at[i] < v && v < at[i + 1]; });
      if (!boxes || !folded) continue;
      if (auto error = place()) return *error;
      more.push_back(Halfway(a, b, body, *placing));
    }
    if (more.size() == stations.size()) {
      return Shell{*std::move(skin), std::move(stations), front_tip, rear_tip};
    }
    stations = std::move(more);
  }
}

// An end of the skin and the patches that close it: a dome, or a rounded edge and the patch that
// leads on from there to a section.
struct Ending {
  std::size_t section = 0, run = 0;
  double at = 0.0;  // Where along its run the skin ends.
  std::optional<Vec3> tip;
  std::optional<Ball> ball;
  int arcs = 1;
  double farthest = 0.0;                // Where the ball touches the skin the farthest from there.
  double until = 0.0;                   // Where the patch that leads on ends.
  std::vector<double> steps{0.0, 1.0};  // The knots of that, from where the ball touches.
  bool opens = true;                    // Whether the dome can meet the skin.

  // At the start and at the end of each strip, and what strips that meet there agree on.
  std::vector<double> opening_starts, opening_ends, openings;
  std::vector<Arcs> starts, ends, meetings;
  std::vector<std::optional<Vec3>> tips;  // Where a corner tighter than the ball turns sharp.

  // The rows of control points it adds, without the rim.
  std::size_t Rows() const {
    if (tip) return 3;
    return ball ? 2 * static_cast<std::size_t>(arcs) + 1 + steps.size() + 2 : 0;
  }
  // `a` is nearer to the end than `b`.
  bool Before(double a, double b) const { return at == 0.0 ? a < b : a > b; }

  // What the rows from where the ball touches on are to the patch.
  std::vector<Condition> Conditions() const {
    std::vector<Condition> conditions{{0.0, 0}, {0.0, 1}};
    for (std::size_t i = 1; i + 1 < steps.size(); ++i) conditions.push_back({steps[i], 0});
    conditions.push_back({1.0, 1});
    conditions.push_back({1.0, 0});
    return conditions;
  }
  Result<Basis> Along() const {
    std::vector<double> knots(3, 0.0);
    knots.insert(knots.end(), steps.begin(), steps.end());
    knots.insert(knots.end(), 3, 1.0);
    return Basis::Make(3, std::move(knots));
  }
};

// The surface whose rows of control points are `rows`, each a curve around the body. Turned
// around, the last of them comes first.
Result<Surface> SurfaceOf(std::vector<Curve> rows, const Basis& along, bool turned) {
  std::vector<double> knots = along.knots();
  if (turned) {
    std::reverse(rows.begin(), rows.end());
    std::reverse(knots.begin(), knots.end());
    for (double& t : knots) t = 1.0 - t;
  }
  auto basis = Basis::Make(along.degree(), std::move(knots));
  if (!basis) return basis.error();
  std::vector<Vec3> points;
  for (const Curve& row : rows) {
    points.insert(points.end(), row.points().begin(), row.points().end());
  }
  return Surface::Make(rows[0].basis(), *std::move(basis), std::move(points));
}

// The rows of control points that meet the conditions which `shares` are for with `given`.
Result<std::vector<Curve>> Combined(const std::vector<double>& shares,
                                    std::span<const Curve> given) {
  std::vector<Curve> rows;
  for (std::size_t j = 0; j < given.size(); ++j) {
    std::vector<Vec3> points(given[0].points().size());
    for (std::size_t k = 0; k < given.size(); ++k) {
      const double share = shares[j * given.size() + k];
      for (std::size_t i = 0; i < points.size(); ++i) points[i] += share * given[k].points()[i];
    }
    auto row = Curve::Make(given[0].basis(), std::move(points));
    if (!row) return row.error();
    rows.push_back(*std::move(row));
  }
  return rows;
}

Curve RowOf(const Surface& surface, int row) {
  const auto from = surface.points().begin() + static_cast<std::ptrdiff_t>(surface.Index(0, row));
  return *Curve::Make(surface.u(), {from, from + surface.u().size()});
}

class Builder {
 public:
  Builder(const Body& body, Shell shell, double tolerance, const std::string& id)
      : body_(body),
        skin_(std::move(shell.skin)),
        stations_(std::move(shell.stations)),
        tolerance_(tolerance) {
    part_.id = id;
    part_.matrix = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    rear_.section = skin_.sections().size() - 1;
    rear_.run = skin_.runs().size() - 1;
    rear_.at = 1.0;
    front_.tip = shell.front_tip;
    rear_.tip = shell.rear_tip;
  }

  Result<Part> Build() {
    for (Ending* end : {&front_, &rear_}) {
      if (end->tip) OpenDome(*end);
    }
    double front = RadiusFor(front_, body_.front), rear = RadiusFor(rear_, body_.rear);
    while (true) {
      SetBall(front_, front);
      SetBall(rear_, rear);
      if (Roll()) {
        if (auto error = Fit()) return *error;
        if (!lost_) break;
      }
      // A ball that touches no skin, or meets the other one there, is too large.
      front *= 0.5;
      rear *= 0.5;
    }
    return Assemble();
  }

 private:
  const Run& RunOf(const Ending& end) const { return skin_.runs()[end.run]; }
  std::size_t Before(std::size_t strip) const {
    return (strip + skin_.strips() - 1) % skin_.strips();
  }
  std::size_t After(std::size_t strip) const { return (strip + 1) % skin_.strips(); }

  void OpenDome(Ending& end) const {
    for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
      const auto opening = [&](double u) {
        return OpeningAt(skin_.RibAt(RunOf(end), strip, u).At(end.at), *end.tip);
      };
      end.opening_starts.push_back(opening(0.0));
      end.opening_ends.push_back(opening(1.0));
    }
    for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
      end.openings.push_back(0.5 * (end.opening_ends[Before(strip)] + end.opening_starts[strip]));
    }
  }

  double RadiusFor(const Ending& end, const BodyEnd& asked) const {
    const Outline& outline = skin_.outlines()[end.section];
    if (end.tip || outline.edges.empty() || !(asked.rounding > 0.0)) return 0.0;
    double length = 0.0;
    for (std::size_t i = 0; i + 1 < body_.sections.size(); ++i) {
      length += Length(body_.sections[i + 1].position - body_.sections[i].position);
    }
    return std::min(
        {asked.rounding, kMostOfEnd * LargestBall(outline, tolerance_), kMostOfLength * length});
  }

  void SetBall(Ending& end, double radius) const {
    end.ball.reset();
    if (!(radius > tolerance_)) return;
    const Vec3 along = skin_.Facing(end.section);
    end.ball = Ball{radius, skin_.sections()[end.section].position, end.at == 0.0 ? along : -along,
                    end.at};
  }

  // Rolls the balls along the ends of the strips. Says whether they touch the skin there.
  bool Roll() {
    lost_ = false;
    for (Ending* end : {&front_, &rear_}) {
      if (!end->ball) continue;
      end->steps = {0.0, 1.0};
      end->farthest = end->at;
      double widest = 0.0;
      std::vector<std::pair<Rib, double>> touched;
      for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
        for (double u : skin_.Breaks(strip)) {
          Rib rib = skin_.RibAt(RunOf(*end), strip, u);
          const auto v = end->ball->Touch(rib, RunOf(*end).at);
          if (!v) return false;
          if (end->Before(end->farthest, *v)) end->farthest = *v;
          widest = std::max(widest, end->ball->AngleAt(rib, *v));
          if (u == 0.0 || u == 1.0) touched.emplace_back(std::move(rib), *v);
        }
      }
      // The cubics and the curves along them share the tolerance.
      end->arcs = ArcsWithin(0.5 * tolerance_, end->ball->radius, widest);
      end->starts.clear();
      end->ends.clear();
      end->meetings.clear();
      for (std::size_t i = 0; i < touched.size(); ++i) {
        const auto& [rib, v] = touched[i];
        (i % 2 == 0 ? end->starts : end->ends).push_back(end->ball->ArcsTo(rib, v, end->arcs));
      }
      Tighten(*end);
      for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
        Arcs before = end->ends[Before(strip)], after = end->starts[strip];
        const auto &tip_before = end->tips[Before(strip)], &tip_after = end->tips[strip];
        if (tip_after && !tip_before) before = Tightened(std::move(before), *tip_after);
        if (tip_before && !tip_after) after = Tightened(std::move(after), *tip_before);
        end->meetings.push_back(Meeting(before, after, skin_.Corner(end->section, strip)));
      }
    }
    return true;
  }

  // Lets the round corners that are tighter than the ball turn sharp towards the flat end, where
  // the flats beside them meet.
  void Tighten(Ending& end) const {
    end.tips.assign(skin_.strips(), std::nullopt);
    const Outline& outline = skin_.outlines()[end.section];
    if (outline.edges.size() != skin_.strips()) return;
    const std::vector<Arcs> starts = end.starts, ends = end.ends;
    for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
      const auto corner = CornerOf(outline, strip);
      if (!corner) continue;
      const double radius = std::get<Arc>(outline.edges[strip].shape).radius;
      if (end.ball->radius <= kMostOfEnd * radius) continue;
      const Vec3 tip = Meeting(starts[corner->first], ends[corner->second], true).points[0];
      end.tips[strip] = tip;
      end.starts[strip] = Tightened(starts[strip], tip);
      end.ends[strip] = Tightened(ends[strip], tip);
    }
  }

  // Finds where the patches that lead on from the roundings end: at the next section, or halfway
  // between both roundings where there is none. Says whether they have any room.
  bool Lead() {
    const bool one = front_.run == rear_.run;
    const auto next = [&](const Ending& end, const Ending& other) {
      const bool meets = one && other.ball;
      std::vector<double> at = RunOf(end).at;
      if (end.at == 1.0) std::reverse(at.begin(), at.end());
      for (double v : at) {
        if (end.Before(end.farthest, v) && !(meets && !end.Before(v, other.farthest))) return v;
      }
      return 0.5 * (end.farthest + (meets ? other.farthest : 1.0 - end.at));
    };
    if (one && front_.ball && rear_.ball && !(front_.farthest < rear_.farthest)) return false;
    front_.until = front_.ball ? next(front_, rear_) : 0.0;
    rear_.until = rear_.ball ? next(rear_, front_) : 1.0;
    if (one && front_.until > rear_.until) {
      front_.until = rear_.until = 0.5 * (front_.farthest + rear_.farthest);
    }
    return true;
  }

  // The rows of control points that an ending adds at a place around the body, from its tip or
  // from the flat end on. Strips that meet have the same ones there.
  void RowsAt(Ending& end, std::size_t strip, double u, std::span<Moving> rows) {
    std::size_t next = 0;
    const auto put = [&](Vec3 place) {
      constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
      rows[next++] = {place, {kNone, kNone, kNone}};
    };
    // What strips agree on where they meet is lost on the way from there.
    const auto shared = [u](double own, double start, double end_, double from, double to,
                            double fades) {
      return own + std::pow(1.0 - u, fades) * (from - start) + std::pow(u, fades) * (to - end_);
    };
    const bool inside = u > 0.0 && u < 1.0;
    const Rib rib = skin_.RibAt(RunOf(end), strip, u);
    if (end.tip) {
      const double from = end.openings[strip], to = end.openings[After(strip)];
      const Rib::Place rim = rib.At(end.at);
      const double opening = inside ? shared(OpeningAt(rim, *end.tip), end.opening_starts[strip],
                                             end.opening_ends[strip], from, to, kCornerFades)
                                    : (u == 0.0 ? from : to);
      end.opens = end.opens && Opens(opening);
      for (Vec3 place : DomeTo(rim.place, *end.tip, opening)) put(place);
      return;
    }
    const Arcs &from = end.meetings[strip], &to = end.meetings[After(strip)];
    Arcs own = u == 0.0 ? from : to;
    if (inside) {
      const auto v = end.ball->Touch(rib, RunOf(end).at);
      if (!v) {
        lost_ = true;
        for (std::size_t i = 0; i < end.Rows(); ++i) put(rib.points[0]);
        return;
      }
      if (end.Before(end.farthest, *v)) end.farthest = *v;
      const Arcs &start = end.starts[strip], &last = end.ends[strip];
      own = end.ball->ArcsTo(rib, *v, end.arcs);
      if (end.tips[strip]) own = Tightened(std::move(own), *end.tips[strip]);
      own.v = shared(own.v, start.v, last.v, from.v, to.v, 1.0);
      for (std::size_t i = 0; i < own.points.size(); ++i) {
        own.points[i] +=
            (1.0 - u) * (from.points[i] - start.points[i]) + u * (to.points[i] - last.points[i]);
      }
    }
    for (std::size_t i = 0; i + 1 < own.points.size(); ++i) put(own.points[i]);
    const double length = end.until - own.v;
    const Rib::Place touched = rib.At(own.v), until = rib.At(end.until);
    put(touched.place);
    put(length * touched.v);
    for (std::size_t i = 1; i + 1 < end.steps.size(); ++i) {
      put(rib.At(own.v + end.steps[i] * length).place);
    }
    put(length * until.v);
    put(until.place);
  }

  // Curves around the body, in each strip: its sections, and the rows of both ends.
  std::optional<Error> Fit() {
    while (true) {
      if (!Lead()) {
        lost_ = true;
        return std::nullopt;
      }
      const Ending front = front_, rear = rear_;
      curves_.clear();
      for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
        if (auto error = FitStrip(strip)) return error;
        if (lost_) return std::nullopt;
      }
      // Where a ball touches farther than was known, or more knots are needed, again.
      const auto same = [](const Ending& before, const Ending& now) {
        return !now.ball || (before.steps == now.steps && !now.Before(now.until, now.farthest));
      };
      if (same(front, front_) && same(rear, rear_)) return std::nullopt;
    }
  }

  std::optional<Error> FitStrip(std::size_t strip) {
    const std::size_t sections = skin_.sections().size();
    std::vector<double> tolerances;
    for (const Run& run : skin_.runs()) {
      tolerances.resize(run.first + run.count, tolerance_ / MostOf(run.shares));
    }
    for (const Ending* end : {&front_, &rear_}) {
      if (end->tip) tolerances.insert(tolerances.end(), 3, tolerance_);
      if (!end->ball) continue;
      const auto along = end->Along();
      if (!along) return along.error();
      const auto shares = Shares(*along, end->Conditions());
      if (!shares) return shares.error();
      tolerances.insert(tolerances.end(), 2 * end->arcs + 1, 0.5 * tolerance_);
      tolerances.insert(tolerances.end(), end->steps.size() + 2,
                        0.5 * tolerance_ / MostOf(*shares));
    }
    const auto rows = [&](double u, std::span<Moving> all) {
      for (std::size_t k = 0; k < sections; ++k) all[k] = skin_.On(k, strip, u);
      if (front_.Rows() > 0) RowsAt(front_, strip, u, all.subspan(sections, front_.Rows()));
      if (rear_.Rows() > 0) RowsAt(rear_, strip, u, all.subspan(sections + front_.Rows()));
    };
    auto curves = FitTogether(rows, tolerances, skin_.Breaks(strip));
    if (!curves) return curves.error();
    curves_.push_back(*std::move(curves));
    for (Ending* end : {&front_, &rear_}) {
      if (!end->ball || lost_) continue;
      if (auto error = Refine(*end, strip)) return error;
    }
    return std::nullopt;
  }

  std::span<const Curve> RowsOf(const Ending& end, std::size_t strip) const {
    const std::size_t from =
        skin_.sections().size() + (&end == &rear_ ? front_.Rows() : std::size_t{0});
    return std::span(curves_[strip]).subspan(from, end.Rows());
  }

  // The rows of control points of the patch that leads on from a rounding.
  Result<std::vector<Curve>> Leading(const Ending& end, std::size_t strip) const {
    const auto along = end.Along();
    if (!along) return along.error();
    const auto shares = Shares(*along, end.Conditions());
    if (!shares) return shares.error();
    return Combined(*shares, RowsOf(end, strip).last(end.steps.size() + 2));
  }

  // Halves the steps of that patch where it is too far from the skin, which bends by itself
  // wherever it has a knot.
  std::optional<Error> Refine(Ending& end, std::size_t strip) {
    const auto rows = Leading(end, strip);
    if (!rows) return rows.error();
    const auto along = end.Along();
    if (!along) return along.error();
    const auto patch = SurfaceOf(*rows, *along, false);
    if (!patch) return patch.error();
    const std::vector<double> around = patch->u().Breaks();
    std::vector<double> steps;
    for (std::size_t j = 0; j + 1 < end.steps.size(); ++j) {
      steps.push_back(end.steps[j]);
      const double from = end.steps[j], length = end.steps[j + 1] - from;
      bool near = true;
      for (std::size_t i = 0; i + 1 < around.size() && near; ++i) {
        const double u = 0.5 * (around[i] + around[i + 1]);
        const Rib rib = skin_.RibAt(RunOf(end), strip, u);
        const auto v = end.ball->Touch(rib, RunOf(end).at);
        if (!v) {
          lost_ = true;
          return std::nullopt;
        }
        const double start = *v + (1.0 - u) * (end.meetings[strip].v - end.starts[strip].v) +
                             u * (end.meetings[After(strip)].v - end.ends[strip].v);
        for (double part : {0.25, 0.5, 0.75}) {
          const double s = from + part * length;
          const Vec3 on = rib.At(start + s * (end.until - start)).place;
          near = near && Length(patch->At(u, s).place - on) <= tolerance_;
        }
      }
      if (!near) steps.push_back(from + 0.5 * length);
    }
    steps.push_back(1.0);
    end.steps = std::move(steps);
    return std::nullopt;
  }

  // The patches of one name around the body.
  struct Band {
    std::string name;
    std::vector<Surface> strips;
    bool sharp = false;  // Whether there is a sharp line where the one before ends.
  };

  Result<Part> Assemble() {
    std::vector<Band> bands;
    std::vector<std::optional<Curve>> front_rims, rear_rims;
    std::vector<Band> skins;
    for (std::size_t r = 0; r < skin_.runs().size(); ++r) {
      const Run& run = skin_.runs()[r];
      Band own{NameOf(r), {}, r > 0 ? !skin_.SmoothInto(r) : !front_.opens};
      const double from = r == front_.run ? front_.until : 0.0;
      const double to = r == rear_.run ? rear_.until : 1.0;
      for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
        auto rows = Combined(run.shares, std::span(curves_[strip]).subspan(run.first, run.count));
        if (!rows) return rows.error();
        std::optional<Curve> front, rear;
        if (from < to) {
          const auto whole = SurfaceOf(*std::move(rows), *run.along, false);
          if (!whole) return whole.error();
          auto part = Between(*whole, from, to);
          if (!part) return part.error();
          front = RowOf(*part, 0);
          rear = RowOf(*part, part->v().size() - 1);
          own.strips.push_back(*std::move(part));
        } else if (from == 0.0 || from == 1.0) {
          front = rear = from == 0.0 ? rows->front() : rows->back();
        }
        if (r == front_.run) front_rims.push_back(std::move(front));
        if (r == rear_.run) rear_rims.push_back(std::move(rear));
      }
      if (!own.strips.empty()) skins.push_back(std::move(own));
    }
    if (auto error = Close(front_, front_rims, bands)) return *error;
    for (Band& own : skins) bands.push_back(std::move(own));
    if (auto error = Close(rear_, rear_rims, bands)) return *error;

    for (std::size_t b = 0; b < bands.size(); ++b) {
      for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
        part_.patches.push_back({PatchOf(bands[b], strip), std::move(bands[b].strips[strip])});
        part_.edges.push_back(
            {{PatchOf(bands[b], Before(strip)) + ":u1", PatchOf(bands[b], strip) + ":u0"},
             !skin_.Smooth(strip)});
        if (b == 0) continue;
        part_.edges.push_back(
            {{PatchOf(bands[b - 1], strip) + ":v1", PatchOf(bands[b], strip) + ":v0"},
             bands[b].sharp});
      }
    }
    part_.ends = {EndOf(front_), EndOf(rear_)};
    for (std::size_t own = 0; own < body_.sections.size(); ++own) Stand(own, bands);
    return std::move(part_);
  }

  std::string NameOf(std::size_t run) const {
    return skin_.runs().size() == 1 ? "skin" : "skin_" + std::to_string(run);
  }
  std::string PatchOf(const Band& band, std::size_t strip) const {
    return part_.id + "/" + band.name + "/" + std::to_string(strip);
  }
  End EndOf(const Ending& end) const {
    return end.tip || skin_.outlines()[end.section].edges.empty() ? End::kPoint : End::kFlat;
  }

  // The patches that close an end of the skin, whose rims are `rims`, from the front on.
  std::optional<Error> Close(const Ending& end, const std::vector<std::optional<Curve>>& rims,
                             std::vector<Band>& bands) const {
    if (end.Rows() == 0) return std::nullopt;
    const bool turned = end.at == 1.0;
    const std::string name = turned ? "rear" : "front";
    Band edge{name, {}, turned && !end.opens}, leading{name + "_lead", {}, false};
    std::vector<double> knots(4, 0.0);
    for (int i = 1; i < end.arcs; ++i)
      knots.insert(knots.end(), 2, static_cast<double>(i) / end.arcs);
    knots.insert(knots.end(), 4, 1.0);
    const auto along = Basis::Make(3, std::move(knots)), on = end.Along();
    if (!along) return along.error();
    if (!on) return on.error();
    for (std::size_t strip = 0; strip < skin_.strips(); ++strip) {
      const std::span<const Curve> rows = RowsOf(end, strip);
      if (end.tip) {
        std::vector<Curve> dome(rows.begin(), rows.end());
        dome.push_back(*rims[strip]);
        auto patch = SurfaceOf(std::move(dome), *along, turned);
        if (!patch) return patch.error();
        edge.strips.push_back(*std::move(patch));
        continue;
      }
      const auto touched = rows.begin() + 2 * end.arcs + 1;
      auto round = SurfaceOf({rows.begin(), touched + 1}, *along, turned);
      if (!round) return round.error();
      edge.strips.push_back(*std::move(round));
      auto lead = Leading(end, strip);
      if (!lead) return lead.error();
      if (rims[strip]) (*lead).back() = *rims[strip];
      auto patch = SurfaceOf(*std::move(lead), *on, turned);
      if (!patch) return patch.error();
      leading.strips.push_back(*std::move(patch));
    }
    if (turned && end.ball) bands.push_back(std::move(leading));
    bands.push_back(std::move(edge));
    if (!turned && end.ball) bands.push_back(std::move(leading));
    return std::nullopt;
  }

  // Tells where a section of the body is on its patches; one that a rounding takes away is not.
  void Stand(std::size_t own, const std::vector<Band>& bands) {
    const BodySection& section = body_.sections[own];
    const auto put = [&](const Band& band, double v) {
      core::Station station;
      station.patch = PatchOf(band, 0);
      station.v = v;
      station.position = section.position;
      station.rotation = section.rotation;
      station.profile = section.profile;
      part_.skeleton.stations.push_back(std::move(station));
    };
    if (own == 0 && front_.Rows() > 0) return put(bands.front(), 0.0);
    if (own + 1 == body_.sections.size() && rear_.Rows() > 0) return put(bands.back(), 1.0);
    const auto found = std::find_if(stations_.begin(), stations_.end(),
                                    [&](const Station& station) { return station.own == own; });
    const auto k = static_cast<std::size_t>(found - stations_.begin());
    // A section between two runs is the end of the first or the start of the second.
    for (std::size_t r = 0; r < skin_.runs().size(); ++r) {
      const Run& run = skin_.runs()[r];
      if (k < run.first || k >= run.first + run.count) continue;
      const double v = run.at[k - run.first];
      const double from = r == front_.run ? front_.until : 0.0;
      const double to = r == rear_.run ? rear_.until : 1.0;
      if (v < from || v > to) continue;
      const auto band = std::find_if(bands.begin(), bands.end(),
                                     [&](const Band& one) { return one.name == NameOf(r); });
      if (band != bands.end()) return put(*band, v);
      return front_.ball ? put(bands[1], 1.0) : put(bands[bands.size() - 2], 0.0);
    }
  }

  const Body& body_;
  Skin skin_;
  std::vector<Station> stations_;
  double tolerance_;
  Part part_;
  Ending front_, rear_;
  bool lost_ = false;  // Whether a ball touched no skin somewhere.
  // Around each strip: the sections of the skin, then the rows of the front end and of the rear.
  std::vector<std::vector<Curve>> curves_;
};

}  // namespace

Result<Part> BuildBody(const Body& body, double tolerance, const std::string& id) {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  auto shell = ShellOf(body, tolerance);
  if (!shell) return shell.error();
  // Its sections look back along it if they are given from the rear to the front.
  const auto& stations = shell->stations;
  double onwards = 0.0;
  for (std::size_t i = 0; i + 1 < stations.size(); ++i) {
    onwards += Dot(stations[i + 1].section.position - stations[i].section.position,
                   shell->skin.Facing(i) + shell->skin.Facing(i + 1));
  }
  if (onwards == 0.0) return Error{"The sections of a body stand at one place"};
  if (onwards < 0.0) {
    Body turned{body.sections, body.straight, body.rear, body.front};
    std::reverse(turned.sections.begin(), turned.sections.end());
    return BuildBody(turned, tolerance, id);
  }
  return Builder(body, *std::move(shell), tolerance, id).Build();
}

}  // namespace setuav::airframe
