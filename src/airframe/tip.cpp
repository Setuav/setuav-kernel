#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <set>
#include <utility>

#include "../core/blossom.h"
#include "carried.h"
#include "setuav/airframe/wing.h"
#include "setuav/core/fit.h"

namespace setuav::airframe {
namespace {

using namespace core;

bool IsSkin(const Patch& patch) {
  return patch.surface.u().first() < 0.0;  // Unlike an open trailing edge.
}

// The section that the skin of a wing starts or ends with, and how fast that and the ends of its
// chord go there along the span.
struct WingEnd {
  Curve section, change;
  Vec3 leading, trailing;
};
Result<WingEnd> EndOf(const Part& wing, bool last) {
  const auto skin = last ? std::find_if(wing.patches.rbegin(), wing.patches.rend(), IsSkin).base()
                         : std::find_if(wing.patches.begin(), wing.patches.end(), IsSkin);
  if (skin == (last ? wing.patches.begin() : wing.patches.end())) {
    return Error{wing.id + " is no lifting surface"};
  }
  const Surface& surface = last ? std::prev(skin)->surface : skin->surface;
  const Basis &around = surface.u(), &along = surface.v();
  if (around.degree() != 3) return Error{wing.id + " is no lifting surface"};
  // The slope at an end is that between its two rows (Piegl and Tiller, The NURBS Book, 3.3).
  const int own = last ? along.size() - 1 : 0, next = last ? own - 1 : 1;
  const double step =
      last ? along.knots()[own] - along.last() : along.knots()[along.degree() + 1] - along.first();
  std::vector<Vec3> section, change;
  for (int i = 0; i < around.size(); ++i) {
    section.push_back(surface.points()[surface.Index(i, own)]);
    change.push_back(along.degree() / step *
                     (surface.points()[surface.Index(i, next)] - section.back()));
  }
  const auto line = [&](std::string_view name) -> std::optional<Vec3> {
    for (const auto& [own_name, curve] : wing.skeleton.lines) {
      const double at = last ? curve.basis().last() : curve.basis().first();
      if (own_name == name) return curve.At(at).first;
    }
    return std::nullopt;
  };
  const auto leading = line("leading_edge"), trailing = line("trailing_edge");
  if (!leading || !trailing) return Error{wing.id + " has no edges"};
  return WingEnd{*Curve::Make(around, std::move(section)), *Curve::Make(around, std::move(change)),
                 *leading, *trailing};
}

// How far a guide is at one of its ends.
struct GuidesEnd {
  Vec3 leading, trailing, height;
};
GuidesEnd StartOf(const Guides& guides) {
  return {guides.leading.points().front(), guides.trailing.points().front(),
          guides.height.points().front()};
}
GuidesEnd EndOf(const Guides& guides) {
  return {guides.leading.points().back(), guides.trailing.points().back(),
          guides.height.points().back()};
}

// How they change there.
GuidesEnd PaceAt(const Guides& guides, double t) {
  return {guides.leading.At(t).first, guides.trailing.At(t).first, guides.height.At(t).first};
}

std::optional<Error> CheckGuides(const Guides& guides) {
  for (const Curve* curve : {&guides.leading, &guides.trailing, &guides.height}) {
    if (curve->basis() != guides.leading.basis() || !curve->weights().empty()) {
      return Error{"The guides of a tip or a root have one basis, and no weights"};
    }
  }
  return std::nullopt;
}

// The airfoil that the end of a wing has between guides that are at `end` there.
Result<Around> CarriedFrom(const WingEnd& wing, const GuidesEnd& end) {
  const Vec3 back = end.trailing - end.leading;
  const double size = Dot(end.height, end.height);
  if (!(size > 0.0)) return Error{"The guides give the section of a wing no height"};
  Around around{wing.section.basis(), {{}}};
  const std::vector<double> squares = SquareOf(around.basis);
  for (std::size_t i = 0; i < squares.size(); ++i) {
    const Vec3 at = wing.section.points()[i] - (end.leading + squares[i] * back);
    around.heights[0].push_back(Dot(at, end.height) / size);
    if (!(Length(at - around.heights[0].back() * end.height) <= kOnePlace)) {
      return Error{"The guides of a tip or a root do not meet its wing"};
    }
  }
  return around;
}

// Lets a tip or a root leave its wing without a corner where the airfoil changes along that: adds
// to `around` how much faster its heights change there than those between guides that are at `end`
// and go on at `pace`. An open trailing edge stays as far open.
void AddChange(Around& around, const WingEnd& wing, const GuidesEnd& end, const GuidesEnd& pace) {
  const Vec3 leading = wing.leading, trailing = wing.trailing;
  // How far the wing goes while its guides go on by 1.
  const double far = (Dot(pace.leading, leading) + Dot(pace.trailing, trailing)) /
                     (Dot(leading, leading) + Dot(trailing, trailing));
  const double size = Dot(end.height, end.height), grows = Dot(pace.height, end.height) / size;
  const std::vector<double> squares = SquareOf(around.basis);
  std::vector<double> more;
  for (std::size_t i = 0; i < squares.size(); ++i) {
    const Vec3 change = wing.change.points()[i] - (leading + squares[i] * (trailing - leading));
    more.push_back(far * Dot(change, end.height) / size - grows * around.heights[0][i]);
  }
  const double opens = 0.5 * (more.back() - more.front());
  const std::vector<double>& t = around.basis.knots();
  for (std::size_t i = 0; i < more.size(); ++i) more[i] -= opens * t[i + 1] * t[i + 2] * t[i + 3];
  around.heights.push_back(std::move(more));
}

// The control points over a cubic `basis` of what is 0 at both of its ends, with a slope of 1 at
// that at the wing and of 0 at the other.
std::vector<double> Fading(const Basis& basis, bool from_start) {
  const double at = from_start ? basis.first() : basis.last();
  const double way = (from_start ? basis.last() : basis.first()) - at;
  std::vector<double> points;
  for (int j = 0; j < basis.size(); ++j) {
    // The blossom of x (1 - x)^2.
    const auto x = [&](int k) { return (basis.knots()[j + k] - at) / way; };
    const double a = x(1), b = x(2), c = x(3);
    points.push_back(way * ((a + b + c) / 3.0 - 2.0 * (a * b + b * c + c * a) / 3.0 + a * b * c));
  }
  return points;
}

// One line of `guides` that go on after each other, over all of them.
Curve LineOf(std::span<const Guides> guides, Curve Guides::* line) {
  const int degree = guides.front().leading.basis().degree();
  std::vector<double> knots(degree + 1, guides.front().leading.basis().first());
  std::vector<Vec3> points(1, (guides.front().*line).points().front());
  for (const Guides& own : guides) {
    const Curve& curve = own.*line;
    // Where two of them meet a knot comes as often as the degree says.
    const std::vector<double>& all = curve.basis().knots();
    knots.insert(knots.end(), all.begin() + degree + 1, all.end() - 1);
    points.insert(points.end(), curve.points().begin() + 1, curve.points().end());
  }
  knots.push_back(knots.back());
  // Bases that fit their points one by one do so together.
  return *Curve::Make(*Basis::Make(degree, std::move(knots)), std::move(points));
}

CarriedBand BandOf(const Guides& guides, bool sharp) {
  CarriedBand band{guides.leading.basis(), {}, sharp, 0};
  for (std::size_t j = 0; j < guides.leading.points().size(); ++j) {
    band.rows.push_back(
        {guides.leading.points()[j], guides.trailing.points()[j], guides.height.points()[j]});
  }
  return band;
}

bool IsCubic(const Guides& guides) { return guides.leading.basis().degree() == 3; }

// Lets the second airfoil of the section go along `height` from the wing on, and fade.
void AddFading(CarriedBand& band, Vec3 height, bool from_start) {
  const std::vector<double> fading = Fading(band.along, from_start);
  for (std::size_t j = 0; j < fading.size(); ++j) band.rows[j].push_back(fading[j] * height);
}

// `curve` from its other end on, its parameter below 0.
Curve Turned(const Curve& curve) {
  std::vector<double> knots = curve.basis().knots();
  std::reverse(knots.begin(), knots.end());
  for (double& knot : knots) knot = -knot;
  std::vector<Vec3> points(curve.points().rbegin(), curve.points().rend());
  return *Curve::Make(*Basis::Make(curve.basis().degree(), std::move(knots)), std::move(points));
}

// The control points over `basis` of a cubic `curve` whose knots there it has all.
std::vector<Vec3> Over(const Basis& basis, const Curve& curve) {
  const std::vector<double>&fine = basis.knots(), &own = curve.basis().knots();
  constexpr int kDegree = 3;
  std::vector<Vec3> points;
  for (int j = 0; j < basis.size(); ++j) {
    // The blossom at the knots within its function, of any polynomial there.
    int within = std::max(j, kDegree);
    while (fine[within] == fine[within + 1]) ++within;
    int span = kDegree;
    while (!(fine[within] < own[span + 1])) ++span;
    std::array<Vec3, kMostDegree + 1> places{};
    for (int k = 0; k <= kDegree; ++k) places[k] = curve.points()[span - kDegree + k];
    points.push_back(Blossom(curve.basis(), span, places, std::span(fine).subspan(j + 1, kDegree)));
  }
  return points;
}

// A cubic basis with one knot at each of `breaks`.
Basis CubicOver(const std::vector<double>& breaks) {
  std::vector<double> knots(3, breaks.front());
  knots.insert(knots.end(), breaks.begin(), breaks.end());
  knots.insert(knots.end(), 3, breaks.back());
  return *Basis::Make(3, std::move(knots));
}

double FarthestOf(const std::vector<Vec3>& points) {
  double most = 0.0;
  for (Vec3 point : points) most = std::max(most, Length(point));
  return most;
}

// How far `heights` go at most, along the direction in which they do.
struct Thickest {
  Vec3 way;
  double most = 0.0;
};
Thickest ThickestOf(const Curve& heights) {
  Thickest found;
  const std::vector<double> breaks = heights.basis().Breaks();
  const auto look = [&](double t) {
    const Vec3 height = heights.At(t).place;
    const double length = Length(height);
    if (length > found.most) found = {1.0 / length * height, length};
  };
  for (double t : breaks) look(t);
  // Between two knots it is highest where its slope, a square function, is 0.
  const Vec3 way = found.way;
  for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
    const double from = breaks[i], all = breaks[i + 1] - from;
    const auto slope = [&](double part) { return Dot(heights.At(from + part * all).first, way); };
    // The knot at its end belongs to the next function, whose slope there is the same.
    const double a = slope(0.0), b = slope(0.5), c = slope(1.0);
    const double square = 2.0 * (a - 2.0 * b + c), line = 4.0 * b - 3.0 * a - c;
    const double root = line * line - 4.0 * square * a;
    if (!(root >= 0.0)) continue;
    const double half = -0.5 * (line + std::copysign(std::sqrt(root), line));
    for (double part : {half / square, a / half}) {
      if (part > 0.0 && part < 1.0) look(from + part * all);
    }
  }
  return found;
}

}  // namespace

Result<Part> BuildCarriedTip(const Part& wing, const Guides& guides, const std::string& id) {
  if (auto error = CheckGuides(guides)) return *error;
  const auto last = EndOf(wing, true);
  if (!last) return last.error();
  const GuidesEnd start = StartOf(guides);
  auto around = CarriedFrom(*last, start);
  if (!around) return around.error();
  std::vector<CarriedBand> bands{BandOf(guides, false)};
  if (IsCubic(guides)) {
    AddChange(*around, *last, start, PaceAt(guides, guides.leading.basis().first()));
    AddFading(bands.back(), start.height, true);
  }
  Part part = Assemble(bands, *around, id, {.first = last->section.points()});
  part.ends = {End::kJoined, End::kFlat};
  part.skeleton.lines = {{"leading_edge", guides.leading}, {"trailing_edge", guides.trailing}};
  return part;
}

Result<Part> BuildCarriedRoot(const Part& wing, std::span<const Guides> guides,
                              const std::string& id) {
  if (guides.empty()) return Error{"A root has guides"};
  std::vector<CarriedBand> bands;
  for (std::size_t i = 0; i < guides.size(); ++i) {
    if (auto error = CheckGuides(guides[i])) return *error;
    if (i > 0) {
      const GuidesEnd before = EndOf(guides[i - 1]), after = StartOf(guides[i]);
      const Basis &own = guides[i].leading.basis(), &last = guides[i - 1].leading.basis();
      if (last.degree() != own.degree()) return Error{"The guides of a root have one degree"};
      if (last.last() != own.first() || before.leading != after.leading ||
          before.trailing != after.trailing || before.height != after.height) {
        return Error{"The guides of a root go on where the ones before end"};
      }
    }
    bands.push_back(BandOf(guides[i], i > 0));
  }
  const auto first = EndOf(wing, false);
  if (!first) return first.error();
  const GuidesEnd end = EndOf(guides.back());
  auto around = CarriedFrom(*first, end);
  if (!around) return around.error();
  if (IsCubic(guides.back())) {
    AddChange(*around, *first, end, PaceAt(guides.back(), guides.back().leading.basis().last()));
    AddFading(bands.back(), end.height, false);
  }
  Part part = Assemble(bands, *around, id, {.last = first->section.points()});
  part.ends = {End::kFlat, End::kJoined};
  part.skeleton.lines = {{"leading_edge", LineOf(guides, &Guides::leading)},
                         {"trailing_edge", LineOf(guides, &Guides::trailing)}};
  return part;
}

Result<Part> BuildCap(const Part& wing, const Cap& cap, double tolerance, const std::string& id) {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  const auto end = EndOf(wing, true);
  if (!end) return end.error();
  // Both sides of the section from the leading edge on, that with the places above 0 first.
  const Curve &last = end->section, turned = Turned(last);
  std::set<double> places;
  for (const Curve* side : {&last, &turned}) {
    for (double t : side->basis().Breaks()) {
      if (t >= 0.0) places.insert(t);
    }
  }
  std::vector<double> breaks(places.begin(), places.end());
  const auto halves = [&](const Basis& basis) {
    std::pair both(Over(basis, last), Over(basis, turned));
    both.second.front() = both.first.front();
    return both;
  };
  const auto between = [](const auto& both, double first, double second) {
    std::vector<Vec3> points;
    for (std::size_t i = 0; i < both.first.size(); ++i) {
      points.push_back(first * both.first[i] + second * both.second[i]);
    }
    return points;
  };
  const Curve heights =
      *Curve::Make(CubicOver(breaks), between(halves(CubicOver(breaks)), 0.5, -0.5));
  const Thickest thickest = ThickestOf(heights);
  if (!(thickest.most > 0.0)) return Error{"The end of the wing has no thickness"};

  // How far out it goes, along the chord: half of the tolerance for that, half for the way over.
  const auto outs = FitTogether(
      [&](double t, std::span<Moving> all) {
        const CurvePoint height = heights.At(t);
        const double share = Dot(height.place, thickest.way) / thickest.most;
        const double grows = Dot(height.first, thickest.way) / thickest.most;
        const Vec3 turns = cap.trailing - cap.leading, way = cap.leading + (t * t) * turns;
        all[0] = {share * way, grows * way + (2.0 * t * share) * turns};
      },
      std::array{0.5 * tolerance}, std::move(breaks));
  if (!outs) return outs.error();
  const Basis along = outs->front().basis();
  const std::vector<Vec3>& out = outs->front().points();
  const auto sides = halves(along);
  const std::vector<Vec3> middle = between(sides, 0.5, 0.5), half = between(sides, 0.5, -0.5);

  // The rows of its patches, and those of the way that closes an open trailing edge.
  struct Rows {
    Basis over;
    std::vector<Vec3> skin, trailing;
  };
  std::vector<Rows> all;
  const auto add = [&](Rows& rows, double outward, double up) {
    // The ends are those of the wing to the last digit, and so is the leading edge.
    const std::vector<Vec3>* own = outward != 0.0 ? nullptr
                                   : up > 0.0     ? &sides.first
                                                  : &sides.second;
    for (std::size_t i = 0; i < out.size(); ++i) {
      rows.skin.push_back(own      ? (*own)[i]
                          : i == 0 ? sides.first[0]
                                   : middle[i] + outward * out[i] + up * half[i]);
    }
    const Vec3 edge = rows.skin.back();
    rows.trailing.insert(rows.trailing.end(),
                         {edge, own ? edge : middle.back() + up * half.back()});
  };
  if (cap.round) {
    const double farthest = std::max(FarthestOf(out), FarthestOf(half));
    const auto arcs = FitTogether(
        [](double v, std::span<Moving> at) {
          // Exact where it starts, in the middle and where it ends.
          const double angle = std::numbers::pi * v;
          const double up = v == 0.5 ? 0.0 : std::cos(angle);
          const double outward = v == 0.0 || v == 1.0 ? 0.0 : std::sin(angle);
          at[0] = {{outward, up, 0.0}, {std::numbers::pi * up, -std::numbers::pi * outward, 0.0}};
        },
        std::array{0.5 * tolerance / farthest}, {0.0, 0.5, 1.0});
    if (!arcs) return arcs.error();
    all.push_back({arcs->front().basis(), {}, {}});
    for (Vec3 point : arcs->front().points()) add(all.back(), point.x, point.y);
  } else {
    all.push_back({*Basis::Make(1, {0.0, 0.0, 1.0, 1.0}), {}, {}});
    add(all.back(), 0.0, 1.0);
    add(all.back(), 1.0, 0.0);
    all.push_back({*Basis::Make(1, {1.0, 1.0, 2.0, 2.0}), {}, {}});
    add(all.back(), 1.0, 0.0);
    add(all.back(), 0.0, -1.0);
  }

  Part part;
  part.id = id;
  part.ends = {End::kJoined, End::kJoined};
  const bool open = sides.first.back() != sides.second.back();
  for (std::size_t n = 0; n < all.size(); ++n) {
    const std::string number = all.size() == 1 ? "" : "_" + std::to_string(n);
    const std::string skin = id + "/skin" + number, trailing = id + "/trailing" + number;
    part.patches.push_back({skin, *Surface::Make(along, all[n].over, std::move(all[n].skin))});
    if (n > 0) part.edges.push_back({{id + "/skin_0:v1", skin + ":v0"}, true});
    if (!open) continue;
    part.patches.push_back(
        {trailing, *Surface::Make(AcrossTheEdge(), all[n].over, std::move(all[n].trailing))});
    part.edges.push_back({{skin + ":u1", trailing + ":u0"}, true});
    if (n > 0) part.edges.push_back({{id + "/trailing_0:v1", trailing + ":v0"}, false});
  }
  return part;
}

}  // namespace setuav::airframe
