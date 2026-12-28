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

// Within this OpenCASCADE takes two places for one: docs/oml-contract.md, 7.
constexpr double kOnePlace = 1e-7;

// The section that the skin of a wing ends with.
Result<Curve> LastOf(const Part& wing) {
  const auto skin =
      std::find_if(wing.patches.rbegin(), wing.patches.rend(), [](const Patch& patch) {
        return patch.surface.u().first() < 0.0;  // An open trailing edge comes after it.
      });
  if (skin == wing.patches.rend() || skin->surface.u().degree() != 3) {
    return Error{wing.id + " is no lifting surface"};
  }
  const auto& points = skin->surface.points();
  return Curve::Make(skin->surface.u(), {points.end() - skin->surface.u().size(), points.end()});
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
  const Curve &leading = guides.leading, &trailing = guides.trailing, &height = guides.height;
  for (const Curve* curve : {&leading, &trailing, &height}) {
    if (curve->basis() != leading.basis() || !curve->weights().empty()) {
      return Error{"The guides of a tip have one basis, and no weights"};
    }
  }
  const auto last = LastOf(wing);
  if (!last) return last.error();
  const Vec3 nose = leading.points().front(), back = trailing.points().front() - nose;
  const Vec3 up = height.points().front();
  const double size = Dot(up, up);
  if (!(size > 0.0)) return Error{"The guides of a tip give its section no height"};
  Around around{last->basis(), {{}}};
  const std::vector<double> squares = SquareOf(last->basis());
  for (std::size_t i = 0; i < squares.size(); ++i) {
    const Vec3 at = last->points()[i] - (nose + squares[i] * back);
    around.heights[0].push_back(Dot(at, up) / size);
    if (!(Length(at - around.heights[0].back() * up) <= kOnePlace)) {
      return Error{"The guides of a tip do not start at the end of its wing"};
    }
  }
  CarriedBand band{leading.basis(), {}, false, 0};
  for (std::size_t j = 0; j < leading.points().size(); ++j) {
    band.rows.push_back({leading.points()[j], trailing.points()[j], height.points()[j]});
  }
  std::vector<CarriedBand> bands{std::move(band)};
  Part part = Assemble(bands, around, id, last->points());
  part.ends = {End::kJoined, End::kFlat};
  part.skeleton.lines = {{"leading_edge", leading}, {"trailing_edge", trailing}};
  return part;
}

Result<Part> BuildCap(const Part& wing, const Cap& cap, double tolerance, const std::string& id) {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  const auto last = LastOf(wing);
  if (!last) return last.error();
  // Both sides of the section from the leading edge on, that with the places above 0 first.
  const Curve turned = Turned(*last);
  std::set<double> places;
  for (const Curve* side : {&*last, &turned}) {
    for (double t : side->basis().Breaks()) {
      if (t >= 0.0) places.insert(t);
    }
  }
  std::vector<double> breaks(places.begin(), places.end());
  const auto halves = [&](const Basis& basis) {
    std::pair both(Over(basis, *last), Over(basis, turned));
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
