#include "setuav/airframe/airfoil.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "../core/root.h"
#include "jet.h"
#include "setuav/core/fit.h"

namespace setuav::airframe {
namespace {

using namespace core;

Jet Polynomial(const std::array<double, 4>& of, Jet x) {
  return of[0] + x * (of[1] + x * (of[2] + x * of[3]));
}
Jet SlopeOf(const std::array<double, 4>& of, Jet x) {
  return of[1] + x * (2.0 * of[2] + x * (3.0 * of[3]));
}

struct Outline {
  Jet x, z;
};

// The outline of `form` at a parameter whose square is the place on the mean line, along the lower
// side while it is below 0. The thickness stands square on the mean line (Jacobs, Ward and
// Pinkerton, The Characteristics of 78 Related Airfoil Sections, NACA Report 460, 1933).
Outline OutlineAt(const NacaForm& form, double parameter) {
  const double side = parameter < 0.0 ? -1.0 : 1.0;
  const Jet root{side * parameter, side, 0.0}, x = root * root;
  const Jet half = 5.0 * form.thickness * root *
                   (0.2969 - root * (0.1260 + x * (0.3516 - x * (0.2843 - x * 0.1015))));
  const auto& line = x.value < form.position ? form.front : form.rear;
  const Jet slope = SlopeOf(line, x), stretch = Sqrt(1.0 + slope * slope);
  const Jet out = side * half / stretch;
  return {x - out * slope, Polynomial(line, x) + out};
}

std::string Quoted(std::string_view code) { return "'" + std::string(code) + "'"; }

// The mean lines of five digits by the second of them: the place where the front part ends, k1,
// and k2 / k1 for a reflexed one (Ladson, Brooks, Hill and Sproles, Computer Program To Obtain
// Ordinates for NACA Airfoils, NASA TM-4741, 1996; for a design lift coefficient of 0.3).
struct FiveDigits {
  double place, k1, ratio;
};
constexpr FiveDigits kStandard[] = {{0.0580, 361.4, 0.0},
                                    {0.1260, 51.64, 0.0},
                                    {0.2025, 15.957, 0.0},
                                    {0.2900, 6.643, 0.0},
                                    {0.3910, 3.230, 0.0}};
constexpr FiveDigits kReflexed[] = {{0.1300, 51.99, 0.000764},
                                    {0.2170, 15.793, 0.00677},
                                    {0.3180, 6.520, 0.0303},
                                    {0.4410, 3.191, 0.1355}};
constexpr double kTabulatedLift = 0.3;

Result<NacaForm> FormOf(std::string_view code) {
  const std::string name = "NACA " + std::to_string(code.size()) + "-digit code " + Quoted(code);
  const auto digit = [&](std::size_t i) { return code[i] - '0'; };
  const std::size_t count = code.size();
  if ((count != 4 && count != 5) ||
      !std::all_of(code.begin(), code.end(), [](char c) { return c >= '0' && c <= '9'; })) {
    return Error{"A NACA code has four or five digits, not " + Quoted(code)};
  }
  NacaForm form;
  form.thickness = (10 * digit(count - 2) + digit(count - 1)) / 100.0;
  if (count == 4) {
    const double camber = digit(0) / 100.0, place = digit(1) / 10.0;
    if (camber == 0.0) return form;
    if (place == 0.0) {
      return Error{name + " has " + code[0] +
                   "% camber but camber-position digit 0; a cambered section needs a camber "
                   "position of 1-9, a symmetric one uses '00'"};
    }
    const double before = camber / (place * place), rest = 1.0 - place;
    const double behind = camber / (rest * rest);
    form.position = place;
    form.front = {0.0, 2.0 * place * before, -before, 0.0};
    form.rear = {(1.0 - 2.0 * place) * behind, 2.0 * place * behind, -behind, 0.0};
    return form;
  }
  const bool reflexed = digit(2) == 1;
  const int first = reflexed ? 2 : 1;
  if (digit(2) > 1) {
    return Error{name + " has reflex digit " + code[2] + "; expected 0 (standard) or 1 (reflexed)"};
  }
  if (digit(1) < first || digit(1) > 5) {
    return Error{name + " has camber-position digit " + code[1] + "; " +
                 (reflexed ? "reflexed mean lines expect 2-5" : "expected 1-5")};
  }
  const FiveDigits& line = reflexed ? kReflexed[digit(1) - 2] : kStandard[digit(1) - 1];
  // The first digit is 20/3 of the design lift coefficient.
  const double scale = line.k1 / 6.0 * (0.15 * digit(0) / kTabulatedLift);
  const double r = line.place, cube = r * r * r, rest = 1.0 - r;
  const double falls = line.ratio * rest * rest * rest + cube;
  form.position = r;
  if (reflexed) {
    const double k = line.ratio;
    form.front = {0.0, scale * (3.0 * r * r - falls), scale * -3.0 * r, scale};
    form.rear = {scale * (cube - k * cube), scale * (3.0 * k * r * r - falls), scale * -3.0 * k * r,
                 scale * k};
  } else {
    form.front = {0.0, scale * r * r * (3.0 - r), scale * -3.0 * r, scale};
    form.rear = {scale * cube, -scale * cube, 0.0, 0.0};
  }
  return form;
}

using Point = std::array<double, 2>;

// Where the foremost place of an outline is, and on which side of the foremost of its points: below
// 0 before that.
struct Front {
  double x, side;
};

// That of the parabola through the foremost point `b` and those beside it, each as far on as the
// root of the distance to it (Lee, Choosing nodes in parametric curve interpolation, 1989).
Front FrontOf(const Point& a, const Point& b, const Point& c) {
  const double before = std::sqrt(std::hypot(b[0] - a[0], b[1] - a[1]));
  const double after = std::sqrt(std::hypot(c[0] - b[0], c[1] - b[1]));
  const double falls = (a[0] - b[0]) / before, rises = (c[0] - b[0]) / after;
  const double bend = (falls + rises) / (before + after);
  if (!(bend > 0.0)) return {b[0], 0.0};
  const double slope = (rises * before - falls * after) / (before + after);
  return {b[0] - 0.25 * slope * slope / bend, -slope};
}

}  // namespace

Result<Airfoil> Airfoil::Naca(std::string_view code) {
  const auto form = FormOf(code);
  if (!form) return form.error();
  // Its foremost point lies a little above the start of the mean line where that rises.
  const double nose = RootOf(
      [&](double t) {
        const Jet x = OutlineAt(*form, t).x;
        return Sloped{x.first, x.second};
      },
      0.0, 1.0, 0.0);
  const double start = OutlineAt(*form, nose).x.value;
  // The sides end square to the mean line, one a little before the other.
  const double end = std::min(OutlineAt(*form, 1.0).x.value, OutlineAt(*form, -1.0).x.value);
  return Airfoil(Drawn{*form, nose, start, end - start});
}

Result<Airfoil> Airfoil::Through(std::span<const std::array<double, 2>> points) {
  const auto ahead = [](const auto& a, const auto& b) { return a[0] < b[0]; };
  if (points.size() < 3) return Error{"An airfoil needs three points at least"};
  if (!std::all_of(points.begin(), points.end(),
                   [](const auto& p) { return std::isfinite(p[0]) && std::isfinite(p[1]); })) {
    return Error{"An airfoil has a point that is no place"};
  }
  const auto nose = std::min_element(points.begin(), points.end(), ahead);
  const auto tail = std::max_element(points.begin(), points.end(), ahead);
  if (!((*tail)[0] > (*nose)[0])) return Error{"An airfoil has no chord"};
  // The foremost point of a file is seldom the foremost place of the airfoil.
  const auto before = std::find_if(std::make_reverse_iterator(nose), points.rend(),
                                   [&](const Point& p) { return p != *nose; });
  const auto after = std::find_if(nose, points.end(), [&](const Point& p) { return p != *nose; });
  const Front front = before == points.rend() || after == points.end()
                          ? Front{(*nose)[0], 0.0}
                          : FrontOf(*before, *nose, *after);
  const double chord = (*tail)[0] - front.x;

  // Each side from there on: the root of the place, and the height. What does not lead on is left
  // out, as a point given twice or the line that closes a blunt trailing edge.
  std::vector<Point> sides[2];
  double middle[2];  // The mean height of each.
  for (int i = 0; i < 2; ++i) {
    std::vector<Point> side;
    for (auto p = nose;; i == 0 ? --p : ++p) {
      const bool is_beyond = *p == *nose && (i == 0 ? front.side < 0.0 : front.side > 0.0);
      if (!is_beyond && (side.empty() || (*p)[0] > side.back()[0])) side.push_back(*p);
      if (p == (i == 0 ? points.begin() : points.end() - 1)) break;
    }
    // One that ends more than a step before the trailing edge has no point there; a smaller rest
    // is that of two sides that do not end quite alike.
    const double last = side.empty() ? front.x : side.back()[0];
    const double step = last - (side.size() < 2 ? front.x : side[side.size() - 2][0]);
    if ((*tail)[0] - last > step) side.push_back(*tail);
    const double length = side.back()[0] - front.x;
    middle[i] = 0.0;
    for (const Point& p : side) {
      sides[i].push_back({std::sqrt((p[0] - front.x) / length), p[1] / chord});
      middle[i] += p[1] / static_cast<double>(side.size());
    }
  }
  if (middle[0] < middle[1]) std::swap(sides[0], sides[1]);
  std::vector<double> at;
  std::vector<Vec3> heights;
  for (auto p = sides[1].rbegin(); p != sides[1].rend(); ++p) {
    at.push_back(-(*p)[0]);
    heights.push_back({0.0, (*p)[1], 0.0});
  }
  for (const Point& p : sides[0]) {
    if (p[0] == at.back()) continue;  // The foremost point, if it is that of both.
    at.push_back(p[0]);
    heights.push_back({0.0, p[1], 0.0});
  }
  const auto basis = Basis::Through(std::min<int>(3, static_cast<int>(at.size()) - 1), at);
  if (!basis) return basis.error();
  auto curve = Interpolate(*basis, at, heights);
  if (!curve) return curve.error();
  return Airfoil(*std::move(curve));
}

Airfoil Airfoil::Shaped(double thickness, double camber, double gap) const {
  Airfoil shaped = *this;
  shaped.thickness_ *= thickness;
  shaped.camber_ *= camber;
  shaped.gap_ = thickness * gap_ + gap;
  return shaped;
}

Passing Airfoil::Plain(double s) const {
  if (const Curve* curve = std::get_if<Curve>(&outline_)) {
    const CurvePoint at = curve->At(s);
    return {at.place.y, at.first.y};
  }
  const Drawn& drawn = *std::get_if<Drawn>(&outline_);
  if (s == 0.0) {
    // It goes by the root of the place from there, whose square the outline follows.
    const Outline at = OutlineAt(drawn.form, drawn.nose);
    return {at.z.value / drawn.length, at.z.first * std::sqrt(2.0 / (at.x.second * drawn.length))};
  }
  const double side = s < 0.0 ? -1.0 : 1.0, want = drawn.start + drawn.length * s * s;
  const double nose = side * drawn.nose;
  const double t = side * RootOf(
                              [&](double way) {
                                const Jet x = OutlineAt(drawn.form, side * way).x;
                                return Sloped{x.value - want, side * x.first};
                              },
                              nose, 1.0, nose + (1.0 - nose) * side * s);
  const Outline at = OutlineAt(drawn.form, t);
  return {at.z.value / drawn.length, at.z.first / at.x.first * 2.0 * s};
}

Passing Airfoil::At(double s) const {
  const Passing here = Plain(s);
  if (thickness_ == 1.0 && camber_ == 1.0) {
    return {here.value + 0.5 * gap_ * s * std::abs(s), here.along + gap_ * std::abs(s)};
  }
  const Passing there = Plain(-s);
  const double middle = 0.5 * (here.value + there.value), half = 0.5 * (here.value - there.value);
  const double turns = 0.5 * (here.along - there.along), opens = 0.5 * (here.along + there.along);
  return {camber_ * middle + thickness_ * half + 0.5 * gap_ * s * std::abs(s),
          camber_ * turns + thickness_ * opens + gap_ * std::abs(s)};
}

}  // namespace setuav::airframe
