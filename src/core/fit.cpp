#include "setuav/core/fit.h"

#include <algorithm>
#include <cmath>
#include <map>

#include "blossom.h"
#include "homogeneous.h"

namespace setuav::core {
namespace {

// Whether as many places as the functions of `basis` make a curve: each has to lie where the
// function of its number is not 0 (Schoenberg and Whitney).
std::optional<Error> Suit(const Basis& basis, std::span<const double> params) {
  const int count = basis.size(), degree = basis.degree();
  if (static_cast<int>(params.size()) != count) {
    return Error{"The knots ask for " + std::to_string(count) + " places, not " +
                 std::to_string(params.size())};
  }
  const auto& knots = basis.knots();
  for (int i = 0; i < count; ++i) {
    if (i > 0 && !(params[i - 1] < params[i])) return Error{"The places do not follow each other"};
    const bool at_end =
        (i == 0 && params[i] == basis.first()) || (i == count - 1 && params[i] == basis.last());
    if (!at_end && !(knots[i] < params[i] && params[i] < knots[i + degree + 1])) {
      return Error{"The places do not fit the knots"};
    }
  }
  return std::nullopt;
}

std::vector<Condition> PlacesAt(std::span<const double> params) {
  std::vector<Condition> conditions;
  for (double t : params) conditions.push_back({t, 0});
  return conditions;
}

// Turns `values`, `columns` to each of `conditions`, into the control points of a curve that
// meets them. The matrix of B-spline functions is banded and needs no change of rows (de Boor, A
// Practical Guide to Splines, chapter XIII). Fails where one of them is met by no curve.
std::optional<Error> Solve(const Basis& basis, std::span<const Condition> conditions,
                           std::span<Weighted> values, int columns) {
  const int count = basis.size(), degree = basis.degree();
  if (static_cast<int>(conditions.size()) != count) {
    return Error{"The knots ask for " + std::to_string(count) + " values, not " +
                 std::to_string(conditions.size())};
  }
  const int width = 2 * degree + 1;  // Of the band; the diagonal is in its middle.
  std::vector<double> band(static_cast<std::size_t>(count) * width, 0.0);
  const auto cell = [&](int row, int column) -> double& {
    return band[static_cast<std::size_t>(row) * width + (column - row + degree)];
  };
  for (int i = 0; i < count; ++i) {
    const int order = conditions[i].order;
    const BasisRow row = basis.At(conditions[i].at, order);
    for (int k = 0; k <= degree; ++k) {
      if (std::abs(row.first + k - i) <= degree) cell(i, row.first + k) = row.value[order][k];
    }
  }
  const auto value = [&](int row, int column) -> Weighted& {
    return values[static_cast<std::size_t>(row) * columns + column];
  };
  for (int i = 0; i < count; ++i) {
    if (cell(i, i) == 0.0) return Error{"The values do not fit the knots"};
    for (int below = i + 1; below <= std::min(i + degree, count - 1); ++below) {
      const double share = cell(below, i) / cell(i, i);
      if (share == 0.0) continue;
      for (int k = i; k <= std::min(i + degree, count - 1); ++k) {
        cell(below, k) -= share * cell(i, k);
      }
      for (int c = 0; c < columns; ++c) value(below, c).Add(-share, value(i, c));
    }
  }
  for (int i = count - 1; i >= 0; --i) {
    for (int c = 0; c < columns; ++c) {
      Weighted left = value(i, c);
      for (int k = i + 1; k <= std::min(i + degree, count - 1); ++k) {
        left.Add(-cell(i, k), value(k, c));
      }
      const double per = 1.0 / cell(i, i);
      value(i, c) = {per * left.p, per * left.w};
    }
  }
  return std::nullopt;
}

}  // namespace

Result<std::vector<double>> Shares(const Basis& basis, std::span<const Condition> conditions) {
  const int count = basis.size();
  // Each value in turn as 1 and the others as 0, three to a point.
  const int columns = (count + 2) / 3;
  std::vector<Weighted> values(conditions.size() * columns);
  const auto number = [](Weighted& of, int i) -> double& {
    return i == 0 ? of.p.x : i == 1 ? of.p.y : of.p.z;
  };
  for (int i = 0; i < static_cast<int>(conditions.size()) && i < count; ++i) {
    number(values[static_cast<std::size_t>(i) * columns + i / 3], i % 3) = 1.0;
  }
  if (auto error = Solve(basis, conditions, values, columns)) return *error;
  std::vector<double> shares;
  for (int j = 0; j < count; ++j) {
    for (int i = 0; i < count; ++i) {
      shares.push_back(number(values[static_cast<std::size_t>(j) * columns + i / 3], i % 3));
    }
  }
  return shares;
}

Result<Curve> Interpolate(const Basis& basis, std::span<const Condition> conditions,
                          std::span<const Vec3> given) {
  if (given.size() != conditions.size()) return Error{"There is not one value to each condition"};
  std::vector<Weighted> values;
  for (Vec3 value : given) values.push_back({value, 0.0});
  if (auto error = Solve(basis, conditions, values, 1)) return *error;
  std::vector<Vec3> points;
  for (const Weighted& value : values) points.push_back(value.p);
  return Curve::Make(basis, std::move(points));
}

Result<Curve> Interpolate(const Basis& basis, std::span<const double> params,
                          std::span<const Vec3> places) {
  if (places.size() != params.size()) return Error{"There is not one place to each parameter"};
  if (auto error = Suit(basis, params)) return *error;
  return Interpolate(basis, PlacesAt(params), places);
}

Result<Surface> Loft(std::span<const Curve> sections, std::span<const double> at,
                     const Basis& along) {
  if (sections.empty() || sections.size() != at.size()) {
    return Error{"There is not one section to each place"};
  }
  const Basis& around = sections[0].basis();
  bool rational = false;
  for (const Curve& section : sections) {
    if (section.basis() != around) return Error{"The sections differ in degree or knots"};
    rational = rational || !section.weights().empty();
  }
  std::vector<Weighted> values;
  for (const Curve& section : sections) {
    for (int i = 0; i < around.size(); ++i) {
      const double weight = section.weights().empty() ? 1.0 : section.weights()[i];
      values.push_back(WithWeight(section.points()[i], weight));
    }
  }
  if (auto error = Suit(along, at)) return *error;
  if (auto error = Solve(along, PlacesAt(at), values, around.size())) return *error;
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (const Weighted& value : values) {
    points.push_back(rational ? (1.0 / value.w) * value.p : value.p);
    if (rational) weights.push_back(value.w);
  }
  return Surface::Make(around, along, std::move(points), std::move(weights));
}

Result<std::vector<Curve>> FitTogether(const std::function<void(double t, std::span<Moving>)>& rows,
                                       std::span<const double> tolerances,
                                       std::vector<double> breaks) {
  const std::size_t count = tolerances.size();
  std::map<double, std::vector<Moving>> known;
  const auto at = [&](double t) -> const std::vector<Moving>& {
    auto [found, is_new] = known.try_emplace(t);
    if (is_new) {
      found->second.resize(count);
      rows(t, found->second);
    }
    return found->second;
  };
  while (true) {
    const std::size_t spans = breaks.size() - 1;
    std::vector<double> knots(3, breaks.front());
    knots.insert(knots.end(), breaks.begin(), breaks.end());
    knots.insert(knots.end(), 3, breaks.back());
    const auto basis = Basis::Make(3, std::move(knots));
    if (!basis) return basis.error();
    // Two more than the breaks: how it leaves its ends, or another place in the outer spans.
    const double first = breaks[0], last = breaks[spans];
    const double second = first + (breaks[1] - first) / 3.0;
    const double before = last - (last - breaks[spans - 1]) / 3.0;
    std::vector<Condition> led{{first, 0}, {first, 1}}, free{{first, 0}, {second, 0}};
    for (std::vector<Condition>* own : {&led, &free}) {
      for (std::size_t i = 1; i < spans; ++i) own->push_back({breaks[i], 0});
      own->push_back(own == &led ? Condition{last, 1} : Condition{before, 0});
      own->push_back({last, 0});
    }
    std::vector<Curve> curves;
    for (std::size_t row = 0; row < count; ++row) {
      const bool known_ends = IsFinite(at(first)[row].along) && IsFinite(at(last)[row].along);
      const std::vector<Condition>& conditions = known_ends ? led : free;
      std::vector<Vec3> values;
      for (const Condition& condition : conditions) {
        const Moving& own = at(condition.at)[row];
        values.push_back(condition.order == 0 ? own.place : own.along);
      }
      auto curve = Interpolate(*basis, conditions, values);
      if (!curve) return curve.error();
      curves.push_back(*std::move(curve));
    }
    // Such a curve is farthest off in the middle of a span; where both sides of it are alike and
    // it is right there, it is so at the quarters.
    std::vector<double> halved;
    for (std::size_t i = 0; i < spans; ++i) {
      halved.push_back(breaks[i]);
      const double length = breaks[i + 1] - breaks[i];
      bool near = true;
      for (const double part : {0.5, 0.25, 0.75}) {
        const double t = breaks[i] + part * length;
        const std::vector<Moving>& own = at(t);
        for (std::size_t row = 0; row < count && near; ++row) {
          near = Length(curves[row].At(t).place - own[row].place) <= tolerances[row];
        }
      }
      if (near) continue;
      const double middle = breaks[i] + 0.5 * length;
      if (!(breaks[i] < middle && middle < breaks[i + 1])) {
        return Error{"No smooth curve comes as near as asked"};
      }
      halved.push_back(middle);
    }
    halved.push_back(last);
    if (halved.size() == breaks.size()) return curves;
    breaks = std::move(halved);
  }
}

Result<Surface> Between(const Surface& surface, double from, double to) {
  const Basis& v = surface.v();
  if (!(v.first() <= from && from < to && to <= v.last())) {
    return Error{"The surface has no such part"};
  }
  if (from == v.first() && to == v.last()) return surface;
  const int q = v.degree(), across = surface.u().size();
  std::vector<double> knots(q + 1, from);
  for (double t : v.knots()) {
    if (from < t && t < to) knots.push_back(t);
  }
  knots.insert(knots.end(), q + 1, to);
  const auto basis = Basis::Make(q, knots);
  if (!basis) return basis.error();
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (int j = 0; j < basis->size(); ++j) {
    // An end of its own the surface keeps to the last digit.
    const bool first = j == 0 && from == v.first();
    if (first || (j == basis->size() - 1 && to == v.last())) {
      const std::size_t row = surface.Index(0, first ? 0 : v.size() - 1);
      for (int i = 0; i < across; ++i) {
        points.push_back(surface.points()[row + i]);
        if (!surface.weights().empty()) weights.push_back(surface.weights()[row + i]);
      }
      continue;
    }
    // A control point is the blossom at the knots within its function, of any polynomial there.
    int own = std::max(j, q);
    while (knots[own] == knots[own + 1]) ++own;
    int span = q;
    while (!(knots[own] < v.knots()[span + 1])) ++span;
    const std::span<const double> at = std::span(knots).subspan(j + 1, q);
    for (int i = 0; i < across; ++i) {
      std::array<Vec3, kMostDegree + 1> places{};
      std::array<double, kMostDegree + 1> counts{};
      for (int k = 0; k <= q; ++k) {
        const std::size_t index = surface.Index(i, span - q + k);
        counts[k] = surface.weights().empty() ? 1.0 : surface.weights()[index];
        places[k] = counts[k] * surface.points()[index];
      }
      const Vec3 place = Blossom(v, span, places, at);
      if (surface.weights().empty()) {
        points.push_back(place);
      } else {
        weights.push_back(Blossom(v, span, counts, at));
        points.push_back((1.0 / weights.back()) * place);
      }
    }
  }
  return Surface::Make(surface.u(), *basis, std::move(points), std::move(weights));
}

}  // namespace setuav::core
