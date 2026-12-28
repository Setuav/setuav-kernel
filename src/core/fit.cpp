#include "setuav/core/fit.h"

#include <algorithm>

#include "homogeneous.h"

namespace setuav::core {
namespace {

// Turns `values`, `columns` to each of `params`, into the control points of a curve through them.
// The matrix of B-spline functions is banded and needs no change of rows (de Boor, A Practical
// Guide to Splines, chapter XIII).
std::optional<Error> Solve(const Basis& basis, std::span<const double> params,
                           std::span<Weighted> values, int columns) {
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
  const int width = 2 * degree + 1;  // Of the band; the diagonal is in its middle.
  std::vector<double> band(static_cast<std::size_t>(count) * width, 0.0);
  const auto cell = [&](int row, int column) -> double& {
    return band[static_cast<std::size_t>(row) * width + (column - row + degree)];
  };
  for (int i = 0; i < count; ++i) {
    const BasisRow row = basis.At(params[i]);
    for (int k = 0; k <= degree; ++k) {
      if (std::abs(row.first + k - i) <= degree) cell(i, row.first + k) = row.value[0][k];
    }
  }
  const auto value = [&](int row, int column) -> Weighted& {
    return values[static_cast<std::size_t>(row) * columns + column];
  };
  for (int i = 0; i < count; ++i) {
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

Result<Curve> Interpolate(const Basis& basis, std::span<const double> params,
                          std::span<const Vec3> places) {
  if (places.size() != params.size()) return Error{"There is not one place to each parameter"};
  std::vector<Weighted> values;
  for (Vec3 place : places) values.push_back({place, 0.0});
  if (auto error = Solve(basis, params, values, 1)) return *error;
  std::vector<Vec3> points;
  for (const Weighted& value : values) points.push_back(value.p);
  return Curve::Make(basis, std::move(points));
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
  if (auto error = Solve(along, at, values, around.size())) return *error;
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (const Weighted& value : values) {
    points.push_back(rational ? (1.0 / value.w) * value.p : value.p);
    if (rational) weights.push_back(value.w);
  }
  return Surface::Make(around, along, std::move(points), std::move(weights));
}

}  // namespace setuav::core
