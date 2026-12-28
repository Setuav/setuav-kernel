#include "setuav/core/curve.h"

#include <algorithm>

#include "homogeneous.h"

namespace setuav::core {

std::optional<Error> CheckPoints(std::size_t count, std::span<const Vec3> points,
                                 std::span<const double> weights) {
  if (points.size() != count) {
    return Error{"The knots ask for " + std::to_string(count) + " points, not " +
                 std::to_string(points.size())};
  }
  if (!std::all_of(points.begin(), points.end(), IsFinite)) return Error{"A point is no place"};
  if (weights.empty()) return std::nullopt;
  if (weights.size() != count) return Error{"There is not one weight to each point"};
  const auto fits = [](double w) { return std::isfinite(w) && w > 0.0; };
  if (!std::all_of(weights.begin(), weights.end(), fits)) return Error{"A weight is not above 0"};
  return std::nullopt;
}

Result<Curve> Curve::Make(Basis basis, std::vector<Vec3> points, std::vector<double> weights) {
  if (auto error = CheckPoints(basis.size(), points, weights)) return *error;
  return Curve(std::move(basis), std::move(points), std::move(weights));
}

CurvePoint Curve::At(double t) const {
  const BasisRow row = basis_.At(t, 2);
  Weighted sum[3];
  for (int i = 0; i <= basis_.degree(); ++i) {
    const int at = row.first + i;
    const Weighted point = WithWeight(points_[at], weights_.empty() ? 1.0 : weights_[at]);
    for (int k = 0; k < 3; ++k) sum[k].Add(row.value[k][i], point);
  }
  if (weights_.empty()) return {sum[0].p, sum[1].p, sum[2].p};
  const double per = 1.0 / sum[0].w;
  CurvePoint at;
  at.place = per * sum[0].p;
  at.first = per * (sum[1].p - sum[1].w * at.place);
  at.second = per * (sum[2].p - 2.0 * sum[1].w * at.first - sum[2].w * at.place);
  return at;
}

}  // namespace setuav::core
