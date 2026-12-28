#include "setuav/core/surface.h"

#include <algorithm>
#include <optional>

#include "homogeneous.h"
#include "rounding.h"
#include "setuav/core/curve.h"

namespace setuav::core {
namespace {

// The place and the derivatives that weighted `sum`s stand for, by the derivative over `u` and
// over `v`.
SurfacePoint Unweighted(const Weighted (&sum)[3][3], bool rational) {
  if (!rational) {
    return {sum[0][0].p, sum[1][0].p, sum[0][1].p, sum[2][0].p, sum[1][1].p, sum[0][2].p};
  }
  const double per = 1.0 / sum[0][0].w;
  SurfacePoint at;
  at.place = per * sum[0][0].p;
  at.u = per * (sum[1][0].p - sum[1][0].w * at.place);
  at.v = per * (sum[0][1].p - sum[0][1].w * at.place);
  at.uu = per * (sum[2][0].p - 2.0 * sum[1][0].w * at.u - sum[2][0].w * at.place);
  at.vv = per * (sum[0][2].p - 2.0 * sum[0][1].w * at.v - sum[0][2].w * at.place);
  at.uv = per * (sum[1][1].p - sum[1][0].w * at.v - sum[0][1].w * at.u - sum[1][1].w * at.place);
  return at;
}

// The most that the first derivatives of the functions can add up to, whatever their signs: each is
// the difference of two functions of the degree below, times the degree and over the knots that one
// of these spans.
double SteepestOf(const Basis& basis) {
  const auto& knots = basis.knots();
  double least = basis.last() - basis.first();
  for (int i = 1; i < basis.size(); ++i) {
    least = std::min(least, knots[i + basis.degree()] - knots[i]);
  }
  return 2.0 * basis.degree() / least;
}

// The direction of `a x b`, if there is one beyond what rounding may make of it: `a` and `b` may be
// off by `off_a` and `off_b`.
std::optional<Vec3> Across(Vec3 a, double off_a, Vec3 b, double off_b) {
  const Vec3 across = Cross(a, b);
  const double long_a = Length(a), long_b = Length(b), length = Length(across);
  // A component is the difference of two products, and each of these two parts of the whole is
  // no longer than both lengths together.
  const double off =
      long_a * off_b + long_b * off_a + off_a * off_b + 2.0 * Rounding(2) * long_a * long_b;
  if (!(length > off)) return std::nullopt;
  return (1.0 / length) * across;
}

// Which way it goes on from a place: ahead, but back from the last one.
double Onwards(const Basis& basis, double at) { return at < basis.last() ? 1.0 : -1.0; }

}  // namespace

Surface::Surface(Basis u, Basis v, std::vector<Vec3> points, std::vector<double> weights)
    : u_(std::move(u)), v_(std::move(v)), points_(std::move(points)), weights_(std::move(weights)) {
  // A function rounds 6 times for each degree (two differences, their sum, a quotient, a product
  // and a sum of terms above 0), and so does its derivative. Adding up the products with the points
  // rounds once more for each degree and once besides, along `u` and along `v`.
  const int plain = (6 + 1) * (u_.degree() + v_.degree()) + 2;
  const double steep_u = SteepestOf(u_), steep_v = SteepestOf(v_);
  double farthest = 0.0;
  for (Vec3 point : points_) farthest = std::max(farthest, Length(point));
  // The functions are above 0 and add up to 1, so their sums are no larger than the farthest point.
  if (weights_.empty()) {
    const double off = Rounding(plain) * farthest;
    off_ = {off, steep_u * off, steep_v * off, steep_u * steep_v * off};
    return;
  }
  // The products with the weights round too, and every step of `Unweighted`. The counts are those
  // of its longest chain, the factors its terms added up: a weight over the sum of the weights is
  // at most the largest over the smallest.
  const auto [low, high] = std::minmax_element(weights_.begin(), weights_.end());
  const double uneven = *high / *low;
  const double first = Rounding(4 * plain + 7) * 2.0 * uneven * farthest;
  off_ = {Rounding(2 * plain + 3) * farthest, steep_u * first, steep_v * first,
          Rounding(6 * plain + 13) * (2.0 + 4.0 * uneven) * uneven * steep_u * steep_v * farthest};
}

Result<Surface> Surface::Make(Basis u, Basis v, std::vector<Vec3> points,
                              std::vector<double> weights) {
  const auto count = static_cast<std::size_t>(u.size()) * static_cast<std::size_t>(v.size());
  if (auto error = CheckPoints(count, points, weights)) return *error;
  return Surface(std::move(u), std::move(v), std::move(points), std::move(weights));
}

SurfacePoint Surface::At(double u, double v) const {
  const BasisRow across = u_.At(u, 2), along = v_.At(v, 2);
  Weighted sum[3][3];
  for (int j = 0; j <= v_.degree(); ++j) {
    Weighted row[3];
    for (int i = 0; i <= u_.degree(); ++i) {
      const std::size_t at = Index(across.first + i, along.first + j);
      const Weighted point = WithWeight(points_[at], weights_.empty() ? 1.0 : weights_[at]);
      for (int k = 0; k < 3; ++k) row[k].Add(across.value[k][i], point);
    }
    for (int k = 0; k < 3; ++k) {
      for (int l = 0; k + l < 3; ++l) sum[k][l].Add(along.value[l][j], row[k]);
    }
  }
  return Unweighted(sum, !weights_.empty());
}

Vec3 Surface::Normal(double u, double v) const {
  const SurfacePoint at = At(u, v);
  return NormalFrom(u, v, at.u, at.v);
}

// Along an edge that is a point one derivative is 0. A step h away from the edge it is h times the
// mixed one, and the direction of the cross product no longer depends on h: that is the limit.
Vec3 Surface::NormalFrom(double u, double v, Vec3 du, Vec3 dv) const {
  if (const auto normal = Across(du, off_.u, dv, off_.v)) return *normal;
  const Vec3 mixed = At(u, v).uv;
  std::optional<Vec3> normal;
  if (Length(du) <= off_.u) normal = Across(Onwards(v_, v) * mixed, off_.uv, dv, off_.v);
  if (!normal && Length(dv) <= off_.v) {
    normal = Across(du, off_.u, Onwards(u_, u) * mixed, off_.uv);
  }
  return normal.value_or(Vec3{});
}

Grid Sample(const Surface& surface, std::span<const double> u, std::span<const double> v) {
  Grid grid{{u.begin(), u.end()}, {v.begin(), v.end()}, {}, {}, surface.off().place};
  grid.places.reserve(u.size() * v.size());
  grid.normals.reserve(u.size() * v.size());
  std::vector<BasisRow> across;
  across.reserve(u.size());
  for (double at : u) across.push_back(surface.u().At(at, 1));

  const auto& points = surface.points();
  const auto& weights = surface.weights();
  // The section at one `v`, and how it changes along it.
  std::vector<Weighted> section(surface.u().size()), change(surface.u().size());
  for (double at_v : v) {
    const BasisRow along = surface.v().At(at_v, 1);
    for (int i = 0; i < surface.u().size(); ++i) {
      section[i] = change[i] = {};
      for (int j = 0; j <= surface.v().degree(); ++j) {
        const std::size_t at = surface.Index(i, along.first + j);
        const Weighted point = WithWeight(points[at], weights.empty() ? 1.0 : weights[at]);
        section[i].Add(along.value[0][j], point);
        change[i].Add(along.value[1][j], point);
      }
    }
    for (std::size_t column = 0; column < u.size(); ++column) {
      const BasisRow& basis = across[column];
      Weighted sum[3][3];
      for (int i = 0; i <= surface.u().degree(); ++i) {
        sum[0][0].Add(basis.value[0][i], section[basis.first + i]);
        sum[1][0].Add(basis.value[1][i], section[basis.first + i]);
        sum[0][1].Add(basis.value[0][i], change[basis.first + i]);
      }
      const SurfacePoint at = Unweighted(sum, !weights.empty());
      grid.places.push_back(at.place);
      grid.normals.push_back(surface.NormalFrom(u[column], at_v, at.u, at.v));
    }
  }
  return grid;
}

}  // namespace setuav::core
