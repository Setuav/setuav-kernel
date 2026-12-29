#include "fill.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

#include "blossom.h"
#include "setuav/core/fit.h"

namespace setuav::core {
namespace {

const Error kNoFilling{"Nothing smooth fills it"};

// Four places to a span: a polynomial through values there is one of degree 3, as the second
// derivative of one of degree 5 is.
constexpr int kNodes = 4;

// Where Gauss and Legendre look between -1 and 1, and how much each place counts (Abramowitz and
// Stegun, Handbook of Mathematical Functions, 25.4.30).
struct Rule {
  std::array<double, kNodes> at, weight;
  double by[kNodes][kNodes];  // How the value at the second one counts in the slope at the first.

  Rule() {
    const double part = 2.0 / 7.0 * std::sqrt(6.0 / 5.0), root = std::sqrt(30.0) / 36.0;
    const double inner = std::sqrt(3.0 / 7.0 - part), outer = std::sqrt(3.0 / 7.0 + part);
    at = {-outer, -inner, inner, outer};
    weight = {0.5 - root, 0.5 + root, 0.5 + root, 0.5 - root};
    for (int i = 0; i < kNodes; ++i) {
      for (int j = 0; j < kNodes; ++j) {
        by[i][j] = 0.0;
        for (int left = 0; left < kNodes; ++left) {
          if (left == j) continue;
          double term = 1.0 / (at[j] - at[left]);
          for (int k = 0; k < kNodes; ++k) {
            if (k != j && k != left) term *= (at[i] - at[k]) / (at[j] - at[k]);
          }
          by[i][j] += term;
        }
      }
    }
  }
};

// So many spans of one length.
std::vector<double> Even(double from, double to, int spans) {
  std::vector<double> breaks{from};
  for (int i = 1; i < spans; ++i) breaks.push_back(from + (to - from) * i / spans);
  breaks.push_back(to);
  return breaks;
}

// The functions of degree 5 over the spans between `breaks`.
Result<Basis> Smooth(const std::vector<double>& breaks) {
  std::vector<double> knots(kMostDegree, breaks.front());
  knots.insert(knots.end(), breaks.begin(), breaks.end());
  knots.insert(knots.end(), kMostDegree, breaks.back());
  return Basis::Make(kMostDegree, std::move(knots));
}

// The control point `i` over `fine` of a curve over `basis`: the blossom at the knots within its
// function. `points(k)` is the control point k over `basis`.
template <class Points>
Vec3 Refined(const Basis& basis, const Basis& fine, int i, Points points) {
  const int p = basis.degree();
  const std::vector<double>& knots = fine.knots();
  int own = std::max(i, p);
  while (knots[own] == knots[own + 1]) ++own;
  int span = p;
  while (!(knots[own] < basis.knots()[span + 1])) ++span;
  std::array<Vec3, kMostDegree + 1> places{};
  for (int k = 0; k <= p; ++k) places[k] = points(span - p + k);
  return Blossom(basis, span, places, std::span(knots).subspan(i + 1, p));
}

// The strip over other knots: as it is along `u`, and along `v` one that leaves both ends as it
// does and runs through it between them.
Result<Surface> Over(const Surface& strip, const Basis& u, const Basis& v) {
  std::vector<Condition> conditions;
  for (int order : {0, 1, 2}) conditions.push_back({v.first(), order});
  for (int j = 3; j < v.size() - 3; ++j) {
    double at = 0.0;
    for (int k = 1; k <= v.degree(); ++k) at += v.knots()[j + k] / v.degree();
    conditions.push_back({at, 0});
  }
  for (int order : {2, 1, 0}) conditions.push_back({v.last(), order});
  const int across = strip.u().size();
  std::vector<std::vector<Vec3>> lines;  // Of the control points along `v`.
  for (int i = 0; i < across; ++i) {
    std::vector<Vec3> values;
    for (const Condition& condition : conditions) {
      const BasisRow row = strip.v().At(condition.at, condition.order);
      Vec3 value;
      for (int k = 0; k <= strip.v().degree(); ++k) {
        value += row.value[condition.order][k] * strip.points()[strip.Index(i, row.first + k)];
      }
      values.push_back(value);
    }
    const auto line = Interpolate(v, conditions, values);
    if (!line) return line.error();
    lines.push_back(line->points());
  }
  std::vector<Vec3> points;
  for (int j = 0; j < v.size(); ++j) {
    for (int i = 0; i < u.size(); ++i) {
      points.push_back(Refined(strip.u(), u, i, [&](int k) { return lines[k][j]; }));
    }
  }
  return Surface::Make(u, v, std::move(points));
}

// The surface that goes straight across from edge to edge of a strip.
Result<Surface> Straight(const Surface& strip) {
  const double from = strip.u().first(), to = strip.u().last();
  std::vector<Vec3> points;
  for (int j = 0; j < strip.v().size(); ++j) {
    points.push_back(strip.points()[strip.Index(0, j)]);
    points.push_back(strip.points()[strip.Index(strip.u().size() - 1, j)]);
  }
  const auto across = Basis::Make(1, {from, from, to, to});
  if (!across) return across.error();
  return Surface::Make(*across, strip.v(), std::move(points));
}

// As `Over`, with `breaks` along `v`, those spans halved over which its edges lie farther above or
// below the strip than `tolerance`. Within it they may go aside: where the hull under it takes a
// jump in its bend, the line on which a ball touches that has a corner, and they none.
Result<Surface> Bordered(const Surface& strip, const Basis& u, std::vector<double> breaks,
                         double tolerance) {
  while (true) {
    const auto v = Smooth(breaks);
    if (!v) return v.error();
    auto border = Over(strip, u, *v);
    if (!border) return border.error();
    std::vector<double> halved{breaks.front()};
    for (std::size_t j = 0; j + 1 < breaks.size(); ++j) {
      const double length = breaks[j + 1] - breaks[j];
      double off = 0.0;
      for (double part : {0.25, 0.5, 0.75, 1.0}) {
        for (double edge : {u.first(), u.last()}) {
          const double at = breaks[j] + part * length;
          const Vec3 away = border->At(edge, at).place - strip.At(edge, at).place;
          off = std::max(off, std::abs(Dot(away, strip.Normal(edge, at))));
        }
      }
      if (!(off <= tolerance)) {
        const double middle = breaks[j] + 0.5 * length;
        if (!(breaks[j] < middle && middle < breaks[j + 1])) return kNoFilling;
        halved.push_back(middle);
      }
      halved.push_back(breaks[j + 1]);
    }
    if (halved.size() == breaks.size()) return border;
    breaks = std::move(halved);
  }
}

// How often a strip is as long as it is wide, in the mean.
double Longer(const Surface& strip) {
  const std::vector<double> vs = strip.v().Breaks();
  double wide = 0.0, along = 0.0;
  Vec3 last[2];
  for (std::size_t j = 0; j < vs.size(); ++j) {
    const Vec3 ends[] = {strip.At(strip.u().first(), vs[j]).place,
                         strip.At(strip.u().last(), vs[j]).place};
    wide += Length(ends[1] - ends[0]) / static_cast<double>(vs.size());
    for (int n : {0, 1}) {
      if (j > 0) along += 0.5 * Length(ends[n] - last[n]);
      last[n] = ends[n];
    }
  }
  return along / wide;
}

// The points of a surface that its edges leave free, those of one `v` after the other, and the sums
// that make its bend change least: they reach no farther than the functions along `v` do.
class Filling {
 public:
  explicit Filling(const Surface& border)
      : u_(border.u()),
        v_(border.v()),
        points_(border.points()),
        across_(u_.size() - 2 * kFixed),
        along_(v_.size() - 2 * kFixed),
        width_((v_.degree() + 1) * across_) {}

  // Puts the free points where the bend changes least, as measured on `metric`.
  bool Solve(const Surface& metric) {
    const std::size_t count = static_cast<std::size_t>(across_) * along_;
    band_.assign(count * width_, 0.0);
    sums_.assign(count, {});
    const std::vector<double> us = u_.Breaks(), vs = v_.Breaks();
    for (std::size_t j = 0; j + 1 < vs.size(); ++j) {
      for (std::size_t i = 0; i + 1 < us.size(); ++i) {
        if (!AddCell(metric, us[i], us[i + 1], vs[j], vs[j + 1])) return false;
      }
    }
    return Eliminate();
  }

  const std::vector<Vec3>& points() const { return points_; }

 private:
  // A place and two derivatives hang on so many points at an edge.
  static constexpr int kFixed = 3;
  static constexpr int kMostOwn = (kMostDegree + 1) * (kMostDegree + 1);

  Vec3 At(int i, int j) const { return points_[static_cast<std::size_t>(j) * u_.size() + i]; }

  // The number of a free point, or -1.
  int Free(int i, int j) const {
    const int a = i - kFixed, b = j - kFixed;
    return a >= 0 && a < across_ && b >= 0 && b < along_ ? b * across_ + a : -1;
  }

  double& Cell(int row, int column) {  // Below the diagonal or on it.
    return band_[static_cast<std::size_t>(row) * width_ + (row - column)];
  }

  bool AddCell(const Surface& metric, double u0, double u1, double v0, double v1) {
    const int p = u_.degree(), q = v_.degree(), own = (p + 1) * (q + 1);
    const double half_u = 0.5 * (u1 - u0), half_v = 0.5 * (v1 - v0);
    // For each place: how every point counts in the surface's own Laplacian there; the metric.
    double laplace[kNodes * kNodes][kMostOwn];
    struct {
      double uu, uv, vv, area;
    } inverse[kNodes * kNodes];
    int first_u = 0, first_v = 0;
    for (int b = 0; b < kNodes; ++b) {
      const double at_v = v0 + half_v * (1.0 + rule_.at[b]);
      const BasisRow along = v_.At(at_v, 2);
      first_v = along.first;
      for (int a = 0; a < kNodes; ++a) {
        const double at_u = u0 + half_u * (1.0 + rule_.at[a]);
        const BasisRow across = u_.At(at_u, 2);
        first_u = across.first;
        const SurfacePoint on = metric.At(at_u, at_v);
        const Vec3 u = on.u, v = on.v;
        const double e = Dot(u, u), f = Dot(u, v), g = Dot(v, v), square = e * g - f * f;
        if (!(square > 0.0)) return false;
        const int n = b * kNodes + a;
        inverse[n] = {g / square, -f / square, e / square,
                      rule_.weight[a] * rule_.weight[b] * half_u * half_v * std::sqrt(square)};
        const auto [iuu, iuv, ivv, area] = inverse[n];
        // The part of the second derivatives that lies in the surface itself does not count.
        const Vec3 sum = iuu * on.uu + 2.0 * iuv * on.uv + ivv * on.vv;
        const double by_u = iuu * Dot(sum, u) + iuv * Dot(sum, v);
        const double by_v = iuv * Dot(sum, u) + ivv * Dot(sum, v);
        for (int l = 0; l <= q; ++l) {
          for (int k = 0; k <= p; ++k) {
            laplace[n][l * (p + 1) + k] = iuu * across.value[2][k] * along.value[0][l] +
                                          2.0 * iuv * across.value[1][k] * along.value[1][l] +
                                          ivv * across.value[0][k] * along.value[2][l] -
                                          by_u * across.value[1][k] * along.value[0][l] -
                                          by_v * across.value[0][k] * along.value[1][l];
          }
        }
      }
    }
    // The free ones first, in their order, and then those that are given.
    int frees[kMostOwn], order[kMostOwn], free_count = 0;
    for (int m = 0; m < own; ++m) {
      frees[m] = Free(first_u + m % (p + 1), first_v + m / (p + 1));
      if (frees[m] >= 0) order[free_count++] = m;
    }
    for (int m = 0, next = free_count; m < own; ++m) {
      if (frees[m] < 0) order[next++] = m;
    }
    double sums[kMostOwn][kMostOwn] = {};
    for (int b = 0; b < kNodes; ++b) {
      for (int a = 0; a < kNodes; ++a) {
        double by_u[kMostOwn] = {}, by_v[kMostOwn] = {};
        for (int k = 0; k < kNodes; ++k) {
          const double *in_u = laplace[b * kNodes + k], *in_v = laplace[k * kNodes + a];
          for (int m = 0; m < own; ++m) {
            by_u[m] += rule_.by[a][k] / half_u * in_u[order[m]];
            by_v[m] += rule_.by[b][k] / half_v * in_v[order[m]];
          }
        }
        const auto [iuu, iuv, ivv, area] = inverse[b * kNodes + a];
        for (int m = 0; m < free_count; ++m) {
          const double with_u = area * (iuu * by_u[m] + iuv * by_v[m]);
          const double with_v = area * (iuv * by_u[m] + ivv * by_v[m]);
          for (int other = m; other < own; ++other) {
            sums[m][other] += with_u * by_u[other] + with_v * by_v[other];
          }
        }
      }
    }
    for (int m = 0; m < free_count; ++m) {
      const int column = frees[order[m]];
      for (int other = m; other < own; ++other) {
        const int number = order[other], row = frees[number];
        if (row >= 0) {
          Cell(row, column) += sums[m][other];
        } else {
          const Vec3 given = At(first_u + number % (p + 1), first_v + number / (p + 1));
          sums_[column] += -sums[m][other] * given;
        }
      }
    }
    return true;
  }

  // Cholesky's way for a band (Golub and Van Loan, Matrix Computations, 4th edition, 4.3.5).
  bool Eliminate() {
    const int count = static_cast<int>(sums_.size());
    for (int i = 0; i < count; ++i) {
      const int first = std::max(0, i - width_ + 1);
      for (int j = first; j <= i; ++j) {
        double left = Cell(i, j);
        for (int k = std::max(first, j - width_ + 1); k < j; ++k) left -= Cell(i, k) * Cell(j, k);
        if (j < i) {
          Cell(i, j) = left / Cell(j, j);
        } else if (left > 0.0) {
          Cell(i, i) = std::sqrt(left);
        } else {
          return false;
        }
      }
      for (int k = first; k < i; ++k) sums_[i] += -Cell(i, k) * sums_[k];
      sums_[i] = (1.0 / Cell(i, i)) * sums_[i];
    }
    for (int i = count - 1; i >= 0; --i) {
      for (int k = i + 1; k < std::min(count, i + width_); ++k) {
        sums_[i] += -Cell(k, i) * sums_[k];
      }
      sums_[i] = (1.0 / Cell(i, i)) * sums_[i];
      if (!IsFinite(sums_[i])) return false;
      const std::size_t row = kFixed + i / across_;
      points_[row * u_.size() + kFixed + i % across_] = sums_[i];
    }
    return true;
  }

  const Basis &u_, &v_;
  std::vector<Vec3> points_;
  int across_, along_, width_;
  std::vector<double> band_;  // Of each row the diagonal and what is before it, backwards.
  std::vector<Vec3> sums_;
  const Rule rule_;
};

// The ends and the middle of every span.
std::vector<double> Places(const Basis& basis) {
  std::vector<double> at;
  for (double t : basis.Breaks()) {
    if (!at.empty()) at.push_back(0.5 * (at.back() + t));
    at.push_back(t);
  }
  return at;
}

// How far a surface lies above or below another one at most. Where places only move within it, it
// is the same.
double Apart(const Surface& a, const Surface& b) {
  double most = 0.0;
  const std::vector<double> us = Places(b.u());
  for (double v : Places(b.v())) {
    for (double u : us) {
      const SurfacePoint at = b.At(u, v);
      const Vec3 across = Cross(at.u, at.v);
      const double length = Length(across);
      if (length == 0.0) return std::numeric_limits<double>::infinity();
      most = std::max(most, std::abs(Dot(a.At(u, v).place - at.place, across)) / length);
    }
  }
  return most;
}

}  // namespace

Result<Surface> Filled(const Surface& strip, double tolerance) {
  const double longer = Longer(strip);
  const auto straight = Straight(strip);
  if (!straight || !std::isfinite(longer)) return kNoFilling;
  // With so many spans across, and along it such that are about as long.
  const auto fill = [&](int spans, const Surface& metric) -> Result<Surface> {
    const auto u = Smooth(Even(strip.u().first(), strip.u().last(), spans));
    if (!u) return kNoFilling;
    const int along = std::max(spans, static_cast<int>(std::ceil(longer * spans)));
    const auto border =
        Bordered(strip, *u, Even(strip.v().first(), strip.v().last(), along), tolerance);
    if (!border) return kNoFilling;
    Filling filling(*border);
    if (!filling.Solve(metric)) return kNoFilling;
    return Surface::Make(*u, border->v(), filling.points());
  };
  std::optional<Surface> last;
  double moved = std::numeric_limits<double>::infinity();
  // Two spans across are the fewest that leave a point free between the edges.
  for (int spans = 2;; spans *= 2) {
    // Measured on the surface that goes straight across: that never folds, as one that comes out
    // of a filling with few spans may.
    auto filled = fill(spans, *straight);
    if (!filled) return filled.error();
    if (last) {
      // With spans half as long a smooth surface is met at least twice as closely. So each step is
      // at most half of the one before it, but for the first two, with spans too long for what they
      // are to follow; if it is not, there is nothing smooth. Those that would follow are smaller
      // by the same share: all together they go as far as the sum of that series.
      const double apart = Apart(*last, *filled), share = apart / moved;
      if (apart <= tolerance) return filled;
      if (spans > 8 && !(share <= 0.5)) return kNoFilling;
      if (share <= 0.5 && std::isfinite(moved) && apart * share / (1.0 - share) <= tolerance) {
        return filled;
      }
      moved = apart;
    }
    last = *std::move(filled);
  }
}

}  // namespace setuav::core
