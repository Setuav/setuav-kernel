#include "setuav/core/mesh.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>

namespace setuav::core {
namespace {

double Choose(int n, int k) {
  double ways = 1.0;
  for (int i = 1; i <= k; ++i) ways = ways * (n - k + i) / i;
  return ways;
}

// A polynomial over the unit square by its Bernstein coefficients, along `u` first. Its values stay
// among them.
template <class T>
struct Polynomial {
  int p, q;
  std::vector<T> values = std::vector<T>((p + 1) * (q + 1));

  T& At(int i, int j) { return values[j * (p + 1) + i]; }
  const T& At(int i, int j) const { return values[j * (p + 1) + i]; }
};

template <class T>
Polynomial<T> AlongU(const Polynomial<T>& of) {
  Polynomial<T> slope{std::max(of.p - 1, 0), of.q};
  for (int j = 0; j <= of.q; ++j) {
    for (int i = 0; i < of.p; ++i) slope.At(i, j) = of.p * (of.At(i + 1, j) - of.At(i, j));
  }
  return slope;
}

template <class T>
Polynomial<T> AlongV(const Polynomial<T>& of) {
  Polynomial<T> slope{of.p, std::max(of.q - 1, 0)};
  for (int j = 0; j < of.q; ++j) {
    for (int i = 0; i <= of.p; ++i) slope.At(i, j) = of.q * (of.At(i, j + 1) - of.At(i, j));
  }
  return slope;
}

template <class T>
Polynomial<T> operator*(const Polynomial<T>& a, const Polynomial<double>& b) {
  Polynomial<T> product{a.p + b.p, a.q + b.q};
  const auto share = [](int n, int i, int m, int k) {
    return Choose(n, i) * Choose(m, k) / Choose(n + m, i + k);
  };
  for (int j = 0; j <= a.q; ++j) {
    for (int l = 0; l <= b.q; ++l) {
      const double along = share(a.q, j, b.q, l);
      for (int i = 0; i <= a.p; ++i) {
        for (int k = 0; k <= b.p; ++k) {
          T& sum = product.At(i + k, j + l);
          sum = sum + (along * share(a.p, i, b.p, k) * b.At(k, l)) * a.At(i, j);
        }
      }
    }
  }
  return product;
}

// a - times * b
Polynomial<Vec3> Less(Polynomial<Vec3> a, double times, const Polynomial<Vec3>& b) {
  for (std::size_t i = 0; i < a.values.size(); ++i) a.values[i] = a.values[i] - times * b.values[i];
  return a;
}

double LongestOf(const Polynomial<Vec3>& of) {
  double most = 0.0;
  for (Vec3 value : of.values) most = std::max(most, Length(value));
  return most;
}

// The most that a / b reaches for a `b` above 0: with both of one degree, it stays among the
// quotients of their coefficients.
double LongestOf(const Polynomial<Vec3>& a, const Polynomial<double>& b) {
  Polynomial<double> one{b.p - a.p, b.q - a.q};
  std::fill(one.values.begin(), one.values.end(), 1.0);
  const Polynomial<Vec3> raised = a * one;
  double most = 0.0;
  for (std::size_t i = 0; i < b.values.size(); ++i) {
    most = std::max(most, Length(raised.values[i]) / b.values[i]);
  }
  return most;
}

// A part of a basis between two knots that differ, as a polynomial over 0 to 1.
struct Span {
  int first;  // Of the control points that count there.
  // How much each of these counts in each of the Bernstein coefficients.
  std::array<std::array<double, kMostDegree + 1>, kMostDegree + 1> shares;
};

std::vector<Span> SpansOf(const Basis& basis) {
  std::vector<Span> spans;
  const int p = basis.degree();
  const auto& knots = basis.knots();
  for (int at = p; at < basis.size(); ++at) {
    if (knots[at] == knots[at + 1]) continue;
    Span span{at - p, {}};
    for (int k = 0; k <= p; ++k) {
      // The coefficient number k is the blossom at p - k times the first knot and k times the
      // last one (Ramshaw, Blossoms are Polar Forms, Computer Aided Geometric Design 6, 1989).
      for (int i = 0; i <= p; ++i) {
        std::array<double, kMostDegree + 1> one{};
        one[i] = 1.0;
        for (int turn = 1; turn <= p; ++turn) {
          const double t = knots[turn <= p - k ? at : at + 1];
          for (int n = p; n >= turn; --n) {
            const double low = knots[at - p + n], high = knots[at + 1 + n - turn];
            one[n] = ((high - t) * one[n - 1] + (t - low) * one[n]) / (high - low);
          }
        }
        span.shares[k][i] = one[p];
      }
    }
    spans.push_back(span);
  }
  return spans;
}

// The polynomial of a surface over two spans, or of its weights. `at` gives the control points.
template <class T, class At>
Polynomial<T> Over(const Span& u, int p, const Span& v, int q, const At& at) {
  Polynomial<T> half{p, q}, whole{p, q};
  for (int j = 0; j <= q; ++j) {
    for (int k = 0; k <= p; ++k) {
      for (int i = 0; i <= p; ++i) {
        half.At(k, j) = half.At(k, j) + u.shares[k][i] * at(u.first + i, v.first + j);
      }
    }
  }
  for (int l = 0; l <= q; ++l) {
    for (int j = 0; j <= q; ++j) {
      for (int k = 0; k <= p; ++k) whole.At(k, l) = whole.At(k, l) + v.shares[l][j] * half.At(k, j);
    }
  }
  return whole;
}

// The most that the second derivatives reach over two spans, both as long as 1.
struct Bends {
  double uu, uv, vv;
};

Bends BendsOf(const Surface& surface, const Span& u, const Span& v) {
  const int p = surface.u().degree(), q = surface.v().degree();
  const auto& points = surface.points();
  const auto& weights = surface.weights();
  // What rounding may add, as they are differences of four places.
  const double rounding = 4.0 * surface.off().place;
  if (weights.empty()) {
    const auto place =
        Over<Vec3>(u, p, v, q, [&](int i, int j) { return points[surface.Index(i, j)]; });
    const auto du = AlongU(place);
    return {LongestOf(AlongU(du)) + rounding, LongestOf(AlongV(du)) + rounding,
            LongestOf(AlongV(AlongV(place))) + rounding};
  }
  // With S = A / w and N = A_u w - A w_u, S_u is N / w^2 and
  // S_uu = (N_u w - 2 N w_u) / w^3, S_uv = (N_v w - 2 N w_v) / w^3; so along v too.
  const auto place = Over<Vec3>(u, p, v, q, [&](int i, int j) {
    const std::size_t at = surface.Index(i, j);
    return weights[at] * points[at];
  });
  const auto weight =
      Over<double>(u, p, v, q, [&](int i, int j) { return weights[surface.Index(i, j)]; });
  const auto weight_u = AlongU(weight), weight_v = AlongV(weight);
  const auto one_u = Less(AlongU(place) * weight, 1.0, place * weight_u);
  const auto one_v = Less(AlongV(place) * weight, 1.0, place * weight_v);
  const auto cube = weight * weight * weight;
  const auto bend = [&](const Polynomial<Vec3>& slope, const Polynomial<Vec3>& one,
                        const Polynomial<double>& weight_slope) {
    return LongestOf(Less(slope * weight, 2.0, one * weight_slope), cube) + rounding;
  };
  return {bend(AlongU(one_u), one_u, weight_u), bend(AlongV(one_u), one_u, weight_v),
          bend(AlongV(one_v), one_v, weight_v)};
}

// Into how many parts two spans have to be cut along `u` and along `v`, before rounding up, for
//   uu / u^2 + 2 uv / (u v) + vv / v^2 <= off
// with the fewest rectangles. These are fewest where the first and the last term are the same.
struct Parts {
  double u = 1.0, v = 1.0;
};

Parts PartsFor(const Bends& bends, double off) {
  const auto [uu, uv, vv] = bends;
  if (uu + 2.0 * uv + vv <= off) return {};
  const double root_u = std::sqrt(uu), root_v = std::sqrt(vv);
  const double factor = std::sqrt(2.0 * (1.0 + uv / (root_u * root_v)) / off);
  const Parts parts{root_u * factor, root_v * factor};
  // Where that would be less than one part, the other direction has to do the rest.
  const auto other = [&](double cut, double rest) {
    return (uv + std::sqrt(uv * uv + cut * (off - rest))) / (off - rest);
  };
  if (parts.u < 1.0) return {1.0, other(vv, uu)};
  if (parts.v < 1.0) return {other(uu, vv), 1.0};
  return parts;
}

std::vector<double> Divided(const std::vector<double>& breaks, const std::vector<double>& counts) {
  std::vector<double> steps;
  for (std::size_t i = 0; i < counts.size(); ++i) {
    for (int k = 0; k < counts[i]; ++k) {
      steps.push_back(breaks[i] + (breaks[i + 1] - breaks[i]) * k / counts[i]);
    }
  }
  steps.push_back(breaks.back());
  return steps;
}

}  // namespace

// A triangle over half a rectangle with the sides a and b is off its surface by at most
// (a^2 |Suu| + 2 a b |Suv| + b^2 |Svv|) / 8 (Filip, Magedson and Markot, Surface Algorithms Using
// Bounds on Derivatives, Computer Aided Geometric Design 3, 1986).
Result<Steps> StepsWithin(const Surface& surface, double tolerance) {
  if (!(tolerance > surface.off().place)) {
    return Error{"The tolerance is finer than the places of the surface are known"};
  }
  const std::vector<Span> across = SpansOf(surface.u()), along = SpansOf(surface.v());
  std::vector<double> columns(across.size(), 1.0), rows(along.size(), 1.0);
  for (std::size_t j = 0; j < along.size(); ++j) {
    for (std::size_t i = 0; i < across.size(); ++i) {
      const Parts parts = PartsFor(BendsOf(surface, across[i], along[j]), 8.0 * tolerance);
      // So written that what is no number stays there, for the check below.
      if (!(parts.u <= columns[i])) columns[i] = std::ceil(parts.u);
      if (!(parts.v <= rows[j])) rows[j] = std::ceil(parts.v);
    }
  }
  const auto places = [](const std::vector<double>& counts) {
    return std::accumulate(counts.begin(), counts.end(), 1.0);
  };
  if (!(places(columns) * places(rows) <= std::numeric_limits<std::int32_t>::max())) {
    return Error{"The tolerance asks for more triangles than a mesh can number"};
  }
  return Steps{Divided(surface.u().Breaks(), columns), Divided(surface.v().Breaks(), rows)};
}

Mesh Triangulate(const Grid& grid) {
  Mesh mesh{grid.places, grid.normals, {}};
  const int across = static_cast<int>(grid.u.size()), along = static_cast<int>(grid.v.size());
  const double none = 2.0 * grid.rounding;  // Two places that are one may each be off by that.
  const auto apart = [&](int a, int b) { return Length(grid.places[a] - grid.places[b]); };
  const auto add = [&](int a, int b, int c) {
    if (apart(a, b) > none && apart(b, c) > none && apart(c, a) > none) {
      mesh.triangles.push_back({a, b, c});
    }
  };
  for (int row = 0; row + 1 < along; ++row) {
    for (int column = 0; column + 1 < across; ++column) {
      const int a = row * across + column, b = a + 1, c = b + across, d = a + across;
      if (apart(a, c) <= apart(b, d)) {
        add(a, b, c);
        add(a, c, d);
      } else {
        add(a, b, d);
        add(b, c, d);
      }
    }
  }
  return mesh;
}

}  // namespace setuav::core
