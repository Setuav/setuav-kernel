#include "setuav/core/mesh.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <string>

#include "blossom.h"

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
  // How much the product of two coefficients counts, by the number of the one and of the other.
  const auto shares = [](int n, int m) {
    std::vector<double> all;
    for (int i = 0; i <= n; ++i) {
      for (int k = 0; k <= m; ++k) {
        all.push_back(Choose(n, i) * Choose(m, k) / Choose(n + m, i + k));
      }
    }
    return all;
  };
  const std::vector<double> around = shares(a.p, b.p), along = shares(a.q, b.q);
  for (int j = 0; j <= a.q; ++j) {
    for (int l = 0; l <= b.q; ++l) {
      for (int k = 0; k <= b.p; ++k) {
        const double value = along[j * (b.q + 1) + l] * b.At(k, l);
        for (int i = 0; i <= a.p; ++i) {
          T& sum = product.At(i + k, j + l);
          sum = sum + (value * around[i * (b.p + 1) + k]) * a.At(i, j);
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

// The ways that the triangles over two spans face: at most `slope` steep against `axis`.
struct Faces {
  Vec3 axis;
  double slope;

  // How far a place that `off` leads to is from such triangles, if it starts on one: as far as it
  // leads away from them, and as they rise or fall below it on the way beside.
  double Away(Vec3 off) const {
    const double up = Dot(off, axis);
    return std::abs(up) + slope * Length(off - up * axis);
  }
};

// The sides of a triangle go the ways of `du` and `dv` on the average, so it faces between the
// products of their coefficients. None if these are half a right angle apart or more, where
// `Faces` tells nothing better than the whole distance.
std::optional<Faces> FacesOf(const Polynomial<Vec3>& du, const Polynomial<Vec3>& dv) {
  const Vec3 middle = Cross(std::accumulate(du.values.begin(), du.values.end(), Vec3{}),
                            std::accumulate(dv.values.begin(), dv.values.end(), Vec3{}));
  if (!(Length(middle) > 0.0)) return std::nullopt;
  Faces faces{(1.0 / Length(middle)) * middle, 0.0};
  for (Vec3 a : du.values) {
    for (Vec3 b : dv.values) {
      const Vec3 way = Cross(a, b);
      const double up = Dot(way, faces.axis), beside = Length(way - up * faces.axis);
      if (up == 0.0 && beside == 0.0) continue;  // A side that is a point.
      if (!(beside < up)) return std::nullopt;
      faces.slope = std::max(faces.slope, beside / up);
    }
  }
  return faces;
}

double Longest(Vec3 off, const std::optional<Faces>& faces) {
  return faces ? faces->Away(off) : Length(off);
}

double LongestOf(const Polynomial<Vec3>& of, const std::optional<Faces>& faces) {
  double most = 0.0;
  for (Vec3 value : of.values) most = std::max(most, Longest(value, faces));
  return most;
}

// The most that a / b reaches for a `b` above 0: with both of one degree, it stays among the
// quotients of their coefficients.
double LongestOf(const Polynomial<Vec3>& a, const Polynomial<double>& b,
                 const std::optional<Faces>& faces) {
  Polynomial<double> one{b.p - a.p, b.q - a.q};
  std::fill(one.values.begin(), one.values.end(), 1.0);
  const Polynomial<Vec3> raised = a * one;
  double most = 0.0;
  for (std::size_t i = 0; i < b.values.size(); ++i) {
    most = std::max(most, Longest(raised.values[i], faces) / b.values[i]);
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
      // last one.
      std::array<double, kMostDegree> ends;
      for (int i = 0; i < p; ++i) ends[i] = knots[i < p - k ? at : at + 1];
      for (int i = 0; i <= p; ++i) {
        std::array<double, kMostDegree + 1> one{};
        one[i] = 1.0;
        span.shares[k][i] = Blossom(basis, at, one, ends);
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

// They lead off the triangles: as far as they reach at all, and if these face about one way, as
// far as that takes a place away from them.
std::vector<Bends> BendsOf(const Surface& surface, const Span& u, const Span& v) {
  const int p = surface.u().degree(), q = surface.v().degree();
  const auto& points = surface.points();
  const auto& weights = surface.weights();
  // What rounding may add, as they are differences of four places.
  const double rounding = 4.0 * surface.off().place;
  std::vector<Bends> both;
  const auto add = [&](const auto& du, const auto& dv, const auto& most) {
    both.push_back(most(std::optional<Faces>()));
    if (const auto faces = FacesOf(du, dv)) both.push_back(most(faces));
  };
  if (weights.empty()) {
    const auto place =
        Over<Vec3>(u, p, v, q, [&](int i, int j) { return points[surface.Index(i, j)]; });
    const auto du = AlongU(place), dv = AlongV(place);
    const auto uu = AlongU(du), uv = AlongV(du), vv = AlongV(dv);
    add(du, dv, [&](const std::optional<Faces>& faces) {
      return Bends{LongestOf(uu, faces) + rounding, LongestOf(uv, faces) + rounding,
                   LongestOf(vv, faces) + rounding};
    });
    return both;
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
  const auto uu = Less(AlongU(one_u) * weight, 2.0, one_u * weight_u);
  const auto uv = Less(AlongV(one_u) * weight, 2.0, one_u * weight_v);
  const auto vv = Less(AlongV(one_v) * weight, 2.0, one_v * weight_v);
  add(one_u, one_v, [&](const std::optional<Faces>& faces) {
    return Bends{LongestOf(uu, cube, faces) + rounding, LongestOf(uv, cube, faces) + rounding,
                 LongestOf(vv, cube, faces) + rounding};
  });
  return both;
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

// Into how many steps each polynomial of a surface is cut.
struct Counts {
  std::vector<double> u, v;
};

// A triangle over half a rectangle with the sides a and b is off its surface by at most
// (a^2 |Suu| + 2 a b |Suv| + b^2 |Svv|) / 8 (Filip, Magedson and Markot, Surface Algorithms Using
// Bounds on Derivatives, Computer Aided Geometric Design 3, 1986).
Result<Counts> CountsWithin(const Surface& surface, double tolerance) {
  if (!(tolerance > surface.off().place)) {
    return Error{"The tolerance is finer than the places of the surface are known"};
  }
  const std::vector<Span> across = SpansOf(surface.u()), along = SpansOf(surface.v());
  Counts counts{std::vector<double>(across.size(), 1.0), std::vector<double>(along.size(), 1.0)};
  for (std::size_t j = 0; j < along.size(); ++j) {
    for (std::size_t i = 0; i < across.size(); ++i) {
      const std::vector<Bends> bends = BendsOf(surface, across[i], along[j]);
      Parts parts = PartsFor(bends[0], 8.0 * tolerance);
      if (bends.size() > 1) {
        const Parts facing = PartsFor(bends[1], 8.0 * tolerance);
        if (facing.u * facing.v < parts.u * parts.v) parts = facing;
      }
      // So written that what is no number stays there, for the check of all of them.
      if (!(parts.u <= counts.u[i])) counts.u[i] = std::ceil(parts.u);
      if (!(parts.v <= counts.v[j])) counts.v[j] = std::ceil(parts.v);
    }
  }
  return counts;
}

double SumOf(const std::vector<double>& counts) {
  return std::accumulate(counts.begin(), counts.end(), 1.0);
}

std::optional<Error> TooMany(double across, double along) {
  if (across * along <= std::numeric_limits<std::int32_t>::max()) return std::nullopt;
  return Error{"The tolerance asks for more triangles than a mesh can number"};
}

// The patches of a part as they lie side by side: by band along it, and in a band by strip.
struct Patches {
  std::vector<const Patch*> all;
  std::size_t strips = 0, bands = 0;

  const Patch& At(std::size_t band, std::size_t strip) const { return *all[band * strips + strip]; }
};

Result<Patches> SideBySide(const Part& part) {
  std::map<std::string, std::string> joined;
  for (const SharedEdge& edge : part.edges) {
    joined[edge.between[0]] = edge.between[1];
    joined[edge.between[1]] = edge.between[0];
  }
  std::map<std::string, const Patch*> left;
  for (const Patch& patch : part.patches) left[patch.id] = &patch;
  // The patch whose edge `there` is the edge `here` of `id`; none if it has no such.
  const auto next = [&](const std::string& id, const char* here, const std::string& there) {
    const auto found = joined.find(id + here);
    if (found == joined.end() || !found->second.ends_with(there)) return std::string();
    return found->second.substr(0, found->second.size() - there.size());
  };
  const Error none{part.id + ": its patches do not lie in rows"};
  Patches patches;
  std::string start = part.patches.empty() ? "" : part.patches[0].id;
  while (!start.empty()) {
    std::size_t strips = 0;
    for (std::string id = start; !id.empty() && (strips == 0 || id != start);
         id = next(id, ":u1", ":u0")) {
      // Each comes once, and behind the one of its strip in the band before.
      const auto found = left.find(id);
      if (found == left.end()) return none;
      if (patches.bands > 0) {
        if (strips == patches.strips) return none;
        const Patch& before = patches.At(patches.bands - 1, strips);
        if (next(before.id, ":v1", ":v0") != id) return none;
      }
      patches.all.push_back(found->second);
      left.erase(found);
      ++strips;
    }
    if (patches.bands == 0) patches.strips = strips;
    if (strips != patches.strips) return none;
    ++patches.bands;
    start = next(start, ":v1", ":v0");
    if (start == part.patches[0].id) break;  // It closes on itself.
  }
  if (patches.bands == 0 || !left.empty()) return none;
  return patches;
}

// The steps of patches one behind the other, as one: where one of them ends the next one starts.
// The number of a patch counts for the length of its own.
std::vector<double> Joined(const std::vector<std::vector<double>>& steps) {
  std::vector<double> all;
  for (std::size_t i = 0; i < steps.size(); ++i) {
    const double from = steps[i].front(), length = steps[i].back() - from;
    for (std::size_t k = i == 0 ? 0 : 1; k < steps[i].size(); ++k) {
      all.push_back(static_cast<double>(i) + (steps[i][k] - from) / length);
    }
  }
  return all;
}

}  // namespace

Result<Steps> StepsWithin(const Surface& surface, double tolerance) {
  const auto counts = CountsWithin(surface, tolerance);
  if (!counts) return counts.error();
  if (auto error = TooMany(SumOf(counts->u), SumOf(counts->v))) return *error;
  return Steps{Divided(surface.u().Breaks(), counts->u), Divided(surface.v().Breaks(), counts->v)};
}

Result<PartRows> RowsWithin(const Part& part, double tolerance) {
  const auto patches = SideBySide(part);
  if (!patches) return patches.error();
  // Patches that share an edge have the same knots along it, so their counts belong together.
  std::vector<Counts> counts;
  for (const Patch* patch : patches->all) {
    auto own = CountsWithin(patch->surface, tolerance);
    if (!own) return own.error();
    counts.push_back(*std::move(own));
  }
  const auto raise = [](std::vector<double>& to, const std::vector<double>& by) {
    to.resize(by.size(), 1.0);
    for (std::size_t i = 0; i < by.size(); ++i) {
      if (!(by[i] <= to[i])) to[i] = by[i];
    }
  };
  std::vector<std::vector<double>> u(patches->strips), v(patches->bands);
  for (std::size_t i = 0; i < counts.size(); ++i) {
    raise(u[i % patches->strips], counts[i].u);
    raise(v[i / patches->strips], counts[i].v);
  }
  double across = 0.0, along = 0.0;
  for (const auto& own : u) across += SumOf(own);
  for (const auto& own : v) along += SumOf(own);
  if (auto error = TooMany(across, along)) return *error;
  for (std::size_t strip = 0; strip < u.size(); ++strip) {
    u[strip] = Divided(patches->At(0, strip).surface.u().Breaks(), u[strip]);
  }
  for (std::size_t band = 0; band < v.size(); ++band) {
    v[band] = Divided(patches->At(band, 0).surface.v().Breaks(), v[band]);
  }
  std::vector<std::size_t> bands;  // Of the stations, each of which gets a row.
  for (const Station& station : part.skeleton.stations) {
    const auto found = std::find_if(patches->all.begin(), patches->all.end(),
                                    [&](const Patch* patch) { return patch->id == station.patch; });
    if (found == patches->all.end()) return Error{part.id + " has no patch " + station.patch};
    bands.push_back((found - patches->all.begin()) / patches->strips);
    std::vector<double>& steps = v[bands.back()];
    const auto place = std::lower_bound(steps.begin(), steps.end(), station.v);
    if (place == steps.end() || *place != station.v) steps.insert(place, station.v);
  }

  PartRows rows{Joined(u), Joined(v), {}, {}};
  rows.places.resize(rows.around.size() * rows.along.size());
  std::vector<std::size_t> starts;  // Of the bands, in rows.
  std::size_t row = 0;
  for (std::size_t band = 0; band < v.size(); ++band) {
    starts.push_back(row);
    std::size_t column = 0;
    for (std::size_t strip = 0; strip < u.size(); ++strip) {
      const Grid grid = Sample(patches->At(band, strip).surface, u[strip], v[band]);
      const std::size_t count = u[strip].size();
      for (std::size_t j = 0; j < v[band].size(); ++j) {
        std::copy_n(grid.places.begin() + static_cast<std::ptrdiff_t>(j * count), count,
                    rows.places.begin() +
                        static_cast<std::ptrdiff_t>((row + j) * rows.around.size() + column));
      }
      column += count - 1;
    }
    row += v[band].size() - 1;
  }
  for (std::size_t i = 0; i < bands.size(); ++i) {
    const std::vector<double>& steps = v[bands[i]];
    const auto place = std::lower_bound(steps.begin(), steps.end(), part.skeleton.stations[i].v);
    rows.stations.push_back(starts[bands[i]] + static_cast<std::size_t>(place - steps.begin()));
  }
  return rows;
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
