#include "setuav/core/fit.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <utility>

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

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
constexpr Vec3 kUnknown{kNone, kNone, kNone};

// Where a fitted curve is held against what it is to follow, as parts of a span.
constexpr double kLookedAt[] = {0.5, 0.25, 0.75};

// A cubic spline without a jump in its bend, with a knot at each of some places. It takes two
// values more than one for each of these: how it leaves its ends, or where it is in the outer
// spans.
struct Cubic {
  Basis basis;
  std::vector<Condition> led, free;

  static Result<Cubic> With(const std::vector<double>& breaks) {
    const std::size_t spans = breaks.size() - 1;
    std::vector<double> knots(3, breaks.front());
    knots.insert(knots.end(), breaks.begin(), breaks.end());
    knots.insert(knots.end(), 3, breaks.back());
    auto basis = Basis::Make(3, std::move(knots));
    if (!basis) return basis.error();
    const double first = breaks[0], last = breaks[spans];
    const double second = first + (breaks[1] - first) / 3.0;
    const double before = last - (last - breaks[spans - 1]) / 3.0;
    Cubic cubic{*std::move(basis), {{first, 0}, {first, 1}}, {{first, 0}, {second, 0}}};
    for (std::vector<Condition>* own : {&cubic.led, &cubic.free}) {
      for (std::size_t i = 1; i < spans; ++i) own->push_back({breaks[i], 0});
      own->push_back(own == &cubic.led ? Condition{last, 1} : Condition{before, 0});
      own->push_back({last, 0});
    }
    return cubic;
  }

  // `count` such curves together, through what `at` gives for each of them at a parameter.
  Result<std::vector<Curve>> Through(std::size_t count,
                                     const std::function<std::vector<Moving>(double)>& at) const {
    std::vector<std::vector<Vec3>> points(count);
    const std::vector<Moving> start = at(basis.first()), end = at(basis.last());
    for (const std::vector<Condition>* conditions : {&led, &free}) {
      std::vector<std::size_t> own;
      for (std::size_t c = 0; c < count; ++c) {
        const bool known_ends = IsFinite(start[c].along) && IsFinite(end[c].along);
        if (known_ends == (conditions == &led)) own.push_back(c);
      }
      if (own.empty()) continue;
      std::vector<Weighted> values;
      for (const Condition& condition : *conditions) {
        const std::vector<Moving> here = at(condition.at);
        for (std::size_t c : own) {
          values.push_back({condition.order == 0 ? here[c].place : here[c].along, 0.0});
        }
      }
      if (auto error = Solve(basis, *conditions, values, static_cast<int>(own.size()))) {
        return *error;
      }
      for (std::size_t i = 0; i < values.size(); ++i) {
        points[own[i % own.size()]].push_back(values[i].p);
      }
    }
    std::vector<Curve> curves;
    for (std::vector<Vec3>& row : points) {
      auto curve = Curve::Make(basis, std::move(row));
      if (!curve) return curve.error();
      curves.push_back(*std::move(curve));
    }
    return curves;
  }
};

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
                                       std::vector<double> breaks, double shortest) {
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
    const auto cubic = Cubic::With(breaks);
    if (!cubic) return cubic.error();
    const auto found = cubic->Through(count, at);
    if (!found) return found.error();
    const std::vector<Curve>& curves = *found;
    // Such a curve is farthest off in the middle of a span; where both sides of it are alike and
    // it is right there, it is so at the quarters.
    std::vector<double> halved;
    for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
      halved.push_back(breaks[i]);
      const double length = breaks[i + 1] - breaks[i];
      bool near = true;
      for (const double part : kLookedAt) {
        if (!near) break;
        const double t = breaks[i] + part * length;
        const std::vector<Moving>& own = at(t);
        const BasisRow row = cubic->basis.At(t);
        for (std::size_t c = 0; c < count && near; ++c) {
          Vec3 place;
          for (int k = 0; k <= cubic->basis.degree(); ++k) {
            place += row.value[0][k] * curves[c].points()[row.first + k];
          }
          if (!IsFinite(own[c].place)) return Error{"A place to follow is no number"};
          near = Length(place - own[c].place) <= tolerances[c];
        }
      }
      if (near) continue;
      const double middle = breaks[i] + 0.5 * length;
      if (!(breaks[i] < middle && middle < breaks[i + 1]) || 0.5 * length < shortest) {
        return Error{"No smooth curve comes as near as asked"};
      }
      halved.push_back(middle);
    }
    halved.push_back(breaks.back());
    if (halved.size() == breaks.size()) return curves;
    breaks = std::move(halved);
  }
}

namespace {

// Fits patches: around them all sections that are looked at together, then along them the control
// points of these, until neither takes another knot.
class Patchwork {
 public:
  Patchwork(const std::vector<std::vector<double>>& strips, const std::vector<Band>& bands,
            const std::function<Section(std::size_t, double)>& shape, double tolerance)
      : around_(strips), bands_(bands), shape_(shape), tolerance_(tolerance) {
    for (const Band& band : bands) {
      std::vector<std::vector<double>> stretches;
      if (band.straight) {
        stretches.push_back({band.at.front(), band.at.back()});
      } else {
        for (std::size_t i = 0; i + 1 < band.at.size(); ++i) {
          stretches.push_back({band.at[i], band.at[i + 1]});
        }
      }
      along_.push_back(std::move(stretches));
    }
  }

  Result<std::vector<Surface>> Fit() {
    while (true) {
      if (auto error = FitAround()) return *error;
      const auto grown = FitAlong();
      if (!grown) return grown.error();
      if (!*grown) return Assemble();
    }
  }

 private:
  // A section of a band, and the control points of all its strips and how these move along `v`.
  struct Cut {
    Section section;
    std::vector<Moving> points;
  };

  Cut& At(std::size_t band, double v) {
    auto [found, is_new] = cuts_.try_emplace({band, v});
    if (is_new) found->second.section = shape_(band, v);
    return found->second;
  }

  // Half of what is allowed is for the sections, half for the way between them.
  std::optional<Error> FitAround() {
    for (std::size_t band = 0; band < bands_.size(); ++band) {
      for (const std::vector<double>& stretch : along_[band]) {
        for (std::size_t i = 0; i < stretch.size(); ++i) {
          At(band, stretch[i]);
          if (bands_[band].straight || i + 1 == stretch.size()) continue;
          for (double part : kLookedAt) {
            At(band, stretch[i] + part * (stretch[i + 1] - stretch[i]));
          }
        }
      }
    }
    std::vector<Section*> sections;
    for (auto& [key, cut] : cuts_) {
      sections.push_back(&cut.section);
      cut.points.clear();
    }
    const std::vector<double> tolerances(sections.size(), 0.5 * tolerance_);
    cubics_.clear();
    for (std::size_t strip = 0; strip < around_.size(); ++strip) {
      const auto rows = [&](double u, std::span<Moving> all) {
        for (std::size_t k = 0; k < sections.size(); ++k) {
          const SurfacePoint point = (*sections[k])(strip, u);
          all[k] = {point.place, point.u};
        }
      };
      const auto curves = FitTogether(rows, tolerances, around_[strip]);
      if (!curves) return curves.error();
      around_[strip] = curves->front().basis().Breaks();
      auto cubic = Cubic::With(around_[strip]);
      if (!cubic) return cubic.error();
      cubics_.push_back(*std::move(cubic));
    }
    return std::nullopt;
  }

  // The control points of a section, as the knots around are now.
  std::optional<Error> Control(Cut& cut) {
    if (!cut.points.empty()) return std::nullopt;
    for (std::size_t strip = 0; strip < around_.size(); ++strip) {
      std::map<double, SurfacePoint> known;
      const auto along = [&](const auto& moving) {
        return cubics_[strip].Through(1, [&, moving](double u) {
          const auto [found, is_new] = known.try_emplace(u);
          if (is_new) found->second = cut.section(strip, u);
          return std::vector<Moving>{moving(found->second)};
        });
      };
      const auto places = along([](const SurfacePoint& at) { return Moving{at.place, at.u}; });
      if (!places) return places.error();
      // One that is a point stays it to the last digit, and how it moves may not be known.
      const auto all = [&](const auto& is) {
        return std::all_of(known.begin(), known.end(),
                           [&](const auto& at) { return is(at.second); });
      };
      const Vec3 first = known.begin()->second.place;
      const bool is_point = all([&](const SurfacePoint& at) { return at.place == first; });
      const bool moves = all([](const SurfacePoint& at) { return IsFinite(at.v); });
      std::vector<Vec3> ways;
      if (moves) {
        const auto found = along([](const SurfacePoint& at) { return Moving{at.v, at.uv}; });
        if (!found) return found.error();
        ways = found->front().points();
      }
      for (std::size_t i = 0; i < places->front().points().size(); ++i) {
        const Vec3 place = is_point ? first : places->front().points()[i];
        cut.points.push_back({place, moves ? ways[i] : kUnknown});
      }
    }
    return std::nullopt;
  }

  // Whether another knot was needed.
  Result<bool> FitAlong() {
    bool grown = false;
    curves_.clear();
    for (std::size_t band = 0; band < bands_.size(); ++band) {
      curves_.emplace_back();
      if (bands_[band].straight) continue;
      for (std::vector<double>& stretch : along_[band]) {
        std::optional<Error> error;
        const auto rows = [&](double v, std::span<Moving> all) {
          Cut& cut = At(band, v);
          if (!error) error = Control(cut);
          for (std::size_t i = 0; i < all.size(); ++i) {
            all[i] = error ? Moving{kUnknown, kUnknown} : cut.points[i];
          }
        };
        std::size_t count = 0;
        for (const Cubic& cubic : cubics_) count += static_cast<std::size_t>(cubic.basis.size());
        auto curves = FitTogether(rows, std::vector<double>(count, 0.5 * tolerance_), stretch);
        if (error) return *error;
        if (!curves) return curves.error();
        std::vector<double> breaks = curves->front().basis().Breaks();
        grown = grown || breaks.size() > stretch.size();
        stretch = std::move(breaks);
        curves_.back().push_back(*std::move(curves));
      }
    }
    return grown;
  }

  Result<std::vector<Surface>> Assemble() {
    std::vector<Surface> patches;
    std::vector<Vec3> last;  // Of the band before: the next one starts with the same places.
    for (std::size_t band = 0; band < bands_.size(); ++band) {
      std::vector<std::vector<Vec3>> rows;
      std::vector<double> knots;
      int degree = 3;
      if (bands_[band].straight) {
        const std::vector<double>& ends = along_[band].front();
        degree = 1;
        knots = {ends[0], ends[0], ends[1], ends[1]};
        for (double v : ends) {
          Cut& cut = At(band, v);
          if (auto error = Control(cut)) return *error;
          rows.emplace_back();
          for (const Moving& point : cut.points) rows.back().push_back(point.place);
        }
      } else {
        // Where two stretches meet the knot counts twice, and the place there follows from the
        // control points beside it.
        knots.assign(4, along_[band].front().front());
        for (std::size_t n = 0; n < curves_[band].size(); ++n) {
          const std::vector<Curve>& curves = curves_[band][n];
          const std::vector<double>& stretch = along_[band][n];
          if (n > 0) knots.insert(knots.end(), 2, stretch.front());
          knots.insert(knots.end(), stretch.begin() + 1, stretch.end() - 1);
          const std::size_t size = curves.front().points().size();
          const bool ends = n + 1 == curves_[band].size();
          for (std::size_t j = n == 0 ? 0 : 1; j < size - (ends ? 0 : 1); ++j) {
            rows.emplace_back();
            for (const Curve& curve : curves) rows.back().push_back(curve.points()[j]);
          }
        }
        knots.insert(knots.end(), 4, along_[band].back().back());
      }
      if (!last.empty()) rows.front() = last;
      last = rows.back();
      const auto along = Basis::Make(degree, std::move(knots));
      if (!along) return along.error();
      std::size_t from = 0;
      for (const Cubic& cubic : cubics_) {
        const auto count = static_cast<std::size_t>(cubic.basis.size());
        std::vector<Vec3> points;
        for (const std::vector<Vec3>& row : rows) {
          points.insert(points.end(), row.begin() + static_cast<std::ptrdiff_t>(from),
                        row.begin() + static_cast<std::ptrdiff_t>(from + count));
        }
        from += count;
        auto patch = Surface::Make(cubic.basis, *along, std::move(points));
        if (!patch) return patch.error();
        patches.push_back(*std::move(patch));
      }
    }
    return patches;
  }

  std::vector<std::vector<double>> around_;  // The knots, by strip.
  const std::vector<Band>& bands_;
  const std::function<Section(std::size_t, double)>& shape_;
  double tolerance_;
  std::vector<std::vector<std::vector<double>>> along_;  // The knots, by band and stretch.
  std::map<std::pair<std::size_t, double>, Cut> cuts_;
  std::vector<Cubic> cubics_;                            // By strip.
  std::vector<std::vector<std::vector<Curve>>> curves_;  // By band and stretch, of all strips.
};

}  // namespace

Result<std::vector<Surface>> FitPatches(
    const std::vector<std::vector<double>>& strips, const std::vector<Band>& bands,
    const std::function<Section(std::size_t band, double v)>& shape, double tolerance) {
  return Patchwork(strips, bands, shape, tolerance).Fit();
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
