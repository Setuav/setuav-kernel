#pragma once
// Curves and surfaces that run through given places.
#include <functional>
#include <span>
#include <vector>

#include "setuav/core/curve.h"
#include "setuav/core/result.h"
#include "setuav/core/surface.h"

namespace setuav::core {

// What a value given with it is of a curve: its place at a parameter, or a derivative there.
struct Condition {
  double at = 0.0;
  int order = 0;  // 2 at most.
};

// How much each of the values given with `conditions` counts in each control point of the curve
// with `basis` that meets them: a row for each control point. Fails unless there are as many as
// the basis has functions, in the order of these; a derivative at the start follows the place
// there, one at the end comes before it.
Result<std::vector<double>> Shares(const Basis& basis, std::span<const Condition> conditions);

// The curve with `basis` that is at each of `places` at the one of `params` beside it. Fails
// unless there are as many as the basis has functions, and each of these has a place of its own.
Result<Curve> Interpolate(const Basis& basis, std::span<const double> params,
                          std::span<const Vec3> places);

// As above, `values` being what `conditions` say.
Result<Curve> Interpolate(const Basis& basis, std::span<const Condition> conditions,
                          std::span<const Vec3> values);

// The surface through `sections`, each at the one of `at` beside it, with the basis `along`.
// Fails unless they all have the same basis and `at` suits `along` as for a curve.
Result<Surface> Loft(std::span<const Curve> sections, std::span<const double> at,
                     const Basis& along);

// A place that moves with a parameter, and how it does; no number if that is not known.
struct Moving {
  Vec3 place, along;
};

// Cubic curves without a jump in their bend, all of one basis: one for each of `tolerances`, that
// near to the place that `rows` gives for it at a parameter. They leave the ends of the first and
// the last of `breaks` as those do, where that is known. The spans between `breaks` are halved
// until it is so, but into none shorter than `shortest`. Fails where that does not help, as at a
// jump.
Result<std::vector<Curve>> FitTogether(const std::function<void(double t, std::span<Moving>)>& rows,
                                       std::span<const double> tolerances,
                                       std::vector<double> breaks, double shortest = 0.0);

// A line across patches: its place at `u` on one of the strips, and the derivatives there but for
// `uu` and `vv`, which are not looked at. No number stands for one that is not known.
using Section = std::function<SurfacePoint(std::size_t strip, double u)>;

// Patches one behind the other: the places along `v` where each of them starts, ends and has a
// jump in its bend. A `straight` one runs straight from its start to its end.
struct Band {
  std::vector<double> at;
  bool straight = false;
};

// The surfaces that come within `tolerance` of what `shape` gives as the section at `v` in a band:
// a band after the other, in each a surface for every one of `strips`, which are places along `u`
// where that starts, ends and may take a jump in how its bend changes. All strips of a band have
// the same knots along `v`, all bands the same around, and the edges between them the same points.
// Fails like `FitTogether`.
Result<std::vector<Surface>> FitPatches(
    const std::vector<std::vector<double>>& strips, const std::vector<Band>& bands,
    const std::function<Section(std::size_t band, double v)>& shape, double tolerance);

// The part of `surface` between two of its `v`. Fails unless they follow each other within it.
Result<Surface> Between(const Surface& surface, double from, double to);

}  // namespace setuav::core
