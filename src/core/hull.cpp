#include "setuav/core/hull.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "placed.h"
#include "setuav/core/contract.h"
#include "setuav/core/mesh.h"

namespace setuav::core {
namespace {

SurfacePoint On(const Surface& surface, int side, double along) {
  const double across = AcrossAt(surface, side);
  return side < 2 ? surface.At(across, along) : surface.At(along, across);
}

// The surface where `matrix` places it, turned around if that mirrors it: its normals stay outside.
Result<Surface> Moved(const Surface& surface, const Matrix& matrix) {
  const Vec3 x = TurnedBy(matrix, {1, 0, 0}), y = TurnedBy(matrix, {0, 1, 0});
  const bool mirrors = Dot(Cross(x, y), TurnedBy(matrix, {0, 0, 1})) < 0.0;
  const int across = surface.u().size();
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (int j = 0; j < surface.v().size(); ++j) {
    for (int i = 0; i < across; ++i) {
      const std::size_t from = surface.Index(mirrors ? across - 1 - i : i, j);
      points.push_back(PlacedBy(matrix, surface.points()[from]));
      if (!surface.weights().empty()) weights.push_back(surface.weights()[from]);
    }
  }
  if (!mirrors) {
    return Surface::Make(surface.u(), surface.v(), std::move(points), std::move(weights));
  }
  std::vector<double> knots;
  for (auto knot = surface.u().knots().rbegin(); knot != surface.u().knots().rend(); ++knot) {
    knots.push_back(-*knot);
  }
  const auto turned = Basis::Make(surface.u().degree(), std::move(knots));
  if (!turned) return turned.error();
  return Surface::Make(*turned, surface.v(), std::move(points), std::move(weights));
}

// The flat surface between the edge `side` of `surface`, where `v` starts or ends, and `middle`.
Result<Surface> Closing(const Surface& surface, int side, Vec3 middle) {
  const int across = surface.u().size();
  const std::size_t row = surface.Index(0, side == 2 ? 0 : surface.v().size() - 1);
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (bool on_edge : {side == 3, side == 2}) {
    for (int i = 0; i < across; ++i) {
      points.push_back(on_edge ? surface.points()[row + i] : middle);
      if (!surface.weights().empty()) weights.push_back(surface.weights()[row + i]);
    }
  }
  const auto straight = Basis::Make(1, {0, 0, 1, 1});
  if (!straight) return straight.error();
  return Surface::Make(surface.u(), *straight, std::move(points), std::move(weights));
}

// Steps between which straight lines stay within `fineness` of an edge. Those of its surface may
// not: triangles beside a line may be nearer to its places than the line is.
Result<std::vector<double>> StepsAlong(const Surface& surface, int side, double fineness) {
  const int across = surface.u().size(), along = surface.v().size();
  std::vector<Vec3> points;
  std::vector<double> weights;
  // A surface that is the edge all along faces nowhere, so that only distances count there.
  for (int twice = 0; twice < 2; ++twice) {
    for (int i = 0; i < (side < 2 ? along : across); ++i) {
      const std::size_t at = side < 2 ? surface.Index(side == 0 ? 0 : across - 1, i)
                                      : surface.Index(i, side == 2 ? 0 : along - 1);
      points.push_back(surface.points()[at]);
      if (!surface.weights().empty()) weights.push_back(surface.weights()[at]);
    }
  }
  const auto straight = Basis::Make(1, {0, 0, 1, 1});
  if (!straight) return straight.error();
  const auto edge =
      Surface::Make(AlongOf(surface, side), *straight, std::move(points), std::move(weights));
  if (!edge) return edge.error();
  auto steps = StepsWithin(*edge, fineness);
  if (!steps) return steps.error();
  return std::move(steps->u);
}

double Outside(const Basis& basis, double at) {
  return at - std::clamp(at, basis.first(), basis.last());
}

}  // namespace

double AcrossAt(const Surface& surface, int side) {
  const Basis& across = side < 2 ? surface.u() : surface.v();
  return side % 2 == 0 ? across.first() : across.last();
}

const Basis& AlongOf(const Surface& surface, int side) {
  return side < 2 ? surface.v() : surface.u();
}

RimPoint AtRim(const Surface& surface, int side, double along) {
  const SurfacePoint at = On(surface, side, along);
  const Vec3 across = Cross(at.u, at.v);
  const double per = 1.0 / Length(across);
  const Vec3 normal = per * across;
  const Vec3 way =
      side < 2 ? Cross(at.uv, at.v) + Cross(at.u, at.vv) : Cross(at.uu, at.v) + Cross(at.u, at.uv);
  const Vec3 turning = per * (way - Dot(way, normal) * normal);
  return {at.place, side < 2 ? at.v : at.u, side < 2 ? at.vv : at.uu, normal, turning};
}

namespace {

// Whether a search for the nearest place may step from one that is `now` away to one `next` away.
// Newton's steps get to where a place is the nearest around: each is less than half of the one
// before, or gets nearer than ever, or it is there. Elsewhere it has to get nearer than ever: so
// it neither stops halfway nor goes around.
class Descent {
 public:
  explicit Descent(double now) : least_(now) {}

  enum class Step { kTake, kHalve, kStop };
  Step Look(bool newton, double far, double next) {
    const bool goes_on = newton && std::isfinite(last_);
    if (!(goes_on && far < 0.5 * last_)) {
      const bool first = newton && !goes_on;  // It may be there but for the rounding.
      if (!(next < least_ + (first ? kOnePlace : 0.0))) return goes_on ? Step::kStop : Step::kHalve;
    }
    last_ = newton ? far : std::numeric_limits<double>::infinity();
    least_ = std::min(least_, next);
    return Step::kTake;
  }

 private:
  double least_;
  double last_ = std::numeric_limits<double>::infinity();
};

}  // namespace

double NearestAlong(const Surface& surface, int side, double along, Vec3 place) {
  const Basis& basis = AlongOf(surface, side);
  SurfacePoint at = On(surface, side, along);
  Descent descent(Length(at.place - place));
  while (true) {
    const Vec3 way = side < 2 ? at.v : at.u, bend = side < 2 ? at.vv : at.uu;
    const Vec3 off = at.place - place;
    const double curve = Dot(way, way) + Dot(off, bend);
    // Where it bends away from the place, only the way counts.
    const bool newton = curve > 0.0;
    double step = -Dot(off, way) / (newton ? curve : Dot(way, way));
    if (!std::isfinite(step)) return along;
    while (true) {
      const double next = std::clamp(along + step, basis.first(), basis.last());
      if (next == along) return along;
      const SurfacePoint there = On(surface, side, next);
      const auto look = descent.Look(newton, std::abs(next - along), Length(there.place - place));
      if (look == Descent::Step::kStop) return along;
      if (look == Descent::Step::kTake) {
        along = next;
        at = there;
        break;
      }
      step *= 0.5;
    }
  }
}

// The same for both numbers. One at an end of the surface stays there while it is drawn beyond.
std::array<double, 2> NearestOn(const Surface& surface, std::array<double, 2> from, Vec3 place,
                                Vec3 counts) {
  const auto counted = [&](Vec3 way) {
    return Vec3{counts.x * way.x, counts.y * way.y, counts.z * way.z};
  };
  const std::array<const Basis*, 2> bases{&surface.u(), &surface.v()};
  std::array<double, 2> at = from;
  SurfacePoint here = surface.At(at[0], at[1]);
  Descent descent(Length(counted(here.place - place)));
  while (true) {
    const Vec3 off = counted(here.place - place);
    for (Vec3* way : {&here.u, &here.v, &here.uu, &here.uv, &here.vv}) *way = counted(*way);
    const std::array<double, 2> pull{-Dot(off, here.u), -Dot(off, here.v)};
    double uu = Dot(here.u, here.u), uv = Dot(here.u, here.v), vv = Dot(here.v, here.v);
    const double bent_uu = uu + Dot(off, here.uu), bent_uv = uv + Dot(off, here.uv),
                 bent_vv = vv + Dot(off, here.vv);
    std::array<bool, 2> held;
    for (int k : {0, 1}) {
      held[k] = (at[k] == bases[k]->first() && pull[k] < 0.0) ||
                (at[k] == bases[k]->last() && pull[k] > 0.0);
    }
    // Where it bends away from the place, only the ways count.
    const bool newton = (held[0] || bent_uu > 0.0) && (held[1] || bent_vv > 0.0) &&
                        (held[0] || held[1] || bent_uu * bent_vv > bent_uv * bent_uv);
    if (newton) {
      uu = bent_uu;
      uv = bent_uv;
      vv = bent_vv;
    }
    std::array<double, 2> step{};
    if (!held[0] && !held[1]) {
      const double per = 1.0 / (uu * vv - uv * uv);
      step = {per * (vv * pull[0] - uv * pull[1]), per * (uu * pull[1] - uv * pull[0])};
    } else if (!held[0]) {
      step[0] = pull[0] / uu;
    } else if (!held[1]) {
      step[1] = pull[1] / vv;
    }
    if (!std::isfinite(step[0]) || !std::isfinite(step[1])) return at;
    while (true) {
      std::array<double, 2> next = at;
      for (int k : {0, 1}) {
        next[k] = std::clamp(at[k] + step[k], bases[k]->first(), bases[k]->last());
      }
      if (next == at) return at;
      const double far = Length((next[0] - at[0]) * here.u + (next[1] - at[1]) * here.v);
      const SurfacePoint there = surface.At(next[0], next[1]);
      const auto look = descent.Look(newton, far, Length(counted(there.place - place)));
      if (look == Descent::Step::kStop) return at;
      if (look == Descent::Step::kTake) {
        at = next;
        here = there;
        break;
      }
      for (double& number : step) number *= 0.5;
    }
  }
}

FacePoint AtFace(const Surface& surface, double u, double v) {
  const double beside_u = Outside(surface.u(), u), beside_v = Outside(surface.v(), v);
  const SurfacePoint at = surface.At(u - beside_u, v - beside_v);
  const Vec3 across = Cross(at.u, at.v);
  const double per = 1.0 / Length(across);
  const Vec3 normal = per * across;
  const auto turning = [&](Vec3 way) { return per * (way - Dot(way, normal) * normal); };
  FacePoint point{at.place,
                  normal,
                  {at.u, at.v},
                  {turning(Cross(at.uu, at.v) + Cross(at.u, at.uv)),
                   turning(Cross(at.uv, at.v) + Cross(at.u, at.vv))}};
  point.place += beside_u * point.place_by[0] + beside_v * point.place_by[1];
  point.normal += beside_u * point.normal_by[0] + beside_v * point.normal_by[1];
  return point;
}

Result<std::vector<Hull::Edge>> Hull::EdgesOf(const std::vector<Surface>& surfaces,
                                              std::size_t from, double fineness) {
  std::vector<Edge> edges;
  for (std::size_t n = from; n < surfaces.size(); ++n) {
    for (int side = 0; side < 4; ++side) {
      auto steps = StepsAlong(surfaces[n], side, fineness);
      if (!steps) return steps.error();
      Edge edge{n, side, *std::move(steps), {}, {}};
      Vec3 low, high;
      for (double along : edge.along) {
        const Vec3 at = On(surfaces[n], side, along).place;
        if (edge.places.empty()) low = high = at;
        low = {std::min(low.x, at.x), std::min(low.y, at.y), std::min(low.z, at.z)};
        high = {std::max(high.x, at.x), std::max(high.y, at.y), std::max(high.z, at.z)};
        edge.places.push_back(at);
      }
      if (Length(high - low) <= kOnePlace) continue;
      edge.box = {low, high};
      edges.push_back(std::move(edge));
    }
  }
  return edges;
}

Result<Hull> Hull::Of(std::span<const Placed> parts, double tolerance, double fineness) {
  std::vector<Surface> surfaces;
  std::vector<std::size_t> part_of;
  // The edges at ends that are flat, by part and end.
  std::vector<std::vector<Rim>> flat;
  for (std::size_t number = 0; number < parts.size(); ++number) {
    const auto& [part, matrix] = parts[number];
    std::size_t first = surfaces.size();
    for (int end : {0, 1}) {
      if (part.ends[end] != End::kFlat) continue;
      flat.emplace_back();
      for (std::size_t n = 0; n < part.patches.size(); ++n) {
        // Where another patch of the part goes on it does not end.
        const std::string name = part.patches[n].id + (end == 0 ? ":v0" : ":v1");
        if (std::any_of(part.edges.begin(), part.edges.end(), [&](const SharedEdge& edge) {
              return edge.between[0] == name || edge.between[1] == name;
            })) {
          continue;
        }
        flat.back().push_back({first + n, 2 + end, 0.0});
      }
    }
    for (const Patch& patch : part.patches) {
      auto moved = Moved(patch.surface, matrix);
      if (!moved) return moved.error();
      surfaces.push_back(*std::move(moved));
      part_of.push_back(number);
    }
  }
  auto targets = Targets::Of(surfaces, fineness);
  if (!targets) return targets.error();
  Hull hull(*std::move(targets));
  hull.within_ = 2.0 * tolerance;  // Each of them may be as far off as that.
  hull.fineness_ = fineness;
  auto edges = EdgesOf(surfaces, 0, fineness);
  if (!edges) return edges.error();
  hull.edges_ = *std::move(edges);

  const std::size_t own = surfaces.size();
  for (const std::vector<Rim>& end : flat) {
    std::vector<Rim> rims;
    Vec3 middle;
    double count = 0.0;
    // Another part goes on there only if it does all along.
    bool goes_on = true;
    for (const Rim& rim : end) {
      const auto edge = std::find_if(hull.edges_.begin(), hull.edges_.end(), [&](const Edge& e) {
        return e.surface == rim.surface && e.side == rim.side;
      });
      if (edge == hull.edges_.end()) continue;
      rims.push_back(rim);
      goes_on = goes_on && std::all_of(edge->along.begin(), edge->along.end(), [&](double along) {
                  return hull.Beyond({rim.surface, rim.side, along}).has_value();
                });
      for (std::size_t i = 0; i + 1 < edge->places.size(); ++i) {
        const double length = Length(edge->places[i + 1] - edge->places[i]);
        middle += 0.5 * length * (edge->places[i] + edge->places[i + 1]);
        count += length;
      }
    }
    if (goes_on) continue;
    for (const Rim& rim : rims) {
      auto closing = Closing(surfaces[rim.surface], rim.side, (1.0 / count) * middle);
      if (!closing) return closing.error();
      surfaces.push_back(*std::move(closing));
      part_of.push_back(part_of[rim.surface]);
    }
  }
  hull.part_of_ = std::move(part_of);
  if (surfaces.size() == own) return hull;
  edges = EdgesOf(surfaces, own, fineness);
  if (!edges) return edges.error();
  hull.edges_.insert(hull.edges_.end(), edges->begin(), edges->end());
  targets = Targets::Of(std::move(surfaces), fineness);
  if (!targets) return targets.error();
  hull.targets_ = *std::move(targets);
  return hull;
}

namespace {

// How far along an edge the lines between `places` on it are the nearest to `at`, and how near.
std::pair<double, double> NearestOnLines(const std::vector<Vec3>& places,
                                         const std::vector<double>& along, Vec3 at) {
  std::pair<double, double> nearest{0.0, std::numeric_limits<double>::infinity()};
  for (std::size_t i = 0; i + 1 < places.size(); ++i) {
    const Vec3 from = places[i], way = places[i + 1] - from;
    const double square = Dot(way, way);
    const double part = square > 0.0 ? std::clamp(Dot(at - from, way) / square, 0.0, 1.0) : 0.0;
    const double off = Length(at - from - part * way);
    if (off < nearest.second) nearest = {along[i] + part * (along[i + 1] - along[i]), off};
  }
  return nearest;
}

}  // namespace

std::optional<Rim> Hull::Beyond(const Rim& rim) const {
  const Surface& own = surface(rim.surface);
  const Basis& basis = AlongOf(own, rim.side);
  const SurfacePoint here = On(own, rim.side, rim.along);
  // At a corner more edges meet: a little farther in it is only one, beyond the reach of theirs.
  const double in = 2.0 * within_ / Length(rim.side < 2 ? here.v : here.u);
  const double half = 0.5 * (basis.first() + basis.last());
  double looked = rim.along;
  if (looked - basis.first() < in) looked = std::min(basis.first() + in, half);
  if (basis.last() - looked < in) looked = std::max(basis.last() - in, half);
  const Vec3 at = looked == rim.along ? here.place : On(own, rim.side, looked).place;

  std::optional<Rim> beyond;
  double nearest = within_;
  const double reach = within_ + fineness_;  // The lines between places are so far off the edge.
  for (const Edge& edge : edges_) {
    if (edge.surface == rim.surface && edge.side == rim.side) continue;
    const Vec3 above = at - edge.box.low, below = edge.box.high - at;
    if (std::min({above.x, above.y, above.z, below.x, below.y, below.z}) < -reach) continue;
    const auto [start, line] = NearestOnLines(edge.places, edge.along, at);
    if (line > reach) continue;
    const double along = NearestAlong(surface(edge.surface), edge.side, start, at);
    const double off = Length(On(surface(edge.surface), edge.side, along).place - at);
    if (!(off <= nearest) || !GoesWith(rim, looked, edge)) continue;
    nearest = off;
    beyond = Rim{edge.surface, edge.side, along};
  }
  if (beyond && looked != rim.along) {
    beyond->along = NearestAlong(surface(beyond->surface), beyond->side, beyond->along, here.place);
  }
  return beyond;
}

bool Hull::GoesWith(const Rim& rim, double looked, const Edge& other) const {
  const Basis &own = AlongOf(surface(rim.surface), rim.side),
              &its = AlongOf(surface(other.surface), other.side);
  const double half = 0.5 * (own.first() + own.last());
  const bool from_first = looked < half;
  const double corner = from_first ? own.first() : own.last();
  for (double in = 2.0 * (looked - corner); in != 0.0 && std::abs(in) < std::abs(half - corner);
       in *= 2.0) {
    const Vec3 at = On(surface(rim.surface), rim.side, corner + in).place;
    const double start = NearestOnLines(other.places, other.along, at).first;
    const double along = NearestAlong(surface(other.surface), other.side, start, at);
    if (along == its.first() || along == its.last()) return true;  // It ends before.
    if (!(Length(On(surface(other.surface), other.side, along).place - at) <= within_)) {
      return false;
    }
  }
  return true;
}

bool Hull::IsPoint(std::size_t surface, int side) const {
  return std::none_of(edges_.begin(), edges_.end(), [&](const Edge& edge) {
    return edge.surface == surface && edge.side == side;
  });
}

}  // namespace setuav::core
