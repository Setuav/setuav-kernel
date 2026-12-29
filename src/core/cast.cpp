#include "setuav/core/cast.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "setuav/core/contract.h"
#include "setuav/core/mesh.h"

namespace setuav::core {
namespace {

constexpr double kEndless = std::numeric_limits<double>::infinity();
constexpr double Vec3::* kAxes[] = {&Vec3::x, &Vec3::y, &Vec3::z};

Box Nothing() { return {{kEndless, kEndless, kEndless}, {-kEndless, -kEndless, -kEndless}}; }

void Widen(Box& box, Vec3 low, Vec3 high) {
  for (const auto axis : kAxes) {
    box.low.*axis = std::min(box.low.*axis, low.*axis);
    box.high.*axis = std::max(box.high.*axis, high.*axis);
  }
}

// Whether the line passes through `box`, from its start on.
bool Passes(const Box& box, Vec3 from, Vec3 way) {
  double first = 0.0, last = kEndless;
  for (const auto axis : kAxes) {
    if (way.*axis == 0.0) {
      if (from.*axis < box.low.*axis || from.*axis > box.high.*axis) return false;
      continue;
    }
    const double a = (box.low.*axis - from.*axis) / way.*axis;
    const double b = (box.high.*axis - from.*axis) / way.*axis;
    first = std::max(first, std::min(a, b));
    last = std::min(last, std::max(a, b));
  }
  return first <= last;
}

// The numbers that make `a`, `b` and `c` add up to `sum` (Cramer's rule); not finite where these
// lie in one plane.
Vec3 Solved(Vec3 a, Vec3 b, Vec3 c, Vec3 sum) {
  const Vec3 across = Cross(b, c);
  const double per = 1.0 / Dot(a, across);
  return {per * Dot(sum, across), per * Dot(a, Cross(sum, c)), per * Dot(a, Cross(b, sum))};
}

}  // namespace

Result<Targets> Targets::Of(std::vector<Surface> surfaces, double tolerance) {
  Targets targets;
  for (std::size_t n = 0; n < surfaces.size(); ++n) {
    const Surface& surface = surfaces[n];
    const auto steps = StepsWithin(surface, tolerance);
    if (!steps) return steps.error();
    const std::vector<double>&u = steps->u, &v = steps->v;
    const Grid grid = Sample(surface, u, v);
    for (std::size_t j = 0; j + 1 < v.size(); ++j) {
      for (std::size_t i = 0; i + 1 < u.size(); ++i) {
        const std::size_t here = j * u.size() + i, behind = here + u.size();
        targets.cells_.push_back({n,
                                  {u[i], u[i + 1]},
                                  {v[j], v[j + 1]},
                                  {grid.places[here], grid.places[here + 1], grid.places[behind],
                                   grid.places[behind + 1]}});
      }
    }
  }
  if (targets.cells_.empty()) return Error{"There is no surface to meet"};
  targets.surfaces_ = std::move(surfaces);
  targets.nodes_.push_back({Nothing(), 0, targets.cells_.size()});
  for (std::size_t node = 0; node < targets.nodes_.size(); ++node) targets.Divide(node);
  // The surface is so near to the triangles, and these lie between their corners.
  const Vec3 more{tolerance, tolerance, tolerance};
  for (Node& node : targets.nodes_) node.box = {node.box.low - more, node.box.high + more};
  return targets;
}

// Finds the box of `node` and halves its cells along the longest side of their middles.
void Targets::Divide(std::size_t node) {
  const std::size_t first = nodes_[node].first, last = nodes_[node].last;
  Box box = Nothing(), middles = Nothing();
  const auto middle = [](const Cell& cell) {
    return cell.corners[0] + cell.corners[1] + cell.corners[2] + cell.corners[3];
  };
  for (std::size_t i = first; i < last; ++i) {
    for (Vec3 corner : cells_[i].corners) Widen(box, corner, corner);
    Widen(middles, middle(cells_[i]), middle(cells_[i]));
  }
  nodes_[node].box = box;
  if (last - first < 2) return;
  const Vec3 sides = middles.high - middles.low;
  const auto longest = std::max_element(std::begin(kAxes), std::end(kAxes),
                                        [&](auto a, auto b) { return sides.*a < sides.*b; });
  const std::size_t half = first + (last - first) / 2;
  const auto at = [&](std::size_t i) { return cells_.begin() + static_cast<std::ptrdiff_t>(i); };
  std::nth_element(at(first), at(half), at(last), [&](const Cell& a, const Cell& b) {
    return middle(a).*(*longest) < middle(b).*(*longest);
  });
  nodes_[node].halves = nodes_.size();
  nodes_.push_back({Nothing(), first, half});
  nodes_.push_back({Nothing(), half, last});
}

Box Targets::Around() const { return nodes_.front().box; }

// Newton's steps from where the line meets a triangle of the cell, held within the surface. The
// first may lead too far where the line runs nearly along the surface. From there on each leaves a
// quarter of what was off, or less, if there is a place to come to; so one that leaves more than
// half leads nowhere.
bool Targets::Find(const Cell& cell, Vec3 from, Vec3 way, Hit& hit) const {
  const Surface& surface = surfaces_[cell.surface];
  const auto& [a, b, c, d] = cell.corners;
  Vec3 start = Solved(b - a, c - a, -way, from - a);
  if (IsFinite(start) && start.x + start.y > 1.0) {
    start = Solved(c - d, b - d, -way, from - d);
    start = {1.0 - start.x, 1.0 - start.y, start.z};
  }
  if (!IsFinite(start)) start = {0.5, 0.5, 0.0};
  const auto within = [](const double (&ends)[2], double part) {
    return ends[0] + std::clamp(part, 0.0, 1.0) * (ends[1] - ends[0]);
  };
  hit = {0.0, cell.surface, within(cell.u, start.x), within(cell.v, start.y), {}};
  const double square = Dot(way, way);
  // Where on the line it is nearest to that.
  const auto look = [&](Hit& at) {
    at.at = surface.At(at.u, at.v);
    at.along = Dot(at.at.place - from, way) / square;
    return Length(at.at.place - from - at.along * way);
  };
  double off = look(hit);
  for (bool first = true; off > 0.0; first = false) {
    const Vec3 step = Solved(hit.at.u, hit.at.v, -way, from + hit.along * way - hit.at.place);
    if (!IsFinite(step)) break;
    Hit next = hit;
    next.u = std::clamp(hit.u + step.x, surface.u().first(), surface.u().last());
    next.v = std::clamp(hit.v + step.y, surface.v().first(), surface.v().last());
    const double left = look(next);
    const bool comes_nearer = left < 0.5 * off;
    if (first || left < off) {
      hit = next;
      off = left;
    }
    if (!first && !comes_nearer) break;
  }
  return off <= kOnePlace && hit.along * Length(way) >= -kOnePlace;
}

std::vector<Hit> Targets::Meet(Vec3 from, Vec3 way) const {
  std::vector<Hit> hits;
  std::vector<std::size_t> open{0};
  while (!open.empty()) {
    const Node& node = nodes_[open.back()];
    open.pop_back();
    if (!Passes(node.box, from, way)) continue;
    if (node.halves > 0) {
      open.push_back(node.halves);
      open.push_back(node.halves + 1);
      continue;
    }
    Hit hit;
    if (Find(cells_[node.first], from, way, hit)) hits.push_back(hit);
  }
  std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) { return a.along < b.along; });
  // Two that are each this near to one place.
  const double apart = 2.0 * kOnePlace / Length(way);
  const auto same = [&](const Hit& a, const Hit& b) { return b.along - a.along <= apart; };
  hits.erase(std::unique(hits.begin(), hits.end(), same), hits.end());
  return hits;
}

}  // namespace setuav::core
