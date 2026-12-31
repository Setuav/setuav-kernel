#include "setuav/core/section.h"

#include <cmath>
#include <utility>

#include "setuav/core/contract.h"
#include "setuav/core/rolling.h"

namespace setuav::core {
namespace {

constexpr Matrix kHere = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};

// A square around `middle` that reaches as far as `reach` along both of its sides. `normal` is of
// length 1.
Result<Surface> Square(Vec3 middle, Vec3 normal, double reach) {
  const Vec3 away = std::abs(normal.x) < std::abs(normal.y) ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
  const Vec3 square_to = Cross(away, normal);
  const Vec3 u = (reach / Length(square_to)) * square_to, v = Cross(normal, u);
  const auto straight = Basis::Make(1, {0, 0, 1, 1});
  if (!straight) return straight.error();
  return Surface::Make(*straight, *straight,
                       {middle - u - v, middle + u - v, middle - u + v, middle + u + v});
}

}  // namespace

Result<std::vector<Outline>> Cut(std::shared_ptr<const Hull> hull, Vec3 place, Vec3 normal,
                                 double tolerance) {
  const double size = Length(normal);
  if (!(size > 0.0) || !std::isfinite(size)) return Error{"A plane needs a normal"};
  normal = (1.0 / size) * normal;
  const Box box = hull->targets().Around();
  const Vec3 middle = 0.5 * (box.low + box.high);
  // No place of the box is farther from its middle than half of this.
  const double across = Length(box.high - box.low);
  // It faces the other way: so a seam has the inside of the hull to its left.
  auto plane = Square(middle - Dot(middle - place, normal) * normal, -normal, across);
  if (!plane) return plane.error();
  const Part part{
      "plane", {}, {}, kHere, {{"plane", *std::move(plane)}}, {}, {End::kOpen, End::kOpen}, {}};
  const Hull::Placed placed[] = {{part, kHere}};
  auto square = Hull::Of(placed, tolerance, hull->fineness());
  if (!square) return square.error();
  const auto meeting =
      Meeting::Of(std::move(hull), std::make_shared<const Hull>(*std::move(square)), tolerance);
  if (!meeting) return meeting.error();
  std::vector<Outline> outlines;
  for (const Seam& seam : meeting->seams()) {
    Outline outline{seam.places, seam.closed};
    // Seen from its first place the areas round off the least.
    const Vec3 from = seam.places.front();
    for (std::size_t i = 1; i < seam.places.size(); ++i) {
      const Vec3 last = seam.places[i - 1] - from, next = seam.places[i] - from;
      outline.length += Length(next - last);
      if (seam.closed) outline.area += 0.5 * Dot(Cross(last, next), normal);
    }
    outlines.push_back(std::move(outline));
  }
  return outlines;
}

}  // namespace setuav::core
