#include "setuav/airframe/host.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace setuav::airframe {
namespace {

using namespace core;

// From how many times as wide as high on a body is stretched, as it was before there was a kernel.
constexpr double kFlat = 2.5;

// Out of the body, and as long as it happens to be.
Vec3 OutAt(const Hit& hit) { return Cross(hit.at.u, hit.at.v); }

}  // namespace

Result<Host> Host::Of(std::span<const Part> parts, double tolerance) {
  std::vector<Surface> surfaces;
  for (const Part& part : parts) {
    for (const Patch& patch : part.patches) surfaces.push_back(patch.surface);
  }
  auto targets = Targets::Of(std::move(surfaces), tolerance);
  if (!targets) return targets.error();
  Host host(*std::move(targets));
  const Box box = host.box_ = host.targets_.Around();
  // The box is that much wider than the body, to either side.
  host.start_ = box.low.x + tolerance;
  host.end_ = box.high.x - tolerance;
  const Vec3 size = box.high - box.low;
  if (size.y > kFlat * size.z) host.stretch_ = size.y / size.z;
  return host;
}

std::optional<double> Host::Middle(double x) const {
  const double below = box_.low.z - 1.0;  // Anywhere under it.
  const std::vector<Hit> hits = targets_.Meet({x, 0.0, below}, {0.0, 0.0, 1.0});
  if (hits.empty()) return std::nullopt;
  return below + 0.5 * (hits.front().along + hits.back().along);
}

std::optional<Host::Place> Host::At(double x, double angle) const {
  const auto middle = Middle(x);
  if (!middle) return std::nullopt;
  const Vec3 way{0.0, std::cos(angle), std::sin(angle) / stretch_};
  const std::vector<Hit> hits = targets_.Meet({x, 0.0, *middle}, way);
  if (hits.empty()) return std::nullopt;
  const Hit& last = hits.back();
  const Vec3 out = OutAt(last);
  const double length = Length(out);
  if (!(length > 0.0)) return std::nullopt;
  return Place{last.at.place, (1.0 / length) * out, last.along};
}

Vec3 Host::Turning(double x, const Place& at) const {
  const auto middle = Middle(x);
  const Vec3 across = Cross(at.normal, Vec3{1.0, 0.0, 0.0});
  if (!middle) return {};
  // How fast the angle grows on the way across.
  const double up = stretch_ * (at.place.z - *middle);
  const double turns =
      (at.place.y * stretch_ * across.z - up * across.y) / (at.place.y * at.place.y + up * up);
  return (1.0 / turns) * across;
}

std::optional<double> Host::AngleOf(Vec3 place) const {
  const auto middle = Middle(place.x);
  if (!middle) return std::nullopt;
  return std::atan2(stretch_ * (place.z - *middle), place.y);
}

bool Host::Inside(Vec3 place) const {
  const Vec3 above = place - box_.low, below = box_.high - place;
  if (std::min({above.x, above.y, above.z, below.x, below.y, below.z}) < 0.0) return false;
  const auto middle = Middle(place.x);
  if (!middle) return false;
  const double up = stretch_ * (place.z - *middle);
  const auto wall = At(place.x, std::atan2(up, place.y));
  return wall && std::hypot(place.y, up) < wall->radius;
}

std::optional<double> Host::Entry(Vec3 from, Vec3 way) const {
  if (Inside(from)) return 0.0;
  const std::vector<Hit> hits = targets_.Meet(from, way);
  // The way out of an open end leads from the inside to the first wall.
  if (hits.empty() || !(Dot(OutAt(hits.front()), way) < 0.0)) return std::nullopt;
  return std::max(hits.front().along, 0.0);
}

}  // namespace setuav::airframe
