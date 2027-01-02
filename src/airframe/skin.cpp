#include "skin.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>
#include <utility>

#include "../core/rounding.h"

namespace setuav::airframe {

using namespace core;

Rib::Place Rib::At(double v) const {
  const BasisRow row = along->At(v, 1);
  Place at;
  for (int i = 0; i <= along->degree(); ++i) {
    at.place += row.value[0][i] * points[row.first + i];
    at.u += row.value[0][i] * slopes[row.first + i];
    at.v += row.value[1][i] * points[row.first + i];
  }
  return at;
}

double MostOf(const std::vector<double>& shares, std::size_t count) {
  double most = 0.0;
  for (std::size_t row = 0; row < shares.size(); row += count) {
    double sum = 0.0;
    for (std::size_t k = 0; k < count; ++k) sum += std::abs(shares[row + k]);
    most = std::max(most, sum);
  }
  return most;
}

Result<Skin> Skin::Through(std::vector<BodySection> sections, bool straight, double tolerance) {
  std::vector<Profile> profiles;
  for (const BodySection& section : sections) profiles.push_back(section.profile);
  auto facing = FacingOutlines(profiles);
  if (!facing) return facing.error();
  Skin skin;
  for (const BodySection& section : sections) {
    const double turn = std::numbers::pi / 180.0;
    const Vec3 by = turn * section.rotation;
    const double cr = std::cos(by.x), sr = std::sin(by.x), cp = std::cos(by.y), sp = std::sin(by.y),
                 cy = std::cos(by.z), sy = std::sin(by.z);
    skin.frames_.push_back({section.position,
                            {cp * cy, cp * sy, -sp},
                            {cy * sp * sr - sy * cr, sy * sp * sr + cy * cr, cp * sr},
                            {cy * sp * cr + sy * sr, sy * sp * cr - cy * sr, cp * cr}});
  }
  skin.sections_ = std::move(sections);
  skin.outlines_ = std::move(facing->outlines);
  skin.Divide(facing->whole);
  const std::size_t count = skin.sections_.size();
  if (straight || count == 2) {
    for (std::size_t i = 0; i + 1 < count; ++i) {
      if (auto error = skin.Add(i, {0.0, 1.0}, Basis::Make(1, {0.0, 0.0, 1.0, 1.0}))) {
        return *error;
      }
    }
    return skin;
  }
  auto at = skin.Apart(tolerance);
  if (!at) return at.error();
  // The natural cubic spline: a knot at every section and no bend at its ends. Of all smooth
  // curves through the sections it bends the least (Holladay's theorem; de Boor, A Practical Guide
  // to Splines, revised edition, chapter V), so it does not swing out where they stand unevenly.
  std::vector<double> knots(3, 0.0);
  knots.insert(knots.end(), at->begin(), at->end());
  knots.insert(knots.end(), 3, 1.0);
  auto along = Basis::Make(3, std::move(knots));
  if (auto error = skin.Add(0, *std::move(at), std::move(along))) return *error;
  return skin;
}

void Skin::Divide(bool whole) {
  std::size_t edges = 0;
  bool corners = false;
  for (const Outline& outline : outlines_) {
    if (outline.edges.empty()) continue;
    edges = outline.edges.size();
    corners = corners || std::count(outline.corners.begin(), outline.corners.end(), true) > 0;
  }
  if (whole && !corners) {
    strips_ = {{0, edges}};
    return;
  }
  for (std::size_t i = 0; i < edges; ++i) strips_.push_back({i, 1});
}

std::optional<Error> Skin::Add(std::size_t first, std::vector<double> at, Result<Basis> along) {
  if (!along) return along.error();
  const std::size_t count = at.size();
  std::vector<Condition> conditions;
  for (double v : at) conditions.push_back({v, 0});
  const bool bends = along->degree() > 1;
  if (bends) {
    conditions.insert(conditions.begin() + 1, {at.front(), 2});
    conditions.insert(conditions.end() - 1, {at.back(), 2});
  }
  const auto all = Shares(*along, conditions);
  if (!all) return all.error();
  // The bend at the ends is none, so it has no share.
  std::vector<double> shares;
  for (std::size_t i = 0; i < all->size(); ++i) {
    if (conditions[i % conditions.size()].order == 0) shares.push_back((*all)[i]);
  }
  runs_.push_back({first, count, std::move(at), *std::move(along), std::move(shares)});
  return std::nullopt;
}

// By how far the places of each section are from those that they face on the one before: the root
// of the mean of its square, every edge counting as much.
Result<std::vector<double>> Skin::Apart(double tolerance) const {
  const std::size_t count = sections_.size();
  // The square of a cubic has degree 6, for which four places by Gauss and Legendre are exact.
  const double root = 2.0 / 7.0 * std::sqrt(6.0 / 5.0);
  const double inner = std::sqrt(3.0 / 7.0 - root), outer = std::sqrt(3.0 / 7.0 + root);
  const double much = (18.0 + std::sqrt(30.0)) / 36.0, less = (18.0 - std::sqrt(30.0)) / 36.0;
  const std::pair<double, double> places[] = {
      {-outer, less}, {-inner, much}, {inner, much}, {outer, less}};
  std::vector<double> square(count - 1, 0.0);
  double edges = 0.0;
  for (std::size_t strip = 0; strip < strips(); ++strip) {
    const auto rows = [&](double u, std::span<Moving> on) {
      for (std::size_t k = 0; k < count; ++k) on[k] = On(k, strip, u);
    };
    const auto curves = FitTogether(rows, std::vector<double>(count, tolerance), Breaks(strip));
    if (!curves) return curves.error();
    const auto own = static_cast<double>(strips_[strip].count);
    edges += own;
    const std::vector<double> breaks = (*curves)[0].basis().Breaks();
    for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
      const double half = 0.5 * (breaks[i + 1] - breaks[i]);
      for (const auto& [place, weight] : places) {
        const double u = breaks[i] + half * (1.0 + place);
        Vec3 before = (*curves)[0].At(u).place;
        for (std::size_t k = 1; k < count; ++k) {
          const Vec3 here = (*curves)[k].At(u).place;
          square[k - 1] += own * half * weight * Dot(here - before, here - before);
          before = here;
        }
      }
    }
  }
  std::vector<double> at{0.0};
  for (double sum : square) {
    const double moved = std::sqrt(sum / edges);
    if (!(moved > tolerance)) return Error{"Two sections of a body are the same"};
    at.push_back(at.back() + moved);
  }
  const double whole = at.back();
  for (double& v : at) v /= whole;
  return at;
}

std::vector<double> Skin::Breaks(std::size_t strip) const {
  std::vector<double> breaks;
  const std::size_t edges = strips_[strip].count;
  for (std::size_t i = 0; i <= edges; ++i) {
    breaks.push_back(static_cast<double>(i) / static_cast<double>(edges));
  }
  return breaks;
}

Moving Skin::On(std::size_t section, std::size_t strip, double u, double ball) const {
  const Outline& outline = outlines_[section];
  const Frame& frame = frames_[section];
  if (outline.edges.empty()) return {frame.at, {}};
  const auto [first, count] = strips_[strip];
  const double place = u * static_cast<double>(count);
  const std::size_t edge = std::min(static_cast<std::size_t>(place), count - 1);
  const OutlinePoint point =
      outline.edges[first + edge].At(place - static_cast<double>(edge), ball);
  return {frame.at + point.place.y * frame.y + point.place.z * frame.z,
          static_cast<double>(count) * (point.along.y * frame.y + point.along.z * frame.z)};
}

Rib Skin::RibAt(const Run& run, std::size_t strip, double u, double ball) const {
  const std::size_t controls = run.shares.size() / run.count;
  Rib rib{&*run.along, std::vector<Vec3>(controls), std::vector<Vec3>(controls)};
  for (std::size_t k = 0; k < run.count; ++k) {
    const Moving on = On(run.first + k, strip, u, ball);
    for (std::size_t j = 0; j < controls; ++j) {
      const double share = run.shares[j * run.count + k];
      rib.points[j] += share * on.place;
      rib.slopes[j] += share * on.along;
    }
  }
  return rib;
}

bool Skin::Corner(std::size_t section, std::size_t strip) const {
  const Outline& outline = outlines_[section];
  return !outline.edges.empty() && outline.corners[strips_[strip].first];
}

// How many roundings a direction on a section takes: by an angle, its sine and cosine, the sizes of
// the outline and a turn in space, and the angle of a corner by the flats beside it.
constexpr int kRoundings = 64;

// It does if both strips move in one direction where they meet, at every section and between
// them. These are sums over the sections, so their cross product is one over pairs of these.
bool Skin::Smooth(std::size_t strip) const {
  const std::size_t before = (strip + strips() - 1) % strips();
  std::vector<Vec3> in, out;
  for (std::size_t k = 0; k < sections_.size(); ++k) {
    in.push_back(On(k, before, 1.0).along);
    out.push_back(On(k, strip, 0.0).along);
    if (!IsFinite(in.back()) || !IsFinite(out.back())) return false;
  }
  for (std::size_t k = 0; k < in.size(); ++k) {
    for (std::size_t l = k; l < in.size(); ++l) {
      const Vec3 turned = Cross(in[k], out[l]) + Cross(in[l], out[k]);
      const double size = Length(in[k]) * Length(out[l]) + Length(in[l]) * Length(out[k]);
      if (Length(turned) > Rounding(kRoundings) * size) return false;
    }
  }
  return true;
}

// Two runs touch one plane at the section between them if they leave its outline in one.
bool Skin::SmoothInto(std::size_t run) const {
  const std::size_t section = runs_[run].first;
  for (std::size_t strip = 0; strip < strips(); ++strip) {
    for (double u : Breaks(strip)) {
      const Moving here = On(section, strip, u);
      const Vec3 before = On(section - 1, strip, u).place, after = On(section + 1, strip, u).place;
      const Vec3 in = here.place - before, out = after - here.place;
      const double size = Length(before) + Length(here.place) + Length(after);
      const double lost = Rounding(kRoundings) * size;
      const double off = Dot(here.along, Cross(in, out));
      if (std::abs(off) > lost * Length(here.along) * (Length(in) + Length(out))) return false;
    }
  }
  return true;
}

}  // namespace setuav::airframe
