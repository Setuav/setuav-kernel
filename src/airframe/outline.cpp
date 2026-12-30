#include "outline.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <optional>
#include <string>

#include "../core/rounding.h"

namespace setuav::airframe {
namespace {

using core::Error;
using core::Profile;
using core::Result;
using std::numbers::pi;

double Dot(Planar a, Planar b) { return a.y * b.y + a.z * b.z; }
double Cross(Planar a, Planar b) { return a.y * b.z - a.z * b.y; }
double Length(Planar a) { return std::hypot(a.y, a.z); }

OutlinePoint On(const Flat& flat, double s, double) {
  const Planar along = flat.end - flat.start;
  return {s == 1.0 ? flat.end : flat.start + s * along, along};
}

OutlinePoint On(const Arc& arc, double s, double) {
  const double angle = arc.from + s * arc.sweep;
  const Planar out{std::cos(angle), std::sin(angle)};
  const Planar place = s == 0.0 ? arc.start : s == 1.0 ? arc.end : arc.centre + arc.radius * out;
  return {place, arc.radius * arc.sweep * Planar{-out.z, out.y}};
}

OutlinePoint On(const Oval& oval, double s, double ball) {
  double part = oval.from + s * oval.turn;
  int quarter = oval.quarter;
  if (part > 1.0) {
    part -= 1.0;
    quarter = (quarter + 1) % 4;
  }
  auto [way, along] = InQuarter(quarter, part);
  along = oval.turn * along;
  if (!oval.seen) {
    way = {oval.a * way.y, oval.b * way.z};
    along = {oval.a * along.y, oval.b * along.z};
  }
  const bool above = quarter == 1 || quarter == 2, beside = quarter < 2;
  const double n = above ? oval.top : oval.bottom;
  const double y = std::abs(way.y) / oval.a, z = std::abs(way.z) / oval.b;
  const double half_y = std::copysign(oval.a, way.y), half_z = std::copysign(oval.b, way.z);
  if (n < 1.0) {
    // It caves in between sharp corners on its axes, and runs along those there. Turning evenly it
    // would leave the corners with a speed that has no end, so its places are those that face the
    // straight line between them: `|y / a|^n` is the share that this has of the y axis.
    const double both = y + z;
    const double turns =
        ((beside ? along.y : -along.y) / oval.a * z - (above ? along.z : -along.z) / oval.b * y) /
        (n * both * both);
    // Where a side is a ball's radius from an axis, the ball fits no nearer to the corner there.
    const auto held = [&](double share, double half) {
      return std::pow(std::max(share, std::min(std::pow(ball / half, n), 0.5)), 1.0 / n - 1.0);
    };
    return {{half_y * std::pow(y / both, 1.0 / n), half_z * std::pow(z / both, 1.0 / n)},
            {half_y * held(y / both, oval.a) * turns, -half_z * held(z / both, oval.b) * turns}};
  }
  // It reaches as far in a direction as makes its equation true there.
  const double most = std::max(y, z);
  const double size = most * std::pow(std::pow(y / most, n) + std::pow(z / most, n), 1.0 / n);
  const double grows = std::pow(y / size, n - 1.0) * (beside ? along.y : -along.y) / oval.a +
                       std::pow(z / size, n - 1.0) * (above ? along.z : -along.z) / oval.b;
  const Planar place{half_y * (y / size), half_z * (z / size)};
  return {place, (1.0 / size) * along - (grows / size) * place};
}

struct Corner {
  Planar at;
  double radius;
};

// An outline has as many corners as its names say: of a polygon `y0`, `z0`, `radius0` and on.
std::vector<Corner> CornersOf(const Profile& profile) {
  const auto size = [&](const char* name) { return SizeOf(profile, name); };
  const double radius = size("corner_radius");
  const double half = 0.5 * size("height");
  const auto pointed = [&](double side) {
    const double base = 0.5 * size("base_width");
    return std::vector<Corner>{{{base, -side * half}, radius},
                               {{0.0, side * half}, radius},
                               {{-base, -side * half}, radius}};
  };
  const auto standing = [&](double top, double bottom) {
    return std::vector<Corner>{{{bottom, -half}, radius},
                               {{top, half}, radius},
                               {{-top, half}, radius},
                               {{-bottom, -half}, radius}};
  };
  if (profile.shape == "rectangle") return standing(0.5 * size("width"), 0.5 * size("width"));
  if (profile.shape == "trapezoid") {
    return standing(0.5 * size("top_width"), 0.5 * size("bottom_width"));
  }
  if (profile.shape == "triangle") return pointed(1.0);
  if (profile.shape == "triangle_down") return pointed(-1.0);
  std::vector<Corner> corners;
  for (std::size_t i = 0; 3 * i + 2 < profile.sizes.size(); ++i) {
    const std::string number = std::to_string(i);
    corners.push_back({{SizeOf(profile, "y" + number), SizeOf(profile, "z" + number)},
                       SizeOf(profile, "radius" + number)});
  }
  return corners;
}

// A rounded corner takes no more than this of the flats beside it, so a strip of them is left.
constexpr double kMostOfFlat = 0.49;

// The flats and rounded corners between `corners`.
Result<Outline> Around(std::vector<Corner> corners) {
  const std::size_t count = corners.size();
  if (count < 3) return Error{"A polygon has three corners at least"};
  double area = 0.0, size = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    area += Cross(corners[i].at, corners[(i + 1) % count].at);
    size = std::max(size, Length(corners[i].at));
  }
  if (area < 0.0) std::reverse(corners.begin(), corners.end());

  struct Turn {
    Planar before, after;
    std::optional<Arc> arc;
  };
  std::vector<Turn> turns;
  for (std::size_t i = 0; i < count; ++i) {
    const Planar at = corners[i].at;
    const Planar back = corners[(i + count - 1) % count].at - at;
    const Planar on = corners[(i + 1) % count].at - at;
    if (Length(back) == 0.0 || Length(on) == 0.0) {
      return Error{"An outline has two corners at one place"};
    }
    const Planar in = (1.0 / Length(back)) * back, out = (1.0 / Length(on)) * on;
    const double half = 0.5 * std::atan2(std::abs(Cross(in, out)), Dot(in, out));
    const double taken = std::min(
        {corners[i].radius / std::tan(half), kMostOfFlat * Length(back), kMostOfFlat * Length(on)});
    // No arc where its ends are one place: by five operations each, a sum of two terms of `size`.
    if (!(taken > core::Rounding(10) * size)) {
      turns.push_back({at, at, std::nullopt});
      continue;
    }
    const double radius = taken * std::tan(half);
    const Planar before = at + taken * in, after = at + taken * out;
    // Its middle is a radius beside the end of the flat, on the side that the outline turns to.
    const double side = Cross(out, in) < 0.0 ? -1.0 : 1.0;
    const Planar centre = before + side * radius * Planar{in.z, -in.y};
    const Planar first = before - centre;
    const double sweep = side * (pi - 2.0 * half);
    turns.push_back(
        {before, after, Arc{before, after, centre, radius, std::atan2(first.z, first.y), sweep}});
  }
  Outline outline;
  Planar least = turns[0].after, most = least;
  for (std::size_t i = 0; i < count; ++i) {
    const Turn& turn = turns[i];
    if (turn.arc) {
      outline.edges.push_back({*turn.arc});
      outline.corners.push_back(false);
      // An arc reaches beyond its ends where it passes an axis.
      for (int axis = -4; axis <= 4; ++axis) {
        const double s = (0.5 * pi * axis - turn.arc->from) / turn.arc->sweep;
        if (!(s > 0.0 && s < 1.0)) continue;
        const Planar place = On(*turn.arc, s, 0.0).place;
        least = {std::min(least.y, place.y), std::min(least.z, place.z)};
        most = {std::max(most.y, place.y), std::max(most.z, place.z)};
      }
    }
    for (Planar place : {turn.before, turn.after}) {
      least = {std::min(least.y, place.y), std::min(least.z, place.z)};
      most = {std::max(most.y, place.y), std::max(most.z, place.z)};
    }
    outline.edges.push_back({Flat{turn.after, turns[(i + 1) % count].before}});
    outline.corners.push_back(!turn.arc);
  }
  outline.width = most.y - least.y;
  outline.height = most.z - least.z;

  // The first edge is the one that the ray from the middle of the area to +y leaves through.
  Planar middle;
  for (std::size_t i = 0; i < count; ++i) {
    const Planar a = corners[i].at, b = corners[(i + 1) % count].at;
    middle = middle + Cross(a, b) / (3.0 * std::abs(area)) * (a + b);
  }
  std::size_t first = 0;
  double farthest = -INFINITY;
  for (std::size_t i = 0; i < outline.edges.size(); ++i) {
    const Planar a = outline.edges[i].At(0.0).place, b = outline.edges[i].At(1.0).place;
    if ((a.z > middle.z) == (b.z > middle.z)) continue;
    const double y = a.y + (b.y - a.y) * (middle.z - a.z) / (b.z - a.z);
    if (y > farthest) {
      farthest = y;
      first = i;
    }
  }
  std::rotate(outline.edges.begin(), outline.edges.begin() + first, outline.edges.end());
  std::rotate(outline.corners.begin(), outline.corners.begin() + first, outline.corners.end());
  return outline;
}

struct OvalSizes {
  double a, b, top, bottom;
};

std::optional<OvalSizes> OvalOf(const Profile& profile) {
  const auto size = [&](const char* name) { return SizeOf(profile, name); };
  if (profile.shape == "circle") {
    return OvalSizes{0.5 * size("diameter"), 0.5 * size("diameter"), 2.0, 2.0};
  }
  if (profile.shape == "ellipse") {
    return OvalSizes{0.5 * size("width"), 0.5 * size("height"), 2.0, 2.0};
  }
  if (profile.shape == "super_ellipse") {
    return OvalSizes{0.5 * size("width"), 0.5 * size("height"), size("top_n"), size("bottom_n")};
  }
  return std::nullopt;
}

// The quarters of an oval from the bottom, for `whole` ones; else its eighths from the one on its
// +y side, cut where an ellipse is at the odd multiples of a sixteenth of its turn, and at its
// corners.
Outline Round(const OvalSizes& oval, bool whole) {
  Outline outline;
  outline.width = 2.0 * oval.a;
  outline.height = 2.0 * oval.b;
  // Whether it has a corner where a quarter starts.
  const auto sharp = [&](int quarter) {
    const double n = quarter == 0   ? oval.bottom
                     : quarter == 2 ? oval.top
                                    : std::min(oval.top, oval.bottom);
    return n <= 1.0;
  };
  if (whole) {
    for (int quarter = 0; quarter < 4; ++quarter) {
      outline.edges.push_back(
          {Oval{oval.a, oval.b, oval.top, oval.bottom, quarter, 0.0, 1.0, true}});
      outline.corners.push_back(sharp(quarter));
    }
    return outline;
  }
  // How far into a right angle, from the y axis, the first cut above it is seen: rounded so that
  // what is added to it here is exact, and an eighth starts where the one before it ends.
  const auto cut = [](double n) {
    return 1.0 + std::atan(std::pow(std::tan(pi / 8.0), 2.0 / std::max(n, 1.0))) / (0.5 * pi) - 1.0;
  };
  const double top = cut(oval.top), bottom = cut(oval.bottom);
  // From the bottom: the parts of the quarters that eighths end at.
  const double ends[4][2] = {
      {bottom, 1.0 - bottom}, {top, 1.0 - top}, {top, 1.0 - top}, {bottom, 1.0 - bottom}};
  for (int eighth = 0; eighth < 8; ++eighth) {
    const int quarter = (eighth + 1) / 2 % 4;  // That it starts in.
    const bool across = eighth % 2 == 0;
    const double from = ends[quarter][across ? 1 : 0];
    const double to = across ? 1.0 + ends[(quarter + 1) % 4][0] : ends[quarter][1];
    const auto piece = [&](int in, double start, double end) {
      outline.edges.push_back(
          {Oval{oval.a, oval.b, oval.top, oval.bottom, in, start, end - start, false}});
    };
    outline.corners.push_back(false);
    if (across && sharp((quarter + 1) % 4)) {
      piece(quarter, from, 1.0);
      piece((quarter + 1) % 4, 0.0, to - 1.0);
      outline.corners.push_back(true);
    } else {
      piece(quarter, from, to);
    }
  }
  return outline;
}

Result<Outline> Drawn(const Profile& profile, bool whole) {
  constexpr std::array kShapes{"point",         "circle",        "ellipse",
                               "super_ellipse", "rectangle",     "trapezoid",
                               "triangle",      "triangle_down", "polygon"};
  if (std::find(kShapes.begin(), kShapes.end(), profile.shape) == kShapes.end()) {
    return Error{"There is no outline called " + profile.shape};
  }
  double most = 0.0;
  for (const auto& [name, size] : profile.sizes) {
    if (!std::isfinite(size)) return Error{"The " + name + " of a section is no number"};
    if (name != "top_n" && name != "bottom_n") most = std::max(most, std::abs(size));
  }
  if (most == 0.0) return Outline{};  // One of no size is a point.
  if (const auto oval = OvalOf(profile)) {
    if (oval->a > 0.0 && oval->b > 0.0 && oval->top > 0.0 && oval->bottom > 0.0) {
      return Round(*oval, whole);
    }
    return Error{"A section encloses nothing"};
  }
  auto outline = Around(CornersOf(profile));
  if (outline && !(outline->width > 0.0 && outline->height > 0.0)) {
    return Error{"A section encloses nothing"};
  }
  return outline;
}

// The way once around an outline, by the angle it is seen at from its middle.
class Walk {
 public:
  explicit Walk(const Outline& outline) : edges_(outline.edges) {
    double length = 0.0;
    for (const Edge& edge : edges_) {
      if (const auto* flat = std::get_if<Flat>(&edge.shape)) {
        const double own = Length(flat->end - flat->start);
        middle_ = middle_ + 0.5 * own * (flat->start + flat->end);
        length += own;
      } else if (const auto* arc = std::get_if<Arc>(&edge.shape)) {
        const double own = arc->radius * std::abs(arc->sweep);
        const Planar chord = arc->end - arc->start;
        middle_ = middle_ + own * arc->centre +
                  std::copysign(arc->radius, arc->sweep) * Planar{chord.z, -chord.y};
        length += own;
      }
    }
    if (length > 0.0) middle_ = (1.0 / length) * middle_;  // That of an oval is 0.
    for (std::size_t i = 0; i < edges_.size(); ++i) {
      const Planar a = edges_[i].At(0.0).place - middle_, b = edges_[i].At(1.0).place - middle_;
      if (i == 0) starts.push_back(std::atan2(a.z, a.y));
      // An edge that turns back is seen at one angle.
      spans.push_back(std::max(std::atan2(Cross(a, b), Dot(a, b)), 0.0));
      starts.push_back(starts.back() + spans.back());
    }
    starts.pop_back();
  }

  // How far along `edge` it is seen at `angle`: 0 before it, 1 past it.
  double Along(std::size_t edge, double angle) const {
    const double off = std::remainder(angle - starts[edge] - 0.5 * spans[edge], 2.0 * pi);
    const double sought = off + 0.5 * spans[edge];
    if (sought <= 0.0) return 0.0;
    if (sought >= spans[edge]) return 1.0;
    const Planar from = edges_[edge].At(0.0).place - middle_;
    double low = 0.0, high = 1.0;
    while (true) {
      const double half = 0.5 * (low + high);
      if (!(low < half && half < high)) return half;
      const Planar there = edges_[edge].At(half).place - middle_;
      (std::atan2(Cross(from, there), Dot(from, there)) < sought ? low : high) = half;
    }
  }

  std::vector<double> starts, spans;

 private:
  const std::vector<Edge>& edges_;
  Planar middle_;
};

// What ends of edges are taken to face each other, of outlines that have not as many: those that
// are seen within a tenth of the edges beside them or a degree. No piece is left shorter than a
// hundredth of its edge, or than leaves room for the others there.
constexpr double kNearPart = 0.1, kNearAngle = pi / 180.0, kShortest = 0.01, kRoom = 0.5;

// Where each of `walks` is cut, at as many places as the others and facing theirs: the edge, and
// how far along it.
struct Place {
  std::size_t edge;
  double along;
};

std::vector<std::vector<Place>> FacingPlaces(const std::vector<Walk>& walks) {
  const double turn = 2.0 * pi;
  struct End {
    double angle;
    std::size_t walk, edge;
    double near;
  };
  std::vector<End> ends;
  for (std::size_t w = 0; w < walks.size(); ++w) {
    const std::size_t count = walks[w].starts.size();
    for (std::size_t e = 0; e < count; ++e) {
      const double angle = walks[w].starts[e] - turn * std::floor(walks[w].starts[e] / turn);
      const double least = std::min(walks[w].spans[(e + count - 1) % count], walks[w].spans[e]);
      ends.push_back({angle, w, e, std::max(kNearPart * least, kNearAngle)});
    }
  }
  std::stable_sort(ends.begin(), ends.end(),
                   [](const End& a, const End& b) { return a.angle < b.angle; });
  // From after the widest gap, so no ends that face each other are taken apart.
  std::size_t first = 0;
  double widest = -1.0;
  for (std::size_t i = 0; i < ends.size(); ++i) {
    const double before = i > 0 ? ends[i - 1].angle : ends.back().angle - turn;
    if (ends[i].angle - before > widest) {
      widest = ends[i].angle - before;
      first = i;
    }
  }
  std::rotate(ends.begin(), ends.begin() + first, ends.end());

  struct Cut {
    double angle, near;
    std::vector<std::optional<std::size_t>> own;  // The edge of each walk that starts there.
  };
  std::vector<Cut> cuts;
  for (const End& end : ends) {
    const double angle = end.angle < ends.front().angle ? end.angle + turn : end.angle;
    if (cuts.empty() || cuts.back().own[end.walk] ||
        angle - cuts.back().angle > std::min(cuts.back().near, end.near)) {
      cuts.push_back({angle, end.near, {}});
      cuts.back().own.resize(walks.size());
    }
    cuts.back().own[end.walk] = end.edge;
  }

  std::vector<std::vector<Place>> places(walks.size());
  const std::size_t count = cuts.size();
  for (std::size_t w = 0; w < walks.size(); ++w) {
    places[w].resize(count);
    std::size_t start = 0;
    while (!cuts[start].own[w]) ++start;
    for (std::size_t from = start; from < start + count;) {
      const std::size_t edge = *cuts[from % count].own[w];
      std::size_t to = from + 1;
      while (to < start + count && !cuts[to % count].own[w]) ++to;
      // The others' ends along this edge, apart from its own and from each other.
      const std::size_t between = to - from - 1;
      const double apart = std::min(kShortest, kRoom / static_cast<double>(between + 1));
      std::vector<double> along(between + 2, 0.0);
      along.back() = 1.0;
      for (std::size_t i = 1; i <= between; ++i) {
        along[i] =
            std::max(walks[w].Along(edge, cuts[(from + i) % count].angle), along[i - 1] + apart);
      }
      for (std::size_t i = between; i > 0; --i) along[i] = std::min(along[i], along[i + 1] - apart);
      for (std::size_t i = 0; i <= between; ++i) places[w][(from + i) % count] = {edge, along[i]};
      from = to;
    }
  }
  return places;
}

// `outline` in as many pieces as `places`, each from one of them to the next.
Outline CutAt(const Outline& outline, const std::vector<Place>& places) {
  Outline cut;
  cut.width = outline.width;
  cut.height = outline.height;
  for (std::size_t i = 0; i < places.size(); ++i) {
    const Place& next = places[(i + 1) % places.size()];
    const bool whole = next.edge != places[i].edge || next.along <= places[i].along;
    cut.edges.push_back(
        outline.edges[places[i].edge].Part(places[i].along, whole ? 1.0 : next.along));
    cut.corners.push_back(places[i].along == 0.0 && outline.corners[places[i].edge]);
  }
  return cut;
}

// The radius that an oval's quarter bends with, `part` of a right angle from the y axis as seen
// where it is as wide as high (from its equation, differentiated twice).
double BendAt(const Oval& oval, double n, double part) {
  const double y = std::sin(0.5 * pi * (1.0 - part)), z = std::sin(0.5 * pi * part);
  const double size = std::pow(std::pow(y, n) + std::pow(z, n), 1.0 / n);
  const auto slope = [&](double at, double half) { return std::pow(at / size, n - 1.0) / half; };
  const auto bend = [&](double at, double half) {
    return (n - 1.0) * std::pow(at / size, n - 2.0) / (half * half);
  };
  const double fy = slope(y, oval.a), fz = slope(z, oval.b);
  const double steep = std::hypot(fy, fz);
  return steep * steep * steep / (bend(y, oval.a) * fz * fz + bend(z, oval.b) * fy * fy);
}

// The least of `value` between two places, of which it has one at most: a search by the golden
// section.
template <class Value>
double LeastOf(const Value& value, double low, double high) {
  const double golden = std::numbers::phi - 1.0;
  double a = high - golden * (high - low), b = low + golden * (high - low);
  double at_a = value(a), at_b = value(b), least = std::min(value(low), value(high));
  while (low < a && a < b && b < high) {
    if (at_a < at_b) {
      high = b, b = a, at_b = at_a;
      a = high - golden * (high - low);
      at_a = value(a);
    } else {
      low = a, a = b, at_a = at_b;
      b = low + golden * (high - low);
      at_b = value(b);
    }
  }
  return std::min({least, at_a, at_b});
}

double LargestIn(const Oval& oval, double tolerance) {
  double least = INFINITY;
  for (const double n : {oval.top, oval.bottom}) {
    if (n <= 1.0) {
      // It does not bend outwards, so a ball fits as long as it reaches its sides from the middle.
      const Oval side{oval.a, oval.b, n, n, 1, 0.0, 1.0, false};
      least = std::min(
          least, LeastOf([&](double part) { return Length(On(side, part, 0.0).place); }, 0.0, 1.0));
      continue;
    }
    // The parts nearer than the tolerance to where it crosses an axis are not seen.
    const double low = std::min(tolerance / oval.b / (0.5 * pi), 0.5);
    const double high = std::max(1.0 - tolerance / oval.a / (0.5 * pi), 0.5);
    // Between them it has one tightest place at most.
    least = std::min(least, LeastOf([&](double part) { return BendAt(oval, n, part); }, low, high));
  }
  return least;
}

}  // namespace

Turned InQuarter(int quarter, double part) {
  const double sine = part == 1.0 ? 1.0 : std::sin(0.5 * pi * part);
  const double cosine = std::sin(0.5 * pi * (1.0 - part));
  const Planar ways[] = {{sine, -cosine}, {cosine, sine}, {-sine, cosine}, {-cosine, -sine}};
  const Planar way = ways[quarter % 4];
  return {way, 0.5 * pi * Planar{-way.z, way.y}};
}

OutlinePoint Edge::At(double s, double ball) const {
  const double at = s == 0.0 ? from : s == 1.0 ? to : from + s * (to - from);
  OutlinePoint point = std::visit([&](const auto& own) { return On(own, at, ball); }, shape);
  point.along = (to - from) * point.along;
  return point;
}

Edge Edge::Part(double start, double end) const {
  return {shape, start == 0.0 ? from : from + start * (to - from),
          end == 1.0 ? to : from + end * (to - from)};
}

Result<Outline> OutlineOf(const Profile& profile) { return Drawn(profile, true); }

Result<Facing> FacingOutlines(std::span<const Profile> profiles) {
  Facing facing;
  facing.whole = std::all_of(profiles.begin(), profiles.end(), [](const Profile& profile) {
    return profile.shape == "point" || OvalOf(profile);
  });
  std::vector<std::size_t> with_edges;
  for (const Profile& profile : profiles) {
    auto outline = Drawn(profile, facing.whole);
    if (!outline) return outline.error();
    if (!outline->edges.empty()) with_edges.push_back(facing.outlines.size());
    facing.outlines.push_back(*std::move(outline));
  }
  if (with_edges.empty()) return Error{"No section has a size"};
  const std::size_t count = facing.outlines[with_edges[0]].edges.size();
  if (std::all_of(with_edges.begin(), with_edges.end(),
                  [&](std::size_t i) { return facing.outlines[i].edges.size() == count; })) {
    return facing;
  }
  std::vector<Walk> walks;
  for (std::size_t i : with_edges) walks.emplace_back(facing.outlines[i]);
  const auto places = FacingPlaces(walks);
  for (std::size_t w = 0; w < walks.size(); ++w) {
    Outline& outline = facing.outlines[with_edges[w]];
    outline = CutAt(outline, places[w]);
  }
  return facing;
}

std::optional<std::pair<std::size_t, std::size_t>> CornerOf(const Outline& outline, std::size_t i) {
  const std::size_t count = outline.edges.size();
  const auto same = [&](std::size_t a, std::size_t b) {
    const auto *one = std::get_if<Arc>(&outline.edges[a].shape),
               *other = std::get_if<Arc>(&outline.edges[b].shape);
    return one && other && one->from == other->from && one->centre.y == other->centre.y &&
           one->centre.z == other->centre.z;
  };
  const auto* arc = std::get_if<Arc>(&outline.edges[i].shape);
  if (!arc || !(arc->sweep > 0.0)) return std::nullopt;
  std::size_t first = i, last = i;
  while (same((first + count - 1) % count, i) && (first + count - 1) % count != last) {
    first = (first + count - 1) % count;
  }
  while (same((last + 1) % count, i) && (last + 1) % count != first) last = (last + 1) % count;
  return std::pair(first, last);
}

double LargestBall(const Outline& outline, double tolerance) {
  double least = INFINITY;
  const std::size_t count = outline.edges.size();
  // A corner takes `share` of the radius from a flat beside it, less that much of its own.
  struct Taken {
    double share = 0.0, radius = 0.0;
  };
  const auto sharp = [&](std::size_t i) {
    const Planar in = outline.edges[(i + count - 1) % count].At(1.0).along;
    const Planar out = outline.edges[i].At(0.0).along;
    return Taken{std::tan(0.5 * std::atan2(Cross(in, out), Dot(in, out))), 0.0};
  };
  const auto taken = [&](std::size_t corner, std::size_t beside) {
    if (outline.corners[corner]) return sharp(corner);
    if (!CornerOf(outline, beside)) return Taken{};
    const Arc& arc = std::get<Arc>(outline.edges[beside].shape);
    return Taken{std::tan(0.5 * arc.sweep), arc.radius};
  };
  for (std::size_t i = 0; i < count; ++i) {
    const Edge& edge = outline.edges[i];
    if (std::holds_alternative<Oval>(edge.shape)) {
      least = std::min(least, LargestIn(std::get<Oval>(edge.shape), tolerance));
    }
    const auto* flat = std::get_if<Flat>(&edge.shape);
    if (!flat) continue;
    const double length = (edge.to - edge.from) * Length(flat->end - flat->start);
    Taken a = taken(i, (i + count - 1) % count), b = taken((i + 1) % count, (i + 1) % count);
    if (a.radius > b.radius) std::swap(a, b);
    // The ball is larger than the smaller corner alone, or than both.
    const double left = length + a.share * a.radius;
    const double alone = a.share > 0.0 ? left / a.share : INFINITY;
    if (alone <= b.radius || !(a.share + b.share > 0.0)) {
      least = std::min(least, alone);
    } else {
      least = std::min(least, (left + b.share * b.radius) / (a.share + b.share));
    }
  }
  return least;
}

Profile Scaled(Profile profile, double across, double up) {
  const double corner = std::min(across, up);
  for (auto& [name, size] : profile.sizes) {
    if (name == "height" || name.starts_with('z')) {
      size *= up;
    } else if (name == "diameter" || name.find("radius") != std::string::npos) {
      size *= corner;
    } else if (name != "top_n" && name != "bottom_n") {
      size *= across;
    }
  }
  return profile;
}

double SizeOf(const Profile& profile, std::string_view name) {
  for (const auto& [own, size] : profile.sizes) {
    if (own == name) return size;
  }
  return 0.0;
}

}  // namespace setuav::airframe
