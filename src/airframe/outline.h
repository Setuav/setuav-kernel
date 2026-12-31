#pragma once
// The outlines of a body's sections, and which place of one faces which of the next.
#include <optional>
#include <span>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "setuav/core/contract.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

struct Planar {
  double y = 0.0, z = 0.0;
};

inline Planar operator+(Planar a, Planar b) { return {a.y + b.y, a.z + b.z}; }
inline Planar operator-(Planar a, Planar b) { return {a.y - b.y, a.z - b.z}; }
inline Planar operator*(double s, Planar a) { return {s * a.y, s * a.z}; }

// The direction `part` of a right angle into a quarter of a turn, exact at both of its ends: from
// the bottom to the +y side, on to the top, and so round.
struct Turned {
  Planar way, along;  // The latter for a turn of one right angle.
};
Turned InQuarter(int quarter, double part);

// A place on an outline, and how it moves along.
struct OutlinePoint {
  Planar place, along;
};

struct Flat {
  Planar start, end;
};

struct Arc {
  Planar start, end, centre;
  double radius, from, sweep;
};

// A part of `|y / a|^n + |z / b|^n = 1`, with an exponent of its own above and below.
struct Oval {
  double a, b, top, bottom;
  int quarter;        // From the bottom to its +y side, on to the top, and so round.
  double from, turn;  // In the quarter and beyond it, as a part of a right angle.
  // Whether it moves on evenly in the angle it is seen at, or in that where it is as wide as high.
  bool seen;
};

// An edge of an outline or a part of one, from 0 to 1. Its ends are the same to the last digit in
// whatever part they are.
struct Edge {
  std::variant<Flat, Arc, Oval> shape;
  double from = 0.0, to = 1.0;

  // Between two sides that cave in towards a sharp corner no `ball` of that radius goes all the
  // way: from where it stops on, `along` stays as it is there. Without a ball it is the exact one.
  OutlinePoint At(double s, double ball = 0.0) const;
  Edge Part(double start, double end) const;
};

struct Outline {
  std::vector<Edge> edges;    // Counter-clockwise as seen from behind; none for a point.
  std::vector<bool> corners;  // Whether it has a corner where each of them starts.
  double width = 0.0, height = 0.0;
};

// The outline of a section on its own. Fails if it encloses nothing.
core::Result<Outline> OutlineOf(const core::Profile& profile);

// The outlines of sections, each edge of one facing the same one of the others. Ovals among
// themselves are `whole`: they face each other where they are seen at the same angle from their
// middle, in quarters from the bottom that go on into each other. Outlines with flats do so edge by
// edge if they have as many; otherwise each is cut wherever one of them has the end of an edge.
struct Facing {
  std::vector<Outline> outlines;
  bool whole = false;
};
core::Result<Facing> FacingOutlines(std::span<const core::Profile> profiles);

// How large a ball may be to round the end of a body along `outline` until one of its flats runs
// out, or it rolls into itself on an oval. Nothing tighter than `tolerance` is seen of these.
double LargestBall(const Outline& outline, double tolerance);

// The first and the last of the edges that make the round corner which edge `i` belongs to, from
// the first on. None if it is no part of one.
std::optional<std::pair<std::size_t, std::size_t>> CornerOf(const Outline& outline, std::size_t i);

// `profile` made larger by `across` and `up`, its corners by the smaller of them.
core::Profile Scaled(core::Profile profile, double across, double up);

// The size of `profile` called `name`; 0 if it has none.
double SizeOf(const core::Profile& profile, std::string_view name);

}  // namespace setuav::airframe
