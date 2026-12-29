#pragma once
// Lifting surfaces, and what goes on from their tips and roots.
#include <optional>
#include <span>
#include <string>
#include <vector>

#include "setuav/airframe/airfoil.h"
#include "setuav/core/contract.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// A section: its leading edge before it is turned about x, then y, then z, and its size.
struct WingSection {
  core::Vec3 position, rotation;
  double chord;
  Airfoil airfoil;
  // Whether the surface passes it in a curve; else it has a corner there, rounded from so far
  // before along the span to as far behind.
  bool smooth = false;
  double rounding = 0.0;
};

struct Wing {
  std::vector<WingSection> sections;  // One behind the other along y, to either side.
  double pivot = 0.0;                 // What part of its chord a section turns about.
  std::optional<double> begins;       // The y from where on it is there, if not from the first.
};

// The outer surface of `wing`, as the part `id`; its component, kind and matrix are left to the
// caller. `u` is the root of the share of the chord that a place lies behind the leading edge,
// below 0 on one side, and `v` how far y goes along the span. Between two sections with corners it
// is straight. Fails where its edges cross.
core::Result<core::Part> BuildWing(const Wing& wing, double tolerance, const std::string& id);

// How a section is carried on: where its leading and its trailing edge go, and which way and how
// far from its chord a height as long as this goes. They have one basis.
// Along guides of degree 3 the airfoil goes on changing at first as it does along the wing, and has
// its heights back where they end, so that it leaves the wing without a corner of its own.
struct Guides {
  core::Curve leading, trailing, height;
};

// A tip that carries the last section of `wing` along `guides`, which start at it.
core::Result<core::Part> BuildCarriedTip(const core::Part& wing, const Guides& guides,
                                         const std::string& id);

// A root that the first section of `wing` is carried along: each of `guides` goes on where the one
// before it ends, with a corner, and the last of them ends at the wing.
core::Result<core::Part> BuildCarriedRoot(const core::Part& wing, std::span<const Guides> guides,
                                          const std::string& id);

// How far out over the end of a wing its edge goes where its section is thickest, if that is at the
// leading edge and at the trailing edge: elsewhere as much less as the section is thinner there.
struct Cap {
  core::Vec3 leading, trailing;
  bool round;  // Over it in half an ellipse; else straight to an edge in the middle.
};

// A tip that closes the end of `wing` from its upper to its lower side. Its `u` runs along the
// chord as there, its `v` over the edge.
core::Result<core::Part> BuildCap(const core::Part& wing, const Cap& cap, double tolerance,
                                  const std::string& id);

}  // namespace setuav::airframe
