#pragma once
// How a body ends: a dome over the rim of its skin, or a ball that rounds the edge of a flat end.
#include <optional>
#include <vector>

#include "setuav/core/vec.h"
#include "skin.h"

namespace setuav::airframe {

// How fast the skin opens at its rim away from the tip of a dome, against a cone from there: 1
// along the cone, 0 where it runs straight back. The dome meets it without a sharp line.
double OpeningAt(const Rib::Place& rim, core::Vec3 tip);

// Whether a dome can open as fast as that.
bool Opens(double opening);

// The control points of a dome's cubic from its tip to a place on the rim, the last one left out:
// flat at the tip, and opening as fast as the skin at the rim.
std::vector<core::Vec3> DomeTo(core::Vec3 rim, core::Vec3 tip, double opening);

// The arcs that round an edge at one place around it, as cubics from the flat end to the skin.
struct Arcs {
  double v = 0.0;  // Where along the skin the ball touches it.
  std::vector<core::Vec3> points;
  core::Vec3 out;  // The way out of the outline of the end.
};

// A ball that rolls around the edge of a flat end and touches both the end and the skin.
struct Ball {
  double radius = 0.0;
  core::Vec3 at, inwards;  // A place on the end, and the way from there into the body.
  double from = 0.0;       // Where along the skin the end is: 0 or 1.

  // Where along the skin it touches it, sought between one of `stops` and the next. None if it
  // does so nowhere.
  std::optional<double> Touch(const Rib& rib, const std::vector<double>& stops) const;
  // How far it rolls from the end to the skin.
  double AngleAt(const Rib& rib, double v) const;
  Arcs ArcsTo(const Rib& rib, double v, int count) const;

 private:
  // How much deeper than on the end the ball lies that touches the skin at `v`.
  double Deep(const Rib& rib, double v) const;
};

// `arcs` of a corner that is tighter than the ball, or of a flat where such a one starts. Towards
// the flat end the corner grows ever tighter, until it is sharp at `tip`.
Arcs Tightened(Arcs arcs, core::Vec3 tip);

// How many cubics stand for a ball's `angle` within `tolerance`.
int ArcsWithin(double tolerance, double radius, double angle);

// Where the roundings of two strips meet: halfway between them, and at a `corner` where the one
// goes on as far out as the other.
Arcs Meeting(const Arcs& a, const Arcs& b, bool corner);

}  // namespace setuav::airframe
