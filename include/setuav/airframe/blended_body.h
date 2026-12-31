#pragma once
// Bodies that the middle of a wing widens into.
#include <span>
#include <string>
#include <vector>

#include "setuav/core/contract.h"
#include "setuav/core/line.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// A section of a lifting surface, and which way its places go on from there as `v` grows: curves of
// one basis, which run around it as the patches of the surface do. At the trailing edge both sides
// go on alike, so that what follows them stays as far open there: where that opens along the
// surface, they would cross on the way back.
struct WingEdge {
  core::Curve section, way;
};

// That of the part `wing` at `v`; where two of its patches meet, as the second one starts.
core::Result<WingEdge> EdgeOf(const core::Part& wing, double v);

// One surface from the wing on one side to that on the other. In the middle it lies between a top
// and a bottom line, heights over the length as seen from the side. Its front and its rear edge are
// drawn from above, on the side of +y: how far along the length they are over how far out, from 0
// to where the wing begins. It leaves the middle straight outwards and goes on into the wing.
struct BlendedBody {
  core::Line top, bottom, front, rear;
  // How far out its top and its bottom stay as they are in the middle, from 0 to 100 %.
  double top_fullness = 50.0, bottom_fullness = 50.0;
  // Of the wing on the side of +y, in the axes of the body, its upper side where `u` is above 0.
  WingEdge wing;
};

// The outer surface of `body`, as the part `id`; its component, kind and matrix are left to the
// caller. `u` runs around it as around the wing and `v` from the one wing to the other, as far as y
// does but where an edge stands square to it. A round tail has its places around it closer together
// there, so its edge on the wing is the wing's within `tolerance` and else to the last digit. Fails
// where the lines enclose nothing.
core::Result<core::Part> BuildBlendedBody(const BlendedBody& body, double tolerance,
                                          const std::string& id);

// Where the surface of `body` has each of `u` so far `out` on the side of +y: the places that
// `BuildBlendedBody` fits, along `u` first. At the leading edge 0 is of its upper side and -0 of
// its lower one, which differ where its nose is cut. Fails as that does.
core::Result<std::vector<core::Vec3>> PlacesOn(const BlendedBody& body, std::span<const double> u,
                                               std::span<const double> out);

// Where around `body` its middle has each of `lengths`: the `u` of its upper side, and that of the
// lower one below 0. Fails where it does not reach.
core::Result<std::vector<double>> AroundTo(const BlendedBody& body,
                                           std::span<const double> lengths);

// Where on the way out, from 0 in the middle to 1 at the wing, a side of `fullness` % has left half
// of the middle behind.
double HalfWay(double fullness);

}  // namespace setuav::airframe
