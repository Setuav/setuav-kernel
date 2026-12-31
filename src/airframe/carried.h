#pragma once
// Surfaces that one section leaves as it is carried along: a sum of functions around it, each
// times one along the way.
#include <string>
#include <vector>

#include "setuav/core/contract.h"

namespace setuav::airframe {

// The heights of airfoils around a section, by the control points of `basis`: that runs by the root
// of the place on the chord, from one side to the other.
struct Around {
  core::Basis basis;
  std::vector<std::vector<double>> heights;
};

// Where the last knots of `Around` are, so that the edge from side to side has some of its own.
core::Basis AcrossTheEdge();

// Patches behind the ones before: rows of control points along the way, in each the leading edge,
// the trailing edge, and for each airfoil how far a height as long as the chord goes; the last ones
// may be missing.
struct CarriedBand {
  core::Basis along;
  std::vector<std::vector<core::Vec3>> rows;
  bool sharp;  // Whether it starts with a corner.
  std::size_t first_patch;
};

// The control points of a wing's section that patches start or end with, if they go on from one.
struct FromWing {
  std::vector<core::Vec3> first{}, last{};
};

// The part `id` of `bands`: a skin around the section, and a trailing edge where that is open.
core::Part Assemble(std::vector<CarriedBand>& bands, const Around& around, const std::string& id,
                    FromWing own = {});

// The share of the chord that each control point of `basis` stands for: that of the square.
std::vector<double> SquareOf(const core::Basis& basis);

}  // namespace setuav::airframe
