#pragma once
// Bodies drawn by their outlines.
#include <string>
#include <vector>

#include "setuav/core/contract.h"
#include "setuav/core/line.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// A body between a top and a bottom line seen from the side, which are its height over its length,
// and a line seen from above, which is half its width. Two more say in % how round its upper and
// its lower corners are: 0 is a box, 100 an ellipse, `kMostRound` a diamond. All five start and end
// at the same places. The body closes to a point where its lines meet at an end; square ones, as a
// smooth end makes them, close it round.
struct LinesBody {
  core::Line top, bottom, side, top_roundness, bottom_roundness;
};

// A super-ellipse with an exponent of 1, past which the sides would cave in; a round number.
constexpr double kMostRound = 170.0;

// A line of roundness through `points`, held from 0 to `kMostRound`: an arm that would lead out of
// that is made flatter, and the one on the other side with it.
core::Result<core::Line> RoundnessLine(std::vector<core::LinePoint> points);

// The exponent of the super-ellipse whose corner lies `roundness` % of the way that the corner of
// an ellipse does from that of the box around it to the middle; infinite for a box.
double ExponentOf(double roundness);

// The outer surface of `body`, as the part `id`; its component, kind and matrix are left to the
// caller. Fails where the lines enclose nothing, or their roundness is out of its range.
core::Result<core::Part> BuildLinesBody(const LinesBody& body, double tolerance,
                                        const std::string& id);

}  // namespace setuav::airframe
