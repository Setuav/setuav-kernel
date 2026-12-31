#pragma once
// Bodies drawn by their outlines.
#include <string>
#include <vector>

#include "setuav/core/contract.h"
#include "setuav/core/line.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// A body between a top and a bottom line seen from the side, which are its height over its length,
// and a line seen from above, which is half its width. `waist` says how high it is that wide, in %
// of the way from the bottom to the top line. Two more say in % how round its upper and its lower
// corners are: 0 is a box, 100 an ellipse, 171 a diamond, and past that the sides cave in. All six
// start and end at the same places. The body closes to a point where its lines meet at an end;
// square ones, as a smooth end makes them, close it round.
struct LinesBody {
  core::Line top, bottom, side, waist, top_roundness, bottom_roundness;
};

// Round numbers. A super-ellipse with an exponent of a little more than one half: down to that the
// ball that rounds a flat end stays within a section, as measured. And next to the top or the
// bottom line one half of a body has no height left.
constexpr double kMostRound = 250.0;
constexpr double kLowestWaist = 5.0, kHighestWaist = 95.0;

// A line of roundness through `points`, held from 0 to `kMostRound`: an arm that would lead out of
// that is made flatter, and the one on the other side with it. So is one between two points that
// are no diamonds yet: sides cave in only beside a section that does.
core::Result<core::Line> RoundnessLine(std::vector<core::LinePoint> points);

// The same for a line that says how high a body is the widest.
core::Result<core::Line> WaistLine(std::vector<core::LinePoint> points);

// The exponent of the super-ellipse whose corner lies `roundness` % of the way that the corner of
// an ellipse does from that of the box around it to the middle; infinite for a box.
double ExponentOf(double roundness);

// The outer surface of `body`, as the part `id`; its component, kind and matrix are left to the
// caller. Fails where the lines enclose nothing, or their roundness is out of its range.
core::Result<core::Part> BuildLinesBody(const LinesBody& body, double tolerance,
                                        const std::string& id);

}  // namespace setuav::airframe
