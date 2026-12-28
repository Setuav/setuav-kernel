#pragma once
// Bodies through sections: fuselages, pods and booms.
#include <optional>
#include <string>
#include <vector>

#include "setuav/core/contract.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// Where a section stands and how it is turned, about x, then y, then z, and its outline: a shape
// of docs/oml-contract.md, 8.
struct BodySection {
  core::Vec3 position, rotation;
  core::Profile profile;
};

struct BodyEnd {
  std::optional<double> dome;  // How full a dome closes it onto its point; without, it is sharp.
  double rounding = 0.0;       // The radius of a ball that rounds the edge of a flat end.
};

struct Body {
  std::vector<BodySection> sections;
  bool straight = false;  // From section to section; else it is smooth through all of them.
  BodyEnd front, rear;
};

// The outer surface of `body`, as the part `id`; its component, kind and matrix are left to the
// caller. A ball that is too large to roll around its end rounds it by as much as fits. Fails
// where the sections enclose nothing.
core::Result<core::Part> BuildBody(const Body& body, double tolerance, const std::string& id);

}  // namespace setuav::airframe
