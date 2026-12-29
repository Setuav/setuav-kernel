#pragma once
// The outer surface of an airframe as programs hand it to each other: docs/oml-contract.md.
#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "setuav/core/curve.h"
#include "setuav/core/result.h"
#include "setuav/core/surface.h"

namespace setuav::core {

constexpr int kContract = 2;
// mm; within this OpenCASCADE takes two places for one: docs/oml-contract.md, 7.
constexpr double kOnePlace = 1e-7;

using Matrix = std::array<double, 16>;  // 4 x 4, row by row.

struct Patch {
  std::string id;
  Surface surface;
};

// Two edges of a part that are one.
struct SharedEdge {
  std::array<std::string, 2> between;
  bool sharp = false;
};

enum class End { kFlat, kPoint, kJoined, kOpen };

struct Profile {
  std::string shape;
  std::vector<std::pair<std::string, double>> sizes;
};

struct Station {
  std::string patch;
  double v = 0.0;
  std::optional<Vec3> position, rotation, leading_edge;
  std::optional<double> chord, twist;
  std::optional<Profile> profile;
};

struct Control {
  std::string component;
  std::array<double, 2> span;
  std::array<Vec3, 2> hinge;
};

struct Skeleton {
  std::vector<Station> stations;
  std::vector<std::pair<std::string, Curve>> lines;
  std::vector<Control> controls;
};

struct Part {
  std::string id, component, kind;
  Matrix matrix;
  std::vector<Patch> patches;
  std::vector<SharedEdge> edges;
  std::array<End, 2> ends;  // At the start and at the end of `v`.
  Skeleton skeleton;
};

struct MirroredPart {
  std::string id, component, mirror_of;
  Matrix matrix;
};

struct SharesEdge {
  std::string a, b;
};

struct Trace {
  std::string patch;
  Curve curve;  // Its x is the patch's `u`, its y the `v`.
};

struct LandsOn {
  std::string part, host;
  std::vector<Trace> trace;  // Empty where it is not worked out.
  double within = 0.0;
};

struct Enters {
  std::string part, host;
};

using Joint = std::variant<SharesEdge, LandsOn, Enters>;

struct Document {
  std::string kernel;  // The version of the kernel that made it.
  double tolerance = 0.0;
  std::vector<Part> parts;
  std::vector<MirroredPart> mirrored;
  std::vector<Joint> joints;
};

// `part` by another name, with which those of its patches begin then.
Part Renamed(Part part, const std::string& id);

// What of `document` breaks the contract, the first of it.
std::optional<Error> Check(const Document& document);

// The file of `document`. Fails if it breaks the contract.
Result<std::vector<std::byte>> Write(const Document& document);

// The document of a file. Fails if that breaks the contract, whatever it holds.
Result<Document> Read(std::span<const std::byte> file);

}  // namespace setuav::core
