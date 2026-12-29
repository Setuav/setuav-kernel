#pragma once
// Where straight lines meet surfaces.
#include <cstddef>
#include <vector>

#include "setuav/core/result.h"
#include "setuav/core/surface.h"

namespace setuav::core {

// A place where a line meets one of the surfaces.
struct Hit {
  double along = 0.0;  // How many times the way of the line it is from its start.
  std::size_t surface = 0;
  double u = 0.0, v = 0.0;
  SurfacePoint at;
};

struct Box {
  Vec3 low, high;
};

// Surfaces that lines are sent at.
class Targets {
 public:
  // Fails like `StepsWithin`; `tolerance` says how fine the squares are that a line is held against
  // to begin with, not how exact its places are.
  static Result<Targets> Of(std::vector<Surface> surfaces, double tolerance);

  const std::vector<Surface>& surfaces() const { return surfaces_; }
  // What all of them lie in, up to `tolerance` more.
  Box Around() const;

  // The places where the line from `from` on along `way` meets them, one after the other, each
  // within `kOnePlace` of it. The first may be as much before its start; a place
  // on an edge that two of them share comes once. One that the line only touches may be missing.
  std::vector<Hit> Meet(Vec3 from, Vec3 way) const;

 private:
  // A square of one of the surfaces, by the triangles that stand for it.
  struct Cell {
    std::size_t surface;
    double u[2], v[2];
    Vec3 corners[4];  // Along `u` first.
  };
  // Cells close to each other: the first and the last one, or two halves of them.
  struct Node {
    Box box;
    std::size_t first, last;
    std::size_t halves = 0;  // The number of the first half, if there are any.
  };

  void Divide(std::size_t node);
  bool Find(const Cell& cell, Vec3 from, Vec3 way, Hit& hit) const;

  std::vector<Surface> surfaces_;
  std::vector<Cell> cells_;
  std::vector<Node> nodes_;
};

}  // namespace setuav::core
