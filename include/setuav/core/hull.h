#pragma once
// Surfaces that lie edge to edge around something, seen as one.
#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "setuav/core/cast.h"
#include "setuav/core/contract.h"
#include "setuav/core/result.h"

namespace setuav::core {

// A place on an edge of a surface: on the one where its `u` starts, 0, or ends, 1, or on that where
// its `v` starts, 2, or ends, 3; and the other of both there.
struct Rim {
  std::size_t surface;
  int side;
  double along;
};

class Hull {
 public:
  struct Placed {
    const Part& part;
    Matrix matrix;
  };
  // What `parts` make up where their matrices place them. A flat end is closed by a plane unless
  // another part goes on there. `tolerance` is that of the parts, `fineness` as for `Targets`.
  static Result<Hull> Of(std::span<const Placed> parts, double tolerance, double fineness);

  // How far off its surfaces the triangles of its targets are at most.
  double fineness() const { return fineness_; }
  // How far two of its edges that are one may be from each other.
  double tolerance() const { return within_; }
  const Targets& targets() const { return targets_; }
  const Surface& surface(std::size_t number) const { return targets_.surfaces()[number]; }
  // Which of its parts a surface is of, or closes.
  std::size_t PartOf(std::size_t surface) const { return part_of_[surface]; }

  // The place on the edge of the surface that goes on beyond an edge; none if there is no such.
  std::optional<Rim> Beyond(const Rim& rim) const;

  // Whether a surface closes to a point along an edge of it.
  bool IsPoint(std::size_t surface, int side) const;

 private:
  // An edge that is no point, by places on it.
  struct Edge {
    std::size_t surface;
    int side;
    std::vector<double> along;
    std::vector<Vec3> places;
    Box box;
  };

  explicit Hull(Targets targets) : targets_(std::move(targets)) {}

  // Whether an edge that is beside `rim`, or beside it at `looked`, stays so away from the corner
  // next to that, until one of them ends: another one that starts there at a small angle is as
  // near at first.
  bool GoesWith(const Rim& rim, double looked, const Edge& other) const;

  static Result<std::vector<Edge>> EdgesOf(const std::vector<Surface>& surfaces, std::size_t from,
                                           double fineness);

  Targets targets_;
  std::vector<Edge> edges_;
  std::vector<std::size_t> part_of_;
  double within_ = 0.0;  // How far two edges that are one may be from each other.
  double fineness_ = 0.0;
};

// The number that is the same all along an edge of a surface, and the basis of the other one.
double AcrossAt(const Surface& surface, int side);
const Basis& AlongOf(const Surface& surface, int side);

// A place on an edge of a surface, and the derivatives along it. The normal is of length 1.
struct RimPoint {
  Vec3 place, way, bend, normal, turning;
};
RimPoint AtRim(const Surface& surface, int side, double along);

// How far along an edge it is the nearest to a place, from about `along` on.
double NearestAlong(const Surface& surface, int side, double along, Vec3 place);

// Where a surface is the nearest to a place, by `u` and `v`, from about `from` on. `counts` is how
// much a way counts along x, y and z.
std::array<double, 2> NearestOn(const Surface& surface, std::array<double, 2> from, Vec3 place,
                                Vec3 counts = {1.0, 1.0, 1.0});

// A place on a surface and the normal there, of length 1, with their derivatives. Beside the
// surface they go on straight.
struct FacePoint {
  Vec3 place, normal, place_by[2], normal_by[2];
};
FacePoint AtFace(const Surface& surface, double u, double v);

}  // namespace setuav::core
