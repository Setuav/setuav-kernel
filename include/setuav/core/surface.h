#pragma once
// A NURBS surface: `u` runs around a section, `v` along the length or the span.
#include <span>
#include <vector>

#include "setuav/core/basis.h"
#include "setuav/core/result.h"
#include "setuav/core/vec.h"

namespace setuav::core {

// A place on a surface, and the derivatives there.
struct SurfacePoint {
  Vec3 place, u, v, uu, uv, vv;
};

// How far a place and the derivatives that a surface gives may be from the exact ones.
struct Accuracy {
  double place = 0.0, u = 0.0, v = 0.0, uv = 0.0;
};

struct Grid;

class Surface {
 public:
  // `points` run along `u` first. Without `weights` it is not rational. Fails unless the points
  // fit the bases.
  static Result<Surface> Make(Basis u, Basis v, std::vector<Vec3> points,
                              std::vector<double> weights = {});

  const Basis& u() const { return u_; }
  const Basis& v() const { return v_; }
  const std::vector<Vec3>& points() const { return points_; }
  const std::vector<double>& weights() const { return weights_; }
  std::size_t Index(int i, int j) const { return static_cast<std::size_t>(j) * u_.size() + i; }

  SurfacePoint At(double u, double v) const;
  const Accuracy& off() const { return off_; }
  // The direction of `du x dv`, of length 1. At a point that an edge of the surface runs into it is
  // the limit from inside. All 0 where there is none: if both derivatives are 0, or go one way.
  Vec3 Normal(double u, double v) const;

  bool operator==(const Surface& other) const {
    return u_ == other.u_ && v_ == other.v_ && points_ == other.points_ &&
           weights_ == other.weights_;
  }

 private:
  friend Grid Sample(const Surface& surface, std::span<const double> u, std::span<const double> v);

  // The normal where the first derivatives are `du` and `dv`.
  Vec3 NormalFrom(double u, double v, Vec3 du, Vec3 dv) const;

  Surface(Basis u, Basis v, std::vector<Vec3> points, std::vector<double> weights);

  Basis u_, v_;
  std::vector<Vec3> points_;
  std::vector<double> weights_;
  Accuracy off_;
};

// Places on a surface where lines of the same `u` and of the same `v` cross, along `u` first.
struct Grid {
  std::vector<double> u, v;
  std::vector<Vec3> places, normals;
  double rounding = 0.0;  // How far a place may be from the exact one.
};

Grid Sample(const Surface& surface, std::span<const double> u, std::span<const double> v);

}  // namespace setuav::core
