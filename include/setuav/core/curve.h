#pragma once
// A NURBS curve.
#include <optional>
#include <span>
#include <vector>

#include "setuav/core/basis.h"
#include "setuav/core/result.h"
#include "setuav/core/vec.h"

namespace setuav::core {

// A place on a curve, and the derivatives there.
struct CurvePoint {
  Vec3 place, first, second;
};

class Curve {
 public:
  // Without `weights` it is not rational. Fails unless the points fit the basis.
  static Result<Curve> Make(Basis basis, std::vector<Vec3> points,
                            std::vector<double> weights = {});

  const Basis& basis() const { return basis_; }
  const std::vector<Vec3>& points() const { return points_; }
  const std::vector<double>& weights() const { return weights_; }

  CurvePoint At(double t) const;

  bool operator==(const Curve&) const = default;

 private:
  Curve(Basis basis, std::vector<Vec3> points, std::vector<double> weights)
      : basis_(std::move(basis)), points_(std::move(points)), weights_(std::move(weights)) {}

  Basis basis_;
  std::vector<Vec3> points_;
  std::vector<double> weights_;
};

// Why `points` and `weights` are none of a curve or a surface with `count` points, if they are not.
std::optional<Error> CheckPoints(std::size_t count, std::span<const Vec3> points,
                                 std::span<const double> weights);

}  // namespace setuav::core
