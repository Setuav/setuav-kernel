#pragma once
// Bodies that lifting surfaces stand on.
#include <optional>
#include <span>

#include "setuav/core/cast.h"
#include "setuav/core/contract.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// The surface of a body along x. A place on it is known by how far along the body it is, and by the
// angle at which it stands around the middle line, from +y towards +z: that line runs halfway
// between the top and the bottom of the body, above and below its x-axis. A body much wider than
// high is stretched upwards for that, to be about as high.
class Host {
 public:
  // The body that `parts` make up, all in its axes. `tolerance` as for `Targets`.
  static core::Result<Host> Of(std::span<const core::Part> parts, double tolerance);

  // Where it starts and ends along x.
  double start() const { return start_; }
  double end() const { return end_; }

  struct Place {
    core::Vec3 place, normal;  // The normal is of length 1.
    double radius;             // How far it is from the middle line, stretched as the body is.
  };
  // The outermost place there; none where the body is open.
  std::optional<Place> At(double x, double angle) const;
  // How a place on the body moves by the angle around it, `x` staying as it is.
  core::Vec3 Turning(double x, const Place& at) const;
  // The angle of any place; none where the body has no middle line.
  std::optional<double> AngleOf(core::Vec3 place) const;

  bool Inside(core::Vec3 place) const;
  // How far it is from a place along a `way` of length 1 into the body: 0 from within it; none if
  // it does not lead there.
  std::optional<double> Entry(core::Vec3 from, core::Vec3 way) const;

 private:
  explicit Host(core::Targets targets) : targets_(std::move(targets)) {}

  std::optional<double> Middle(double x) const;

  core::Targets targets_;
  core::Box box_;
  double start_ = 0.0, end_ = 0.0, stretch_ = 1.0;
};

}  // namespace setuav::airframe
