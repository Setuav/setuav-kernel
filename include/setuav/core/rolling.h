#pragma once
// Where two hulls meet, and the rounding of that along which a ball rolls.
#include <array>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "setuav/core/contract.h"
#include "setuav/core/hull.h"
#include "setuav/core/result.h"

namespace setuav::core {

// A line along which two hulls meet. One that closes has its first place at its end again; one that
// does not ends at an edge that nothing goes on from, or where the hulls go on together.
struct Seam {
  std::vector<Vec3> places;
  std::vector<std::array<Vec3, 2>> outs;  // The normals of the first and the second hull at each.
  bool closed = false;
  // The parts of both hulls that it runs over, by their numbers there.
  std::array<std::vector<std::size_t>, 2> on = {};
};

// The rounding between two hulls: one patch behind the other, as the part `id`; its component, kind
// and matrix are left to the caller. `u` runs over it from the second hull to the first one, `v`
// along it. It is what a ball on its way around leaves between the two places where it touches
// them: across it is the arc of a circle of the ball's radius everywhere, and starts and ends along
// both hulls. How it bends is its own: there the bend has a step.
struct Rolled {
  Part part;
  // Whether, along the first and along the last `u` of each patch, the ball does not touch a
  // surface but a sharp edge that it turns around.
  std::vector<std::array<bool, 2>> turns;
  // The parts of the first and of the second hull that the ball touches, by their numbers there.
  std::array<std::vector<std::size_t>, 2> on = {};
};

// A ball that rolls near a `place` is smaller: within `reach` of it the radius gets less, down to
// `least` if its centre were there. A rounding gets out of a sharp corner like that.
struct Narrowing {
  Vec3 place;
  double least = 0.0;
  double reach = 0.0;
};

// How large a ball of `radius` is with its centre at a place, and how that grows from there on.
struct BallSize {
  double radius;
  Vec3 by;
};
BallSize SizeAt(double radius, std::span<const Narrowing> narrowings, Vec3 centre);

class Meeting {
 public:
  // All lines along which `first` and `second` meet, within `tolerance`. Where they only touch,
  // some may be missing. Fails if one of them cannot be followed.
  static Result<Meeting> Of(std::shared_ptr<const Hull> first, std::shared_ptr<const Hull> second,
                            double tolerance);

  const std::vector<Seam>& seams() const { return seams_; }

  // The roundings of all of them by a ball outside of both hulls, which is smaller near the
  // `narrowings` of each seam, if there are any. Fails unless it gets around, touches nothing
  // else on its way and goes on all across: around what is sharper than it can follow it would go
  // back between the two places that it touches, and its line run over itself.
  Result<std::vector<Rolled>> Round(double radius, double tolerance, const std::string& id,
                                    std::span<const std::vector<Narrowing>> narrowings = {}) const;

 private:
  Meeting(std::shared_ptr<const Hull> first, std::shared_ptr<const Hull> second)
      : hulls_{std::move(first), std::move(second)} {}

  // A place beside a seam that a ball may start from: a surface of each hull, and where on them.
  struct Start {
    std::size_t surface[2];
    std::array<double, 4> numbers;
  };

  std::array<std::shared_ptr<const Hull>, 2> hulls_;
  std::vector<Seam> seams_;
  std::vector<std::vector<Start>> starts_;  // Of each seam.
};

}  // namespace setuav::core
