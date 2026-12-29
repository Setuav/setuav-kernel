#pragma once
// Roots that leave a wing along its surface and land on a body along that of the body.
#include <array>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

#include "setuav/airframe/blended_body.h"
#include "setuav/airframe/host.h"
#include "setuav/core/contract.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// Where a wing meets its body: a stretch of the body's length and one of the angle around it.
struct Footprint {
  double front, rear, low, high;
};

// A lifting surface that comes out of a body.
class Standing {
 public:
  // The part `wing` where `to_body` places it in the axes of the body. Fails unless it comes out of
  // the body with its root in it or beside it, and runs into it all around.
  static core::Result<Standing> Of(const core::Part& wing, const Host& body,
                                   const core::Matrix& to_body, double tolerance);

  // The first `v` from which on all of it is outside the body: that of its root if it starts there.
  double clear() const { return clear_; }
  // Where it meets the body, run straight on from there.
  const Footprint& footprint() const { return footprint_; }
  // The `v` from which on it is that far outside, but at most halfway from there to its tip.
  double Outside(double distance) const;

 private:
  double clear_ = 0.0, tip_ = 0.0, gap_ = 0.0;
  Footprint footprint_{};
};

// How far a root spreads over the body from where the wing would meet it, in mm: ahead of it and
// behind it, and beside its upper and its lower side.
struct Reach {
  double front, rear, top, bottom;
};

// The root of a wing from one of its sections to a body.
class TangentRoot {
 public:
  // From the section of `wing` at the `v` `begins` on, which has to be outside the body. `own` is
  // where the wing meets that, `others` where others do: it keeps clear of them. Fails unless the
  // wing runs into the body all around, and if two of them meet there.
  static core::Result<TangentRoot> Of(const core::Part& wing, double begins,
                                      std::shared_ptr<const Host> body, const core::Matrix& to_body,
                                      const Footprint& own, std::span<const Footprint> others);

  // How much of `reach` the skin can take without folding over itself: all of it, 1, or the most
  // that is found by halving. Fails if it can take nothing.
  core::Result<double> Share(const Reach& reach) const;

  // Where a skin with all of `reach` lands at each `u` of the wing, in the axes of that.
  core::Result<std::vector<core::Vec3>> Landing(const Reach& reach,
                                                std::span<const double> u) const;

  // For the front, the rear, the top and the bottom in turn the `u` whose place on the body each
  // moves the most, and from how many mm on it hardly moves it any more.
  struct Pulled {
    double u, most;
  };
  std::array<Pulled, 4> MostPulled() const;

  // The outer surface with all of `reach`, as the part `id` in the axes of the wing: from the body
  // to the wing's section. Its component, kind and matrix are left to the caller.
  core::Result<core::Part> Build(const Reach& reach, double tolerance, const std::string& id) const;

 private:
  friend class Standing;

  // The places that the spread is worked out at: from the trailing edge along the upper side to the
  // leading one, and back along the lower side. The leading edge comes three times.
  static constexpr int kSide = 28, kRing = 2 * kSide + 1, kNose = kSide;

  // Where the wing, run straight on, meets the body at one of them.
  struct Root {
    double u, way, x, angle;  // `way` is how far it is from the wing.
    core::Vec3 place, normal, turning;
  };
  static std::array<double, kRing> Around(double upper);
  static core::Result<std::vector<Root>> MeetingOf(const WingEdge& edge, const Host& body,
                                                   const core::Matrix& to_body);
  // What a skin follows, by `u`: how far along the body and at which angle it lands, and how long
  // it holds the way it leaves the body in; and the first two less those where the wing would meet
  // it.
  struct Lines {
    core::Curve to, by;
  };
  // How the body goes on from where a skin lands, back to where the wing would meet it: the way, of
  // length 1, how that bends for each mm, and how far it is.
  struct Landed {
    core::Vec3 place, way, bend;
    double back;
  };
  // The control points of a skin at a place around it, from the body to the wing, in the axes of
  // that.
  using Rows = std::array<core::Vec3, 6>;

  TangentRoot(WingEdge edge, std::shared_ptr<const Host> body, const core::Matrix& to_body,
              const Footprint& room)
      : edge_(std::move(edge)), body_(std::move(body)), to_body_(to_body), room_(room) {}

  // The `u` of the trailing edge of the upper side.
  double upper() const { return ring_.front().u; }
  std::array<core::Vec3, kRing> SpreadOf(const Reach& reach) const;
  // No lines where the body is open.
  core::Result<Lines> LinesOf(const Reach& reach) const;
  std::optional<Landed> LandedAt(core::Vec3 to, core::Vec3 by) const;
  std::optional<Rows> RowsAt(const Lines& lines, double u) const;
  core::Result<bool> Folds(const Reach& reach) const;

  WingEdge edge_;
  std::shared_ptr<const Host> body_;
  core::Matrix to_body_;  // From the axes of the wing.
  Footprint room_;
  std::vector<Root> ring_;
};

}  // namespace setuav::airframe
