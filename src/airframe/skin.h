#pragma once
// The skin of a body through its sections.
#include <optional>
#include <vector>

#include "outline.h"
#include "setuav/airframe/body.h"
#include "setuav/core/basis.h"
#include "setuav/core/fit.h"

namespace setuav::airframe {

inline core::Vec3 Unit(core::Vec3 a) { return (1.0 / core::Length(a)) * a; }

// The skin along the body at one place around it.
struct Rib {
  const core::Basis* along = nullptr;
  std::vector<core::Vec3> points, slopes;  // Its control points; how they move around the body.

  struct Place {
    core::Vec3 place, u, v;

    core::Vec3 Normal() const { return Unit(core::Cross(u, v)); }
  };
  Place At(double v) const;
};

// Sections one after the other and the skin through them, from 0 at the first to 1 at the last.
struct Run {
  std::size_t first = 0, count = 0;
  std::vector<double> at;  // Where along it they stand.
  std::optional<core::Basis> along;
  std::vector<double> shares;  // Of each of its `count` sections in each of its control points.
};

// The most that a fault of the `count` values given with `shares` grows by in what they make.
double MostOf(const std::vector<double>& shares, std::size_t count);

// Strips of skin around a body: one for all of ovals that go on into each other, else one for each
// edge of the outlines. It is one run, or one between two sections each if it is straight.
class Skin {
 public:
  static core::Result<Skin> Through(std::vector<BodySection> sections, bool straight,
                                    double tolerance);

  const std::vector<BodySection>& sections() const { return sections_; }
  const std::vector<Outline>& outlines() const { return outlines_; }
  const std::vector<Run>& runs() const { return runs_; }
  std::size_t strips() const { return strips_.size(); }

  // The places on a strip where edges of the outlines meet, from 0 to 1.
  std::vector<double> Breaks(std::size_t strip) const;
  // The place `u` along a strip on the outline of a section, as a `ball` of that radius takes it.
  core::Moving On(std::size_t section, std::size_t strip, double u, double ball = 0.0) const;
  Rib RibAt(const Run& run, std::size_t strip, double u, double ball = 0.0) const;
  // Which way the plane of a section looks: along the body.
  core::Vec3 Facing(std::size_t section) const { return frames_[section].x; }

  // Whether the outline of a section has a corner where a strip starts.
  bool Corner(std::size_t section, std::size_t strip) const;
  // Whether the skin goes on into a strip from the one before it without a sharp line.
  bool Smooth(std::size_t strip) const;
  // Whether it does so from a run into the next.
  bool SmoothInto(std::size_t run) const;

 private:
  struct Frame {
    core::Vec3 at, x, y, z;
  };
  struct Strip {
    std::size_t first, count;  // Edges.
  };

  void Divide(bool whole);
  std::optional<core::Error> Add(std::size_t first, std::vector<double> at,
                                 core::Result<core::Basis> along);
  core::Result<std::vector<double>> Apart(double tolerance) const;

  std::vector<BodySection> sections_;
  std::vector<Frame> frames_;
  std::vector<Outline> outlines_;
  std::vector<Strip> strips_;
  std::vector<Run> runs_;
};

}  // namespace setuav::airframe
