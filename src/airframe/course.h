#pragma once
// How `v` runs along the lines that a body is drawn by.
#include <span>
#include <vector>

#include "setuav/core/fit.h"
#include "setuav/core/line.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// Bands of patches along lines over one length: they end where one of these has a corner or stands
// square to the length. There `v` starts from standing still, so that all lines have a derivative
// by it; elsewhere it goes as far as the length.
class Course {
 public:
  // Bands end at `cuts` as well. Fails unless the lines start and end at the same places.
  static core::Result<Course> Along(std::span<const core::Line* const> lines,
                                    std::span<const double> cuts = {});

  const std::vector<core::Band>& bands() const { return bands_; }
  // Whether a line has a corner where a band starts.
  bool Sharp(std::size_t band) const { return sharp_[band]; }

  // The length at `v` in a band, and whether a point there ends a piece of its line.
  struct Place {
    core::Pace pace;
    bool before;

    core::Passing On(const core::Line& line) const { return line.At(pace, before); }
  };
  Place At(std::size_t band, double v) const;

  // Where a point of the lines is, the first band that has it.
  struct Mark {
    std::size_t band;
    double v;
  };
  Mark Of(double x) const;

 private:
  // Between two points of the lines.
  struct Span {
    double start, end;  // Of the length.
    bool square_start, square_end;
    double from, to;  // Of `v`.

    core::Pace At(double v) const;
  };

  std::vector<Span> spans_;
  std::vector<core::Band> bands_;
  std::vector<bool> sharp_;
};

}  // namespace setuav::airframe
