#pragma once
// Airfoils over a chord of 1.
#include <array>
#include <span>
#include <string_view>
#include <utility>
#include <variant>

#include "setuav/core/curve.h"
#include "setuav/core/line.h"
#include "setuav/core/result.h"

namespace setuav::airframe {

// How far beside a point of its file an airfoil may pass, as a share of its chord: 0.01 mm where
// that is 300 mm. The files round to about as much, and a curve through every point shows that as
// ripples: docs/oml-contract.md, 7.
constexpr double kBeside = 1.0 / 30000.0;

// A mean line of the NACA airfoils of four and of five digits, and the thickness around it.
struct NacaForm {
  // The mean line before and behind a place of the chord: how much of 1, x, x² and x³ it has.
  std::array<double, 4> front{}, rear{};
  double position = 0.0;
  double thickness = 0.0;  // As a share of the chord.

  bool operator==(const NacaForm&) const = default;
};

// The outline of an airfoil as its height at a place `s`: from the trailing edge, -1, along the
// lower side to the leading edge, 0, and along the upper side to the trailing edge, 1. The place
// is s² of the chord behind the leading edge; so a round nose is smooth.
class Airfoil {
 public:
  // That of a NACA code of four or five digits.
  static core::Result<Airfoil> Naca(std::string_view code);
  // The one that bends as evenly as it can no farther than `kBeside` from `points`, how far back
  // and how far up each. They run from the trailing edge around the leading one to the trailing
  // edge, along the upper or the lower side first.
  static core::Result<Airfoil> Through(std::span<const std::array<double, 2>> points);

  // It with its thickness and its camber made so many times as large, and then opened evenly from
  // the leading edge on by a `gap` at the trailing one.
  Airfoil Shaped(double thickness, double camber, double gap) const;

  // The height at `s`, and how it changes with that.
  core::Passing At(double s) const;

  bool operator==(const Airfoil&) const = default;

 private:
  // The outline of a `form` in its own measure: where it begins and how long it is.
  struct Drawn {
    NacaForm form;
    double nose, start, length;  // The first by its parameter.

    bool operator==(const Drawn&) const = default;
  };

  explicit Airfoil(std::variant<Drawn, core::Curve> outline) : outline_(std::move(outline)) {}

  core::Passing Plain(double s) const;

  std::variant<Drawn, core::Curve> outline_;
  double thickness_ = 1.0, camber_ = 1.0, gap_ = 0.0;
};

}  // namespace setuav::airframe
