#pragma once
// A line drawn through points with an arm to each side, a value over a length.
#include <array>
#include <optional>
#include <vector>

#include "setuav/core/curve.h"
#include "setuav/core/result.h"

namespace setuav::core {

// Where an arm ends, seen from its point: how far along the length, and how much in value.
struct Arm {
  double x = 0.0, value = 0.0;

  bool operator==(const Arm&) const = default;
};

// A point of a line. An arm that is given holds the line on that side; the line finds the others
// itself. At a `smooth` point it goes on in one direction, at any other it has a corner. It leaves
// a smooth first point square to the length, as an ellipse does its tip, and meets a smooth last
// one so.
struct LinePoint {
  double x = 0.0, value = 0.0;
  bool smooth = true;
  std::optional<Arm> before, after;
};

// How the length runs with a parameter: where it is, and its first and second derivative there.
struct Pace {
  double x = 0.0, first = 1.0, second = 0.0;
};

// A value of a line, and how it changes with that parameter.
struct Passing {
  double value = 0.0, along = 0.0;
};

// Cubic pieces from point to point, each held by the arms at its ends. Without arms of its own
// the line has no jump in its bend at a smooth point, unless that made it swing past the points:
// within a rise it only rises, between two of the same value it is straight, and it goes past a
// high or a low by little.
class Line {
 public:
  // Fails unless there are two points at least, one behind the other, and no arm reaches past the
  // next point, where the line would turn back.
  static Result<Line> Make(std::vector<LinePoint> points);

  const std::vector<LinePoint>& points() const { return points_; }
  // The arms of a point, those the line found among them; none before the first point and after
  // the last one.
  std::optional<Arm> Before(std::size_t point) const;
  std::optional<Arm> After(std::size_t point) const;

  // The value at `x`; that of the nearest end where there is no line.
  double At(double x) const;
  // The same at `pace`; at a point as the piece `before` it ends there, or as the next one starts.
  // Where the line stands square to the length its value has a derivative only if the length stands
  // still there; else that is no number.
  Passing At(const Pace& pace, bool before) const;
  // Whether the line stands square to the length at a point, on either side of it.
  bool Square(std::size_t point) const;
  // The line as one curve: the length is its x, the value its y.
  Curve AsCurve() const;

 private:
  // A piece: its two inner control points, seen from its first and from its last point.
  struct Piece {
    Arm start, end;
  };

  // Where in a piece, from 0 to 1, the length is `x`.
  double Within(std::size_t piece, double x) const;

  Line(std::vector<LinePoint> points, std::vector<Piece> pieces)
      : points_(std::move(points)), pieces_(std::move(pieces)) {}

  std::vector<LinePoint> points_;
  std::vector<Piece> pieces_;
};

}  // namespace setuav::core
