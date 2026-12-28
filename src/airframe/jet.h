#pragma once
// Numbers that carry their first and second derivative along.
#include <cmath>

#include "setuav/core/vec.h"

namespace setuav::airframe {

struct Jet {
  double value = 0.0, first = 0.0, second = 0.0;

  Jet(double constant) : value(constant) {}
  Jet(double at, double way, double bend) : value(at), first(way), second(bend) {}
};

inline Jet operator+(Jet a, Jet b) {
  return {a.value + b.value, a.first + b.first, a.second + b.second};
}
inline Jet operator-(Jet a, Jet b) {
  return {a.value - b.value, a.first - b.first, a.second - b.second};
}
inline Jet operator*(Jet a, Jet b) {
  return {a.value * b.value, a.first * b.value + a.value * b.first,
          a.second * b.value + 2.0 * a.first * b.first + a.value * b.second};
}
// A function of `a` from its value and its derivatives there.
inline Jet Of(Jet a, double value, double first, double second) {
  return {value, first * a.first, second * a.first * a.first + first * a.second};
}
inline Jet operator/(Jet a, Jet b) {
  const double per = 1.0 / b.value;
  return a * Of(b, per, -per * per, 2.0 * per * per * per);
}
inline Jet Sqrt(Jet a) {
  const double root = std::sqrt(a.value);
  return Of(a, root, 0.5 / root, -0.25 / (root * a.value));
}
inline Jet Sin(Jet a) {
  const double sine = std::sin(a.value);
  return Of(a, sine, std::cos(a.value), -sine);
}
inline Jet Cos(Jet a) {
  const double cosine = std::cos(a.value);
  return Of(a, cosine, -std::sin(a.value), -cosine);
}

}  // namespace setuav::airframe
