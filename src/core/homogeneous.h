#pragma once
// A point with its weight, as rational curves and surfaces add them up.
#include "setuav/core/vec.h"

namespace setuav::core {

struct Weighted {
  Vec3 p;
  double w = 0.0;

  void Add(double share, const Weighted& other) {
    p += share * other.p;
    w += share * other.w;
  }
};

inline Weighted WithWeight(Vec3 point, double weight) { return {weight * point, weight}; }

}  // namespace setuav::core
