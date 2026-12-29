#pragma once
// Places in the axes of another part.
#include "setuav/core/contract.h"

namespace setuav::airframe {

// `way` as `matrix` turns it.
inline core::Vec3 TurnedBy(const core::Matrix& matrix, core::Vec3 way) {
  const core::Matrix& m = matrix;
  return {m[0] * way.x + m[1] * way.y + m[2] * way.z, m[4] * way.x + m[5] * way.y + m[6] * way.z,
          m[8] * way.x + m[9] * way.y + m[10] * way.z};
}

inline core::Vec3 PlacedBy(const core::Matrix& matrix, core::Vec3 place) {
  return TurnedBy(matrix, place) + core::Vec3{matrix[3], matrix[7], matrix[11]};
}

// The matrix that undoes `matrix`, whose axes stand square to each other and are of length 1.
inline core::Matrix Undoing(const core::Matrix& matrix) {
  const core::Matrix& m = matrix;
  core::Matrix back{m[0], m[4], m[8],  0.0, m[1], m[5], m[9], 0.0,
                    m[2], m[6], m[10], 0.0, 0.0,  0.0,  0.0,  1.0};
  const core::Vec3 moved = TurnedBy(back, {m[3], m[7], m[11]});
  back[3] = -moved.x;
  back[7] = -moved.y;
  back[11] = -moved.z;
  return back;
}

}  // namespace setuav::airframe
