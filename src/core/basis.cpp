#include "setuav/core/basis.h"

#include <algorithm>
#include <cmath>

namespace setuav::core {

Result<Basis> Basis::Make(int degree, std::vector<double> knots) {
  if (degree < 1 || degree > kMostDegree) {
    return Error{"A degree is from 1 to " + std::to_string(kMostDegree)};
  }
  const auto order = static_cast<std::size_t>(degree) + 1;
  if (knots.size() < 2 * order) return Error{"There are too few knots for the degree"};
  if (!std::all_of(knots.begin(), knots.end(), [](double t) { return std::isfinite(t); })) {
    return Error{"A knot is not a number"};
  }
  if (!std::is_sorted(knots.begin(), knots.end())) return Error{"The knots do not rise"};
  if (!(knots.front() < knots.back())) return Error{"All knots are the same"};
  if (knots[degree] != knots.front() || knots[knots.size() - order] != knots.back()) {
    return Error{"The knots are not clamped"};
  }
  Basis basis(degree, std::move(knots));
  if (basis.Multiplicity() > degree) return Error{"An inner knot comes too often"};
  return basis;
}

Result<Basis> Basis::Through(int degree, std::span<const double> params) {
  const int count = static_cast<int>(params.size());
  if (degree < 1 || count <= degree) return Error{"There are too few points for the degree"};
  std::vector<double> knots(degree + 1, params.front());
  for (int inner = 1; inner < count - degree; ++inner) {
    double sum = 0.0;
    for (int i = inner; i < inner + degree; ++i) sum += params[i];
    knots.push_back(sum / degree);
  }
  knots.insert(knots.end(), degree + 1, params.back());
  return Make(degree, std::move(knots));
}

int Basis::Multiplicity() const {
  int most = 0, count = 0;
  for (int i = degree_ + 1; i < size(); ++i) {
    count = i > degree_ + 1 && knots_[i] == knots_[i - 1] ? count + 1 : 1;
    most = std::max(most, count);
    if (knots_[i] == first() || knots_[i] == last()) return degree_ + 1;
  }
  return most;
}

std::vector<double> Basis::Breaks() const {
  std::vector<double> breaks(knots_);
  breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());
  return breaks;
}

// The NURBS Book, algorithms A2.1 and A2.3.
BasisRow Basis::At(double t, int order) const {
  const int p = degree_;
  t = std::clamp(t, first(), last());
  const auto above = std::upper_bound(knots_.begin(), knots_.end(), t);
  const int span = std::clamp(static_cast<int>(above - knots_.begin()) - 1, p, size() - 1);

  BasisRow row;
  row.first = span - p;
  // Above the diagonal the functions of each lower degree, below it the knot differences.
  double table[kMostDegree + 1][kMostDegree + 1];
  double left[kMostDegree + 1], right[kMostDegree + 1];
  table[0][0] = 1.0;
  for (int j = 1; j <= p; ++j) {
    left[j] = t - knots_[span + 1 - j];
    right[j] = knots_[span + j] - t;
    double saved = 0.0;
    for (int r = 0; r < j; ++r) {
      table[j][r] = right[r + 1] + left[j - r];
      const double part = table[r][j - 1] / table[j][r];
      table[r][j] = saved + right[r + 1] * part;
      saved = left[j - r] * part;
    }
    table[j][j] = saved;
  }
  for (int i = 0; i <= p; ++i) row.value[0][i] = table[i][p];

  const int most = std::min({order, p, 2});
  for (int r = 0; r <= p && most > 0; ++r) {
    double a[2][kMostDegree + 1] = {};
    int now = 0, next = 1;
    a[0][0] = 1.0;
    for (int k = 1; k <= most; ++k) {
      double sum = 0.0;
      const int rk = r - k, pk = p - k;
      if (rk >= 0) {
        a[next][0] = a[now][0] / table[pk + 1][rk];
        sum = a[next][0] * table[rk][pk];
      }
      const int from = rk >= -1 ? 1 : -rk;
      const int to = r - 1 <= pk ? k - 1 : p - r;
      for (int j = from; j <= to; ++j) {
        a[next][j] = (a[now][j] - a[now][j - 1]) / table[pk + 1][rk + j];
        sum += a[next][j] * table[rk + j][pk];
      }
      if (r <= pk) {
        a[next][k] = -a[now][k - 1] / table[pk + 1][r];
        sum += a[next][k] * table[r][pk];
      }
      row.value[k][r] = sum;
      std::swap(now, next);
    }
  }
  double factor = p;
  for (int k = 1; k <= most; ++k) {
    for (int i = 0; i <= p; ++i) row.value[k][i] *= factor;
    factor *= p - k;
  }
  return row;
}

}  // namespace setuav::core
