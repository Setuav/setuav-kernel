#include "setuav/core/basis.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <limits>

#include "shapes.h"

using namespace shapes;
using Catch::Matchers::WithinAbs;

TEST_CASE("Only clamped knots that rise make a basis") {
  CHECK(Basis::Make(2, {0, 0, 0, 0.5, 1, 1, 1}));
  CHECK_FALSE(Basis::Make(0, {0, 1}));
  CHECK_FALSE(Basis::Make(kMostDegree + 1, {0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1}));
  CHECK_FALSE(Basis::Make(3, {0, 0, 1, 1}));
  CHECK_FALSE(Basis::Make(2, {0, 0, 0, 0.7, 0.5, 1, 1, 1}));
  CHECK_FALSE(Basis::Make(2, {0, 0, 0.1, 0.5, 1, 1, 1}));
  CHECK_FALSE(Basis::Make(2, {0, 0, 0, 1, 1, 0.9}));
  CHECK_FALSE(Basis::Make(1, {1, 1, 1, 1}));
  CHECK_FALSE(Basis::Make(1, {0, 0, std::numeric_limits<double>::quiet_NaN(), 1, 1}));
  CHECK_FALSE(Basis::Make(1, {0, 0, 0.5, 0.5, 1, 1}));  // A gap in the curve.
  CHECK_FALSE(Basis::Make(1, {0, 0, 0, 1, 1}));         // One at its start.
}

TEST_CASE("The functions add up to 1 and their derivatives to 0") {
  for (int degree = 1; degree <= kMostDegree; ++degree) {
    std::vector<double> knots(degree + 1, -2.0);
    knots.insert(knots.end(), {-1.5, 0.0, 0.3, 4.0});
    knots.insert(knots.end(), degree + 1, 5.0);
    const Basis basis = *Basis::Make(degree, knots);
    for (double t : {-2.0, -1.7, -1.5, 0.0, 0.1, 0.3, 3.9, 4.0, 4.5, 5.0}) {
      const BasisRow row = basis.At(t, 2);
      double sum[3] = {};
      for (int k = 0; k < 3; ++k) {
        for (int i = 0; i <= degree; ++i) sum[k] += row.value[k][i];
      }
      const double off = Rounding((6 + 1) * degree);
      CHECK_THAT(sum[0], WithinAbs(1.0, off));
      CHECK_THAT(sum[1], WithinAbs(0.0, off * SteepestOf(basis)));
      CHECK_THAT(sum[2], WithinAbs(0.0, off * SecondSteepestOf(basis)));
      CHECK(row.first >= 0);
      CHECK(row.first + degree < basis.size());
    }
  }
}

TEST_CASE("Outside its knots a basis is as at its ends") {
  const Basis basis = *Basis::Make(3, {0, 0, 0, 0, 2, 3, 3, 3, 3});
  CHECK(basis.At(-7.0).value[0][0] == basis.At(0.0).value[0][0]);
  CHECK(basis.At(7.0).first == basis.At(3.0).first);
  CHECK(basis.At(3.0).value[0][3] == 1.0);
  const int first = basis.At(std::numeric_limits<double>::quiet_NaN()).first;
  CHECK((first >= 0 && first + 3 < basis.size()));
}

TEST_CASE("It knows where its polynomials end and how sharply they may meet") {
  const Basis basis = *Basis::Make(3, {0, 0, 0, 0, 1, 2, 2, 5, 5, 5, 5});
  CHECK(basis.Breaks() == std::vector<double>{0, 1, 2, 5});
  CHECK(basis.Multiplicity() == 2);
  CHECK(Basis::Make(3, {0, 0, 0, 0, 1, 1, 1, 1})->Multiplicity() == 0);
}
