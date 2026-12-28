#pragma once
// The B-spline functions that curves and surfaces are made of.
#include <span>
#include <vector>

#include "setuav/core/result.h"

namespace setuav::core {

// The highest one the contract knows: docs/oml-contract.md, 4.
constexpr int kMostDegree = 5;

// The functions that are not 0 at a place: `value[order][i]` is a derivative of number
// `first + i`, up to the second.
struct BasisRow {
  int first = 0;
  double value[3][kMostDegree + 1] = {};
};

// The B-spline functions of one degree over clamped knots, all of them given: as many as there
// are functions, and the degree and one more.
class Basis {
 public:
  // Fails unless the knots rise, are clamped and leave no gap at an inner one.
  static Result<Basis> Make(int degree, std::vector<double> knots);
  // The knots for a curve through as many points as `params`, spread as those are.
  static Result<Basis> Through(int degree, std::span<const double> params);

  int degree() const { return degree_; }
  const std::vector<double>& knots() const { return knots_; }
  int size() const { return static_cast<int>(knots_.size()) - degree_ - 1; }
  double first() const { return knots_.front(); }
  double last() const { return knots_.back(); }
  // How often the inner knots come at most.
  int Multiplicity() const;
  // The places where one polynomial ends and the next begins, both ends included.
  std::vector<double> Breaks() const;

  // Derivatives up to `order`, 2 at most. Before the first knot it is as there, after the last
  // one too; at an inner knot it is what follows.
  BasisRow At(double t, int order = 0) const;

  bool operator==(const Basis&) const = default;

 private:
  Basis(int degree, std::vector<double> knots) : degree_(degree), knots_(std::move(knots)) {}

  int degree_;
  std::vector<double> knots_;
};

}  // namespace setuav::core
