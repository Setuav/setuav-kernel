#include "setuav/core/section.h"

#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <cmath>
#include <memory>

#include "shapes.h"

using namespace shapes;

namespace {

constexpr double kTolerance = 0.01;
constexpr Matrix kHere = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};

Part PartOf(std::vector<Surface> surfaces, End end) {
  Part part;
  part.id = "part";
  part.ends = {end, end};
  for (Surface& surface : surfaces) {
    part.patches.push_back({"part/" + std::to_string(part.patches.size()), std::move(surface)});
  }
  return part;
}

std::shared_ptr<const Hull> HullOf(const std::vector<Hull::Placed>& placed) {
  auto hull = Hull::Of(placed, kTolerance, 0.05);
  REQUIRE(hull);
  return std::make_shared<const Hull>(*std::move(hull));
}

std::vector<Outline> CutOf(std::shared_ptr<const Hull> hull, Vec3 place, Vec3 normal) {
  auto outlines = Cut(std::move(hull), place, normal, kTolerance);
  REQUIRE(outlines);
  return *std::move(outlines);
}

// A round bar along z from 0 on that ends as `end` says.
Part BarOf(double radius, double length, End end) { return PartOf({Bar(radius, length)}, end); }

// An outline whose lines stay within the tolerance has an area as near as its length times that.
void CheckIs(const Outline& outline, double area, double length) {
  CHECK(outline.closed);
  CHECK(std::abs(outline.area - area) <= length * kTolerance);
  // Lines within the tolerance of an arc are shorter by less than its square over the radius.
  CHECK(std::abs(outline.length - length) <= kTolerance);
}

}  // namespace

TEST_CASE("A plane cuts a circle out of a ball") {
  const Part ball = PartOf({Sphere(50)}, End::kPoint);
  const auto hull = HullOf({{ball, kHere}});
  const auto normal = GENERATE(Vec3{0, 0, 1}, Vec3{1, 0, 0}, Vec3{0, -3, 0}, Vec3{1, 2, 3});
  const auto far = GENERATE(0.0, 20.0, -30.0);
  const auto outlines = CutOf(hull, (far / Length(normal)) * normal, normal);
  REQUIRE(outlines.size() == 1);
  const double radius = std::sqrt(50.0 * 50.0 - far * far);
  CheckIs(outlines[0], kPi * radius * radius, 2.0 * kPi * radius);
  CHECK(CutOf(hull, {0, 0, 51}, {0, 0, 1}).empty());
}

TEST_CASE("A cut goes over the flat ends of a bar") {
  const Part bar = BarOf(20, 100, End::kFlat);
  const auto hull = HullOf({{bar, kHere}});
  const auto along = CutOf(hull, {0, 0, 50}, {1, 0, 0});
  REQUIRE(along.size() == 1);
  CheckIs(along[0], 40.0 * 100.0, 280.0);
  const auto across = CutOf(hull, {0, 0, 50}, {0, 0, 1});
  REQUIRE(across.size() == 1);
  CheckIs(across[0], kPi * 400.0, 2.0 * kPi * 20.0);
}

TEST_CASE("Where a patch of a part goes on with another one nothing is closed") {
  const Surface low = Bar(20, 40);
  std::vector<Vec3> points = low.points();
  for (Vec3& point : points) point.z += 40.0;
  Part bar = PartOf({low, *Surface::Make(low.u(), low.v(), points, low.weights())}, End::kFlat);
  bar.edges.push_back({{"part/0:v1", "part/1:v0"}});
  const auto outlines = CutOf(HullOf({{bar, kHere}}), {0, 0, 20}, {1, 0, 0});
  REQUIRE(outlines.size() == 1);
  CheckIs(outlines[0], 40.0 * 80.0, 240.0);
}

TEST_CASE("Around a hollow an area is below zero") {
  const Part outside = BarOf(20, 100, End::kOpen);
  const Part inside = BarOf(10, 100, End::kOpen);
  // With its u the other way around a bar faces inwards.
  const Surface turned = inside.patches[0].surface;
  std::vector<Vec3> points;
  std::vector<double> weights;
  for (int j = 0; j < turned.v().size(); ++j) {
    for (int i = turned.u().size() - 1; i >= 0; --i) {
      points.push_back(turned.points()[turned.Index(i, j)]);
      weights.push_back(turned.weights()[turned.Index(i, j)]);
    }
  }
  const Part hollow = PartOf({*Surface::Make(turned.u(), turned.v(), points, weights)}, End::kOpen);
  const auto outlines = CutOf(HullOf({{outside, kHere}, {hollow, kHere}}), {0, 0, 50}, {0, 0, 1});
  REQUIRE(outlines.size() == 2);
  const double area = outlines[0].area + outlines[1].area;
  CHECK(std::abs(area - kPi * 300.0) <= 2.0 * kPi * 30.0 * kTolerance);
  CHECK(std::min(outlines[0].area, outlines[1].area) < 0.0);
}

TEST_CASE("A cut goes on from a part to the next one and to its mirror image") {
  const Part half = BarOf(20, 60, End::kFlat);
  const Matrix mirror = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1};
  const auto outlines = CutOf(HullOf({{half, kHere}, {half, mirror}}), {0, 5, 0}, {0, 1, 0});
  REQUIRE(outlines.size() == 1);
  const double wide = 2.0 * std::sqrt(400.0 - 25.0);
  CheckIs(outlines[0], wide * 120.0, 2.0 * (wide + 120.0));
}

TEST_CASE("A cut through what is open there does not close") {
  const Part bar = BarOf(20, 100, End::kOpen);
  const auto outlines = CutOf(HullOf({{bar, kHere}}), {0, 0, 50}, {1, 0, 0});
  REQUIRE(outlines.size() == 2);
  for (const Outline& outline : outlines) {
    CHECK_FALSE(outline.closed);
    CHECK(outline.area == 0.0);
    CHECK(std::abs(outline.length - 100.0) <= kTolerance);
  }
}

TEST_CASE("A flat end is closed also beside an edge as narrow as the tolerance") {
  // A wedge with a back 0.04 wide: a patch above, one below and one on its back.
  const Basis straight = *Basis::Make(1, {0, 0, 1, 1});
  const auto face = [&](Vec3 a, Vec3 b) {
    const Vec3 up{0, 0, 100};
    return *Surface::Make(straight, straight, {a, b, a + up, b + up});
  };
  const Vec3 tip{0, 0, 0}, low{50, -0.02, 0}, high{50, 0.02, 0}, belly{20, -5, 0}, back{20, 5, 0};
  const Part wedge = PartOf(
      {face(tip, belly), face(belly, low), face(low, high), face(high, back), face(back, tip)},
      End::kFlat);
  const auto outlines = CutOf(HullOf({{wedge, kHere}}), {0, 0, 50}, {0, 1, 0});
  REQUIRE(outlines.size() == 1);
  CheckIs(outlines[0], 50.0 * 100.0, 300.0);
}

TEST_CASE("A plane without a normal cuts nothing") {
  const Part ball = PartOf({Sphere(50)}, End::kPoint);
  CHECK_FALSE(Cut(HullOf({{ball, kHere}}), {}, {}, kTolerance));
}
