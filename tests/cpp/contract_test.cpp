#include "setuav/core/contract.h"

#include <catch2/catch_test_macros.hpp>
#include <cstring>
#include <limits>
#include <random>

#include "shapes.h"

using namespace shapes;

namespace {

constexpr Matrix kHere = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};

// A document with one of everything.
Document Everything() {
  Part body{.id = "body",
            .component = "fuselage-1",
            .kind = "fuselage",
            .matrix = kHere,
            .patches = {{"body/skin", Tube()}},
            .edges = {{{"body/skin:u0", "body/skin:u1"}, false}},
            .ends = {End::kPoint, End::kFlat},
            .skeleton = {}};
  body.skeleton.stations.push_back(
      {.patch = "body/skin",
       .v = 200.0,
       .position = Vec3{200, 0, 4},
       .rotation = Vec3{},
       .leading_edge = {},
       .chord = {},
       .twist = {},
       .profile = Profile{"rectangle", {{"width", 90}, {"height", 80}}}});
  body.skeleton.lines.emplace_back("top", Circle(12.0));

  Part wing{.id = "wing",
            .component = "wing-1",
            .kind = "lifting_surface",
            .matrix = kHere,
            .patches = {{"wing/skin", Quarter()}},
            .edges = {},
            .ends = {End::kJoined, End::kOpen},
            .skeleton = {}};
  wing.matrix[3] = 120.5;
  wing.skeleton.stations.push_back({.patch = "wing/skin",
                                    .v = 1.0,
                                    .position = {},
                                    .rotation = {},
                                    .leading_edge = Vec3{1, 2, 3},
                                    .chord = 180.0,
                                    .twist = -2.0,
                                    .profile = {}});
  wing.skeleton.controls.push_back({"aileron-1", {100, 400}, {Vec3{1, 2, 3}, Vec3{4, 5, 6}}});

  Matrix across = kHere;
  across[5] = -1.0;
  const Curve trace =
      *Curve::Make(*Basis::Make(1, {0, 0, 1, 1}), {{0.1, 0.2, 0.0}, {0.3, 0.4, 0.0}});
  return {.kernel = "0.1.0",
          .tolerance = 0.01,
          .parts = {body, wing},
          .mirrored = {{"wing-copy", "wing-1", "wing", across}},
          .joints = {SharesEdge{"wing:v0", "wing-copy:v0"},
                     LandsOn{"wing:v0", "body", {{"body/skin", trace}}, 0.02},
                     LandsOn{"wing:u0", "body", {}, 0.02}, Enters{"wing-copy", "body"}}};
}

}  // namespace

TEST_CASE("A document comes back from its file bit for bit") {
  const Document document = Everything();
  const auto file = Write(document);
  REQUIRE(file);
  CHECK(std::memcmp(file->data(), "SOML", 4) == 0);
  CHECK(file->size() % 8 == 0);
  const auto back = Read(*file);
  REQUIRE(back);
  CHECK(back->kernel == "0.1.0");
  CHECK(back->tolerance == 0.01);
  REQUIRE(back->parts.size() == 2);
  CHECK(back->parts[0].patches[0].surface == document.parts[0].patches[0].surface);
  CHECK(back->parts[1].patches[0].surface == document.parts[1].patches[0].surface);
  CHECK(back->parts[0].skeleton.lines[0].second == document.parts[0].skeleton.lines[0].second);
  CHECK(back->parts[0].skeleton.stations[0].profile->sizes ==
        document.parts[0].skeleton.stations[0].profile->sizes);
  CHECK(back->parts[1].matrix == document.parts[1].matrix);
  CHECK(back->mirrored[0].mirror_of == "wing");
  CHECK(std::get<LandsOn>(back->joints[1]).trace[0].curve ==
        std::get<LandsOn>(document.joints[1]).trace[0].curve);
  CHECK(*Write(*back) == *file);
}

TEST_CASE("A part by another name is still within the contract") {
  Document document = Everything();
  document.joints.clear();
  document.mirrored.clear();
  for (Part& part : document.parts) part = Renamed(part, "new-" + part.id);
  CHECK(document.parts[0].patches[0].id == "new-body/skin");
  CHECK_FALSE(Check(document));
}

TEST_CASE("A document that breaks the contract is not written") {
  const auto broken = [](auto change) {
    Document document = Everything();
    change(document);
    const auto error = Check(document);
    CHECK_FALSE(Write(document));
    return error.has_value();
  };
  const double none = std::numeric_limits<double>::quiet_NaN();
  CHECK(broken([](Document& d) { d.tolerance = 0.0; }));
  CHECK(broken([](Document& d) { d.parts[1].id = "body"; }));
  CHECK(broken([](Document& d) { d.parts[1].id = ""; }));
  CHECK(broken([](Document& d) { d.parts[0].kind = "balloon"; }));
  CHECK(broken([](Document& d) { d.parts[0].patches.clear(); }));
  CHECK(broken([&](Document& d) { d.parts[0].matrix[3] = none; }));
  CHECK(broken([](Document& d) { d.parts[0].matrix[15] = 2.0; }));
  CHECK(broken([](Document& d) { d.parts[0].edges[0].between[1] = "body/skin:v1"; }));
  CHECK(broken([](Document& d) { d.parts[0].edges[0].between[1] = "wing/skin:u1"; }));
  CHECK(broken([](Document& d) { d.parts[0].skeleton.stations[0].v = 400.5; }));
  CHECK(broken([](Document& d) { d.parts[0].skeleton.stations[0].patch = "wing/skin"; }));
  CHECK(broken([&](Document& d) { d.parts[1].skeleton.stations[0].chord = none; }));
  CHECK(broken([&](Document& d) { d.parts[1].skeleton.controls[0].span[0] = none; }));
  CHECK(broken([](Document& d) { d.mirrored[0].mirror_of = "wing-copy"; }));
  CHECK(broken([](Document& d) { d.joints[0] = SharesEdge{"wing:v0", "wing-copy:u0"}; }));
  CHECK(broken([](Document& d) { d.joints[0] = Enters{"wing", "nothing"}; }));
  CHECK(broken([](Document& d) { d.joints[0] = LandsOn{"wing:v0", "body", {}, -0.02}; }));
  CHECK(broken([](Document& d) {  // A corner within a patch.
    const Basis bent = *Basis::Make(1, {0, 0, 0.5, 1, 1}), line = *Basis::Make(1, {0, 0, 1, 1});
    d.parts[1].patches[0].surface = *Surface::Make(
        bent, line, {{0, 0, 0}, {1, 0, 1}, {2, 0, 0}, {0, 1, 0}, {1, 1, 1}, {2, 1, 0}});
  }));
}

TEST_CASE("A file with other text than the contract knows is refused") {
  const auto file = *Write(Everything());
  std::uint64_t length = 0;
  std::memcpy(&length, file.data() + 8, 8);
  const std::string text(reinterpret_cast<const char*>(file.data()) + 16, length);
  const auto with = [&](const std::string& old, const std::string& now) {
    std::string changed = text;
    REQUIRE(changed.find(old) != std::string::npos);
    changed.replace(changed.find(old), old.size(), now);
    changed.append((8 - changed.size() % 8) % 8, ' ');
    const std::uint64_t size = changed.size();
    std::vector<std::byte> other(file.begin(), file.begin() + 16);
    std::memcpy(other.data() + 8, &size, 8);
    const auto* bytes = reinterpret_cast<const std::byte*>(changed.data());
    other.insert(other.end(), bytes, bytes + changed.size());
    other.insert(other.end(), file.begin() + 16 + static_cast<std::ptrdiff_t>(length), file.end());
    return Read(other);
  };
  CHECK(with("\"twist\":-2", "\"twist\":-3"));
  CHECK_FALSE(with("\"twist\":-2", "\"twist\":\"-2\""));
  CHECK_FALSE(with("\"twist\"", "\"twirl\""));
  CHECK_FALSE(with("\"contract\":2", "\"contract\":3"));
  CHECK_FALSE(with("\"tolerance\":0.01,", ""));
  CHECK_FALSE(with("\"v1\":\"flat\"", "\"v1\":\"round\""));
  CHECK_FALSE(with("\"offset\":0", "\"offset\":4"));
  CHECK_FALSE(with("\"offset\":0", "\"offset\":9e15"));
  CHECK_FALSE(with("\"offset\":0", "\"offset\":-8"));
  CHECK_FALSE(with("\"count\":21", "\"count\":22"));
  CHECK_FALSE(with("\"count\":21", "\"count\":1e15"));
  CHECK_FALSE(with("\"knots_u\":0", "\"knots_u\":99"));
  CHECK_FALSE(with("\"degree\":[2,1]", "\"degree\":[2.5,1]"));
  CHECK_FALSE(with("\"degree\":[2,1]", "\"degree\":[1e300,1]"));
  CHECK_FALSE(with("\"size\":[17,4]", "\"size\":[4,17]"));
  const auto wrong = with("\"kind\":\"enters\"", "\"kind\":\"floats\"");
  REQUIRE_FALSE(wrong);
  CHECK(wrong.error().message == "file.joints[3].kind is no known joint");
}

TEST_CASE("No file whatever does harm") {
  const auto file = *Write(Everything());
  for (std::size_t size = 0; size < file.size(); size += 7) {
    CHECK_FALSE(Read(std::span(file).first(size)));
  }
  std::mt19937 random(3);
  int read = 0;
  for (int run = 0; run < 20000; ++run) {
    auto other = file;
    for (int k = 0; k < 1 + run % 3; ++k) {
      other[random() % other.size()] = static_cast<std::byte>(random() % 256);
    }
    if (const auto document = Read(other)) {
      ++read;
      CHECK_FALSE(Check(*document));
    }
  }
  CHECK(read > 0);  // A number may be another without harm.
}
