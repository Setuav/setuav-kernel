#include "json.h"

#include <catch2/catch_test_macros.hpp>
#include <clocale>
#include <limits>

using setuav::core::Json;

TEST_CASE("JSON comes back as it was written") {
  for (const char* text : {R"({"a":[1,-2.5,1e-300,true,false,null],"b":{"c":"d"},"e":[],"f":{}})",
                           R"("\"\\\u0001 İğneada")", "0", "-0", "0.1"}) {
    const auto json = Json::Read(text, 2);
    REQUIRE(json);
    CHECK(json->Written() == text);
  }
  for (double number : {0.1 + 0.2, 1.0 / 3.0, 5e-324, std::numeric_limits<double>::max()}) {
    CHECK(*Json::Read(Json(number).Written(), 0)->As<double>() == number);
  }
}

TEST_CASE("Escaped letters are read") {
  CHECK(*Json::Read(R"("\u0131\n\/\ud83d\ude00")", 0)->As<std::string>() == "ı\n/😀");
}

TEST_CASE("A language that writes numbers with a comma changes nothing") {
  const std::string before = std::setlocale(LC_ALL, nullptr);
  if (std::setlocale(LC_ALL, "tr_TR.UTF-8") == nullptr) SKIP("There is no Turkish here");
  CHECK(*Json::Read("0.5", 0)->As<double>() == 0.5);
  CHECK(Json(0.5).Written() == "0.5");
  std::setlocale(LC_ALL, before.c_str());
}

TEST_CASE("What is no JSON is refused") {
  for (const char* text :
       {"",    "{",     "[1,]", "[1 2]",   "{\"a\":1,\"a\":2}", "{\"a\"}",   "01",     "1.",  ".5",
        "+1",  "1e",    "nul",  "\"\\x\"", "\"\\ud83d\"",       "\"\\u12\"", "\"\n\"", "\"a", "1 1",
        "NaN", "1e999", "{1:2}"}) {
    CAPTURE(text);
    CHECK_FALSE(Json::Read(text, 2));
  }
}

TEST_CASE("JSON that nests deeper than allowed is refused") {
  CHECK(Json::Read("[[[1]]]", 3));
  CHECK_FALSE(Json::Read("[[[1]]]", 2));
  CHECK_FALSE(Json::Read(std::string(100000, '['), 8));
}
