#pragma once
// JSON as the contract needs it. Numbers are doubles and come back exactly as they were.
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "setuav/core/result.h"

namespace setuav::core {

class Json {
 public:
  using Array = std::vector<Json>;
  using Object = std::vector<std::pair<std::string, Json>>;  // In the order it is written.

  Json() = default;
  Json(bool value) : held_(value) {}
  Json(double value) : held_(value) {}
  Json(int value) : held_(static_cast<double>(value)) {}
  Json(std::string value) : held_(std::move(value)) {}
  Json(const char* value) : held_(std::string(value)) {}
  Json(Array value) : held_(std::move(value)) {}
  Json(Object value) : held_(std::move(value)) {}

  // What it holds, if that is a `T`.
  template <class T>
  const T* As() const {
    return std::get_if<T>(&held_);
  }

  std::string Written() const;
  // Fails if anything lies deeper than within `deepest` arrays and objects.
  static Result<Json> Read(std::string_view text, int deepest);

 private:
  void WriteTo(std::string& out) const;

  std::variant<std::nullptr_t, bool, double, std::string, Array, Object> held_ = nullptr;
};

}  // namespace setuav::core
