#include "json.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <limits>
#ifdef __APPLE__
#include <xlocale.h>
#endif

namespace setuav::core {
namespace {

void WriteText(const std::string& text, std::string& out) {
  constexpr char kHex[] = "0123456789abcdef";
  out += '"';
  for (char c : text) {
    const auto code = static_cast<unsigned char>(c);
    if (c == '"' || c == '\\') {
      out += '\\';
      out += c;
    } else if (code < 0x20) {
      out += "\\u00";
      out += kHex[code >> 4];
      out += kHex[code & 15];
    } else {
      out += c;
    }
  }
  out += '"';
}

// Whatever the language of the program, which may write a comma for the point.
bool ReadNumber(const std::string& text, double& value) {
#ifdef __APPLE__  // Its library reads no floating-point number with `from_chars` yet.
  char* end = nullptr;
  value = strtod_l(text.c_str(), &end, nullptr);
  return end == text.c_str() + text.size() && std::isfinite(value);
#else
  const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
  return error == std::errc() && end == text.data() + text.size();
#endif
}

class Reader {
 public:
  Reader(std::string_view text, int deepest) : text_(text), deepest_(deepest) {}

  Result<Json> All() {
    Json value;
    if (!Value(value, 0)) return Failure();
    Space();
    if (at_ != text_.size()) return Failure();
    return value;
  }

 private:
  Error Failure() const { return Error{"No JSON at character " + std::to_string(at_ + 1)}; }

  void Space() {
    while (at_ < text_.size() &&
           (text_[at_] == ' ' || text_[at_] == '\n' || text_[at_] == '\r' || text_[at_] == '\t')) {
      ++at_;
    }
  }

  bool Take(std::string_view word) {
    if (text_.substr(at_, word.size()) != word) return false;
    at_ += word.size();
    return true;
  }

  bool Value(Json& value, int depth) {
    if (depth > deepest_) return false;
    Space();
    if (at_ >= text_.size()) return false;
    switch (text_[at_]) {
      case '{':
        return Members(value, depth);
      case '[':
        return Items(value, depth);
      case '"': {
        std::string text;
        if (!Text(text)) return false;
        value = Json(std::move(text));
        return true;
      }
      case 't':
        value = Json(true);
        return Take("true");
      case 'f':
        value = Json(false);
        return Take("false");
      case 'n':
        value = Json();
        return Take("null");
      default:
        return Number(value);
    }
  }

  bool Members(Json& value, int depth) {
    Json::Object members;
    ++at_;
    Space();
    if (!Take("}")) {
      do {
        Space();
        std::string name;
        if (!Text(name)) return false;
        const auto same = [&](const auto& member) { return member.first == name; };
        if (std::any_of(members.begin(), members.end(), same)) return false;
        Space();
        Json member;
        if (!Take(":") || !Value(member, depth + 1)) return false;
        members.emplace_back(std::move(name), std::move(member));
        Space();
      } while (Take(","));
      if (!Take("}")) return false;
    }
    value = Json(std::move(members));
    return true;
  }

  bool Items(Json& value, int depth) {
    Json::Array items;
    ++at_;
    Space();
    if (!Take("]")) {
      do {
        Json item;
        if (!Value(item, depth + 1)) return false;
        items.push_back(std::move(item));
        Space();
      } while (Take(","));
      if (!Take("]")) return false;
    }
    value = Json(std::move(items));
    return true;
  }

  bool Digits() {
    const std::size_t from = at_;
    while (at_ < text_.size() && text_[at_] >= '0' && text_[at_] <= '9') ++at_;
    return at_ > from;
  }

  bool Number(Json& value) {
    const std::size_t from = at_;
    Take("-");
    if (!Take("0") && !Digits()) return false;
    if (Take(".") && !Digits()) return false;
    if (Take("e") || Take("E")) {
      if (!Take("+")) Take("-");
      if (!Digits()) return false;
    }
    double number = 0.0;
    if (!ReadNumber(std::string(text_.substr(from, at_ - from)), number)) return false;
    value = Json(number);
    return true;
  }

  bool Text(std::string& text) {
    if (!Take("\"")) return false;
    while (at_ < text_.size()) {
      const char c = text_[at_++];
      if (c == '"') return true;
      if (static_cast<unsigned char>(c) < 0x20) return false;
      if (c != '\\') {
        text += c;
        continue;
      }
      if (at_ >= text_.size()) return false;
      const char escaped = text_[at_++];
      constexpr std::string_view kNames = "\"\\/bfnrt", kMeant = "\"\\/\b\f\n\r\t";
      if (const auto which = kNames.find(escaped); which != std::string_view::npos) {
        text += kMeant[which];
      } else if (escaped != 'u' || !Escaped(text)) {
        return false;
      }
    }
    return false;
  }

  bool Unit(unsigned& unit) {
    if (text_.size() - at_ < 4) return false;
    const char* from = text_.data() + at_;
    const auto [end, error] = std::from_chars(from, from + 4, unit, 16);
    at_ += 4;
    return error == std::errc() && end == from + 4;
  }

  bool Escaped(std::string& text) {
    unsigned code = 0;
    if (!Unit(code)) return false;
    if (code >= 0xD800 && code < 0xE000) {  // The first of two halves.
      unsigned second = 0;
      if (code >= 0xDC00 || !Take("\\u") || !Unit(second)) return false;
      if (second < 0xDC00 || second >= 0xE000) return false;
      code = 0x10000 + ((code - 0xD800) << 10) + (second - 0xDC00);
    }
    const auto add = [&](unsigned byte) { text += static_cast<char>(byte); };
    if (code < 0x80) {
      add(code);
    } else if (code < 0x800) {
      add(0xC0 | code >> 6);
      add(0x80 | (code & 63));
    } else if (code < 0x10000) {
      add(0xE0 | code >> 12);
      add(0x80 | (code >> 6 & 63));
      add(0x80 | (code & 63));
    } else {
      add(0xF0 | code >> 18);
      add(0x80 | (code >> 12 & 63));
      add(0x80 | (code >> 6 & 63));
      add(0x80 | (code & 63));
    }
    return true;
  }

  std::string_view text_;
  int deepest_;
  std::size_t at_ = 0;
};

}  // namespace

void Json::WriteTo(std::string& out) const {
  if (const auto* boolean = As<bool>()) {
    out += *boolean ? "true" : "false";
  } else if (const auto* number = As<double>()) {
    // The longest one has a sign, a point and an exponent with a sign and three digits.
    char digits[std::numeric_limits<double>::max_digits10 + 7];
    out.append(digits, std::to_chars(digits, digits + sizeof digits, *number).ptr);
  } else if (const auto* text = As<std::string>()) {
    WriteText(*text, out);
  } else if (const auto* items = As<Array>()) {
    out += '[';
    for (std::size_t i = 0; i < items->size(); ++i) {
      if (i > 0) out += ',';
      (*items)[i].WriteTo(out);
    }
    out += ']';
  } else if (const auto* members = As<Object>()) {
    out += '{';
    for (std::size_t i = 0; i < members->size(); ++i) {
      if (i > 0) out += ',';
      WriteText((*members)[i].first, out);
      out += ':';
      (*members)[i].second.WriteTo(out);
    }
    out += '}';
  } else {
    out += "null";
  }
}

std::string Json::Written() const {
  std::string out;
  WriteTo(out);
  return out;
}

Result<Json> Json::Read(std::string_view text, int deepest) { return Reader(text, deepest).All(); }

}  // namespace setuav::core
