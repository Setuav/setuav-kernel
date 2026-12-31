// Makes a boom with the installed kernel and writes its file.
#include <setuav/airframe/body.h>
#include <setuav/core/contract.h>

#include <iostream>

int main() {
  using namespace setuav;
  const core::Profile circle{"circle", {{"diameter", 20.0}}};
  const airframe::Body boom{{{{0, 0, 0}, {}, circle}, {{600, 0, 0}, {}, circle}}, true, {}, {}};
  auto part = airframe::BuildBody(boom, 0.01, "boom");
  if (!part) {
    std::cerr << part.error().message << '\n';
    return 1;
  }
  (*part).component = "boom";
  (*part).kind = "body";
  (*part).matrix = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
  const auto file = core::Write({"0.2.0", 0.01, {*part}, {}, {}});
  if (!file) {
    std::cerr << file.error().message << '\n';
    return 1;
  }
  std::cout << (*file).size() << " bytes\n";
}
