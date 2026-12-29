#include "carried.h"

#include <algorithm>
#include <utility>

namespace setuav::airframe {

using namespace core;

std::vector<double> SquareOf(const Basis& basis) {
  // The mean of the products of each two knots of its function (the blossom of the square).
  std::vector<double> squares;
  const std::vector<double>& t = basis.knots();
  for (int i = 0; i < basis.size(); ++i) {
    squares.push_back((t[i + 1] * t[i + 2] + t[i + 1] * t[i + 3] + t[i + 2] * t[i + 3]) / 3.0);
  }
  return squares;
}

Basis AcrossTheEdge() { return *Basis::Make(1, {1.0, 1.0, 2.0, 2.0}); }

Part Assemble(std::vector<CarriedBand>& bands, const Around& around, const std::string& id,
              FromWing own) {
  Part part;
  part.id = id;
  part.ends = {End::kFlat, End::kFlat};
  const std::vector<double> squares = SquareOf(around.basis);
  const std::size_t across = squares.size();
  const auto name = [&](const char* of, std::size_t band) {
    return id + "/" + of + (bands.size() == 1 ? "" : "_" + std::to_string(band));
  };
  std::vector<Vec3> last =
      std::move(own.first);  // A band starts with the places of the one before.
  bool was_open = false;
  for (std::size_t n = 0; n < bands.size(); ++n) {
    CarriedBand& band = bands[n];
    std::vector<Vec3> points, edge;
    bool open = false;
    for (std::size_t j = 0; j < band.rows.size(); ++j) {
      const std::vector<Vec3>& row = band.rows[j];
      std::vector<Vec3> places;
      if (j == 0 && !last.empty()) {
        places = last;
      } else if (n + 1 == bands.size() && j + 1 == band.rows.size() && !own.last.empty()) {
        places = own.last;
      } else {
        for (std::size_t i = 0; i < across; ++i) {
          Vec3 place = (1.0 - squares[i]) * row[0] + squares[i] * row[1];
          for (std::size_t k = 0; k < around.heights.size(); ++k) {
            place += around.heights[k][i] * row[2 + k];
          }
          places.push_back(place);
        }
      }
      edge.insert(edge.end(), {places.back(), places.front()});
      open = open || places.front() != places.back();
      points.insert(points.end(), places.begin(), places.end());
      if (j + 1 == band.rows.size()) last = std::move(places);
    }
    band.first_patch = part.patches.size();
    // As many points as the bases ask for, all of them made here.
    part.patches.push_back({name("skin", n), *Surface::Make(around.basis, band.along, points)});
    if (open) {
      part.patches.push_back(
          {name("trailing", n), *Surface::Make(AcrossTheEdge(), band.along, edge)});
      part.edges.push_back({{name("skin", n) + ":u1", name("trailing", n) + ":u0"}, true});
      part.edges.push_back({{name("trailing", n) + ":u1", name("skin", n) + ":u0"}, true});
    } else {
      part.edges.push_back({{name("skin", n) + ":u1", name("skin", n) + ":u0"}, true});
    }
    if (n > 0) {
      part.edges.push_back({{name("skin", n - 1) + ":v1", name("skin", n) + ":v0"}, band.sharp});
      if (open && was_open) {
        part.edges.push_back(
            {{name("trailing", n - 1) + ":v1", name("trailing", n) + ":v0"}, band.sharp});
      }
    }
    was_open = open;
  }
  return part;
}

}  // namespace setuav::airframe
