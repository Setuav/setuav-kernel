#include "setuav/airframe/wing.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <utility>

#include "../core/rounding.h"
#include "carried.h"
#include "jet.h"
#include "setuav/core/fit.h"
#include "setuav/core/line.h"

namespace setuav::airframe {
namespace {

using namespace core;

// A direction or a place that changes along the span.
struct Turning {
  Jet x, y, z;

  Moving At() const { return {{x.value, y.value, z.value}, {x.first, y.first, z.first}}; }
};
Turning operator+(Turning a, Turning b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Turning operator*(Jet s, Turning a) { return {s * a.x, s * a.y, s * a.z}; }

// The leading edge of a section, its trailing edge, and for each airfoil how far a height as long
// as the chord goes; and how all that changes along the span. The surface is a sum of these.
using Frame = std::vector<Moving>;

// Between two places along the span: straight, or as the lines of the sections go, or rounding the
// corner at the second of two sections.
enum class Way { kStraight, kDrawn, kRounded };

struct Piece {
  Way way;
  std::size_t section;  // The one before it; for a rounded one that with the corner.
  double from, to;
};

class Builder {
 public:
  Builder(const Wing& wing, double tolerance, const std::string& id)
      : wing_(wing), tolerance_(tolerance), id_(id) {}

  Result<Part> Build() {
    if (auto error = Draw()) return *error;
    if (auto error = FitAirfoils()) return *error;
    Divide();
    std::vector<CarriedBand> bands;
    for (std::size_t i = 0; i < pieces_.size(); ++i) {
      if (bands.empty() || !goes_on_[i]) {
        auto band = Fit(i);
        if (!band) return band.error();
        bands.push_back(*std::move(band));
      }
    }
    Part part = Assemble(bands, around_, id_);
    for (const WingSection& section : wing_.sections) {
      const double v = side_ * section.position.y;
      if (v < pieces_.front().from) continue;
      std::size_t band = 0;
      while (v > bands[band].along.last()) ++band;
      Station station;
      station.patch = part.patches[bands[band].first_patch].id;
      station.v = v;
      station.leading_edge = At(v).front().place;
      station.chord = section.chord;
      station.twist = section.rotation.y;
      part.skeleton.stations.push_back(std::move(station));
    }
    part.skeleton.lines.emplace_back("leading_edge", EdgeLine(bands, 0));
    part.skeleton.lines.emplace_back("trailing_edge", EdgeLine(bands, 1));
    return part;
  }

 private:
  // The lines of what the sections are along the span, and the airfoils that differ.
  std::optional<Error> Draw() {
    const std::vector<WingSection>& sections = wing_.sections;
    if (sections.size() < 2) return Error{"A lifting surface needs two sections at least"};
    side_ = sections.back().position.y < sections.front().position.y ? -1.0 : 1.0;
    std::vector<LinePoint> values[kLines];
    for (std::size_t i = 0; i < sections.size(); ++i) {
      const WingSection& section = sections[i];
      if (!(section.chord > 0.0)) return Error{"A section has no chord"};
      const Vec3 place = section.position, turn = section.rotation;
      const double of[kLines] = {place.x, place.x + section.chord, place.z, turn.x, turn.y, turn.z};
      const bool smooth = section.smooth && i > 0 && i + 1 < sections.size();
      for (int k = 0; k < kLines; ++k) {
        values[k].push_back({side_ * place.y, of[k], smooth, std::nullopt, std::nullopt});
      }
      auto known = std::find(airfoils_.begin(), airfoils_.end(), section.airfoil);
      airfoil_of_.push_back(static_cast<std::size_t>(known - airfoils_.begin()));
      if (known == airfoils_.end()) airfoils_.push_back(section.airfoil);
    }
    for (std::vector<LinePoint>& points : values) {
      auto line = Line::Make(std::move(points));
      if (!line) return line.error();
      lines_.push_back(*std::move(line));
    }
    return std::nullopt;
  }

  // The heights of all airfoils over one basis around the section.
  std::optional<Error> FitAirfoils() {
    double longest = 0.0;
    for (const WingSection& section : wing_.sections) longest = std::max(longest, section.chord);
    const std::vector<double> tolerances(airfoils_.size(), 0.5 * tolerance_ / longest);
    const auto heights = FitTogether(
        [&](double u, std::span<Moving> all) {
          for (std::size_t k = 0; k < all.size(); ++k) {
            const Passing at = airfoils_[k].At(side_ * u);
            all[k] = {{0.0, at.value, 0.0}, {0.0, side_ * at.along, 0.0}};
          }
        },
        tolerances, {-1.0, 0.0, 1.0});
    if (!heights) return heights.error();
    around_ = Around{heights->front().basis(), {}};
    double all = 0.0;
    for (const Curve& curve : *heights) {
      double most = 0.0;
      around_.heights.emplace_back();
      for (Vec3 point : curve.points()) {
        around_.heights.back().push_back(point.y);
        most = std::max(most, std::abs(point.y));
      }
      // One that closes at the trailing edge does so to the last digit.
      const Airfoil& airfoil = airfoils_[around_.heights.size() - 1];
      if (airfoil.At(-1.0).value == airfoil.At(1.0).value) {
        around_.heights.back().back() = around_.heights.back().front();
      }
      all += most;
    }
    // Half of the tolerance is left for the way along the span: a place lies between the edges,
    // and goes from there by the heights.
    along_.assign(2, 0.25 * tolerance_);
    along_.insert(along_.end(), airfoils_.size(), 0.25 * tolerance_ / all);
    most_ = all;
    return std::nullopt;
  }

  bool IsStraight(std::size_t span) const {
    const auto smooth = [&](std::size_t i) {
      return i > 0 && i + 1 < wing_.sections.size() && wing_.sections[i].smooth;
    };
    return !smooth(span) && !smooth(span + 1);
  }

  // The frame that the lines give at `v`, between the section `span` and the next.
  Frame DrawnAt(std::size_t span, double v) const {
    const WingSection &a = wing_.sections[span], &b = wing_.sections[span + 1];
    const double from = side_ * a.position.y, to = side_ * b.position.y;
    const auto line = [&](int k) {
      const Passing at = lines_[k].At(Pace{v}, v == to);
      return Jet{at.value, at.along, 0.0};
    };
    const auto turned = [&](int k) {
      const Jet angle = std::numbers::pi / 180.0 * line(k);
      return std::pair(Cos(angle), Sin(angle));
    };
    const Jet chord = line(1) - line(0), pivot = wing_.pivot * chord;
    const auto [cr, sr] = turned(3);
    const auto [cp, sp] = turned(4);
    const auto [cy, sy] = turned(5);
    const Turning back{cp * cy, cp * sy, Jet(0.0) - sp};
    const Turning up{cy * sp * cr + sy * sr, sy * sp * cr - cy * sr, cp * cr};
    const Turning place{line(0) + pivot, Jet{side_ * v, side_, 0.0}, line(2)};
    Frame frame(2 + airfoils_.size());
    frame[0] = (place + (Jet(0.0) - pivot) * back).At();
    frame[1] = (place + (chord - pivot) * back).At();
    // A straight way between two sections is one between these scaled by their chords.
    const Jet way = Jet{v - from, 1.0, 0.0} / Jet(to - from);
    const Jet first = (Jet(1.0) - way) * a.chord, last = way * b.chord,
              share = last / (first + last);
    for (const auto& [section, part] :
         {std::pair(span, Jet(1.0) - share), std::pair(span + 1, share)}) {
      Moving& height = frame[2 + airfoil_of_[section]];
      const Moving own = (part * chord * up).At();
      height = {height.place + own.place, height.along + own.along};
    }
    return frame;
  }

  Frame AtSpan(std::size_t span, double v) const {
    if (!IsStraight(span)) return DrawnAt(span, v);
    const double from = side_ * wing_.sections[span].position.y;
    const double to = side_ * wing_.sections[span + 1].position.y;
    const Frame a = DrawnAt(span, from), b = DrawnAt(span, to);
    const double way = (v - from) / (to - from);
    Frame frame;
    for (std::size_t k = 0; k < a.size(); ++k) {
      const Vec3 all = b[k].place - a[k].place;
      const Vec3 place = v == to ? b[k].place : a[k].place + way * all;
      frame.push_back({place, 1.0 / (to - from) * all});
    }
    return frame;
  }

  // How far to either side the corner at a section is rounded: no farther than half of the way to
  // the next one.
  double Reach(std::size_t section) const {
    const auto far = [&](std::size_t other) {
      return 0.5 * std::abs(wing_.sections[other].position.y - wing_.sections[section].position.y);
    };
    return std::min({wing_.sections[section].rounding, far(section - 1), far(section + 1)});
  }

  Frame AtPiece(const Piece& piece, double v) const {
    if (piece.way != Way::kRounded) return AtSpan(piece.section, v);
    const double corner = side_ * wing_.sections[piece.section].position.y;
    const double reach = Reach(piece.section), from = corner - reach, all = 2.0 * reach;
    const Frame a = AtSpan(piece.section - 1, from), b = AtSpan(piece.section, corner + reach);
    const double t = (v - from) / all, s = 1.0 - t;
    Frame frame;
    for (std::size_t k = 0; k < a.size(); ++k) {
      const Vec3 rise = b[k].place - a[k].place;
      const Vec3 leaves = all * a[k].along, comes = all * b[k].along;
      frame.push_back({a[k].place + (t * t * (3.0 - 2.0 * t)) * rise + (t * s * s) * leaves -
                           (t * t * s) * comes,
                       1.0 / all *
                           ((6.0 * t * s) * rise + (s * (1.0 - 3.0 * t)) * leaves -
                            (t * (2.0 - 3.0 * t)) * comes)});
    }
    return frame;
  }

  // How far the direction of the surface along the span leaps from one frame to another.
  double Leap(const Frame& a, const Frame& b) const {
    double edges = 0.0, heights = 0.0;
    for (std::size_t k = 0; k < a.size(); ++k) {
      double& most = k < 2 ? edges : heights;
      most = std::max(most, Length(b[k].along - a[k].along));
    }
    return edges + most_ * heights;
  }

  // The pieces of the span, and whether each goes on smoothly in the patch of the one before it.
  void Divide() {
    const std::vector<WingSection>& sections = wing_.sections;
    const auto v_of = [&](std::size_t i) { return side_ * sections[i].position.y; };
    const double begins = wing_.begins ? side_ * *wing_.begins : v_of(0);
    const auto add = [&](Piece piece, bool goes_on) {
      if (!(piece.to > begins)) return;
      goes_on_.push_back(goes_on && !pieces_.empty());
      piece.from = std::max(piece.from, begins);
      pieces_.push_back(piece);
    };
    double from = v_of(0);
    bool goes_on = false;
    for (std::size_t span = 0; span + 1 < sections.size(); ++span) {
      const Way way = IsStraight(span) ? Way::kStraight : Way::kDrawn;
      const std::size_t next = span + 1;
      const double to = v_of(next);
      if (next + 1 == sections.size()) {
        add({way, span, from, to}, goes_on);
        break;
      }
      const double reach = Reach(next);
      const double leap = Leap(AtSpan(span, to), AtSpan(next, to));
      // The curve of a rounded corner passes it by a quarter of what the leap makes over its reach.
      if (!sections[next].smooth && 0.25 * reach * leap > tolerance_) {
        // Two rounded corners may have nothing between them but what these four steps lose: how
        // far apart their sections are, either end, and the way between these.
        const double lost = Rounding(4) * std::max(std::abs(from), std::abs(to));
        const bool meets = to - reach - from <= lost;
        if (!meets) add({way, span, from, to - reach}, goes_on);
        add({Way::kRounded, next, meets ? from : to - reach, to + reach}, false);
        from = to + reach;
        goes_on = false;
        continue;
      }
      add({way, span, from, to}, goes_on);
      from = to;
      const auto own = airfoil_of_[next];
      goes_on = sections[next].smooth && airfoil_of_[span] == own && airfoil_of_[next + 1] == own;
    }
  }

  // The band of patches from the piece `first` on.
  Result<CarriedBand> Fit(std::size_t first) const {
    std::vector<std::pair<Basis, std::vector<std::vector<Vec3>>>> parts;
    std::size_t last = first;
    while (last + 1 < pieces_.size() && goes_on_[last + 1]) ++last;
    CarriedBand band{*Basis::Make(1, {0.0, 0.0, 1.0, 1.0}), {}, true, 0};
    const Piece &start = pieces_[first], &end = pieces_[last];
    if (first > 0) {
      const Piece& before = pieces_[first - 1];
      band.sharp = start.way != Way::kRounded && before.way != Way::kRounded &&
                   Leap(AtPiece(before, start.from), AtPiece(start, start.from)) > 0.0;
    }
    const auto rows_of = [](const Frame& frame) {
      std::vector<Vec3> row;
      for (const Moving& one : frame) row.push_back(one.place);
      return row;
    };
    if (start.way == Way::kStraight) {
      band.along = *Basis::Make(1, {start.from, start.from, start.to, start.to});
      band.rows = {rows_of(AtPiece(start, start.from)), rows_of(AtPiece(start, start.to))};
      return band;
    }
    // Where two pieces meet the knot counts twice, and the place there follows from the control
    // points beside it.
    std::vector<double> knots(4, start.from);
    for (std::size_t i = first; i <= last; ++i) {
      const Piece& piece = pieces_[i];
      bool crosses = false;
      const auto curves = FitTogether(
          [&](double v, std::span<Moving> all) {
            const Frame frame = AtPiece(piece, v);
            std::copy(frame.begin(), frame.end(), all.begin());
            crosses = crosses || !(lines_[1].At(v) > lines_[0].At(v));
          },
          along_, {piece.from, piece.to});
      if (crosses) return Error{"The leading and the trailing edge cross between two sections"};
      if (!curves) return curves.error();
      const std::vector<double> breaks = curves->front().basis().Breaks();
      if (i > first) knots.insert(knots.end(), 2, piece.from);
      knots.insert(knots.end(), breaks.begin() + 1, breaks.end() - 1);
      const std::size_t size = curves->front().points().size();
      for (std::size_t j = i == first ? 0 : 1; j < size - (i == last ? 0 : 1); ++j) {
        band.rows.emplace_back();
        for (const Curve& curve : *curves) band.rows.back().push_back(curve.points()[j]);
      }
    }
    knots.insert(knots.end(), 4, end.to);
    auto along = Basis::Make(3, std::move(knots));
    if (!along) return along.error();
    band.along = *std::move(along);
    band.rows.front() = rows_of(AtPiece(start, start.from));
    band.rows.back() = rows_of(AtPiece(end, end.to));
    return band;
  }

  Frame At(double v) const {
    std::size_t i = 0;
    while (i + 1 < pieces_.size() && v > pieces_[i].to) ++i;
    return AtPiece(pieces_[i], v);
  }

  // The way of one of the edges, over all bands.
  static Curve EdgeLine(const std::vector<CarriedBand>& bands, std::size_t which) {
    std::vector<double> knots(1, bands.front().along.first());
    std::vector<Vec3> points{bands.front().rows.front()[which]};
    for (const CarriedBand& band : bands) {
      const std::vector<double>& own = band.along.knots();
      if (band.along.degree() == 1) {
        const Vec3 from = band.rows.front()[which], all = band.rows.back()[which] - from;
        knots.insert(knots.end(), 3, own.front());
        points.insert(points.end(), {from + 1.0 / 3.0 * all, from + 2.0 / 3.0 * all, from + all});
        continue;
      }
      knots.insert(knots.end(), own.begin() + 1, own.end() - 4);
      for (std::size_t j = 1; j < band.rows.size(); ++j) points.push_back(band.rows[j][which]);
    }
    knots.insert(knots.end(), 4, bands.back().along.last());
    // Bases that fit their points one by one do so together.
    return *Curve::Make(*Basis::Make(3, std::move(knots)), std::move(points));
  }

  // The leading and the trailing edge, the height, the roll, the twist and the yaw.
  static constexpr int kLines = 6;

  const Wing& wing_;
  double tolerance_;
  std::string id_;
  double side_ = 1.0;  // Along +y or -y.
  std::vector<Line> lines_;
  std::vector<Airfoil> airfoils_;
  std::vector<std::size_t> airfoil_of_;  // By section.
  Around around_{*Basis::Make(1, {0.0, 0.0, 1.0, 1.0}), {}};
  std::vector<double> along_;  // How near the parts of a frame have to be.
  double most_ = 0.0;          // The heights of all airfoils together, where they are highest.
  std::vector<Piece> pieces_;
  std::vector<bool> goes_on_;
};

}  // namespace

Result<Part> BuildWing(const Wing& wing, double tolerance, const std::string& id) {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  return Builder(wing, tolerance, id).Build();
}

}  // namespace setuav::airframe
