#include "ending.h"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace setuav::airframe {

using namespace core;

namespace {

// How far inwards and outwards a dome opens at its rim at most.
constexpr double kInwards = -1.0, kOutwards = 10.0;

// How long the handles of a cubic are that stands for `angle` of a circle of radius 1.
double HandleFor(double angle) { return 4.0 / 3.0 * std::tan(0.25 * angle); }

// How far that cubic leaves the circle (Goldapp, Approximation of Circular Arcs by Cubic
// Polynomials, Computer Aided Geometric Design 8, 1991).
double OffCircle(double angle) {
  const double sine = std::sin(0.25 * angle), cosine = std::cos(0.25 * angle);
  return 2.0 / 27.0 * std::pow(sine, 6) / (cosine * cosine);
}

}  // namespace

// So fast that the spoke from the tip, that much steeper, lies in the plane that touches the skin.
double OpeningAt(const Rib::Place& rim, Vec3 tip) {
  const Vec3 normal = Cross(rim.u, rim.v), spoke = rim.place - tip;
  const double back = -normal.x * spoke.x, out = normal.y * spoke.y + normal.z * spoke.z;
  if (out > 0.0) return back / out;
  return back > 0.0 ? kOutwards : back < 0.0 ? kInwards : 0.0;
}

bool Opens(double opening) { return kInwards <= opening && opening <= kOutwards; }

std::vector<Vec3> DomeTo(Vec3 rim, Vec3 tip, double opening) {
  opening = std::clamp(opening, kInwards, kOutwards);
  // The straighter back the skin runs, the nearer to a quarter of an ellipse; else a cubic by the
  // distance from the tip. Neither passes the tip.
  const double quarter = HandleFor(0.5 * std::numbers::pi);
  const double blunt = std::clamp(1.0 - 3.0 * opening, 0.0, 1.0);
  const double reach = blunt > 0.0 ? 1.0 - (1.0 - quarter) * blunt : 1.0 / (3.0 * opening);
  const double by_tip = (1.0 - blunt) / 3.0 + blunt * quarter, by_rim = 1.0 - opening * reach;
  const Vec3 spoke = rim - tip;
  return {tip, tip + Vec3{0.0, by_tip * spoke.y, by_tip * spoke.z},
          tip + Vec3{(1.0 - reach) * spoke.x, by_rim * spoke.y, by_rim * spoke.z}};
}

double Ball::Deep(const Rib& rib, double v) const {
  const Rib::Place on = rib.At(v);
  return Dot(on.place - at, inwards) - radius * (1.0 + Dot(on.Normal(), inwards));
}

std::optional<double> Ball::Touch(const Rib& rib, const std::vector<double>& stops) const {
  double low = from, off_low = Deep(rib, from);
  for (std::size_t i = 1; i < stops.size(); ++i) {
    double high = from == stops.front() ? stops[i] : stops[stops.size() - 1 - i];
    double off_high = Deep(rib, high);
    if (off_high < 0.0) {
      low = high;
      off_low = off_high;
      continue;
    }
    double nearest = off_high < -off_low ? high : low, least = std::min(off_high, -off_low);
    // A chord between places on both sides of it, which halves the value at one that stays (the
    // Illinois rule; Dowell and Jarratt, A Modified Regula Falsi Method, BIT 11, 1971).
    for (int stays = 0; least > 0.0;) {
      const double chord = low - off_low * (high - low) / (off_high - off_low);
      if (!(std::min(low, high) < chord && chord < std::max(low, high))) break;
      const double off = Deep(rib, chord);
      if (std::abs(off) < least) {
        nearest = chord;
        least = std::abs(off);
      }
      if (off < 0.0) {
        low = chord;
        off_low = off;
        if (stays < 0) off_high *= 0.5;
        stays = -1;
      } else {
        high = chord;
        off_high = off;
        if (stays > 0) off_low *= 0.5;
        stays = 1;
      }
    }
    return nearest;
  }
  return std::nullopt;
}

double Ball::AngleAt(const Rib& rib, double v) const {
  const Vec3 normal = rib.At(v).Normal();
  return std::atan2(Length(Cross(inwards, normal)), -Dot(inwards, normal));
}

Arcs Ball::ArcsTo(const Rib& rib, double v, int count) const {
  const Rib::Place on = rib.At(v);
  const Vec3 normal = on.Normal(), middle = on.place - radius * normal;
  Arcs arcs{v, {}, Unit(normal - Dot(normal, inwards) * inwards)};
  const double angle = AngleAt(rib, v) / count, handle = HandleFor(angle);
  // The end of a handle that leaves the circle at `turn`.
  const auto by = [&](double turn, double length) {
    const double sine = std::sin(turn), cosine = std::cos(turn);
    return middle - radius * (cosine - length * sine) * inwards +
           radius * (sine + length * cosine) * arcs.out;
  };
  arcs.points.push_back(by(0.0, 0.0));
  for (int i = 0; i < count; ++i) {
    arcs.points.push_back(by(i * angle, handle));
    arcs.points.push_back(by((i + 1) * angle, -handle));
  }
  arcs.points.push_back(on.place);
  return arcs;
}

Arcs Tightened(Arcs arcs, Vec3 tip) {
  const Vec3 on = arcs.points.back(), out = arcs.out;
  const double whole = Dot(on - arcs.points.front(), out);
  // From the skin to the tip as seen along the body, in place of straight inwards.
  const Vec3 way = tip - arcs.points.front() - whole * out;
  for (std::size_t i = 0; i < arcs.points.size(); ++i) {
    const double in = Dot(on - arcs.points[i], out);
    // Where they leave the skin they are as far in as before, so they stay in the plane that
    // touches it; else they are as much of the way in.
    const double reach = i + 2 == arcs.points.size() ? -Dot(way, out) : whole;
    arcs.points[i] += in * out + (in / reach) * way;
  }
  return arcs;
}

int ArcsWithin(double tolerance, double radius, double angle) {
  int count = 1;
  while (radius * OffCircle(angle / count) > tolerance) ++count;
  return count;
}

Arcs Meeting(const Arcs& a, const Arcs& b, bool corner) {
  Arcs meeting{0.5 * (a.v + b.v), {}, Unit(a.out + b.out)};
  const double both = Dot(a.out, b.out), room = 1.0 - both * both;
  for (std::size_t i = 0; i < a.points.size(); ++i) {
    Vec3 place = 0.5 * (a.points[i] + b.points[i]);
    if (corner && room > 0.0) {
      const double by_a = Dot(a.points[i] - place, a.out), by_b = Dot(b.points[i] - place, b.out);
      place = place + ((by_a - both * by_b) / room) * a.out + ((by_b - both * by_a) / room) * b.out;
    }
    meeting.points.push_back(place);
  }
  return meeting;
}

}  // namespace setuav::airframe
