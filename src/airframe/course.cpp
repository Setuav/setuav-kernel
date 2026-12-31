#include "course.h"

#include <algorithm>
#include <iterator>
#include <set>

namespace setuav::airframe {

using namespace core;

Pace Course::Span::At(double v) const {
  const double length = end - start, all = to - from, t = (v - from) / all;
  const double first = square_start ? 0.0 : all, last = square_end ? 0.0 : all;
  const double cube = first + last - 2.0 * length, square = 3.0 * length - 2.0 * first - last;
  const auto bend = [&](double at) { return (2.0 * square + 6.0 * at * cube) / (all * all); };
  if (v == from) return {start, square_start ? 0.0 : 1.0, bend(0.0)};
  if (v == to) return {end, square_end ? 0.0 : 1.0, bend(1.0)};
  return {start + t * (first + t * (square + t * cube)),
          (first + t * (2.0 * square + 3.0 * t * cube)) / all, bend(t)};
}

Result<Course> Course::Along(std::span<const Line* const> lines, std::span<const double> cuts) {
  std::set<double> stations(cuts.begin(), cuts.end()), corners, square;
  for (const Line* line : lines) {
    const std::vector<LinePoint>& points = line->points();
    if (points.front().x != lines[0]->points().front().x ||
        points.back().x != lines[0]->points().back().x) {
      return Error{"The lines of a body start and end at the same places"};
    }
    for (std::size_t i = 0; i < points.size(); ++i) {
      stations.insert(points[i].x);
      const bool is_end = i == 0 || i + 1 == points.size();
      if (!points[i].smooth && !is_end) corners.insert(points[i].x);
      if (line->Square(i)) square.insert(points[i].x);
    }
  }
  Course course;
  double v = *stations.begin();
  for (auto next = stations.begin(); std::next(next) != stations.end(); ++next) {
    const double start = *next, end = *std::next(next);
    const bool from = square.contains(start), to = square.contains(end);
    // It runs evenly at a plain end, and from standing still to that takes twice as long.
    const double after = v + (from || to ? 2.0 : 1.0) * (end - start);
    const bool cut = std::find(cuts.begin(), cuts.end(), start) != cuts.end();
    if (course.spans_.empty() || corners.contains(start) || from || cut) {
      course.bands_.push_back({{v}});
      course.sharp_.push_back(corners.contains(start));
    }
    course.bands_.back().at.push_back(after);
    course.spans_.push_back({start, end, from, to, v, after});
    v = after;
  }
  return course;
}

Course::Place Course::At(std::size_t band, double v) const {
  const auto own = std::find_if(spans_.begin(), spans_.end(), [&](const Span& span) {
    return v < span.to || (v == span.to && v == bands_[band].at.back());
  });
  return {own->At(v), v == own->to};
}

Course::Mark Course::Of(double x) const {
  const auto span =
      std::find_if(spans_.begin(), spans_.end(), [&](const Span& own) { return x <= own.end; });
  const double v = x == span->start ? span->from : span->to;
  std::size_t band = 0;
  while (v > bands_[band].at.back()) ++band;
  return {band, v};
}

}  // namespace setuav::airframe
