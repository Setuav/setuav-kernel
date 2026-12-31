#include "setuav/airframe/blended_body.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <optional>
#include <utility>

#include "../core/root.h"
#include "carried.h"
#include "course.h"
#include "setuav/core/fit.h"

namespace setuav::airframe {
namespace {

using namespace core;

// What shapes the body between its lines, as it was before there was a kernel. The ends of the
// curve from the middle to the wing hold their directions over this part of the way together; the
// middle has the least share of it at 0 % fullness and the most at 100 %.
constexpr double kHeld = 0.4, kLeastShare = 0.1, kMostShare = 0.9;
// The height of an edge, where the top meets the bottom, goes over in such a curve too.
constexpr double kEdgeFullness = 50.0;

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
constexpr Vec3 kUnknown{kNone, kNone, kNone};

// A number that changes along `u` and along `v`.
struct Both {
  double value = 0.0, u = 0.0, v = 0.0, uv = 0.0;
};
Both operator+(Both a, Both b) { return {a.value + b.value, a.u + b.u, a.v + b.v, a.uv + b.uv}; }
Both operator-(Both a, Both b) { return {a.value - b.value, a.u - b.u, a.v - b.v, a.uv - b.uv}; }
Both operator*(Both a, Both b) {
  return {a.value * b.value, a.u * b.value + a.value * b.u, a.v * b.value + a.value * b.v,
          a.uv * b.value + a.u * b.v + a.v * b.u + a.value * b.uv};
}
Both Number(double value) { return {value, 0.0, 0.0, 0.0}; }
Both AlongU(double value, double way) { return {value, way, 0.0, 0.0}; }
Both AlongV(double value, double way) { return {value, 0.0, way, 0.0}; }

// How much of the middle a side still has on its way out, from 1 to 0, and how much of the way that
// the wing goes on in, each with how it changes over the whole way.
struct Blend {
  Passing kept, onward;
};

// A Bézier curve of degree five that starts and ends straight, over how far out it is.
class Curved {
 public:
  explicit Curved(double fullness) {
    const double share = kLeastShare + (kMostShare - kLeastShare) * fullness / 100.0;
    first_ = kHeld * share;
    last_ = kHeld * (1.0 - share);
  }

  Blend At(double out) const {
    const std::array places{0.0, first_, 2.0 * first_, 1.0 - 2.0 * last_, 1.0 - last_, 1.0};
    const double t = RootOf(
        [&](double at) { return Sloped{Value(places, at) - out, Way(places, at)}; }, 0.0, 1.0, out);
    const double per = 1.0 / Way(places, t);
    const std::array kept{1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
    const std::array onward{0.0, 0.0, 0.0, -2.0 * last_, -last_, 0.0};
    return {{Value(kept, t), per * Way(kept, t)}, {Value(onward, t), per * Way(onward, t)}};
  }

  // Where the middle of the curve is, which has as much of the one end as of the other.
  double Middle() const { return (16.0 + 25.0 * (first_ - last_)) / 32.0; }

 private:
  static double Value(const std::array<double, 6>& c, double t) {
    const double s = 1.0 - t;
    const double one = s * (s * (s * c[0] + 5.0 * t * c[1]) + 10.0 * t * t * c[2]);
    const double two = t * (t * (t * c[5] + 5.0 * s * c[4]) + 10.0 * s * s * c[3]);
    return s * s * one + t * t * two;
  }
  static double Way(const std::array<double, 6>& c, double t) {
    const double s = 1.0 - t;
    const double ends = s * s * s * s * (c[1] - c[0]) + t * t * t * t * (c[5] - c[4]);
    const double inner = s * s * (c[2] - c[1]) + t * t * (c[4] - c[3]);
    return 5.0 * (ends + s * t * (4.0 * inner + 6.0 * s * t * (c[3] - c[2])));
  }

  double first_, last_;
};

// What a section of the wing has at one of its ends or at a place around it: where it is, and how
// far it would go on over the whole way out.
struct OfWing {
  Both x, y, z, x_on, z_on;
};

// All that does not change along `v` at a place around the body.
struct OnSection {
  Both share;   // Of the way from the front to the rear edge.
  Both height;  // Of the middle.
  OfWing wing;
  bool above;
};

// All that does not change along `u` at a place on the way out.
struct OnWay {
  Both out, front, rear;
  std::pair<Both, Both> top, bottom, edge;
};

class Shape {
 public:
  static Result<Shape> Of(const BlendedBody& body) {
    const auto begins = [](const Line& line) { return line.points().front(); };
    const auto ends = [](const Line& line) { return line.points().back(); };
    if (begins(body.top).x != begins(body.bottom).x || ends(body.top).x != ends(body.bottom).x) {
      return Error{"The lines of a body start and end at the same places"};
    }
    if (begins(body.front).x != 0.0 || begins(body.rear).x != 0.0) {
      return Error{"The edges of a body start in its middle"};
    }
    const Basis& around = body.wing.section.basis();
    if (around != body.wing.way.basis() || around.first() != -1.0 || around.last() != 1.0) {
      return Error{"The section of a wing runs from -1 to 1"};
    }
    for (double fullness : {body.top_fullness, body.bottom_fullness}) {
      if (!(fullness >= 0.0 && fullness <= 100.0)) return Error{"A fullness is from 0 to 100 %"};
    }
    return Shape(body);
  }

  const BlendedBody& body() const { return *body_; }
  // Whether its nose is cut: a flat that runs into the leading edge of the wing.
  bool cut() const { return cut_; }

  // The places around one side of the middle where one of its lines has a point, from the leading
  // edge on, and whether it has a corner there.
  struct Mark {
    double u, x;
    bool corner;
  };
  const std::vector<Mark>& Marks(bool above) const { return above ? above_ : below_; }

  // Where around it, from 0 at the leading edge to 1 at the trailing one, its middle has `x`.
  double AroundTo(double x) const {
    const double nose = body_->top.points().front().x;
    return ToShare((x - nose) / (body_->top.points().back().x - nose));
  }
  // Where it goes on into `u` of the wing.
  double AroundFrom(double u) const { return std::copysign(ToShare(u * u), u); }

  // Around the body at `u` of its upper or lower side; as the piece of the line `before` it ends.
  Result<OnSection> AroundAt(bool above, double u, bool before) const {
    const double from = std::abs(u), way = above ? 1.0 : -1.0;
    OnSection at{{}, {}, WingAt(u), above};
    const Line &own = above ? body_->top : body_->bottom,
               &other = above ? body_->bottom : body_->top;
    const double nose = own.points().front().x, length = own.points().back().x - nose;
    const double square = from * from;
    // The square of the way around makes a round nose smooth, that of the rest a round tail, all
    // the way out to the wing.
    const double share = round_ ? square * (2.0 - square) : square;
    Pace pace{nose + share * length, length * (round_ ? 4.0 * from * (1.0 - square) : 2.0 * from),
              length * (round_ ? 4.0 - 12.0 * square : 2.0)};
    for (const Mark& mark : Marks(above)) {
      if (mark.u == from) pace.x = mark.x;
    }
    const Passing height = own.At(pace, before);
    const bool inside = pace.x > nose && pace.x < nose + length;
    if (inside && !((height.value - other.At(pace.x)) * way > 0.0)) {
      return Error{"The top line is not over the bottom line at " + Text(pace.x) + " mm"};
    }
    at.height = AlongU(height.value, way * height.along);
    at.share = AlongU(share, way * pace.first / length);
    return at;
  }

  // At `out` of the way to the wing, which grows by `grows` along `v`.
  Result<OnWay> AcrossAt(double out, double grows, Passing front, Passing rear) const {
    if (!(rear.value > front.value)) {
      return Error{"The edges of the body cross on its way to the wing, " +
                   Text(out * body_->front.points().back().x) + " mm from the middle"};
    }
    const auto of = [&](const Curved& curved) {
      const Blend blend = curved.At(out);
      return std::pair(AlongV(blend.kept.value, grows * blend.kept.along),
                       AlongV(blend.onward.value, grows * blend.onward.along));
    };
    return OnWay{AlongV(out, grows),
                 AlongV(front.value, front.along),
                 AlongV(rear.value, rear.along),
                 of(Curved(body_->top_fullness)),
                 of(Curved(body_->bottom_fullness)),
                 of(Curved(kEdgeFullness))};
  }

  SurfacePoint Place(const OnSection& around, const OnWay& across) const {
    const auto& [kept, onward] = around.above ? across.top : across.bottom;
    const OfWing& wing = around.wing;
    const Both share = around.share;
    const Both chord = across.rear - across.front, one = Number(1.0);
    // How far the wing's place is behind that share of its chord, and so on.
    const auto beside = [&](Both OfWing::* x) {
      return wing.*x - front_.*x - around.share * (rear_.*x - front_.*x);
    };
    const Both x = across.front + share * chord + (one - kept) * beside(&OfWing::x) +
                   onward * beside(&OfWing::x_on);
    Both z = wing.z + kept * (around.height - wing.z) + onward * wing.z_on;
    // Near an edge both sides come to the height of that.
    const Both late = across.edge.first - kept, more = across.edge.second - onward;
    const auto meet = [&](const OfWing& edge, double middle, Both part) {
      return (late * (Number(middle) - edge.z) + more * edge.z_on) * (part * part * part);
    };
    z = z + meet(front_, nose_, one - share) + meet(rear_, tail_, share);
    if (around.share.value == 0.0 || around.share.value == 1.0) {
      // At an edge, by how far it is from there: the same to the last digit from both sides.
      const bool ahead = around.share.value == 0.0;
      const OfWing& edge = ahead ? front_ : rear_;
      const Both middle = Number(ahead ? nose_ : tail_), aside = wing.z - edge.z;
      const Both own = edge.z + across.edge.first * (middle - edge.z) +
                       across.edge.second * edge.z_on + aside +
                       kept * ((around.height - middle) - aside) + onward * (wing.z_on - edge.z_on);
      z = {own.value, z.u, own.v, z.uv};
    }
    const Both y = across.out * wing.y;
    SurfacePoint point;
    point.place = {x.value, y.value, z.value};
    point.u = {x.u, y.u, z.u};
    point.v = {x.v, y.v, z.v};
    point.uv = {x.uv, y.uv, z.uv};
    return point;
  }

  static std::string Text(double number) {
    char text[32];
    std::snprintf(text, sizeof text, "%.4g", number);
    return text;
  }

 private:
  explicit Shape(const BlendedBody& body) : body_(&body) {
    const std::vector<LinePoint>&top = body.top.points(), &bottom = body.bottom.points();
    cut_ = top.front().value != bottom.front().value;
    round_ = body.top.Square(top.size() - 1) || body.bottom.Square(bottom.size() - 1);
    nose_ = 0.5 * (top.front().value + bottom.front().value);
    tail_ = 0.5 * (top.back().value + bottom.back().value);
    front_ = WingAt(0.0);
    const OfWing under = WingAt(-1.0), over = WingAt(1.0);
    const Both half = Number(0.5);
    const auto mean = [&](Both OfWing::* of) {
      return Number((half * (under.*of + over.*of)).value);
    };
    rear_ = {mean(&OfWing::x), mean(&OfWing::y), mean(&OfWing::z), mean(&OfWing::x_on),
             mean(&OfWing::z_on)};
    for (Both OfWing::* of : {&OfWing::x, &OfWing::y, &OfWing::z, &OfWing::x_on, &OfWing::z_on}) {
      front_.*of = Number((front_.*of).value);
    }
    for (bool above : {false, true}) {
      const std::vector<LinePoint>& points = above ? top : bottom;
      std::vector<Mark>& marks = above ? above_ : below_;
      for (std::size_t i = 0; i < points.size(); ++i) {
        const bool first = i == 0, last = i + 1 == points.size();
        marks.push_back({AroundTo(points[i].x), points[i].x, !first && !last && !points[i].smooth});
      }
    }
  }

  // The share of the chord there is the square of the wing's own `u`.
  double ToShare(double share) const {
    return std::sqrt(round_ ? 1.0 - std::sqrt(1.0 - share) : share);
  }

  // `curve` of the wing where the body has `u`, and how it changes with that.
  CurvePoint Own(const Curve& curve, double u) const {
    if (!round_) return curve.At(u);
    const double root = std::sqrt(2.0 - u * u), per = 2.0 * (1.0 - u * u) / root;
    CurvePoint at = curve.At(std::clamp(u * root, -1.0, 1.0));
    at.first = per * at.first;
    return at;
  }

  OfWing WingAt(double u) const {
    const CurvePoint at = Own(body_->wing.section, u), way = Own(body_->wing.way, u);
    // The way that the wing goes on in, by how far out that leads.
    const Both y = AlongU(at.place.y, at.first.y);
    const double per = 1.0 / way.place.y;
    const auto onward = [&](double along, double turns) {
      return AlongU(along * per, (turns - along * per * way.first.y) * per) * y;
    };
    return {AlongU(at.place.x, at.first.x), y, AlongU(at.place.z, at.first.z),
            onward(way.place.x, way.first.x), onward(way.place.z, way.first.z)};
  }

  const BlendedBody* body_;
  bool cut_ = false, round_ = false;  // Its nose, and its tail.
  double nose_ = 0.0, tail_ = 0.0;    // How high it is there in the middle.
  OfWing front_, rear_;               // The edges of the wing.
  std::vector<Mark> below_, above_;
};

class Builder {
 public:
  Builder(const Shape& shape, double tolerance, const std::string& id)
      : shape_(shape), tolerance_(tolerance) {
    part_.id = id;
  }

  Result<Part> Build() {
    const Line *front = &shape_.body().front, *rear = &shape_.body().rear;
    const std::array lines{front, rear};
    auto course = Course::Along(lines);
    if (!course) return course.error();
    course_ = *std::move(course);
    if (auto error = MeetsWing()) return *error;
    Divide();
    auto half = FitPatches(
        strips_, course_.bands(), [this](std::size_t band, double v) { return At(band, v); },
        tolerance_);
    if (error_) return *error_;
    if (!half) return half.error();
    Put(*std::move(half), front->After(0)->value == 0.0 && rear->After(0)->value == 0.0);
    Name();
    Draw();
    return std::move(part_);
  }

 private:
  std::optional<Error> MeetsWing() const {
    const Curve& section = shape_.body().wing.section;
    const Vec3 nose = section.At(0.0).place;
    const double tail = 0.5 * (section.At(-1.0).place.x + section.At(1.0).place.x);
    for (const auto& [line, x] :
         {std::pair(&shape_.body().front, nose.x), std::pair(&shape_.body().rear, tail)}) {
      if (!(std::abs(line->points().back().value - x) <= tolerance_)) {
        return Error{"The edges of a body end at those of its wing"};
      }
    }
    return std::nullopt;
  }

  // The strips from the lower side of the trailing edge to its upper one. They end at the leading
  // edge and where a line of the middle has a corner.
  void Divide() {
    const std::vector<double> knots = shape_.body().wing.section.basis().Breaks();
    for (bool above : {false, true}) {
      std::map<double, bool> places{{0.0, true}, {1.0, true}};  // Whether a strip ends there.
      for (double u : knots) {
        if (u != 0.0 && (u > 0.0) == above) {
          places.emplace(std::abs(shape_.AroundFrom(u)), false);
        }
      }
      for (const Shape::Mark& mark : shape_.Marks(above)) {
        places[mark.u] = places[mark.u] || mark.corner;
      }
      std::vector<std::vector<double>> strips;
      for (const auto& [from, ends] : places) {
        const double u = above ? from : -from;
        if (!strips.empty()) strips.back().push_back(u);
        if (ends && from < 1.0) strips.push_back({u});
      }
      if (!above) {
        for (std::vector<double>& strip : strips) std::reverse(strip.begin(), strip.end());
        std::reverse(strips.begin(), strips.end());
        seam_ = strips.size();
      }
      strips_.insert(strips_.end(), strips.begin(), strips.end());
    }
    around_.resize(strips_.size());
  }

  const OnSection& AroundAt(std::size_t strip, double u) {
    const auto [found, is_new] = around_[strip].try_emplace(u);
    if (is_new) {
      const bool above = strip >= seam_;
      const bool before = u == (above ? strips_[strip].back() : strips_[strip].front());
      auto around = shape_.AroundAt(above, u, before);
      if (around) {
        found->second = *std::move(around);
      } else if (!error_) {
        error_ = around.error();
      }
    }
    return found->second;
  }

  Section At(std::size_t band, double v) {
    const Course::Place place = course_.At(band, v);
    const double whole = shape_.body().front.points().back().x;
    const auto across =
        shape_.AcrossAt(place.pace.x / whole, place.pace.first / whole,
                        place.On(shape_.body().front), place.On(shape_.body().rear));
    if (!across) {
      if (!error_) error_ = across.error();
      return [](std::size_t, double) { return SurfacePoint{kUnknown, {}, {}, {}, {}, {}}; };
    }
    const bool at_wing = place.pace.x == whole;
    return [this, here = *across, at_wing](std::size_t strip, double u) {
      const OnSection& around = AroundAt(strip, u);
      SurfacePoint point = shape_.Place(around, here);
      if (error_) point.place = kUnknown;  // Which ends the fit.
      if (at_wing) {                       // It is the wing's to the last digit.
        const OfWing& own = around.wing;
        point.place = {own.x.value, own.y.value, own.z.value};
        point.u = {own.x.u, own.y.u, own.z.u};
      }
      return point;
    };
  }

  // The half towards +y and the one mirrored to it, their first bands joined where they go on into
  // each other.
  void Put(std::vector<Surface> half, bool smooth) {
    const std::size_t strips = strips_.size(), bands = half.size() / strips;
    for (std::size_t band = bands; band-- > 0;) {
      sharp_.push_back(band + 1 < bands && course_.Sharp(band + 1));
      for (std::size_t strip = 0; strip < strips; ++strip) {
        patches_.push_back(Mirrored(half[band * strips + strip]));
      }
    }
    for (std::size_t band = 0; band < bands; ++band) {
      if (band == 0 && smooth) {
        for (std::size_t strip = 0; strip < strips; ++strip) {
          Surface& own = patches_[patches_.size() - strips + strip];
          own = Joined(own, half[strip]);
        }
        continue;
      }
      sharp_.push_back(band == 0 || course_.Sharp(band));
      for (std::size_t strip = 0; strip < strips; ++strip) {
        patches_.push_back(std::move(half[band * strips + strip]));
      }
    }
  }

  static Surface Mirrored(const Surface& half) {
    std::vector<double> knots;
    for (double knot : half.v().knots()) knots.insert(knots.begin(), knot == 0.0 ? 0.0 : -knot);
    std::vector<Vec3> points;
    for (int j = half.v().size() - 1; j >= 0; --j) {
      for (int i = 0; i < half.u().size(); ++i) {
        const Vec3 point = half.points()[half.Index(i, j)];
        points.push_back({point.x, -point.y, point.z});
      }
    }
    // As many points and knots as before, the knots rising again.
    return *Surface::Make(half.u(), *Basis::Make(half.v().degree(), std::move(knots)),
                          std::move(points));
  }

  // Two that go on into each other as one: the knot between them counts twice, and the places there
  // follow from the control points beside it.
  static Surface Joined(const Surface& before, const Surface& after) {
    std::vector<double> knots(before.v().knots().begin(), before.v().knots().end() - 2);
    knots.insert(knots.end(), after.v().knots().begin() + 4, after.v().knots().end());
    std::vector<Vec3> points(before.points().begin(), before.points().end() - before.u().size());
    points.insert(points.end(), after.points().begin() + after.u().size(), after.points().end());
    return *Surface::Make(before.u(), *Basis::Make(3, std::move(knots)), std::move(points));
  }

  std::size_t bands() const { return patches_.size() / strips_.size(); }
  std::string NameOf(const char* of, std::size_t band) const {
    return part_.id + "/" + of + (bands() == 1 ? "" : "_" + std::to_string(band));
  }
  std::string PatchOf(std::size_t band, std::size_t strip) const {
    return NameOf("skin", band) + "/" + std::to_string(strip);
  }

  // Gives the patches their names and lists the edges between them, with the flat of a cut nose and
  // of a trailing edge that has a thickness.
  void Name() {
    const std::size_t strips = strips_.size(), last = strips - 1;
    const bool round = shape_.body().top.Square(0) && shape_.body().bottom.Square(0);
    bool was_open = false;
    for (std::size_t band = 0; band < bands(); ++band) {
      for (std::size_t strip = 0; strip < strips; ++strip) {
        part_.patches.push_back({PatchOf(band, strip), patches_[band * strips + strip]});
        if (strip == 0) continue;
        const std::string before = PatchOf(band, strip - 1), after = PatchOf(band, strip);
        if (strip == seam_ && shape_.cut()) {
          Between(band, strip - 1, strip, "leading");
        } else {
          Share(before + ":u1", after + ":u0", strip != seam_ || !round);
        }
      }
      const bool open = Between(band, last, 0, "trailing");
      if (band > 0) {
        const auto go_on = [&](const std::string& before, const std::string& after) {
          Share(before + ":v1", after + ":v0", sharp_[band]);
        };
        for (std::size_t strip = 0; strip < strips; ++strip) {
          go_on(PatchOf(band - 1, strip), PatchOf(band, strip));
        }
        if (shape_.cut()) go_on(NameOf("leading", band - 1), NameOf("leading", band));
        if (open && was_open) go_on(NameOf("trailing", band - 1), NameOf("trailing", band));
      }
      was_open = open;
    }
    part_.ends = {End::kJoined, End::kJoined};
  }

  void Share(std::string one, std::string other, bool sharp) {
    part_.edges.push_back({{std::move(one), std::move(other)}, sharp});
  }

  // A flat patch `of` the edge from the end of a strip to the start of the `next` one, where these
  // are apart. Returns whether they are.
  bool Between(std::size_t band, std::size_t strip, std::size_t next, const char* of) {
    const Surface &one = patches_[band * strips_.size() + strip],
                  &other = patches_[band * strips_.size() + next];
    std::vector<Vec3> edge;
    bool open = false;
    for (int j = 0; j < one.v().size(); ++j) {
      const Vec3 from = one.points()[one.Index(one.u().size() - 1, j)];
      const Vec3 to = other.points()[other.Index(0, j)];
      edge.insert(edge.end(), {from, to});
      open = open || from != to;
    }
    const std::string before = PatchOf(band, strip) + ":u1", after = PatchOf(band, next) + ":u0";
    if (!open) {
      Share(before, after, true);
      return false;
    }
    const std::string name = NameOf(of, band);
    part_.patches.push_back({name, *Surface::Make(AcrossTheEdge(), one.v(), std::move(edge))});
    Share(before, name + ":u0", true);
    Share(name + ":u1", after, true);
    return true;
  }

  // The skeleton: the lines, and a station wherever an edge has a point.
  void Draw() {
    const std::pair<const char*, const Line*> seen[] = {{"top", &shape_.body().top},
                                                        {"bottom", &shape_.body().bottom}};
    for (const auto& [name, line] : seen) {
      const Curve curve = line->AsCurve();
      std::vector<Vec3> points = curve.points();
      for (Vec3& point : points) point = {point.x, 0.0, point.y};
      part_.skeleton.lines.emplace_back(name, *Curve::Make(curve.basis(), std::move(points)));
    }
    const std::size_t strips = strips_.size();
    // An edge is in the middle between the strips that meet there.
    const auto between = [&](std::size_t one, std::size_t other) {
      return EdgeLine([&, one, other](std::size_t band, int j) {
        const Surface &ends = patches_[band * strips + one],
                      &starts = patches_[band * strips + other];
        return 0.5 * (ends.points()[ends.Index(ends.u().size() - 1, j)] +
                      starts.points()[starts.Index(0, j)]);
      });
    };
    const Curve front = between(seam_ - 1, seam_), rear = between(strips - 1, 0);
    std::map<double, std::size_t> stations;  // The first band that has each.
    for (const Line* line : {&shape_.body().front, &shape_.body().rear}) {
      for (const LinePoint& point : line->points()) {
        const double v = course_.Of(point.x).v;
        for (double at : {-v, v}) {
          std::size_t band = 0;
          while (at > patches_[band * strips].v().last()) ++band;
          stations.emplace(at == 0.0 ? 0.0 : at, band);
        }
      }
    }
    for (const auto& [v, band] : stations) {
      core::Station station;
      station.patch = PatchOf(band, 0);
      station.v = v;
      station.position = 0.5 * (front.At(v).place + rear.At(v).place);
      part_.skeleton.stations.push_back(std::move(station));
    }
    part_.skeleton.lines.emplace_back("front", front);
    part_.skeleton.lines.emplace_back("rear", rear);
  }

  // The way of an edge over all bands, `at` being its control points in each.
  template <class Points>
  Curve EdgeLine(const Points& at) const {
    std::vector<double> knots(1, patches_.front().v().first());
    std::vector<Vec3> points{at(0, 0)};
    for (std::size_t band = 0; band < bands(); ++band) {
      const std::vector<double>& own = patches_[band * strips_.size()].v().knots();
      knots.insert(knots.end(), own.begin() + 1, own.end() - 4);
      for (int j = 1; j < static_cast<int>(own.size()) - 4; ++j) points.push_back(at(band, j));
    }
    knots.insert(knots.end(), 4, patches_.back().v().last());
    // Bases that fit their points one by one do so together.
    return *Curve::Make(*Basis::Make(3, std::move(knots)), std::move(points));
  }

  const Shape& shape_;
  double tolerance_;
  Part part_;
  Course course_;
  std::vector<std::vector<double>> strips_;
  std::size_t seam_ = 0;                             // The first strip of the upper side.
  std::vector<std::map<double, OnSection>> around_;  // By strip.
  std::vector<Surface> patches_;                     // Of the skin, along `u` first.
  std::vector<bool> sharp_;                          // Whether a band starts with a corner.
  std::optional<Error> error_;
};

}  // namespace

Result<WingEdge> EdgeOf(const Part& wing, double v) {
  const Surface* own = nullptr;
  for (const Patch& patch : wing.patches) {
    const Basis& along = patch.surface.v();
    // The skin runs from one side to the other, and its patches follow each other.
    if (patch.surface.u().first() == -1.0 && v >= along.first() && v <= along.last()) {
      own = &patch.surface;
    }
  }
  if (own == nullptr) return Error{"The lifting surface does not reach there"};
  if (own->u().degree() != 3) return Error{wing.id + " is no lifting surface"};
  const BasisRow row = own->v().At(v, 1);
  std::vector<Vec3> section(own->u().size()), way(own->u().size());
  for (int i = 0; i < own->u().size(); ++i) {
    for (int k = 0; k <= own->v().degree(); ++k) {
      const Vec3 point = own->points()[own->Index(i, row.first + k)];
      section[i] += row.value[0][k] * point;
      way[i] += row.value[1][k] * point;
    }
  }
  // Less a share of what opens the trailing edge that grows like u³, whose control points are the
  // products of three knots (its blossom).
  const Vec3 opens = 0.5 * (way.back() - way.front());
  const std::vector<double>& t = own->u().knots();
  for (std::size_t i = 0; i < way.size(); ++i) {
    way[i] = way[i] - (t[i + 1] * t[i + 2] * t[i + 3]) * opens;
  }
  return WingEdge{*Curve::Make(own->u(), std::move(section)),
                  *Curve::Make(own->u(), std::move(way))};
}

Result<Part> BuildBlendedBody(const BlendedBody& body, double tolerance, const std::string& id) {
  if (!(tolerance > 0.0)) return Error{"A tolerance is above 0"};
  const auto shape = Shape::Of(body);
  if (!shape) return shape.error();
  return Builder(*shape, tolerance, id).Build();
}

Result<std::vector<Vec3>> PlacesOn(const BlendedBody& body, std::span<const double> u,
                                   std::span<const double> out) {
  const auto shape = Shape::Of(body);
  if (!shape) return shape.error();
  std::vector<OnSection> around;
  for (double at : u) {
    auto found = shape->AroundAt(!std::signbit(at), at, true);
    if (!found) return found.error();
    around.push_back(*std::move(found));
  }
  std::vector<Vec3> places;
  for (double y : out) {
    const auto across = shape->AcrossAt(y / body.front.points().back().x, 0.0,
                                        body.front.At(Pace{y}, true), body.rear.At(Pace{y}, true));
    if (!across) return across.error();
    for (const OnSection& at : around) places.push_back(shape->Place(at, *across).place);
  }
  return places;
}

Result<std::vector<double>> AroundTo(const BlendedBody& body, std::span<const double> lengths) {
  const auto shape = Shape::Of(body);
  if (!shape) return shape.error();
  std::vector<double> around;
  const std::vector<LinePoint>& points = body.top.points();
  for (double x : lengths) {
    if (!(x >= points.front().x && x <= points.back().x)) {
      return Error{"The middle of the body does not reach there"};
    }
    around.push_back(shape->AroundTo(x));
  }
  return around;
}

double HalfWay(double fullness) { return Curved(fullness).Middle(); }

}  // namespace setuav::airframe
