#include "setuav/core/contract.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <set>
#include <string_view>

#include "json.h"

namespace setuav::core {
namespace {

static_assert(std::endian::native == std::endian::little);

constexpr char kMark[4] = {'S', 'O', 'M', 'L'};
constexpr std::size_t kHead = 16;  // Bytes before the JSON.
// What lies deepest in the JSON: a number in file.parts[0].skeleton.controls[0].hinge[0].
constexpr int kDeepest = 8;
// Up to this every whole number is a `double`.
constexpr double kLargestWhole = 1ull << std::numeric_limits<double>::digits;
constexpr std::array<std::string_view, 6> kKinds = {"fuselage",        "pod", "boom",
                                                    "lifting_surface", "tip", "root"};
constexpr std::array<std::string_view, 4> kEnds = {"flat", "point", "joined", "open"};
constexpr std::array<std::string_view, 4> kSides = {"u0", "u1", "v0", "v1"};

template <std::size_t N>
std::optional<std::size_t> Which(const std::array<std::string_view, N>& names,
                                 std::string_view name) {
  const auto found = std::find(names.begin(), names.end(), name);
  if (found == names.end()) return std::nullopt;
  return found - names.begin();
}

// ---- Checking

struct EdgeName {
  std::string owner;
  std::string_view side;
};

// `<owner>:<side>` taken apart; an owner may hold a colon of its own.
std::optional<EdgeName> Parted(const std::string& name) {
  const std::size_t colon = name.rfind(':');
  if (colon == std::string::npos) return std::nullopt;
  const auto side = Which(kSides, std::string_view(name).substr(colon + 1));
  if (!side) return std::nullopt;
  return EdgeName{name.substr(0, colon), kSides[*side]};
}

// What an edge of a patch is made of.
struct EdgeOf {
  const Basis& basis;
  std::vector<Vec3> points;
  std::vector<double> weights;

  EdgeOf(const Surface& surface, std::string_view side)
      : basis(side[0] == 'u' ? surface.v() : surface.u()) {
    const bool last = side[1] == '1';
    for (int k = 0; k < basis.size(); ++k) {
      const std::size_t at = side[0] == 'u' ? surface.Index(last ? surface.u().size() - 1 : 0, k)
                                            : surface.Index(k, last ? surface.v().size() - 1 : 0);
      points.push_back(surface.points()[at]);
      if (!surface.weights().empty()) weights.push_back(surface.weights()[at]);
    }
  }

  bool operator==(const EdgeOf& other) const {
    return basis == other.basis && points == other.points && weights == other.weights;
  }
};

bool AllFinite(std::span<const double> numbers) {
  return std::all_of(numbers.begin(), numbers.end(), [](double n) { return std::isfinite(n); });
}

class Checker {
 public:
  explicit Checker(const Document& document) : document_(document) {}

  std::optional<Error> All() {
    if (!(document_.tolerance > 0.0) || !std::isfinite(document_.tolerance)) {
      return Error{"The tolerance is not above 0"};
    }
    for (const Part& part : document_.parts) {
      if (auto error = Known(part.id, part.matrix)) return error;
      parts_.insert(part.id);
      for (const Patch& patch : part.patches) {
        if (auto error = New(patch.id)) return error;
        patches_.insert(patch.id);
      }
    }
    for (const MirroredPart& copy : document_.mirrored) {
      if (!parts_.contains(copy.mirror_of)) return Error{copy.id + " mirrors no part"};
      if (auto error = Known(copy.id, copy.matrix)) return error;
      copies_.insert(copy.id);
    }
    for (const Part& part : document_.parts) {
      if (auto error = Of(part)) return error;
    }
    for (const Joint& joint : document_.joints) {
      if (auto error = std::visit([this](const auto& one) { return Of(one); }, joint)) return error;
    }
    return std::nullopt;
  }

 private:
  std::optional<Error> New(const std::string& id) {
    if (id.empty()) return Error{"An id is empty"};
    if (!ids_.insert(id).second) return Error{"The id " + id + " is there twice"};
    return std::nullopt;
  }

  std::optional<Error> Known(const std::string& id, const Matrix& matrix) {
    if (auto error = New(id)) return error;
    if (!AllFinite(matrix) || matrix[12] != 0.0 || matrix[13] != 0.0 || matrix[14] != 0.0 ||
        matrix[15] != 1.0) {
      return Error{id + " has no place"};
    }
    return std::nullopt;
  }

  std::optional<Error> Of(const Part& part) {
    if (!Which(kKinds, part.kind)) return Error{part.id + " is of no known kind"};
    if (part.patches.empty()) return Error{part.id + " has no patch"};
    const auto patch_of = [&](const std::string& id) {
      const auto found = std::find_if(part.patches.begin(), part.patches.end(),
                                      [&](const Patch& patch) { return patch.id == id; });
      return found == part.patches.end() ? nullptr : &found->surface;
    };
    for (const Patch& patch : part.patches) {
      for (const Basis* basis : {&patch.surface.u(), &patch.surface.v()}) {
        if (basis->Multiplicity() >= basis->degree()) {
          return Error{patch.id + " has an inner knot at which it may bend sharply"};
        }
      }
    }
    for (const SharedEdge& edge : part.edges) {
      const auto a = Parted(edge.between[0]), b = Parted(edge.between[1]);
      const Surface* one = a ? patch_of(a->owner) : nullptr;
      const Surface* other = b ? patch_of(b->owner) : nullptr;
      if (!one || !other) return Error{part.id + " has an edge that is none of its patches'"};
      if (EdgeOf(*one, a->side) != EdgeOf(*other, b->side)) {
        return Error{edge.between[0] + " and " + edge.between[1] + " are not the same edge"};
      }
    }
    for (const Station& station : part.skeleton.stations) {
      const Surface* surface = patch_of(station.patch);
      if (!surface) return Error{part.id + " has a station on none of its patches"};
      if (!(station.v >= surface->v().first() && station.v <= surface->v().last())) {
        return Error{part.id + " has a station beside its patch"};
      }
      for (const auto& place : {station.position, station.rotation, station.leading_edge}) {
        if (place && !IsFinite(*place)) return Error{part.id + " has a station that is no place"};
      }
      for (const auto& number : {station.chord, station.twist}) {
        if (number && !std::isfinite(*number))
          return Error{part.id + " has a station without size"};
      }
      if (!station.profile) continue;
      for (const auto& [name, size] : station.profile->sizes) {
        if (!std::isfinite(size)) return Error{part.id + " has a profile without a " + name};
      }
    }
    for (const Control& control : part.skeleton.controls) {
      if (!AllFinite(control.span) || !IsFinite(control.hinge[0]) || !IsFinite(control.hinge[1])) {
        return Error{control.component + " has no hinge"};
      }
    }
    return std::nullopt;
  }

  bool IsPart(const std::string& id) const { return parts_.contains(id) || copies_.contains(id); }

  std::optional<Error> EdgeThere(const std::string& name) const {
    const auto edge = Parted(name);
    const bool there =
        edge && (patches_.contains(edge->owner) || (IsPart(edge->owner) && edge->side[0] == 'v'));
    if (there) return std::nullopt;
    return Error{"A joint names " + name + ", which is no edge"};
  }

  std::optional<Error> PartThere(const std::string& id) const {
    if (IsPart(id)) return std::nullopt;
    return Error{"A joint names " + id + ", which is no part"};
  }

  std::optional<Error> Of(const SharesEdge& joint) const {
    if (auto error = EdgeThere(joint.a)) return error;
    return EdgeThere(joint.b);
  }

  std::optional<Error> Of(const LandsOn& joint) const {
    if (auto error = EdgeThere(joint.part)) return error;
    if (auto error = PartThere(joint.host)) return error;
    if (!(joint.within >= 0.0) || !std::isfinite(joint.within)) {
      return Error{joint.part + " lands within no distance"};
    }
    if (joint.trace.empty()) return Error{joint.part + " lands without a trace"};
    for (const Trace& trace : joint.trace) {
      if (!patches_.contains(trace.patch)) return Error{joint.part + " lands on no patch"};
    }
    return std::nullopt;
  }

  std::optional<Error> Of(const Enters& joint) const {
    if (auto error = PartThere(joint.part)) return error;
    return PartThere(joint.host);
  }

  std::optional<Error> Of(const Rounded& joint) const {
    if (!(joint.radius > 0.0) || !std::isfinite(joint.radius)) {
      return Error{joint.part + " is rounded without a radius"};
    }
    if (auto error = PartThere(joint.part)) return error;
    return PartThere(joint.host);
  }

  const Document& document_;
  std::set<std::string> ids_, parts_, copies_, patches_;
};

// ---- Writing

class Writer {
 public:
  std::vector<std::byte> File(const Document& document) {
    Json::Array parts, joints;
    for (const Part& part : document.parts) parts.push_back(Of(part));
    for (const MirroredPart& copy : document.mirrored) {
      parts.push_back(Json::Object{{"id", copy.id},
                                   {"component", copy.component},
                                   {"mirror_of", copy.mirror_of},
                                   {"matrix", Numbers(copy.matrix)}});
    }
    for (const Joint& joint : document.joints) {
      joints.push_back(std::visit([&](const auto& one) { return Of(one); }, joint));
    }
    std::string text = Json(Json::Object{{"contract", kContract},
                                         {"kernel", document.kernel},
                                         {"tolerance", document.tolerance},
                                         {"parts", std::move(parts)},
                                         {"joints", std::move(joints)},
                                         {"buffers", std::move(blocks_)}})
                           .Written();
    text.append((8 - text.size() % 8) % 8, ' ');

    const auto version = static_cast<std::uint32_t>(kContract);
    const std::uint64_t length = text.size();
    std::vector<std::byte> file(kHead + text.size() + 8 * numbers_.size());
    std::memcpy(file.data(), kMark, sizeof kMark);
    std::memcpy(file.data() + 4, &version, sizeof version);
    std::memcpy(file.data() + 8, &length, sizeof length);
    std::memcpy(file.data() + kHead, text.data(), text.size());
    if (!numbers_.empty()) {
      std::memcpy(file.data() + kHead + text.size(), numbers_.data(), 8 * numbers_.size());
    }
    return file;
  }

 private:
  static Json Numbers(std::span<const double> numbers) {
    return Json::Array(numbers.begin(), numbers.end());
  }
  static Json Place(Vec3 p) { return Json::Array{p.x, p.y, p.z}; }

  Json Block(std::span<const double> numbers) {
    blocks_.push_back(Json::Object{{"offset", static_cast<double>(8 * numbers_.size())},
                                   {"count", static_cast<double>(numbers.size())}});
    numbers_.insert(numbers_.end(), numbers.begin(), numbers.end());
    return static_cast<double>(blocks_.size() - 1);
  }

  Json Places(const std::vector<Vec3>& places, int dimensions = 3) {
    std::vector<double> numbers;
    for (Vec3 p : places) {
      numbers.insert(numbers.end(), {p.x, p.y});
      if (dimensions == 3) numbers.push_back(p.z);
    }
    return Block(numbers);
  }

  Json Of(const Curve& curve, int dimensions = 3) {
    Json::Object json{{"degree", curve.basis().degree()},
                      {"knots", Block(curve.basis().knots())},
                      {"points", Places(curve.points(), dimensions)}};
    if (!curve.weights().empty()) json.emplace_back("weights", Block(curve.weights()));
    return json;
  }

  Json Of(const Patch& patch) {
    const Surface& surface = patch.surface;
    Json::Object json{{"id", patch.id},
                      {"degree", Json::Array{surface.u().degree(), surface.v().degree()}},
                      {"size", Json::Array{surface.u().size(), surface.v().size()}},
                      {"knots_u", Block(surface.u().knots())},
                      {"knots_v", Block(surface.v().knots())},
                      {"points", Places(surface.points())}};
    if (!surface.weights().empty()) json.emplace_back("weights", Block(surface.weights()));
    return json;
  }

  static Json Of(const Station& station) {
    Json::Object json{{"patch", station.patch}, {"v", station.v}};
    if (station.position) json.emplace_back("position", Place(*station.position));
    if (station.rotation) json.emplace_back("rotation", Place(*station.rotation));
    if (station.leading_edge) json.emplace_back("leading_edge", Place(*station.leading_edge));
    if (station.chord) json.emplace_back("chord", *station.chord);
    if (station.twist) json.emplace_back("twist", *station.twist);
    if (station.profile) {
      Json::Object profile{{"shape", station.profile->shape}};
      for (const auto& [name, size] : station.profile->sizes) profile.emplace_back(name, size);
      json.emplace_back("profile", std::move(profile));
    }
    return json;
  }

  Json Of(const Part& part) {
    Json::Array patches, edges;
    for (const Patch& patch : part.patches) patches.push_back(Of(patch));
    for (const SharedEdge& edge : part.edges) {
      edges.push_back(Json::Object{{"between", Json::Array{edge.between[0], edge.between[1]}},
                                   {"sharp", edge.sharp}});
    }
    const auto end = [&](int which) {
      return Json(std::string(kEnds[static_cast<std::size_t>(part.ends[which])]));
    };
    return Json::Object{{"id", part.id},
                        {"component", part.component},
                        {"kind", part.kind},
                        {"matrix", Numbers(part.matrix)},
                        {"patches", std::move(patches)},
                        {"edges", std::move(edges)},
                        {"ends", Json::Object{{"v0", end(0)}, {"v1", end(1)}}},
                        {"skeleton", Of(part.skeleton)}};
  }

  Json Of(const Skeleton& skeleton) {
    Json::Object json;
    if (!skeleton.stations.empty()) {
      Json::Array stations;
      for (const Station& station : skeleton.stations) stations.push_back(Of(station));
      json.emplace_back("stations", std::move(stations));
    }
    if (!skeleton.lines.empty()) {
      Json::Object lines;
      for (const auto& [name, curve] : skeleton.lines) lines.emplace_back(name, Of(curve));
      json.emplace_back("lines", std::move(lines));
    }
    if (!skeleton.controls.empty()) {
      Json::Array controls;
      for (const Control& control : skeleton.controls) {
        controls.push_back(
            Json::Object{{"component", control.component},
                         {"span", Numbers(control.span)},
                         {"hinge", Json::Array{Place(control.hinge[0]), Place(control.hinge[1])}}});
      }
      json.emplace_back("controls", std::move(controls));
    }
    return json;
  }

  static Json Of(const SharesEdge& joint) {
    return Json::Object{{"kind", "shares_edge"}, {"a", joint.a}, {"b", joint.b}};
  }

  Json Of(const LandsOn& joint) {
    Json::Array trace;
    for (const Trace& one : joint.trace) {
      trace.push_back(Json::Object{{"patch", one.patch}, {"curve", Of(one.curve, 2)}});
    }
    return Json::Object{{"kind", "lands_on"},
                        {"part", joint.part},
                        {"host", joint.host},
                        {"trace", std::move(trace)},
                        {"within", joint.within}};
  }

  static Json Of(const Enters& joint) {
    return Json::Object{{"kind", "enters"}, {"part", joint.part}, {"host", joint.host}};
  }

  static Json Of(const Rounded& joint) {
    return Json::Object{
        {"kind", "rounded"}, {"part", joint.part}, {"host", joint.host}, {"radius", joint.radius}};
  }

  Json::Array blocks_;
  std::vector<double> numbers_;
};

// ---- Reading

// The first thing that is wrong in a file; what is read after it counts for nothing.
class Wrong {
 public:
  void Say(const std::string& where, const std::string& what) {
    if (!error_) error_ = Error{where + " " + what};
  }
  const std::optional<Error>& error() const { return error_; }

 private:
  std::optional<Error> error_;
};

// The fields of an object. Each has to be asked for before `Done`.
class Fields {
 public:
  Fields(const Json* json, std::string where, Wrong& wrong)
      : where_(std::move(where)),
        wrong_(wrong),
        members_(json ? json->As<Json::Object>() : nullptr) {
    if (!members_) wrong_.Say(where_, "is no object");
  }

  const std::string& where() const { return where_; }
  Wrong& wrong() { return wrong_; }
  std::string Path(const std::string& name) const { return where_ + "." + name; }

  // The field, if it is there.
  const Json* Find(const std::string& name) {
    asked_.insert(name);
    if (!members_) return nullptr;
    const auto found = std::find_if(members_->begin(), members_->end(),
                                    [&](const auto& member) { return member.first == name; });
    return found == members_->end() ? nullptr : &found->second;
  }

  template <class T>
  T Get(const std::string& name) {
    const Json* json = Find(name);
    const T* value = json ? json->As<T>() : nullptr;
    if (value) return *value;
    wrong_.Say(Path(name), json ? "is of the wrong type" : "is missing");
    return {};
  }

  std::size_t Whole(const std::string& name) {
    const auto number = Get<double>(name);
    if (number >= 0.0 && number <= kLargestWhole && number == std::floor(number)) {
      return static_cast<std::size_t>(number);
    }
    wrong_.Say(Path(name), "is no whole number");
    return 0;
  }

  template <std::size_t N>
  std::array<double, N> Numbers(const std::string& name) {
    return NumbersOf<N>(Find(name), Path(name));
  }

  template <std::size_t N>
  std::array<double, N> NumbersOf(const Json* json, const std::string& path) {
    std::array<double, N> numbers{};
    const auto* items = json ? json->As<Json::Array>() : nullptr;
    bool fits = items && items->size() == N;
    for (std::size_t i = 0; fits && i < N; ++i) {
      const auto* number = (*items)[i].template As<double>();
      fits = number != nullptr;
      if (number) numbers[i] = *number;
    }
    if (!fits) wrong_.Say(path, "is not made of " + std::to_string(N) + " numbers");
    return numbers;
  }

  // Calls `each` with every item of a list and where it is.
  template <class Each>
  void Items(const std::string& name, Each each) {
    const auto items = Find(name);
    const auto* list = items ? items->As<Json::Array>() : nullptr;
    if (!list) return wrong_.Say(Path(name), items ? "is no list" : "is missing");
    for (std::size_t i = 0; i < list->size() && !wrong_.error(); ++i) {
      each((*list)[i], Path(name) + "[" + std::to_string(i) + "]");
    }
  }

  void Done() {
    if (!members_) return;
    for (const auto& [name, value] : *members_) {
      if (!asked_.contains(name)) wrong_.Say(Path(name), "is no field of the contract");
    }
  }

 private:
  std::string where_;
  Wrong& wrong_;
  const Json::Object* members_;
  std::set<std::string> asked_;
};

Vec3 AsVec(const std::array<double, 3>& p) { return {p[0], p[1], p[2]}; }

class Reader {
 public:
  explicit Reader(std::span<const std::byte> numbers) : numbers_(numbers) {}

  Result<Document> All(const Json& json) {
    Document document;
    Fields fields(&json, "file", wrong_);
    if (fields.Whole("contract") != kContract) wrong_.Say("file.contract", "is another version");
    document.kernel = fields.Get<std::string>("kernel");
    document.tolerance = fields.Get<double>("tolerance");
    fields.Items("buffers", [&](const Json& item, const std::string& where) {
      Fields block(&item, where, wrong_);
      const std::size_t offset = block.Whole("offset"), count = block.Whole("count");
      block.Done();
      if (offset % 8 != 0 || offset > numbers_.size() || count > (numbers_.size() - offset) / 8) {
        wrong_.Say(where, "is not within the file");
      }
      blocks_.push_back({offset, count});
    });
    fields.Items("parts", [&](const Json& item, const std::string& where) {
      ReadPart(Fields(&item, where, wrong_), document);
    });
    fields.Items("joints", [&](const Json& item, const std::string& where) {
      ReadJoint(Fields(&item, where, wrong_), document);
    });
    fields.Done();
    if (wrong_.error()) return *wrong_.error();
    if (auto error = Check(document)) return *error;
    return document;
  }

 private:
  struct Block {
    std::size_t offset, count;
  };

  std::vector<double> Numbers(Fields& fields, const std::string& name) {
    const std::size_t which = fields.Whole(name);
    if (wrong_.error()) return {};
    if (which >= blocks_.size()) {
      wrong_.Say(fields.Path(name), "is no buffer");
      return {};
    }
    std::vector<double> numbers(blocks_[which].count);
    if (!numbers.empty()) {
      std::memcpy(numbers.data(), numbers_.data() + blocks_[which].offset, 8 * numbers.size());
    }
    return numbers;
  }

  std::vector<Vec3> Places(Fields& fields, std::size_t dimensions) {
    const std::vector<double> numbers = Numbers(fields, "points");
    if (numbers.size() % dimensions != 0) wrong_.Say(fields.Path("points"), "are no places");
    std::vector<Vec3> places;
    for (std::size_t i = 0; i + dimensions <= numbers.size(); i += dimensions) {
      places.push_back({numbers[i], numbers[i + 1], dimensions == 3 ? numbers[i + 2] : 0.0});
    }
    return places;
  }

  std::vector<double> Weights(Fields& fields) {
    return fields.Find("weights") ? Numbers(fields, "weights") : std::vector<double>();
  }

  // What `made` holds; nothing if that is an error, which is noted.
  template <class T>
  std::optional<T> Made(Result<T> made, const std::string& where) {
    if (made) return *std::move(made);
    wrong_.Say(where, "is none: " + made.error().message);
    return std::nullopt;
  }

  std::optional<Curve> ReadCurve(Fields fields, std::size_t dimensions = 3) {
    const std::size_t degree = fields.Whole("degree");
    std::vector<double> knots = Numbers(fields, "knots");
    std::vector<Vec3> points = Places(fields, dimensions);
    std::vector<double> weights = Weights(fields);
    fields.Done();
    if (wrong_.error()) return std::nullopt;
    auto basis = Made(Basis::Make(Degree(degree), std::move(knots)), fields.where());
    if (!basis) return std::nullopt;
    return Made(Curve::Make(*std::move(basis), std::move(points), std::move(weights)),
                fields.where());
  }

  static int Degree(std::size_t degree) {
    return static_cast<int>(std::min<std::size_t>(degree, kMostDegree + 1));
  }

  std::optional<Patch> ReadPatch(Fields fields) {
    std::string id = fields.Get<std::string>("id");
    const auto degree = fields.Numbers<2>("degree"), size = fields.Numbers<2>("size");
    std::vector<double> knots_u = Numbers(fields, "knots_u"), knots_v = Numbers(fields, "knots_v");
    std::vector<Vec3> points = Places(fields, 3);
    std::vector<double> weights = Weights(fields);
    fields.Done();
    for (double number : degree) {
      if (!(number >= 1.0 && number <= kMostDegree && number == std::floor(number))) {
        wrong_.Say(fields.Path("degree"), "is none that a patch may have");
      }
    }
    if (wrong_.error()) return std::nullopt;
    auto u = Made(Basis::Make(static_cast<int>(degree[0]), std::move(knots_u)), fields.where());
    auto v = Made(Basis::Make(static_cast<int>(degree[1]), std::move(knots_v)), fields.where());
    if (!u || !v) return std::nullopt;
    if (size[0] != u->size() || size[1] != v->size()) {
      wrong_.Say(fields.Path("size"), "does not fit the knots");
      return std::nullopt;
    }
    auto surface =
        Made(Surface::Make(*std::move(u), *std::move(v), std::move(points), std::move(weights)),
             fields.where());
    if (!surface) return std::nullopt;
    return Patch{std::move(id), *std::move(surface)};
  }

  void ReadPart(Fields fields, Document& document) {
    std::string id = fields.Get<std::string>("id");
    std::string component = fields.Get<std::string>("component");
    const Matrix matrix = fields.Numbers<16>("matrix");
    if (fields.Find("mirror_of")) {
      document.mirrored.push_back(
          {std::move(id), std::move(component), fields.Get<std::string>("mirror_of"), matrix});
      return fields.Done();
    }
    Part part{std::move(id),
              std::move(component),
              fields.Get<std::string>("kind"),
              matrix,
              {},
              {},
              {},
              {}};
    fields.Items("patches", [&](const Json& item, const std::string& where) {
      if (auto patch = ReadPatch(Fields(&item, where, wrong_))) {
        part.patches.push_back(*std::move(patch));
      }
    });
    fields.Items("edges", [&](const Json& item, const std::string& where) {
      Fields edge(&item, where, wrong_);
      SharedEdge shared;
      std::size_t count = 0;
      edge.Items("between", [&](const Json& name, const std::string& at) {
        const auto* text = name.As<std::string>();
        if (!text || count >= 2) return wrong_.Say(at, "is no edge");
        shared.between[count++] = *text;
      });
      if (count != 2) wrong_.Say(where, "is not between two");
      shared.sharp = edge.Get<bool>("sharp");
      edge.Done();
      part.edges.push_back(std::move(shared));
    });
    Fields ends(fields.Find("ends"), fields.Path("ends"), wrong_);
    for (int which = 0; which < 2; ++which) {
      const std::string name = which == 0 ? "v0" : "v1";
      const auto end = Which(kEnds, ends.Get<std::string>(name));
      if (!end) wrong_.Say(ends.Path(name), "is no known end");
      part.ends[which] = static_cast<End>(end.value_or(0));
    }
    ends.Done();
    part.skeleton = ReadSkeleton(Fields(fields.Find("skeleton"), fields.Path("skeleton"), wrong_));
    fields.Done();
    document.parts.push_back(std::move(part));
  }

  Station ReadStation(Fields fields) {
    Station station;
    station.patch = fields.Get<std::string>("patch");
    station.v = fields.Get<double>("v");
    const auto place = [&](const char* name, std::optional<Vec3>& to) {
      if (fields.Find(name)) to = AsVec(fields.Numbers<3>(name));
    };
    place("position", station.position);
    place("rotation", station.rotation);
    place("leading_edge", station.leading_edge);
    if (fields.Find("chord")) station.chord = fields.Get<double>("chord");
    if (fields.Find("twist")) station.twist = fields.Get<double>("twist");
    if (const Json* json = fields.Find("profile")) {
      Fields profile(json, fields.Path("profile"), wrong_);
      station.profile.emplace().shape = profile.Get<std::string>("shape");
      if (const auto* members = json->As<Json::Object>()) {
        for (const auto& [name, value] : *members) {
          if (name != "shape") station.profile->sizes.emplace_back(name, profile.Get<double>(name));
        }
      }
    }
    fields.Done();
    return station;
  }

  Skeleton ReadSkeleton(Fields fields) {
    Skeleton skeleton;
    if (fields.Find("stations")) {
      fields.Items("stations", [&](const Json& item, const std::string& where) {
        skeleton.stations.push_back(ReadStation(Fields(&item, where, wrong_)));
      });
    }
    if (const Json* json = fields.Find("lines")) {
      const auto* lines = json->As<Json::Object>();
      if (!lines) wrong_.Say(fields.Path("lines"), "is no object");
      for (std::size_t i = 0; lines && i < lines->size() && !wrong_.error(); ++i) {
        const auto& [name, line] = (*lines)[i];
        if (auto curve = ReadCurve(Fields(&line, fields.Path("lines") + "." + name, wrong_))) {
          skeleton.lines.emplace_back(name, *std::move(curve));
        }
      }
    }
    if (fields.Find("controls")) {
      fields.Items("controls", [&](const Json& item, const std::string& where) {
        Fields one(&item, where, wrong_);
        Control control{one.Get<std::string>("component"), one.Numbers<2>("span"), {}};
        std::size_t count = 0;
        one.Items("hinge", [&](const Json& place, const std::string& at) {
          if (count >= 2) return wrong_.Say(at, "is one point too many");
          control.hinge[count++] = AsVec(one.NumbersOf<3>(&place, at));
        });
        if (count != 2) wrong_.Say(where, "has no hinge");
        one.Done();
        skeleton.controls.push_back(std::move(control));
      });
    }
    fields.Done();
    return skeleton;
  }

  void ReadJoint(Fields fields, Document& document) {
    const std::string kind = fields.Get<std::string>("kind");
    const auto text = [&](const char* name) { return fields.Get<std::string>(name); };
    if (kind == "shares_edge") {
      document.joints.push_back(SharesEdge{text("a"), text("b")});
    } else if (kind == "lands_on") {
      LandsOn joint{text("part"), text("host"), {}, fields.Get<double>("within")};
      fields.Items("trace", [&](const Json& item, const std::string& where) {
        Fields trace(&item, where, wrong_);
        std::string patch = trace.Get<std::string>("patch");
        auto curve = ReadCurve(Fields(trace.Find("curve"), trace.Path("curve"), wrong_), 2);
        trace.Done();
        if (curve) joint.trace.push_back({std::move(patch), *std::move(curve)});
      });
      document.joints.push_back(std::move(joint));
    } else if (kind == "enters") {
      document.joints.push_back(Enters{text("part"), text("host")});
    } else if (kind == "rounded") {
      document.joints.push_back(Rounded{text("part"), text("host"), fields.Get<double>("radius")});
    } else {
      wrong_.Say(fields.Path("kind"), "is no known joint");
    }
    fields.Done();
  }

  std::span<const std::byte> numbers_;
  std::vector<Block> blocks_;
  Wrong wrong_;
};

}  // namespace

std::optional<Error> Check(const Document& document) { return Checker(document).All(); }

Result<std::vector<std::byte>> Write(const Document& document) {
  if (auto error = Check(document)) return *error;
  return Writer().File(document);
}

Result<Document> Read(std::span<const std::byte> file) {
  if (file.size() < kHead || std::memcmp(file.data(), kMark, sizeof kMark) != 0) {
    return Error{"This is no file of the contract"};
  }
  std::uint32_t version = 0;
  std::uint64_t length = 0;
  std::memcpy(&version, file.data() + 4, sizeof version);
  std::memcpy(&length, file.data() + 8, sizeof length);
  if (version != kContract) {
    return Error{"The file has version " + std::to_string(version) + " of the contract, not " +
                 std::to_string(kContract)};
  }
  if (length % 8 != 0 || length > file.size() - kHead) return Error{"The file is cut short"};
  const std::string_view text(reinterpret_cast<const char*>(file.data()) + kHead, length);
  const auto json = Json::Read(text, kDeepest);
  if (!json) return json.error();
  return Reader(file.subspan(kHead + length)).All(*json);
}

}  // namespace setuav::core
