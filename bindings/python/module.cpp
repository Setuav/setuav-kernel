// The kernel in Python: the same names, numbers in and out as numpy arrays, and a ValueError for
// what fails.
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include <limits>
#include <memory>

#include "setuav/airframe/blended_body.h"
#include "setuav/airframe/body.h"
#include "setuav/airframe/host.h"
#include "setuav/airframe/lines_body.h"
#include "setuav/airframe/tangent_root.h"
#include "setuav/airframe/wing.h"
#include "setuav/core/contract.h"
#include "setuav/core/fit.h"
#include "setuav/core/hull.h"
#include "setuav/core/line.h"
#include "setuav/core/mesh.h"
#include "setuav/core/rolling.h"
#include "setuav/core/section.h"

namespace nb = nanobind;
using namespace nb::literals;
using namespace setuav::core;

template <>
struct nb::detail::type_caster<Vec3> {
  NB_TYPE_CASTER(Vec3, const_name("tuple[float, float, float]"))

  bool from_python(handle from, uint8_t flags, cleanup_list* cleanup) noexcept {
    make_caster<std::array<double, 3>> numbers;
    if (!numbers.from_python(from, flags, cleanup)) return false;
    value = {numbers.value[0], numbers.value[1], numbers.value[2]};
    return true;
  }
  static handle from_cpp(Vec3 p, rv_policy, cleanup_list*) noexcept {
    return nb::make_tuple(p.x, p.y, p.z).release();
  }
};

namespace {

static_assert(sizeof(Vec3) == 3 * sizeof(double));

using Numbers = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using Places = nb::ndarray<const double, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu>;
using Rows = nb::ndarray<const double, nb::shape<-1, -1, 3>, nb::c_contig, nb::device::cpu>;
using RowNumbers = nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

using NumbersView = nb::ndarray<nb::numpy, const double, nb::ndim<1>>;
using PlacesView = nb::ndarray<nb::numpy, const double, nb::shape<-1, 3>>;
using RowsView = nb::ndarray<nb::numpy, const double, nb::shape<-1, -1, 3>>;
using RowNumbersView = nb::ndarray<nb::numpy, const double, nb::ndim<2>>;

template <class T>
T OrThrow(Result<T> result) {
  if (!result) throw nb::value_error(result.error().message.c_str());
  return *std::move(result);
}

std::span<const double> Span(const Numbers& numbers) { return {numbers.data(), numbers.size()}; }

std::vector<double> Copy(const Numbers& numbers) {
  return {numbers.data(), numbers.data() + numbers.size()};
}

std::vector<Vec3> CopyPlaces(const double* numbers, std::size_t count) {
  std::vector<Vec3> places(count);
  for (std::size_t i = 0; i < count; ++i) {
    places[i] = {numbers[3 * i], numbers[3 * i + 1], numbers[3 * i + 2]};
  }
  return places;
}

// An array that holds `items` itself.
template <class Array, class T>
Array Owned(std::vector<T> items, std::initializer_list<std::size_t> shape) {
  auto held = std::make_unique<std::vector<T>>(std::move(items));
  const auto* data = reinterpret_cast<const typename Array::Scalar*>(held->data());
  nb::capsule owner(held.get(), [](void* p) noexcept { delete static_cast<std::vector<T>*>(p); });
  held.release();
  return Array(data, shape, owner);
}

const double* Data(const std::vector<Vec3>& places) {
  return reinterpret_cast<const double*>(places.data());
}

NumbersView View(const std::vector<double>& numbers) {
  return NumbersView(numbers.data(), {numbers.size()});
}

void BindShapes(nb::module_& m) {
  nb::class_<Basis>(m, "Basis", "The B-spline functions of one degree over clamped knots.")
      .def(
          "__init__",
          [](Basis* self, int degree, const Numbers& knots) {
            new (self) Basis(OrThrow(Basis::Make(degree, Copy(knots))));
          },
          "degree"_a, "knots"_a)
      .def_static(
          "through",
          [](int degree, const Numbers& params) {
            return OrThrow(Basis::Through(degree, Span(params)));
          },
          "degree"_a, "params"_a, "The knots for a curve through as many points as `params`.")
      .def_prop_ro("degree", &Basis::degree)
      .def_prop_ro(
          "knots", [](const Basis& self) { return View(self.knots()); },
          nb::rv_policy::reference_internal)
      .def("__len__", &Basis::size);

  nb::class_<CurvePoint>(m, "CurvePoint", "A place on a curve, and the derivatives there.")
      .def_ro("place", &CurvePoint::place)
      .def_ro("first", &CurvePoint::first)
      .def_ro("second", &CurvePoint::second);

  nb::class_<Curve>(m, "Curve", "A NURBS curve.")
      .def(
          "__init__",
          [](Curve* self, const Basis& basis, const Places& points,
             const std::optional<Numbers>& weights) {
            new (self)
                Curve(OrThrow(Curve::Make(basis, CopyPlaces(points.data(), points.shape(0)),
                                          weights ? Copy(*weights) : std::vector<double>())));
          },
          "basis"_a, "points"_a, "weights"_a = nb::none())
      .def_prop_ro("basis", &Curve::basis, nb::rv_policy::reference_internal)
      .def_prop_ro(
          "points",
          [](const Curve& self) {
            return PlacesView(Data(self.points()), {self.points().size(), 3});
          },
          nb::rv_policy::reference_internal)
      .def_prop_ro(
          "weights",
          [](const Curve& self) -> std::optional<NumbersView> {
            if (self.weights().empty()) return std::nullopt;
            return View(self.weights());
          },
          nb::rv_policy::reference_internal)
      .def("at", &Curve::At, "t"_a, "The place at `t` and the derivatives there.");

  nb::class_<SurfacePoint>(m, "SurfacePoint", "A place on a surface, and the derivatives there.")
      .def_ro("place", &SurfacePoint::place)
      .def_ro("u", &SurfacePoint::u)
      .def_ro("v", &SurfacePoint::v)
      .def_ro("uu", &SurfacePoint::uu)
      .def_ro("uv", &SurfacePoint::uv)
      .def_ro("vv", &SurfacePoint::vv);

  nb::class_<Surface>(m, "Surface",
                      "A NURBS surface. Its points are rows along `u`, one row for each of `v`.")
      .def(
          "__init__",
          [](Surface* self, const Basis& u, const Basis& v, const Rows& points,
             const std::optional<RowNumbers>& weights) {
            const auto fits = [&](const auto& rows) {
              return rows.shape(0) == static_cast<std::size_t>(v.size()) &&
                     rows.shape(1) == static_cast<std::size_t>(u.size());
            };
            if (!fits(points) || (weights && !fits(*weights))) {
              throw nb::value_error("The rows do not fit the bases");
            }
            std::vector<double> numbers;
            if (weights) numbers.assign(weights->data(), weights->data() + weights->size());
            new (self) Surface(OrThrow(
                Surface::Make(u, v, CopyPlaces(points.data(), points.shape(0) * points.shape(1)),
                              std::move(numbers))));
          },
          "u"_a, "v"_a, "points"_a, "weights"_a = nb::none())
      .def_prop_ro("u", &Surface::u, nb::rv_policy::reference_internal)
      .def_prop_ro("v", &Surface::v, nb::rv_policy::reference_internal)
      .def_prop_ro(
          "points",
          [](const Surface& self) {
            return RowsView(Data(self.points()), {static_cast<std::size_t>(self.v().size()),
                                                  static_cast<std::size_t>(self.u().size()), 3});
          },
          nb::rv_policy::reference_internal)
      .def_prop_ro(
          "weights",
          [](const Surface& self) -> std::optional<RowNumbersView> {
            if (self.weights().empty()) return std::nullopt;
            return RowNumbersView(self.weights().data(),
                                  {static_cast<std::size_t>(self.v().size()),
                                   static_cast<std::size_t>(self.u().size())});
          },
          nb::rv_policy::reference_internal)
      .def("at", &Surface::At, "u"_a, "v"_a, "The place at `u` and `v` and the derivatives there.")
      .def("normal", &Surface::Normal, "u"_a, "v"_a,
           "The direction of `du x dv`, of length 1; all 0 where there is none.");
}

void BindWork(nb::module_& m) {
  m.def(
      "interpolate",
      [](const Basis& basis, const Numbers& params, const Places& places) {
        return OrThrow(
            Interpolate(basis, Span(params), CopyPlaces(places.data(), places.shape(0))));
      },
      "basis"_a, "params"_a, "places"_a,
      "The curve that is at each of `places` at the one of `params` beside it.");
  m.def(
      "loft",
      [](const std::vector<Curve>& sections, const Numbers& at, const Basis& along) {
        return OrThrow(Loft(sections, Span(at), along));
      },
      "sections"_a, "at"_a, "along"_a,
      "The surface through `sections`, each at the one of `at` beside it.");
  m.def(
      "sample",
      [](const Surface& surface, const Numbers& u, const Numbers& v) {
        Grid grid;
        {
          nb::gil_scoped_release release;
          grid = Sample(surface, Span(u), Span(v));
        }
        return std::pair(Owned<RowsView>(std::move(grid.places), {v.size(), u.size(), 3}),
                         Owned<RowsView>(std::move(grid.normals), {v.size(), u.size(), 3}));
      },
      "surface"_a, "u"_a, "v"_a,
      "The places and the normals where lines of `u` and of `v` cross, in rows along `u`.");
  m.def(
      "steps_within",
      [](const Surface& surface, double tolerance) {
        Steps steps = OrThrow([&] {
          nb::gil_scoped_release release;
          return StepsWithin(surface, tolerance);
        }());
        const std::size_t across = steps.u.size(), along = steps.v.size();
        return std::pair(Owned<NumbersView>(std::move(steps.u), {across}),
                         Owned<NumbersView>(std::move(steps.v), {along}));
      },
      "surface"_a, "tolerance"_a,
      "Where lines of `u` and of `v` stand for triangles that stay within `tolerance`.");
  m.def(
      "rows",
      [](const Part& part, double tolerance) {
        PartRows rows = OrThrow([&] {
          nb::gil_scoped_release release;
          return RowsWithin(part, tolerance);
        }());
        const std::size_t around = rows.around.size(), along = rows.along.size();
        return nb::typed<nb::tuple, RowsView, NumbersView, NumbersView, nb::tuple>(
            nb::make_tuple(Owned<RowsView>(std::move(rows.places), {along, around, 3}),
                           Owned<NumbersView>(std::move(rows.around), {around}),
                           Owned<NumbersView>(std::move(rows.along), {along}),
                           nb::tuple(nb::cast(rows.stations))));
      },
      "part"_a, "tolerance"_a,
      "Places on all patches of a part in rows around it, whose triangles stay within "
      "`tolerance`; where they are around and along it, by the number of the patch and how far "
      "on in it; and the rows of its stations.");
  m.def(
      "mesh",
      [](const Surface& surface, const Numbers& u, const Numbers& v) {
        Mesh mesh;
        {
          nb::gil_scoped_release release;
          mesh = Triangulate(Sample(surface, Span(u), Span(v)));
        }
        using Triangles = nb::ndarray<nb::numpy, const std::int32_t, nb::shape<-1, 3>>;
        const std::size_t places = mesh.places.size(), triangles = mesh.triangles.size();
        return nb::typed<nb::tuple, PlacesView, PlacesView, Triangles>(
            nb::make_tuple(Owned<PlacesView>(std::move(mesh.places), {places, 3}),
                           Owned<PlacesView>(std::move(mesh.normals), {places, 3}),
                           Owned<Triangles>(std::move(mesh.triangles), {triangles, 3})));
      },
      "surface"_a, "u"_a, "v"_a, "The places, their normals and the triangles between them.");
}

void BindLine(nb::module_& m) {
  nb::class_<Arm>(m, "Arm", "Where an arm ends, seen from its point.")
      .def(nb::init<double, double>(), "x"_a, "value"_a)
      .def_ro("x", &Arm::x)
      .def_ro("value", &Arm::value);

  nb::class_<LinePoint>(m, "LinePoint",
                        "A point of a line; the line finds the arms that are not given.")
      .def(nb::init<double, double, bool, std::optional<Arm>, std::optional<Arm>>(), "x"_a,
           "value"_a, "smooth"_a = true, "before"_a = nb::none(), "after"_a = nb::none())
      .def_ro("x", &LinePoint::x)
      .def_ro("value", &LinePoint::value)
      .def_ro("smooth", &LinePoint::smooth)
      .def_ro("before", &LinePoint::before)
      .def_ro("after", &LinePoint::after);

  const auto within = [](const Line& line, std::size_t point) {
    if (point >= line.points().size()) throw nb::index_error("The line has no such point");
  };
  nb::class_<Line>(m, "Line", "A line through points with an arm to each side.")
      .def(
          "__init__",
          [](Line* self, std::vector<LinePoint> points) {
            new (self) Line(OrThrow(Line::Make(std::move(points))));
          },
          "points"_a)
      .def_prop_ro("points", &Line::points, nb::rv_policy::reference_internal)
      .def(
          "before",
          [within](const Line& self, std::size_t point) {
            within(self, point);
            return self.Before(point);
          },
          "point"_a, "The arm of a point towards the one before it.")
      .def(
          "after",
          [within](const Line& self, std::size_t point) {
            within(self, point);
            return self.After(point);
          },
          "point"_a, "The arm of a point towards the one after it.")
      .def("at", nb::overload_cast<double>(&Line::At, nb::const_), "x"_a,
           "The value at `x`; that of the nearest end where there is no line.")
      .def(
          "at",
          [](const Line& self, const Numbers& x) {
            std::vector<double> values(x.size());
            for (std::size_t i = 0; i < x.size(); ++i) values[i] = self.At(x(i));
            const std::size_t count = values.size();
            return Owned<NumbersView>(std::move(values), {count});
          },
          "x"_a)
      .def("as_curve", &Line::AsCurve, "The line as one curve: x is the length, y the value.");
}

void BindContract(nb::module_& m) {
  m.attr("CONTRACT") = kContract;

  nb::class_<Patch>(m, "Patch", "One of the surfaces that a part is made of.")
      .def_ro("id", &Patch::id)
      .def_ro("surface", &Patch::surface);
  nb::class_<SharedEdge>(m, "SharedEdge", "Two edges of a part that are one.")
      .def_ro("between", &SharedEdge::between, "Their names, `<patch>:u0`, `:u1`, `:v0` or `:v1`.")
      .def_ro("sharp", &SharedEdge::sharp, "Whether the surface has a crease there.");
  nb::enum_<End>(m, "End", "How a part ends along `v`.")
      .value("FLAT", End::kFlat)
      .value("POINT", End::kPoint)
      .value("JOINED", End::kJoined)
      .value("OPEN", End::kOpen);
  nb::class_<Profile>(m, "Profile", "The outline of a section: a shape and its sizes.")
      .def(
          "__init__",
          [](Profile* self, std::string shape, const std::map<std::string, double>& sizes) {
            new (self) Profile{std::move(shape), {sizes.begin(), sizes.end()}};
          },
          "shape"_a, "sizes"_a)
      .def_ro("shape", &Profile::shape)
      .def_ro("sizes", &Profile::sizes);
  nb::class_<Station>(m, "Station",
                      "A section that a part was made along. What does not apply to it is None.")
      .def_ro("patch", &Station::patch, "The patch that it stands on.")
      .def_ro("v", &Station::v, "Where on that patch.")
      .def_ro("position", &Station::position, "The middle of the section of a body.")
      .def_ro("rotation", &Station::rotation, "How that is turned about x, then y, then z.")
      .def_ro("leading_edge", &Station::leading_edge, "Where the section of a wing begins.")
      .def_ro("chord", &Station::chord)
      .def_ro("twist", &Station::twist)
      .def_ro("profile", &Station::profile);
  nb::class_<Control>(m, "Control",
                      "A control surface: from where to where along the span, and both ends of its "
                      "hinge.")
      .def(nb::init<std::string, std::array<double, 2>, std::array<Vec3, 2>>(), "component"_a,
           "span"_a, "hinge"_a)
      .def_ro("component", &Control::component)
      .def_ro("span", &Control::span)
      .def_ro("hinge", &Control::hinge);
  nb::class_<Skeleton>(m, "Skeleton",
                       "The sections and the lines that a part was made along, and the control "
                       "surfaces that are cut from it.")
      .def_ro("stations", &Skeleton::stations)
      .def_ro("lines", &Skeleton::lines, "Each with its name, such as `leading_edge`.")
      .def_ro("controls", &Skeleton::controls);
  nb::class_<Part>(m, "Part",
                   "A body, a wing, a tip or another piece of the outer surface, in axes of its "
                   "own.")
      .def_ro("id", &Part::id)
      .def_ro("component", &Part::component, "The id of what it draws in the project.")
      .def_ro("kind", &Part::kind, "One of the kinds in OML_CONTRACT.md, such as `fuselage`.")
      .def_ro("matrix", &Part::matrix,
              "What takes it from its own axes to those of the aircraft: 4 x 4, row by row.")
      .def_ro("patches", &Part::patches)
      .def_ro("edges", &Part::edges, "The edges of its patches that are one.")
      .def_ro("ends", &Part::ends, "How it ends at the start and at the end of `v`.")
      .def_ro("skeleton", &Part::skeleton)
      .def(
          "placed",
          [](const Part& self, const std::string& id, std::string component, std::string kind,
             const Matrix& matrix, const std::array<End, 2>& ends, std::vector<Control> controls) {
            Part part = Renamed(self, id);
            part.component = std::move(component);
            part.kind = std::move(kind);
            part.matrix = matrix;
            part.ends = ends;
            part.skeleton.controls = std::move(controls);
            return part;
          },
          "id"_a, "component"_a, "kind"_a, "matrix"_a, nb::kw_only(), "ends"_a,
          "controls"_a = std::vector<Control>{},
          "The part as it is in a document: by its name there, for what it draws, where it stands, "
          "what is at its ends and which control surfaces are cut from it.");
  nb::class_<MirroredPart>(m, "MirroredPart",
                           "Another part seen in a mirror. It has no patches: `mirror_of` is the "
                           "id of that part, and the reflection is in `matrix`.")
      .def(nb::init<std::string, std::string, std::string, Matrix>(), "id"_a, "component"_a,
           "mirror_of"_a, "matrix"_a)
      .def_ro("id", &MirroredPart::id)
      .def_ro("component", &MirroredPart::component)
      .def_ro("mirror_of", &MirroredPart::mirror_of)
      .def_ro("matrix", &MirroredPart::matrix);

  nb::class_<SharesEdge>(m, "SharesEdge",
                         "A joint of two parts that have an edge in common, as a wing and its "
                         "winglet. `a` and `b` are the names of that edge.")
      .def(nb::init<std::string, std::string>(), "a"_a, "b"_a)
      .def_ro("a", &SharesEdge::a)
      .def_ro("b", &SharesEdge::b);
  nb::class_<Trace>(m, "Trace", "The line along which a part lands on a patch of its host.")
      .def_ro("patch", &Trace::patch)
      .def_ro("curve", &Trace::curve, "Its x is the `u` of the patch, its y the `v`.");
  nb::class_<LandsOn>(m, "LandsOn",
                      "A joint where an edge of a part, named by `part`, lies on the surface of "
                      "`host`, as a rounding on a wing: no farther than `within` from it.")
      .def(
          "__init__",
          [](LandsOn* self, std::string part, std::string host, double within) {
            new (self) LandsOn{std::move(part), std::move(host), {}, within};
          },
          "part"_a, "host"_a, "within"_a)
      .def_ro("part", &LandsOn::part)
      .def_ro("host", &LandsOn::host)
      .def_ro("trace", &LandsOn::trace, "Empty where it is not worked out.")
      .def_ro("within", &LandsOn::within);
  nb::class_<Enters>(m, "Enters",
                     "A joint where `part` runs into `host`, as a wing into a fuselage.")
      .def(nb::init<std::string, std::string>(), "part"_a, "host"_a)
      .def_ro("part", &Enters::part)
      .def_ro("host", &Enters::host);

  nb::class_<Document>(m, "Document", "The outer surface of an airframe: OML_CONTRACT.md.")
      .def(
          "__init__",
          [](Document* self, double tolerance, std::vector<Part> parts,
             std::vector<MirroredPart> mirrored, std::vector<Joint> joints) {
            new (self) Document{KERNEL_VERSION, tolerance, std::move(parts), std::move(mirrored),
                                std::move(joints)};
          },
          "tolerance"_a, "parts"_a, "mirrored"_a = std::vector<MirroredPart>(),
          "joints"_a = std::vector<Joint>())
      .def_ro("kernel", &Document::kernel, "The version of the kernel that made it.")
      .def_ro("tolerance", &Document::tolerance,
              "How far its surfaces may be from the shapes that they stand for.")
      .def_ro("parts", &Document::parts)
      .def_ro("mirrored", &Document::mirrored)
      .def_ro("joints", &Document::joints);

  m.def(
      "read",
      [](nb::bytes file) {
        const std::span bytes(static_cast<const std::byte*>(file.data()), file.size());
        return OrThrow([&] {
          nb::gil_scoped_release release;
          return Read(bytes);
        }());
      },
      "file"_a, "The document of a file.");
  m.def(
      "write",
      [](const Document& document) {
        const auto file = OrThrow(Write(document));
        return nb::bytes(file.data(), file.size());
      },
      "document"_a, "The file of a document.");
}

void BindRolling(nb::module_& m) {
  nb::class_<Hull>(m, "Hull",
                   "Parts that lie edge to edge, seen as one. A flat end of them is closed by a "
                   "plane unless another part goes on there.")
      .def_static(
          "of",
          [](const std::vector<std::pair<const Part*, Matrix>>& parts, double tolerance,
             double fineness) {
            std::vector<Hull::Placed> placed;
            for (const auto& [part, matrix] : parts) placed.push_back({*part, matrix});
            return std::make_shared<const Hull>(OrThrow([&] {
              nb::gil_scoped_release release;
              return Hull::Of(placed, tolerance, fineness);
            }()));
          },
          "parts"_a, nb::kw_only(), "tolerance"_a, "fineness"_a,
          "Each part comes with the matrix that places it. `tolerance` is that of the parts, "
          "`fineness` how far the triangles that places are looked for with may be off them.");
  nb::class_<Seam>(m, "Seam", "A line along which two hulls meet.")
      .def_prop_ro(
          "places",
          [](const Seam& self) { return PlacesView(Data(self.places), {self.places.size(), 3}); },
          nb::rv_policy::reference_internal)
      .def_prop_ro(
          "outs",
          [](const Seam& self) {
            return RowsView(self.outs.empty() ? nullptr : &self.outs.front()[0].x,
                            {self.outs.size(), 2, 3});
          },
          nb::rv_policy::reference_internal, "The normals of both hulls at each place.")
      .def_ro("closed", &Seam::closed)
      .def_ro("on", &Seam::on,
              "The parts of both hulls that it runs over, by their numbers there.");
  nb::class_<Narrowing>(m, "Narrowing",
                        "Within `reach` of a place the radius of a ball gets less, down to `least` "
                        "with its centre there.")
      .def(nb::init<Vec3, double, double>(), "place"_a, "least"_a, "reach"_a);
  nb::class_<Rolled>(m, "Rolled",
                     "The rounding along a seam, between the places where a ball that rolls there "
                     "touches both hulls: the arc of a circle across. Its `u` runs from the "
                     "second hull to the first one, its `v` along the seam.")
      .def_ro("part", &Rolled::part)
      .def_ro("turns", &Rolled::turns,
              "Whether, along the first and along the last `u` of each patch, the ball turns "
              "around a sharp edge.")
      .def_ro("on", &Rolled::on,
              "The parts of the first and of the second hull that the ball touches, by their "
              "numbers there.");
  nb::class_<Meeting>(m, "Meeting", "Where two hulls meet.")
      .def_static(
          "of",
          [](std::shared_ptr<const Hull> first, std::shared_ptr<const Hull> second,
             double tolerance) {
            return OrThrow([&] {
              nb::gil_scoped_release release;
              return Meeting::Of(std::move(first), std::move(second), tolerance);
            }());
          },
          "first"_a, "second"_a, nb::kw_only(), "tolerance"_a,
          "Finds all lines along which the two meet. Where they only touch, some may be missing. "
          "Fails if one of them cannot be followed.")
      .def_prop_ro("seams", &Meeting::seams, nb::rv_policy::reference_internal)
      .def(
          "rounded",
          [](const Meeting& self, const std::string& id, const std::string& component,
             double radius, double tolerance,
             const std::vector<std::vector<Narrowing>>& narrowings) {
            std::vector<Rolled> roundings = OrThrow([&] {
              nb::gil_scoped_release release;
              return self.Round(radius, tolerance, id, narrowings);
            }());
            for (Rolled& rounding : roundings) {
              rounding.part.component = component;
              rounding.part.kind = "rounding";
              rounding.part.matrix = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
            }
            return roundings;
          },
          "id"_a, "component"_a, "radius"_a, nb::kw_only(), "tolerance"_a,
          "narrowings"_a = std::vector<std::vector<Narrowing>>{},
          "The rounding along each seam, as wide as a ball that rolls there outside of both "
          "hulls. The ball is smaller near the narrowings, a list for each seam or none at all. "
          "Fails unless it gets around, as where one hull hardly reaches into the other.");
}

void BindSections(nb::module_& m) {
  nb::class_<Outline>(m, "Outline",
                      "A line along which a plane cuts a hull, counterclockwise around what is "
                      "inside of the hull, seen from where the plane's normal points.")
      .def_prop_ro(
          "places",
          [](const Outline& self) {
            return PlacesView(Data(self.places), {self.places.size(), 3});
          },
          nb::rv_policy::reference_internal, "One that closes ends where it starts.")
      .def_ro("closed", &Outline::closed,
              "Whether it goes around; if not it ends at an edge that nothing goes on from.")
      .def_ro("length", &Outline::length)
      .def_ro("area", &Outline::area,
              "What it goes around, less than 0 around a hollow; 0 of one that does not close.");
  m.def(
      "cut",
      [](std::shared_ptr<const Hull> hull, Vec3 place, Vec3 normal, double tolerance) {
        return OrThrow([&] {
          nb::gil_scoped_release release;
          return Cut(std::move(hull), place, normal, tolerance);
        }());
      },
      "hull"_a, "place"_a, "normal"_a, nb::kw_only(), "tolerance"_a,
      "The outlines of a hull in the plane through `place` that `normal` is square to. Where the "
      "plane only touches the hull there is none. Fails where it goes through parts of the hull "
      "that run into each other.");
}

void BindAirframe(nb::module_& m) {
  using namespace setuav::airframe;
  nb::class_<BodySection>(m, "BodySection",
                          "A section: where it stands, how it is turned about x, "
                          "then y, then z, and its outline.")
      .def(nb::init<Vec3, Vec3, Profile>(), "position"_a, "rotation"_a, "profile"_a);
  nb::class_<BodyEnd>(m, "BodyEnd",
                      "How full a dome closes an end onto its point, or the radius that rounds a "
                      "flat one.")
      .def(nb::init<std::optional<double>, double>(), "dome"_a = nb::none(), "rounding"_a = 0.0);
  m.def(
      "build_body",
      [](const std::string& id, std::string component, std::string kind, const Matrix& matrix,
         std::vector<BodySection> sections, bool straight, BodyEnd front, BodyEnd rear,
         double tolerance) {
        const Body body{std::move(sections), straight, front, rear};
        Part part = OrThrow([&] {
          nb::gil_scoped_release release;
          return BuildBody(body, tolerance, id);
        }());
        part.component = std::move(component);
        part.kind = std::move(kind);
        part.matrix = matrix;
        return part;
      },
      "id"_a, "component"_a, "kind"_a, "matrix"_a, "sections"_a, nb::kw_only(), "straight"_a,
      "front"_a, "rear"_a, "tolerance"_a, "The outer surface of a body through sections.");
  m.def(
      "build_lines_body",
      [](const std::string& id, std::string component, std::string kind, const Matrix& matrix,
         const Line& top, const Line& bottom, const Line& side, const Line& waist,
         const Line& top_roundness, const Line& bottom_roundness, double tolerance) {
        const LinesBody body{top, bottom, side, waist, top_roundness, bottom_roundness};
        Part part = OrThrow([&] {
          nb::gil_scoped_release release;
          return BuildLinesBody(body, tolerance, id);
        }());
        part.component = std::move(component);
        part.kind = std::move(kind);
        part.matrix = matrix;
        return part;
      },
      "id"_a, "component"_a, "kind"_a, "matrix"_a, nb::kw_only(), "top"_a, "bottom"_a, "side"_a,
      "waist"_a, "top_roundness"_a, "bottom_roundness"_a, "tolerance"_a,
      "The outer surface of a body drawn by its outlines.");
  m.def(
      "roundness_line",
      [](std::vector<LinePoint> points) { return OrThrow(RoundnessLine(std::move(points))); },
      "points"_a, "A line of roundness, in %, held between that of a box and `MOST_ROUND`.");
  m.def(
      "waist_line",
      [](std::vector<LinePoint> points) { return OrThrow(WaistLine(std::move(points))); },
      "points"_a,
      "A line of how high a body is the widest, in % of the way from its bottom to its top, held "
      "between `LOWEST_WAIST` and `HIGHEST_WAIST`.");
  m.def("exponent_of", &ExponentOf, "roundness"_a,
        "The exponent of the super-ellipse whose corners are so round, in %.");
  m.attr("MOST_ROUND") = kMostRound;
  m.attr("LOWEST_WAIST") = kLowestWaist;
  m.attr("HIGHEST_WAIST") = kHighestWaist;
}

void BindWing(nb::module_& m) {
  using namespace setuav::airframe;
  nb::class_<Airfoil>(m, "Airfoil",
                      "An airfoil over a chord of 1: its height at `s`, which is s² of the chord "
                      "behind the leading edge, above 0 on the upper side and below 0 on the lower "
                      "one.")
      .def_static(
          "naca", [](std::string_view code) { return OrThrow(Airfoil::Naca(code)); }, "code"_a,
          "That of a code of four or five digits.")
      .def_static(
          "through",
          [](const nb::ndarray<const double, nb::shape<-1, 2>, nb::c_contig, nb::device::cpu>&
                 points) {
            std::vector<std::array<double, 2>> own(points.shape(0));
            for (std::size_t i = 0; i < own.size(); ++i) own[i] = {points(i, 0), points(i, 1)};
            return OrThrow(Airfoil::Through(own));
          },
          "points"_a,
          "The one that bends as evenly as it can close to points that run from the trailing edge "
          "around the leading one: no farther from any than 1/30000 of its chord.")
      .def("shaped", &Airfoil::Shaped, nb::kw_only(), "thickness"_a = 1.0, "camber"_a = 1.0,
           "gap"_a = 0.0,
           "It with its thickness and camber so many times as large, and opened by a gap at the "
           "trailing edge.")
      .def(
          "at",
          [](const Airfoil& self, const Numbers& s) {
            std::vector<double> heights(s.size());
            for (std::size_t i = 0; i < s.size(); ++i) heights[i] = self.At(s(i)).value;
            const std::size_t count = heights.size();
            return Owned<NumbersView>(std::move(heights), {count});
          },
          "s"_a, "The heights at `s`.")
      .def(
          "__eq__", [](const Airfoil& self, const Airfoil& other) { return self == other; },
          nb::is_operator());

  nb::class_<WingSection>(m, "WingSection",
                          "A section of a lifting surface: its leading edge before it is turned "
                          "about x, then y, then z, its chord and its airfoil; and whether the "
                          "surface passes it in a curve, or how far its corner is rounded.")
      .def(nb::init<Vec3, Vec3, double, Airfoil, bool, double>(), "position"_a, "rotation"_a,
           "chord"_a, "airfoil"_a, "smooth"_a = false, "rounding"_a = 0.0);

  // What a builder gives, as a part of `component`.
  const auto placed = [](auto build, std::string component, const char* kind,
                         const Matrix& matrix) {
    Part part = OrThrow([&] {
      nb::gil_scoped_release release;
      return build();
    }());
    part.component = std::move(component);
    part.kind = kind;
    part.matrix = matrix;
    return part;
  };
  m.def(
      "build_wing",
      [placed](const std::string& id, std::string component, const Matrix& matrix,
               std::vector<WingSection> sections, double pivot, std::optional<double> begins,
               double tolerance) {
        const Wing wing{std::move(sections), pivot, begins};
        return placed([&] { return BuildWing(wing, tolerance, id); }, std::move(component),
                      "lifting_surface", matrix);
      },
      "id"_a, "component"_a, "matrix"_a, "sections"_a, nb::kw_only(), "pivot"_a,
      "begins"_a = nb::none(), "tolerance"_a,
      "The outer surface of a lifting surface. Its `u` is the root of the share of the chord that "
      "a place lies behind the leading edge, its `v` how far y goes along the span.");
  m.def(
      "carried_tip",
      [placed](const std::string& id, std::string component, const Part& wing, const Curve& leading,
               const Curve& trailing, const Curve& height) {
        const Guides guides{leading, trailing, height};
        return placed([&] { return BuildCarriedTip(wing, guides, id); }, std::move(component),
                      "tip", wing.matrix);
      },
      "id"_a, "component"_a, "wing"_a, nb::kw_only(), "leading"_a, "trailing"_a, "height"_a,
      "A tip that carries the last section of a wing on between two edges; `height` is which way "
      "and how far one as long as the chord goes.");
  m.def(
      "carried_root",
      [placed](const std::string& id, std::string component, const Part& wing,
               const std::vector<std::tuple<Curve, Curve, Curve>>& guides) {
        std::vector<Guides> all;
        for (const auto& [leading, trailing, height] : guides) {
          all.push_back({leading, trailing, height});
        }
        return placed([&] { return BuildCarriedRoot(wing, all, id); }, std::move(component), "root",
                      wing.matrix);
      },
      "id"_a, "component"_a, "wing"_a, "guides"_a,
      "A root that the first section of a wing is carried along: between a leading and a trailing "
      "edge, with which way and how far a height as long as the chord goes, one such three after "
      "the other, the last up to the wing.");
  m.def(
      "cap",
      [placed](const std::string& id, std::string component, const Part& wing, Vec3 leading,
               Vec3 trailing, bool round, double tolerance) {
        const Cap cap{leading, trailing, round};
        return placed([&] { return BuildCap(wing, cap, tolerance, id); }, std::move(component),
                      "tip", wing.matrix);
      },
      "id"_a, "component"_a, "wing"_a, nb::kw_only(), "leading"_a, "trailing"_a, "round"_a,
      "tolerance"_a,
      "A tip that closes the end of a wing over its edge: how far out that goes where the section "
      "is thickest, if this is at the leading and at the trailing edge.");
  m.def(
      "fit",
      [](const Numbers& at, const std::vector<Places>& ways, const std::vector<double>& within) {
        if (ways.size() != within.size()) {
          throw nb::value_error("There is not one tolerance to each way");
        }
        const Basis fine = OrThrow(Basis::Through(3, Span(at)));
        std::vector<Curve> dense;
        for (const Places& way : ways) {
          dense.push_back(
              OrThrow(Interpolate(fine, Span(at), CopyPlaces(way.data(), way.shape(0)))));
        }
        return OrThrow(FitTogether(
            [&](double t, std::span<Moving> all) {
              for (std::size_t k = 0; k < all.size(); ++k) {
                const CurvePoint point = dense[k].At(t);
                all[k] = {point.place, point.first};
              }
            },
            within, {at(0), at(at.size() - 1)}));
      },
      "at"_a, "ways"_a, "within"_a,
      "Curves of one basis, each within its tolerance of the smooth one through the places of a "
      "way at the parameters `at`.");
}

void BindBlendedBody(nb::module_& m) {
  using namespace setuav::airframe;
  nb::class_<WingEdge>(m, "WingEdge",
                       "A section of a lifting surface, and which way its places go on from there: "
                       "curves of one basis around it.")
      .def(nb::init<Curve, Curve>(), "section"_a, "way"_a)
      .def_ro("section", &WingEdge::section)
      .def_ro("way", &WingEdge::way);
  m.def(
      "wing_edge", [](const Part& wing, double v) { return OrThrow(EdgeOf(wing, v)); }, "wing"_a,
      "v"_a, "The section of a lifting surface at `v`.");
  auto blended =
      nb::class_<BlendedBody>(
          m, "BlendedBody",
          "A body that the middle of a wing widens into: from the side between a top and a bottom "
          "line, from above between a front and a rear edge over how far out they are, up to the "
          "wing "
          "on the side of +y. The fullness says in % how far out its top and its bottom stay as "
          "they "
          "are in the middle.")
          .def(nb::init<Line, Line, Line, Line, double, double, WingEdge>(), nb::kw_only(), "top"_a,
               "bottom"_a, "front"_a, "rear"_a, "top_fullness"_a, "bottom_fullness"_a, "wing"_a)
          .def(
              "places",
              [](const BlendedBody& self, const Numbers& u, const Numbers& out) {
                std::vector<Vec3> places = OrThrow(PlacesOn(self, Span(u), Span(out)));
                return Owned<RowsView>(std::move(places), {out.size(), u.size(), 3});
              },
              "u"_a, "out"_a,
              "Where its surface has each of `u` so far `out` on the side of +y, in rows along "
              "`u`; "
              "0 is of its upper side and -0 of its lower one.");
  blended.def(
      "around",
      [](const BlendedBody& self, const Numbers& x) {
        std::vector<double> around = OrThrow(AroundTo(self, Span(x)));
        return Owned<NumbersView>(std::move(around), {x.size()});
      },
      "x"_a,
      "The `u` of the upper side that its middle has at each `x`; below 0 on the lower one.");
  m.def(
      "build_blended_body",
      [](const std::string& id, std::string component, const Matrix& matrix,
         const BlendedBody& body, double tolerance) {
        Part part = OrThrow([&] {
          nb::gil_scoped_release release;
          return BuildBlendedBody(body, tolerance, id);
        }());
        part.component = std::move(component);
        part.kind = "fuselage";
        part.matrix = matrix;
        return part;
      },
      "id"_a, "component"_a, "matrix"_a, "body"_a, nb::kw_only(), "tolerance"_a,
      "The outer surface of a body that a wing widens into. Its `u` runs around it as around the "
      "wing, its `v` from the one wing to the other.");
  m.def("half_way", &HalfWay, "fullness"_a,
        "Where on the way out, from 0 in the middle to 1 at the wing, a side of such a fullness "
        "has left half of the middle behind.");
}

void BindRoot(nb::module_& m) {
  using namespace setuav::airframe;
  nb::class_<Host>(
      m, "Host",
      "The surface of a body that lifting surfaces stand on: parts in one frame, whose "
      "length runs along x.")
      .def_static(
          "of",
          [](const std::vector<const Part*>& parts, double tolerance) {
            std::vector<Part> own;
            for (const Part* part : parts) own.push_back(*part);
            return std::make_shared<const Host>(OrThrow([&] {
              nb::gil_scoped_release release;
              return Host::Of(own, tolerance);
            }()));
          },
          "parts"_a, "tolerance"_a, "The body that `parts` make up, all in its axes.")
      .def(
          "entry",
          [](const Host& self, const Places& places, Vec3 way) {
            std::vector<double> far;
            for (Vec3 from : CopyPlaces(places.data(), places.shape(0))) {
              far.push_back(
                  self.Entry(from, way).value_or(std::numeric_limits<double>::quiet_NaN()));
            }
            const std::size_t count = far.size();
            return Owned<NumbersView>(std::move(far), {count});
          },
          "places"_a, "way"_a,
          "How far it is from each of `places` along `way`, which has a length of 1, into the "
          "body: "
          "0 from within it, not a number where it does not lead there.");
  nb::class_<Footprint>(m, "Footprint",
                        "Where a wing meets its body: a stretch of the length of that and one of "
                        "the angle around it.")
      .def_ro("front", &Footprint::front)
      .def_ro("rear", &Footprint::rear)
      .def_ro("low", &Footprint::low)
      .def_ro("high", &Footprint::high);
  nb::class_<Standing>(
      m, "Standing",
      "A lifting surface that comes out of a body, `to_body` being the matrix that "
      "places it in the axes of that.")
      .def(
          "__init__",
          [](Standing* self, const Part& wing, const Host& body, const Matrix& to_body,
             double tolerance) {
            new (self) Standing(OrThrow([&] {
              nb::gil_scoped_release release;
              return Standing::Of(wing, body, to_body, tolerance);
            }()));
          },
          "wing"_a, "body"_a, "to_body"_a, nb::kw_only(), "tolerance"_a)
      .def_prop_ro("clear", &Standing::clear, "The `v` from which on it is outside the body.")
      .def_prop_ro("footprint", &Standing::footprint,
                   "Where it meets the body, run straight on from there.")
      .def("outside", &Standing::Outside, "distance"_a,
           "The `v` from which on it is that far outside, at most halfway to its tip.");
  nb::class_<Reach>(m, "Reach",
                    "How far a root spreads over the body from where its wing would meet it, in "
                    "mm: ahead of it, behind it, and beside its upper and its lower side.")
      .def(nb::init<double, double, double, double>(), "front"_a, "rear"_a, "top"_a, "bottom"_a);
  nb::class_<TangentRoot>(m, "TangentRoot",
                          "The root of a wing from its section at `begins`, outside a body, that "
                          "leaves it along its surface and lands on the body along that of the "
                          "body. `own` is where the wing meets the body, `others` are where others "
                          "do.")
      .def(
          "__init__",
          [](TangentRoot* self, const Part& wing, double begins, std::shared_ptr<const Host> body,
             const Matrix& to_body, const Footprint& own, const std::vector<Footprint>& others) {
            new (self) TangentRoot(OrThrow([&] {
              nb::gil_scoped_release release;
              return TangentRoot::Of(wing, begins, std::move(body), to_body, own, others);
            }()));
          },
          "wing"_a, "begins"_a, "body"_a, "to_body"_a, "own"_a, "others"_a)
      .def(
          "share",
          [](const TangentRoot& self, const Reach& reach) {
            return OrThrow([&] {
              nb::gil_scoped_release release;
              return self.Share(reach);
            }());
          },
          "reach"_a, "How much of `reach`, up to 1, the skin takes without folding.")
      .def(
          "landing",
          [](const TangentRoot& self, const Reach& reach, const Numbers& u) {
            std::vector<Vec3> places = OrThrow(self.Landing(reach, Span(u)));
            return Owned<PlacesView>(std::move(places), {u.size(), 3});
          },
          "reach"_a, "u"_a,
          "Where a skin with all of `reach` lands at each `u` of the wing, in its axes.")
      .def(
          "most_pulled",
          [](const TangentRoot& self) {
            std::vector<std::pair<double, double>> all;
            for (const auto& [u, most] : self.MostPulled()) all.emplace_back(u, most);
            return all;
          },
          "For the front, the rear, the top and the bottom the `u` where each spreads the root the "
          "most, and from how many mm on it hardly spreads it any more.")
      .def(
          "build",
          [](const TangentRoot& self, const std::string& id, std::string component,
             const Matrix& matrix, const Reach& reach, double tolerance) {
            Part part = OrThrow([&] {
              nb::gil_scoped_release release;
              return self.Build(reach, tolerance, id);
            }());
            part.component = std::move(component);
            part.kind = "root";
            part.matrix = matrix;
            return part;
          },
          "id"_a, "component"_a, "matrix"_a, "reach"_a, nb::kw_only(), "tolerance"_a,
          "The skin with all of `reach`, from the body to the wing, in the axes of that.");
}

}  // namespace

NB_MODULE(_kernel, m) {
  m.attr("__version__") = KERNEL_VERSION;
  BindShapes(m);
  BindWork(m);
  BindLine(m);
  BindContract(m);
  BindRolling(m);
  BindSections(m);
  BindAirframe(m);
  BindWing(m);
  BindBlendedBody(m);
  BindRoot(m);
}
