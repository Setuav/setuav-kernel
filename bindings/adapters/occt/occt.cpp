#include "setuav/occt/occt.h"

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <Standard_Failure.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColStd_Array2OfReal.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Solid.hxx>
#include <algorithm>
#include <vector>

namespace setuav::occt {
namespace {

using core::Basis;
using core::Error;
using core::Part;
using core::Result;
using core::Surface;

// The knots of `basis`, each once, and how often each comes.
struct Knots {
  TColStd_Array1OfReal values;
  TColStd_Array1OfInteger counts;

  explicit Knots(const Basis& basis)
      : values(1, static_cast<int>(basis.Breaks().size())), counts(1, values.Length()) {
    const std::vector<double> breaks = basis.Breaks();
    for (int i = 1; i <= values.Length(); ++i) {
      values(i) = breaks[i - 1];
      counts(i) =
          static_cast<int>(std::count(basis.knots().begin(), basis.knots().end(), breaks[i - 1]));
    }
  }
};

Handle(Geom_BSplineSurface) SurfaceOf(const Surface& surface) {
  const int across = surface.u().size(), along = surface.v().size();
  TColgp_Array2OfPnt poles(1, across, 1, along);
  TColStd_Array2OfReal weights(1, across, 1, along);
  for (int j = 0; j < along; ++j) {
    for (int i = 0; i < across; ++i) {
      const std::size_t at = surface.Index(i, j);
      const core::Vec3 point = surface.points()[at];
      poles(i + 1, j + 1) = gp_Pnt(point.x, point.y, point.z);
      weights(i + 1, j + 1) = surface.weights().empty() ? 1.0 : surface.weights()[at];
    }
  }
  const Knots u(surface.u()), v(surface.v());
  return new Geom_BSplineSurface(poles, weights, u.values, v.values, u.counts, v.counts,
                                 surface.u().degree(), surface.v().degree());
}

// Whether the two edges along the length of `surface`, or the two around it, meet: at an end that
// is no point itself.
bool MeetsItself(const Handle(Geom_BSplineSurface) & surface, bool around) {
  double u[2], v[2];
  surface->Bounds(u[0], u[1], v[0], v[1]);
  const auto apart = [&](double u0, double v0, double u1, double v1) {
    return surface->Value(u0, v0).Distance(surface->Value(u1, v1)) > Precision::Confusion();
  };
  for (int end : {0, 1}) {
    const double middle = 0.5 * (around ? u[0] + u[1] : v[0] + v[1]);
    if (around ? !apart(u[0], v[end], u[1], v[end]) && apart(u[0], v[end], middle, v[end])
               : !apart(u[end], v[0], u[end], v[1]) && apart(u[end], v[0], u[end], middle)) {
      return true;
    }
  }
  return false;
}

std::vector<TopoDS_Face> FacesIn(const Part& part) {
  std::vector<TopoDS_Face> faces;
  for (const core::Patch& patch : part.patches) {
    const Handle(Geom_BSplineSurface) surface = SurfaceOf(patch.surface);
    double u0, u1, v0, v1;
    surface->Bounds(u0, u1, v0, v1);
    std::vector<double> around{u0, u1}, along{v0, v1};
    if (MeetsItself(surface, true)) around.insert(around.begin() + 1, 0.5 * (u0 + u1));
    if (MeetsItself(surface, false)) along.insert(along.begin() + 1, 0.5 * (v0 + v1));
    for (std::size_t j = 0; j + 1 < along.size(); ++j) {
      for (std::size_t i = 0; i + 1 < around.size(); ++i) {
        // Each on a surface of its own: an edge has one curve on every surface, and where two of
        // these faces meet it is at both ends of that.
        const Handle(Geom_Surface) own = Handle(Geom_Surface)::DownCast(surface->Copy());
        faces.push_back(BRepBuilderAPI_MakeFace(own, around[i], around[i + 1], along[j],
                                                along[j + 1], Precision::Confusion()));
      }
    }
  }
  return faces;
}

// The planes that close the openings of `skin`.
std::vector<TopoDS_Face> CapsOf(const TopoDS_Shape& skin) {
  const ShapeAnalysis_FreeBounds bounds(skin, Precision::Confusion());
  std::vector<TopoDS_Face> caps;
  for (TopExp_Explorer wire(bounds.GetClosedWires(), TopAbs_WIRE); wire.More(); wire.Next()) {
    caps.push_back(BRepBuilderAPI_MakeFace(TopoDS::Wire(wire.Current()), Standard_True));
  }
  return caps;
}

TopoDS_Shape Sewed(const std::vector<TopoDS_Face>& faces) {
  BRepBuilderAPI_Sewing sewing(Precision::Confusion());
  for (const TopoDS_Face& face : faces) sewing.Add(face);
  sewing.Perform();
  return sewing.SewedShape();
}

}  // namespace

Result<std::vector<TopoDS_Shape>> FacesOf(const Part& part) try {
  std::vector<TopoDS_Shape> faces;
  for (const TopoDS_Face& face : FacesIn(part)) faces.push_back(face);
  return faces;
} catch (const Standard_Failure& failure) {
  return Error{part.id + ": " + failure.GetMessageString()};
}

Result<TopoDS_Shape> SolidOf(const Part& part) try {
  for (core::End end : part.ends) {
    if (end != core::End::kFlat && end != core::End::kPoint) {
      return Error{part.id + " is not closed by itself"};
    }
  }
  std::vector<TopoDS_Face> faces = FacesIn(part);
  for (const TopoDS_Face& cap : CapsOf(Sewed(faces))) faces.push_back(cap);
  const TopoDS_Shape skin = Sewed(faces);
  TopExp_Explorer shell(skin, TopAbs_SHELL);
  if (!shell.More() || !BRep_Tool::IsClosed(shell.Current())) {
    return Error{part.id + " does not close"};
  }
  TopoDS_Solid solid = BRepBuilderAPI_MakeSolid(TopoDS::Shell(shell.Current()));
  BRepLib::OrientClosedSolid(solid);
  if (!BRepCheck_Analyzer(solid).IsValid()) return Error{part.id + " is no valid solid"};
  return TopoDS_Shape(solid);
} catch (const Standard_Failure& failure) {
  return Error{part.id + ": " + failure.GetMessageString()};
}

}  // namespace setuav::occt
