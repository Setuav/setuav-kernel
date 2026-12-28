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

std::vector<TopoDS_Face> FacesIn(const Part& part) {
  std::vector<TopoDS_Face> faces;
  for (const core::Patch& patch : part.patches) {
    const Handle(Geom_BSplineSurface) surface = SurfaceOf(patch.surface);
    double u0, u1, v0, v1;
    surface->Bounds(u0, u1, v0, v1);
    std::vector<double> cuts{u0, u1};
    if (surface->IsUClosed()) cuts.insert(cuts.begin() + 1, 0.5 * (u0 + u1));
    for (std::size_t i = 0; i + 1 < cuts.size(); ++i) {
      faces.push_back(
          BRepBuilderAPI_MakeFace(surface, cuts[i], cuts[i + 1], v0, v1, Precision::Confusion()));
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
