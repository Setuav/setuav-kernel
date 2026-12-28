#pragma once
// Parts of a contract as shapes of OpenCASCADE.
#include <TopoDS_Shape.hxx>
#include <vector>

#include "setuav/core/contract.h"
#include "setuav/core/result.h"

namespace setuav::occt {

// The faces of `part` in its own frame, one for each patch and in their order; two for one that
// closes around the section, as OpenCASCADE's intersections do not end on a face that meets itself.
core::Result<std::vector<TopoDS_Shape>> FacesOf(const core::Part& part);

// The solid that `part` encloses, in its own frame, its flat ends closed by a plane. Fails if it
// has an end that is joined or open.
core::Result<TopoDS_Shape> SolidOf(const core::Part& part);

}  // namespace setuav::occt
