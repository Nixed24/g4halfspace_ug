#ifndef G4_HALF_TRIM_UTILS_HH
#define G4_HALF_TRIM_UTILS_HH

#include "G4HalfSurface.hh"

#include "TopoDS_Face.hxx"

#include <Geom_Plane.hxx>

namespace G4HalfTrimUtils
{
    G4HalfSurface* ConvertToHalfPlane(const TopoDS_Face& face);
    G4HalfSurface* ConvertToHalfSphere(const TopoDS_Face& face);
#if 0
    G4TwoVector ProjectToPlaneUV(const Handle_Geom_Plane& plane, const G4ThreeVector& p);
#endif
}

#endif