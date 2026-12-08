#ifndef G4_HALF_TRIM_UTILS_HH
#define G4_HALF_TRIM_UTILS_HH

#include "G4HalfSurface.hh"
#include "TopoDS_Face.hxx"

namespace G4HalfTrimUtils
{
    static G4HalfSurface* ConvertToHalfPlane(const TopoDS_Face& face);
    static G4HalfSurface* ConvertToHalfSphere(const TopoDS_Face& face);

}

#endif