#ifndef G4_HALF_TRIM_UTILS_HH
#define G4_HALF_TRIM_UTILS_HH

#include "G4HalfSurface.hh"
#include "G4HalfSolid.hh"
#include "G4HalfTrim.hh"

#include "TopoDS_Face.hxx"

#include <Geom_Plane.hxx>

namespace G4HalfTrimUtils
{
    G4HalfSurface* ConvertToHalfPlane(const TopoDS_Face& face);
    G4HalfSurface* ConvertToHalfSphere(const TopoDS_Face& face);

    G4TwoVector ProjectToPlaneUV(const Handle(Geom_Plane)& plane, const G4ThreeVector& p);

    G4ThreeVector ClosestPointToLineSegment(const TrimCurve& curve, const G4ThreeVector& p);

    G4HalfSolid* ConvertToHalfSolid(const TopoDS_Shape& loadedShape);

    G4SurfaceMeshCGAL* ConvertToSurfaceMesh(const std::vector<TopoDS_Face>& faces,
                                            G4double linDeflection,
                                            G4double angDeflection);

}

#endif