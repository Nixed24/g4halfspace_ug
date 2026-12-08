#include "G4HalfTrimUtils.hh"

#include "G4HalfPlane.hh"
#include "G4HalfSphere.hh"

#include "Geom_Surface.hxx"
#include "Geom_Plane.hxx"
#include "Geom_SphericalSurface.hxx"
#include <BRep_Tool.hxx>

G4HalfSurface *G4HalfTrimUtils::ConvertToHalfPlane(const TopoDS_Face& face)
{
    const Handle_Geom_Surface geometry = BRep_Tool::Surface(face);
    const auto plane = Handle_Geom_Plane::DownCast(geometry);

    if (plane.IsNull())
        throw std::invalid_argument("Passed in surface not a plane");

    G4ThreeVector normal =
    {
        plane->Axis().Direction().X(),
        plane->Axis().Direction().Y(),
        plane->Axis().Direction().Z()
    };

    if (face.Orientation() == TopAbs_REVERSED) {
        normal = -normal;
    }

    const G4ThreeVector planePoint =
    {
        plane->Location().X(),
        plane->Location().Y(),
        plane->Location().Z()
    };

    const G4double d = normal.dot(planePoint);

    return new G4HalfPlane(normal.unit(), d);
}

G4HalfSurface *G4HalfTrimUtils::ConvertToHalfSphere(const TopoDS_Face& face)
{
    const Handle_Geom_Surface geometry = BRep_Tool::Surface(surface.face);
    const Handle_Geom_SphericalSurface sphere = Handle_Geom_SphericalSurface::DownCast(geometry);

    if (sphere.IsNull())
        throw std::invalid_argument("Passed in surface is not a spherical surface.");

    const G4ThreeVector centre =
    {
        sphere->Location().X(),
        sphere->Location().Y(),
        sphere->Location().Z()
    };

    const G4double radius = sphere->Radius();

    return new G4HalfSphere(radius, centre);
}
