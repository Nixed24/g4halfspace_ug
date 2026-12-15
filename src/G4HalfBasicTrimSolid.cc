#include "G4HalfBasicTrimSolid.hh"

G4HalfBasicTrimSolid::G4HalfBasicTrimSolid() {}

G4HalfBasicTrimSolid::G4HalfBasicTrimSolid(const std::vector<G4HalfTrim *> &trimSurfaces)
    : trimSurfaces_(trimSurfaces)
{}

G4HalfBasicTrimSolid::~G4HalfBasicTrimSolid()
{
    for (const auto &surface: trimSurfaces_)
        delete surface;
}

G4int G4HalfBasicTrimSolid::CountCrossings(const G4ThreeVector& p) const
{
    const G4ThreeVector vUnit{1.0, 0.0, 0.0};
    std::vector<G4ThreeVector> crossings;
    G4int winding{0};

    for (const auto &surface: trimSurfaces_)
    {
        const std::vector<G4ThreeVector> intersections = surface->RayIntersection(p, vUnit);

        for (const auto &intersection: intersections)
        {
            const G4double distance = (intersection - p).dot(vUnit);
            if (distance < -1e-9) continue;

            const G4ThreeVector normal = surface->SurfaceNormal(intersection);
            winding += vUnit.dot(normal) > 0 ? 1 : -1; // Sign function
        }

    }

    return winding;
}

EInside G4HalfBasicTrimSolid::Inside(const G4ThreeVector& p) const
{
    for (const auto &surface: trimSurfaces_)
    {
        if (surface->Inside(p) == kSurface) return kSurface;
    }

    G4int crossing = CountCrossings(p);

    if (crossing % 2 == 0) return kOutside;

    return kInside;
}

