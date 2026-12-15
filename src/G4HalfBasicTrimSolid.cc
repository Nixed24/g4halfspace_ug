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

    for (const auto &surface: trimSurfaces_)
    {
        const std::vector<G4ThreeVector> &intersections = surface->RayIntersection(p, vUnit);
        crossings.insert(crossings.end(), intersections.begin(), intersections.end());
    }

    crossings.erase(std::remove_if(
        crossings.begin(), crossings.end(),
        [this, &vUnit](const G4ThreeVector &p)
        {
            const G4ThreeVector before = p - vUnit*2*1e-9;
            const G4ThreeVector after = p + vUnit*2*1e-9;

            return Inside(before) == kOutside && Inside(after) == kInside;
        }));

    return static_cast<G4int>(crossings.size());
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

