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
    const G4ThreeVector v{1, 2, 3};
    const G4ThreeVector vUnit = v.unit();
    std::vector<G4double> ts;

    for (const auto &surface: trimSurfaces_)
    {
        const std::vector<G4ThreeVector> intersections = surface->RayIntersection(p, vUnit);
        for (const auto &hit : intersections)
        {
            const G4double t = (p - hit).dot(vUnit);
            if (t > 0) ts.push_back(t);
        }
    }

    std::sort(ts.begin(), ts.end());
    G4int crossingNumber = 0;
    for (std::size_t i = 0; i < ts.size(); ++i)
    {
        if (i == 0 || ts[i] - ts[i - 1] > 1e-9) ++crossingNumber;
    }

    return crossingNumber;
}

EInside G4HalfBasicTrimSolid::Inside(const G4ThreeVector& p) const
{
    for (const auto &surface: trimSurfaces_)
    {
        if (surface->Inside(p) == kSurface) return kSurface;
    }

    const G4int crossing = CountCrossings(p);

    if (crossing % 2 == 0) return kOutside;

    return kInside;
}

std::vector<G4ThreeVector> G4HalfBasicTrimSolid::RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    const G4ThreeVector vUnit = v.unit();
    std::vector<G4ThreeVector> intersections;

    for (const auto &ts : trimSurfaces_)
    {
        const std::vector<G4ThreeVector> &i = ts->RayIntersection(p, vUnit);

        intersections.insert(intersections.end(), i.begin(), i.end());
    }

    std::sort(intersections.begin(), intersections.end(),
        [&p](const G4ThreeVector &a, const G4ThreeVector &b)
        {
            const G4double da = (p - a).mag();
            const G4double db = (p - b).mag();

            return da < db;
        });

    return intersections;
}

