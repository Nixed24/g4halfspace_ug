#include "G4HalfBasicTrimSolid.hh"
#include "G4HalfTrimUtils.hh"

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
    // Choose the vector in a smarter way later
    const G4ThreeVector v{1, 0, 0};
    const G4ThreeVector vUnit = v.unit();
    std::vector<G4double> ts;

    for (const auto &surface: trimSurfaces_)
    {
        const std::vector<G4ThreeVector> intersections = surface->RayIntersection(p, vUnit);
        for (const auto &hit : intersections)
        {
            const G4double t = (hit - p).dot(vUnit);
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
        // This should already reject backward rays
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

G4ThreeVector G4HalfBasicTrimSolid::ClosestSurfacePoint(const G4ThreeVector &p) const
{
    G4double bestDistance{kInfinity};
    G4ThreeVector best;

    for (const auto &ts : trimSurfaces_)
    {
        const G4ThreeVector candidatePoint = ts->ClosestSurfacePoint(p);
        const G4double candidateDistance = (p - candidatePoint).mag();

        if (candidateDistance < bestDistance)
        {
            bestDistance = candidateDistance;
            best = candidatePoint;
        }
    }

    return best;
}

G4double G4HalfBasicTrimSolid::SignedDistance(const G4ThreeVector &p) const
{
    const G4ThreeVector q = ClosestSurfacePoint(p);

    return Inside(p) == kInside ? (p - q).mag() : -(p - q).mag();
}

G4ThreeVector G4HalfBasicTrimSolid::SurfaceNormal(const G4ThreeVector &p) const
{
    const G4HalfTrim* nearest = nullptr;
    G4double best = kInfinity;

    for (const auto &ts : trimSurfaces_)
    {
        const G4double t = (ts->ClosestSurfacePoint(p) - p).mag();

        if (t < best)
        {
            best = t;
            nearest = ts;
        }
    }

    if (!nearest)
        throw std::logic_error("G4HalfBasicTrimSolid::SurfaceNormal : Could not find suitable face for normal calculation.");

    return nearest->SurfaceNormal(p);
}

G4HalfBasicTrimSolid *G4HalfBasicTrimSolid::CopyTransform(const G4AffineTransform &t) const
{
    throw std::logic_error("Copy transform currently unsupported.");
#if 0
    std::vector<G4HalfTrim*> trims;

    for (const auto &ts : trimSurfaces_)
    {
        G4HalfTrim* transformedSurface = ts->CopyTransform(t);
        trims.push_back(transformedSurface); // Will not work for now
    }

    return new G4HalfBasicTrimSolid(trims);
#endif
}

void G4HalfBasicTrimSolid::Transform(const G4AffineTransform &t)
{
    for (const auto &ts : trimSurfaces_)
    {
        ts->Transform(t);
    }
}

std::ostream& G4HalfBasicTrimSolid::StreamInfo(std::ostream &os) const
{
    os << "G4HalfBasicTrimSolid" << G4endl;

    return os;
}

// Claude generated
G4SurfaceMeshCGAL* G4HalfBasicTrimSolid::GetSurfaceMesh()
{
    std::vector<TopoDS_Face> faces;
    for (const auto* ts : trimSurfaces_) faces.push_back(ts->GetFace());
    return G4HalfTrimUtils::ConvertToSurfaceMesh(faces, 0.1, 0.5);
}

