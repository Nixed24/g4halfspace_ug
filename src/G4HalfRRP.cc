#include "G4HalfRRP.hh"
#include "G4HalfIntersectionSolid.hh"
#include "G4HalfSurface.hh"
#include "G4HalfPlane.hh"

G4HalfRRP::G4HalfRRP(G4double xmin, G4double xmax, G4double ymin, G4double ymax, G4double zmin, G4double zmax)
    :CachedSolid{nullptr}
{
    const std::vector<G4HalfSurface*> faceList({
        new G4HalfPlane(G4ThreeVector(1,0,0), xmax),
        new G4HalfPlane(G4ThreeVector(0,1,0), ymax),
        new G4HalfPlane (G4ThreeVector(0,0,1), zmax),
        new G4HalfPlane (G4ThreeVector(-1,0,0), xmin),
        new G4HalfPlane (G4ThreeVector(0,-1,0), ymin),
        new G4HalfPlane (G4ThreeVector(0,0,-1), zmin)
    });


    this->CachedSolid = new G4HalfIntersectionSolid(faceList, {}, "G4HalfRRP");
}

G4HalfRRP::G4HalfRRP(const G4ThreeVector &d, const G4ThreeVector &c)
:G4HalfRRP(
    -d.x() + c.x(), d.x() + c.x(),
    -d.y() + c.y(), d.y() + c.y(),
    -d.z() + c.z(), d.z() + c.z()
    )
{}

G4HalfRRP::G4HalfRRP(G4HalfIntersectionSolid *s) : CachedSolid(s)
{}

G4HalfRRP::~G4HalfRRP()
{
    delete CachedSolid;
}

G4double G4HalfRRP::ImplicitFunction(const G4ThreeVector &p) const
{
    return CachedSolid->ImplicitFunction(p);
}

std::vector<G4ThreeVector> G4HalfRRP::RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    std::vector<RayHit> rayHits;
    std::vector<G4ThreeVector> hits;

    CachedSolid->GetSolidRayIntersections(p, v, rayHits, false);

    for (const auto& rayHit : rayHits)
    {
        hits.push_back(rayHit.intersection);
    }

    return hits;
}

G4double G4HalfRRP::DistanceToSurface(const G4ThreeVector &p) const
{
    if (this->Inside(p) == kInside) return -CachedSolid->DistanceToOut(p);
    if (this->Inside(p) == kOutside) return CachedSolid->DistanceToIn(p);
    return 0;
}

G4double G4HalfRRP::DistanceToSurface(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    if (this->Inside(p) == kInside) return -CachedSolid->DistanceToOut(p, v, false, nullptr, nullptr);
    if (this->Inside(p) == kOutside) return CachedSolid->DistanceToIn(p, v);
    return 0;
}

void G4HalfRRP::Transform(const G4AffineTransform &t)
{
    const auto transformedSolid = CachedSolid->Transform(t);

    delete CachedSolid;

    CachedSolid = transformedSolid;
}

G4ThreeVector G4HalfRRP::ClosestSurfacePoint(const G4ThreeVector &p) const
{
    return CachedSolid->ClosestSurfacePoint(p );
}

G4ThreeVector G4HalfRRP::SurfaceNormal(const G4ThreeVector &p) const
{
    const G4ThreeVector surfacePoint = CachedSolid->ClosestSurfacePoint(p);

    return CachedSolid->SurfaceNormal(surfacePoint);
}

void G4HalfRRP::GetExtent(G4ThreeVector &maxBounds, G4ThreeVector &minBounds, const G4ThreeVector &boundLimit) const
{
    maxBounds = boundLimit;
    minBounds = -boundLimit;
}

G4HalfSurface *G4HalfRRP::CopyTransform(const G4AffineTransform &t) const
{
    return new G4HalfRRP(CachedSolid->Transform(t));
}

G4SurfaceMeshCGAL *G4HalfRRP::GetSurfaceMesh()
{
    return CachedSolid->GetSurfaceMesh();
}

std::ostream &G4HalfRRP::StreamInfo(std::ostream &os) const
{
    os << "G4HalfRRP" << G4endl;

    return os;
}
