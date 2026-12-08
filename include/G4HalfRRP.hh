#ifndef G4_HALF_RRP
#define G4_HALF_RRP

#include "G4HalfSurface.hh"
#include "G4HalfIntersectionSolid.hh"

class G4HalfRRP : public G4HalfSurface
{
    G4HalfIntersectionSolid* CachedSolid;

public:
    G4HalfRRP(G4double xmin, G4double xmax, G4double ymin, G4double ymax, G4double zmin, G4double zmax);
    G4HalfRRP(const G4ThreeVector &d, const G4ThreeVector &c);
    G4HalfRRP(G4HalfIntersectionSolid *s);
    ~G4HalfRRP() override;

    G4double ImplicitFunction(const G4ThreeVector &p) const override;
    std::vector<G4ThreeVector> RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const override;
    G4double DistanceToSurface(const G4ThreeVector &p) const override;
    G4double DistanceToSurface(const G4ThreeVector &p, const G4ThreeVector &v) const override;
    G4ThreeVector ClosestSurfacePoint(const G4ThreeVector &p) const override;
    G4ThreeVector SurfaceNormal(const G4ThreeVector &) const override;
    G4HalfSurface *CopyTransform(const G4AffineTransform &t) const override;
    void Transform(const G4AffineTransform &t) override;
    void GetExtent(G4ThreeVector &maxBounds, G4ThreeVector &minBounds, const G4ThreeVector &boundLimit) const override;
    std::ostream &StreamInfo(std::ostream &) const override;
    G4SurfaceMeshCGAL *GetSurfaceMesh() override;
};

#endif