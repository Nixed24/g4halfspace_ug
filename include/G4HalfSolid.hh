#ifndef GEANT4_G4HALFSOLID_HH
#define GEANT4_G4HALFSOLID_HH

#include "G4VSolid.hh"
#include "G4HalfSurface.hh"
#include "G4SurfaceMeshCGAL.hh"
#include "G4HalfConvexSolid.hh"

class G4HalfSolid : public G4VSolid, G4HalfSurface
{
    std::vector<G4HalfConvexSolid*> convexSolids_;

protected:
    mutable G4SurfaceMeshCGAL* cachedMesh_{nullptr};

public:
    G4HalfSolid();
    G4HalfSolid(const std::vector<G4HalfConvexSolid*>& convexSolids, const G4String& name);
    ~G4HalfSolid() override;

    void AddConvexSolid(G4HalfConvexSolid* convexSolid);

    G4double ImplicitFunction(const G4ThreeVector&) const override;
    G4double SignedDistance(const G4ThreeVector &p) const override;

    EInside Inside(const G4ThreeVector &p) const override {return G4HalfSurface::Inside(p);}

    std::vector<G4ThreeVector> RayIntersection(const G4ThreeVector& p, const G4ThreeVector &v) const override;

    G4double DistanceToIn(const G4ThreeVector &p) const override;
    G4double DistanceToOut(const G4ThreeVector &p) const override;

    G4double DistanceToIn(const G4ThreeVector&, const G4ThreeVector&) const override;
    G4double DistanceToOut(const G4ThreeVector&, const G4ThreeVector&, const G4bool, G4bool*, G4ThreeVector*) const override;

    G4ThreeVector ClosestSurfacePoint(const G4ThreeVector &p) const override;
    G4ThreeVector SurfaceNormal(const G4ThreeVector& p) const override;

    G4HalfSolid* CopyTransform(const G4AffineTransform& t) const override;
    void Transform(const G4AffineTransform &t) override;

    G4SurfaceMeshCGAL* GetSurfaceMesh() override;

    G4bool CalculateExtent(const EAxis pAxis, const G4VoxelLimits &pVoxelLimit, const G4AffineTransform &pTransform,
        G4double &pMin, G4double &pMax) const override {return false;}
    void DescribeYourselfTo(G4VGraphicsScene &scene) const override;
    std::ostream& StreamInfo(std::ostream& os) const override;
    G4GeometryType GetEntityType() const override;
};

#endif //GEANT4_G4HALFSOLID_HH
