#ifndef G4_HALF_BASIC_TRIM_HH
#define G4_HALF_BASIC_TRIM_HH

#include "G4HalfConvexSolid.hh"
#include "G4HalfTrim.hh"

class G4HalfBasicTrimSolid : public G4HalfConvexSolid
{
    std::vector<G4HalfTrim*> trimSurfaces_;

    G4int CountCrossings(const G4ThreeVector& p) const;

    using G4HalfConvexSolid::Inside;

public:
    G4HalfBasicTrimSolid();
    G4HalfBasicTrimSolid(const std::vector<G4HalfTrim*>& trimSurfaces);
    ~G4HalfBasicTrimSolid() override;

    EInside Inside(const G4ThreeVector& p) const override;

    std::vector<G4ThreeVector> RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const override;

    G4double SignedDistance(const G4ThreeVector &p) const override;

    G4ThreeVector ClosestSurfacePoint(const G4ThreeVector &p) const override;
    G4ThreeVector SurfaceNormal(const G4ThreeVector &p) const override;

    G4HalfBasicTrimSolid* CopyTransform(const G4AffineTransform& t) const override;
    void Transform(const G4AffineTransform& t) override;

    std::ostream& StreamInfo(std::ostream& os) const override;
    G4SurfaceMeshCGAL* GetSurfaceMesh() override;
};

#endif