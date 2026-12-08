#ifndef G4HALF_INTERSECTION_SOLID_HH
#define G4HALF_INTERSECTION_SOLID_HH

#include "G4HalfSurface.hh"
#include "G4HalfSolid.hh"
#include <vector>
#include <memory>
#include "G4VSolid.hh"
#include "G4SurfaceMeshCGAL.hh"

class G4HalfIntersectionSolid : public G4HalfSolid
{
    std::vector<G4HalfSurface*> intersectionSurfaces_;
    std::vector<G4HalfSurface*> subtractionSurfaces_;

protected:
    void GetOnSurfaceNormal(const G4ThreeVector& p, G4ThreeVector& normal) const override;

    static G4double SetDistance(const std::vector<G4HalfSurface*>& surfaces, const G4ThreeVector& p,
        G4HalfSurface*& s, const G4int& sign);
    void GetHits(const std::vector<G4HalfSurface*>& surfaces,
        const G4bool& subtraction, const G4ThreeVector &p, const G4ThreeVector &v,
        const G4bool& keepOnlySolidHits, std::vector<RayHit>& hits) const;

public:
    using G4HalfSolid::DistanceToIn;
    using G4HalfSolid::DistanceToOut;

    explicit G4HalfIntersectionSolid(const G4String& name = "G4HalfIntersectionSolid"); // Name only constructor
    G4HalfIntersectionSolid(const std::vector<G4HalfSurface*>& intersectionSurfaces,
                            const std::vector<G4HalfSurface*>& subtractionSurfaces,
                            const G4String& name = "G4HalfIntersectionSolid");

    ~G4HalfIntersectionSolid() override;

    void AddIntersectionSurface(G4HalfSurface* surface);
    void AddSubtractionSurface(G4HalfSurface* surface);

    G4ThreeVector ClosestSurfacePoint(const G4ThreeVector &p, G4HalfSurface*& closestSurface) const;

    std::vector<G4HalfSurface*> GetIntersectionSurfaces() const;

    G4double ImplicitFunction(const G4ThreeVector &p) const override;

    // --- Inherited functions ---
    void GetPotentialRayIntersections(const G4ThreeVector&, const G4ThreeVector&,
        std::vector<RayHit>&, const G4bool) const override;

    G4double SignedDistance(const G4ThreeVector&, G4ThreeVector*, const G4bool) const override;

    G4HalfIntersectionSolid* Transform(const G4AffineTransform& t) const override;

    G4GeometryType GetEntityType() const override;
    G4bool CalculateExtent(const EAxis pAxis, const G4VoxelLimits& pVoxelLimit, const G4AffineTransform& pTransform,
                          G4double& pMin, G4double& pMax) const override;
    std::ostream& StreamInfo(std::ostream& os) const override;
    G4SurfaceMeshCGAL* GetSurfaceMesh() override;
};

#endif