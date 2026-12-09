#ifndef G4HALF_INTERSECTION_SOLID_HH
#define G4HALF_INTERSECTION_SOLID_HH

#include "G4HalfSurface.hh"
#include <vector>
#include "G4VSolid.hh"
#include "G4SurfaceMeshCGAL.hh"

class G4HalfConvexSolid : public G4HalfSurface
{
    std::vector<G4HalfSurface*> intersectionSurfaces_;
    std::vector<G4HalfSurface*> subtractionSurfaces_;

    G4SurfaceMeshCGAL* cachedMesh_;

protected:
    static G4double ClosestDistanceAndSurface(const std::vector<G4HalfSurface*>& surfaces, const G4ThreeVector& p,
        const G4int& sign, G4HalfSurface*& surface);
    void GetHits(const std::vector<G4HalfSurface*>& surfaces, const G4ThreeVector &p, const G4ThreeVector &v, std::vector<G4ThreeVector>& hits) const;

public:
    G4HalfConvexSolid(const std::vector<G4HalfSurface*>& intersectionSurfaces);
    G4HalfConvexSolid(const std::vector<G4HalfSurface*>& intersectionSurfaces,
                            const std::vector<G4HalfSurface*>& subtractionSurfaces);

    ~G4HalfConvexSolid() override;

    void AddIntersectionSurface(G4HalfSurface* surface);
    void AddSubtractionSurface(G4HalfSurface* surface);

    G4ThreeVector ClosestSurfacePoint(const G4ThreeVector &p) const override;

    std::vector<G4HalfSurface*> GetIntersectionSurfaces() const;

    G4double ImplicitFunction(const G4ThreeVector &p) const override;

    std::vector<G4ThreeVector> RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const override;

    G4double SignedDistance(const G4ThreeVector &p) const override;

    G4ThreeVector SurfaceNormal(const G4ThreeVector &p) const override;

    G4HalfConvexSolid* CopyTransform(const G4AffineTransform& t) const override;
    void Transform(const G4AffineTransform& t) override;


    std::ostream& StreamInfo(std::ostream& os) const override;
    G4SurfaceMeshCGAL* GetSurfaceMesh() override;
};

#endif