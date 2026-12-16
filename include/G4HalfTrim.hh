#ifndef G4_HALF_TRIM_HH
#define G4_HALF_TRIM_HH


#include "G4HalfSurface.hh"

#include <BRepAdaptor_Surface.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>

struct TrimCurve
{
    GeomAbs_CurveType type{GeomAbs_OtherCurve};
    gp_Pnt2d startUV;
    gp_Pnt2d endUV;
    gp_Pnt startXYZ;
    gp_Pnt endXYZ;
};

class G4HalfTrim : public G4HalfSurface
{
    TopoDS_Face face_;
    GeomAbs_SurfaceType surfaceType_;
    std::vector<TopoDS_Wire> wireList_;
    std::vector<TopoDS_Edge> edgeList_;
    std::vector<TrimCurve> trimCurvesUV_;

    G4HalfSurface* cachedSurface_{nullptr};

    void AssignWiresAndEdges(const TopoDS_Face& face);
    std::vector<TrimCurve> GetTrimCurves() const;
    G4HalfSurface* GetHalfSurface() const;

public:
    G4HalfTrim(const TopoDS_Face& face);
    const TopoDS_Face& GetFace() const;

    G4bool WithinTrim(const G4ThreeVector &p) const;

    EInside Inside(const G4ThreeVector& p) const override;

    G4double ImplicitFunction(const G4ThreeVector &p) const override;

    std::vector<G4ThreeVector> RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const override;

    G4double DistanceToSurface(const G4ThreeVector &p, const G4ThreeVector &v) const override;
    G4double SignedDistance(const G4ThreeVector &p) const override;

    G4ThreeVector ClosestSurfacePoint(const G4ThreeVector &p) const override;
    G4ThreeVector SurfaceNormal(const G4ThreeVector &p) const override;

    G4HalfTrim *CopyTransform(const G4AffineTransform &t) const override;
    void Transform(const G4AffineTransform &t) override;

    std::ostream &StreamInfo(std::ostream &os) const override;
    G4SurfaceMeshCGAL *GetSurfaceMesh() override;

};

#endif