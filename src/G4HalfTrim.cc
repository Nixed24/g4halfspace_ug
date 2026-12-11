#include "G4HalfTrim.hh"
#include "G4HalfTrimUtils.hh"

#include <BRep_Tool.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <TopAbs_State.hxx>
#include <TopoDS.hxx>
#include <TopExp_Explorer.hxx>

void G4HalfTrim::AssignWiresAndEdges(const TopoDS_Face &face)
{
    for (TopExp_Explorer wireExp(face, TopAbs_WIRE); wireExp.More(); wireExp.Next())
    {
        auto currentWire = TopoDS::Wire(wireExp.Current());
        wireList_.push_back(currentWire);

        for (TopExp_Explorer edgeExp(currentWire, TopAbs_EDGE); edgeExp.More(); edgeExp.Next())
        {
            auto currentEdge = TopoDS::Edge(edgeExp.Current());
            edgeList_.push_back(currentEdge);
        }
    }
}

std::vector<TrimCurve> G4HalfTrim::GetTrimCurves() const
{
    std::vector<TrimCurve> trimCurves;
    for (const auto& edge : edgeList_)
    {
        TrimCurve curve;
        curve.pCurve = BRep_Tool::CurveOnSurface(edge, face_, curve.lowerT, curve.upperT);
        curve.pCurve->D0(curve.lowerT, curve.startUV);
        curve.pCurve->D0(curve.upperT, curve.endUV);
        trimCurves.push_back(curve);
    }

    return trimCurves;
}

G4HalfSurface* G4HalfTrim::GetHalfSurface() const
{
    const G4String surfaceName = BRep_Tool::Surface(face_)->DynamicType()->Name();

    if (surfaceName == "Geom_Plane")
    {
        return G4HalfTrimUtils::ConvertToHalfPlane(face_);
    }
    if (surfaceName == "Geom_SphericalSurface")
    {
        return G4HalfTrimUtils::ConvertToHalfSphere(face_);
    }

    throw std::invalid_argument("Unsupported surface type");
}

G4HalfTrim::G4HalfTrim(const TopoDS_Face& face) : face_(face)
{
    AssignWiresAndEdges(face);
    trimCurvesUV_ = GetTrimCurves();
    cachedSurface_ = GetHalfSurface();
}

G4bool G4HalfTrim::WithinTrim(const G4ThreeVector &p) const
{
    if (cachedSurface_->Inside(p) != kSurface) return false;

    G4int winding{0};

    const Handle(Geom_Surface) surface = BRep_Tool::Surface(face_);
    const G4String name = surface->DynamicType()->Name();
    Handle(Geom_Plane) uvFace;

    if (name == "Geom_Plane")
        uvFace = Handle(Geom_Plane)::DownCast(surface);
#if 0
    G4TwoVector projection = G4HalfTrimUtils::ProjectToPlaneUV(uvFace, p);
#endif
    G4TwoVector projection{0,0};
    G4double pu = projection.x();
    G4double pv = projection.y();

    for (const auto& curve : trimCurvesUV_)
    {
        G4double ui = curve.startUV.X();
        G4double vi = curve.startUV.Y();
        G4double uf = curve.endUV.X();
        G4double vf = curve.endUV.Y();


        if (curve.startUV.Y() <= p.y() || p.y() < curve.endUV.Y())
            winding++;
        if (curve.startUV.Y() >= p.y())
            winding--;
    }

    return false;
}

G4double G4HalfTrim::ImplicitFunction(const G4ThreeVector &p) const
{
    return cachedSurface_->ImplicitFunction(p);
}

EInside G4HalfTrim::Inside(const G4ThreeVector &p) const
{
    const gp_Pnt oP(p.x(), p.y(), p.z());
    BRepClass_FaceClassifier classifier;
    classifier.Perform(face_, oP, 1e-9);
    if (cachedSurface_->Inside(p) != kSurface)
    {
        return cachedSurface_->Inside(p);
    }

    switch (classifier.State())
    {
        case TopAbs_IN: return kSurface;
        case TopAbs_OUT: return kOutside;
        case TopAbs_ON: return kSurface;
        default:
            throw std::logic_error("Unknown state in G4HalfTrim::Inside");
    }
}

