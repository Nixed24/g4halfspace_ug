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

    const G4TwoVector projection = G4HalfTrimUtils::ProjectToPlaneUV(uvFace, p);
    const G4double pu = projection.x();
    const G4double pv = projection.y();

    for (const auto& curve : trimCurvesUV_)
    {
        const G4double ui = curve.startUV.X();
        const G4double vi = curve.startUV.Y();
        const G4double uf = curve.endUV.X();
        const G4double vf = curve.endUV.Y();

        const G4double s = (vf - vi)*(ui - pu) + (uf - ui)*(pv - vi);

        if (vi < vf && s > 0)
            winding++;
        if (vi > vf && s < 0)
            winding--;
    }

    // 0 -> False, winding number is 0, not within trim
    // 1 -> True, winding number is 1, within the trim
    return winding;
}

G4double G4HalfTrim::ImplicitFunction(const G4ThreeVector &p) const
{
    return cachedSurface_->ImplicitFunction(p);
}

EInside G4HalfTrim::Inside(const G4ThreeVector &p) const
{
    if (cachedSurface_->Inside(p) != kSurface)
    {
        return cachedSurface_->Inside(p);
    }

    if (WithinTrim(p)) return kSurface;

    return kOutside;
}

std::vector<G4ThreeVector> G4HalfTrim::RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    if (v.mag() == 0)
        throw std::invalid_argument("G4HalfTrim::RayIntersection : Cannot pass 0 magnitude unit vector");

    const G4ThreeVector vUnit = v.unit();

    std::vector<G4ThreeVector> intersections = cachedSurface_->RayIntersection(p, vUnit);

    intersections.erase(std::remove_if(
        intersections.begin(), intersections.end(),
        [this](const G4ThreeVector &intersection)
        {
            return !WithinTrim(intersection);
        }), intersections.end());

    return intersections;
}

