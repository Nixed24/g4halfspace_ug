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
    for (const auto edge : edgeList_)
    {
        TrimCurve curve;
        curve.pCurve = BRep_Tool::CurveOnSurface(edge, face_, curve.lowerT, curve.upperT);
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
        case TopAbs_IN: return kInside;
        case TopAbs_OUT: return kOutside;
        case TopAbs_ON: return kSurface;
        default:
            throw std::logic_error("Unknown state in G4HalfTrim::Inside");
    }
}

