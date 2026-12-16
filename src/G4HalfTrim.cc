#include "G4HalfTrim.hh"
#include "G4HalfTrimUtils.hh"

#include <BRep_Tool.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Curve2d.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <GeomAbs_CurveType.hxx>
#include <Geom2d_Curve.hxx>
#include <TopoDS.hxx>
#include <TopExp.hxx>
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
        G4double lowerT, upperT;

        const Handle(Geom2d_Curve) pCurve = BRep_Tool::CurveOnSurface(edge, face_, lowerT, upperT);
        if (pCurve.IsNull()) continue;

        curve.type = Geom2dAdaptor_Curve(pCurve, lowerT, upperT).GetType();

        gp_Pnt2d lower = pCurve->Value(lowerT);
        gp_Pnt2d upper = pCurve->Value(upperT);
        if (edge.Orientation() == TopAbs_REVERSED) std::swap(upper,lower);
        curve.startUV = lower;
        curve.endUV = upper;

        curve.startXYZ = BRep_Tool::Pnt(TopExp::FirstVertex(edge, true));
        curve.endXYZ = BRep_Tool::Pnt(TopExp::LastVertex(edge, true));

        trimCurves.push_back(curve);
    }

    return trimCurves;
}

G4HalfSurface* G4HalfTrim::GetHalfSurface() const
{
    if (surfaceType_ == GeomAbs_Plane)
    {
        return G4HalfTrimUtils::ConvertToHalfPlane(face_);
    }
    if (surfaceType_ == GeomAbs_Sphere)
    {
        return G4HalfTrimUtils::ConvertToHalfSphere(face_);
    }

    throw std::invalid_argument("Unsupported surface type");
}

G4HalfTrim::G4HalfTrim(const TopoDS_Face& face) : face_(face)
{
    const BRepAdaptor_Surface adaptor(face_);

    surfaceType_ = adaptor.GetType();
    AssignWiresAndEdges(face);
    trimCurvesUV_ = GetTrimCurves();
    cachedSurface_ = GetHalfSurface();
}

G4bool G4HalfTrim::WithinTrim(const G4ThreeVector &p) const
{
    G4ThreeVector point = p;

    if (cachedSurface_->Inside(p) != kSurface)
        point = cachedSurface_->ClosestSurfacePoint(p);

    G4int winding{0};

    const Handle(Geom_Surface) surface = BRep_Tool::Surface(face_);
    Handle(Geom_Plane) uvFace;

    if (surfaceType_ == GeomAbs_Plane)
        uvFace = Handle(Geom_Plane)::DownCast(surface);
    else
        throw std::domain_error("Unsupported surface type");

    const G4TwoVector projection = G4HalfTrimUtils::ProjectToPlaneUV(uvFace, point);
    const G4double pu = projection.x();
    const G4double pv = projection.y();

    for (const auto& curve : trimCurvesUV_)
    {
        const G4double ui = curve.startUV.X();
        const G4double vi = curve.startUV.Y();
        const G4double uf = curve.endUV.X();
        const G4double vf = curve.endUV.Y();

        const G4double s = (vf - vi)*(ui - pu) + (uf - ui)*(pv - vi);

        if (vi <= pv)
        {
            if (vf > pv && s > 0)
                winding++;
        }
        else
        {
            if (vf <= pv && s < 0)
                winding--;
        }
    }

    return winding != 0;
}

const TopoDS_Face &G4HalfTrim::GetFace() const
{
    return face_;
}

G4double G4HalfTrim::ImplicitFunction(const G4ThreeVector &p) const
{
    return cachedSurface_->ImplicitFunction(p);
}

EInside G4HalfTrim::Inside(const G4ThreeVector &p) const
{
    EInside insideState = cachedSurface_->Inside(p);

    if (insideState != kSurface) return insideState;

    return WithinTrim(p) ? kSurface : kOutside;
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
        }), intersections.end()); // Remove intersections not in the trim

    intersections.erase(std::remove_if(
        intersections.begin(), intersections.end(),
        [&vUnit, &p](const G4ThreeVector &a)
        {
            return (a - p).dot(vUnit) < -1e-9;
        }), intersections.end()); // Keep only forward rays

    std::sort(intersections.begin(), intersections.end(),
        [&p](const G4ThreeVector& a, const G4ThreeVector& b)
        {
            const G4double da = (p - a).mag();
            const G4double db = (p - b).mag();

            return da < db;
        }); // Closest intersections first

    return intersections;
}

G4double G4HalfTrim::DistanceToSurface(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    if (v.mag() == 0)
        throw std::invalid_argument("G4HalfTrim::DistanceToSurface : Cannot pass 0 magnitude unit vector");
    const G4ThreeVector vUnit = v.unit();

    const std::vector<G4ThreeVector> intersections = RayIntersection(p, vUnit);
    
    if (intersections.empty()) return kInfinity;

    return (intersections[0] - p).dot(vUnit);
}

G4ThreeVector G4HalfTrim::ClosestSurfacePoint(const G4ThreeVector &p) const
{
    G4ThreeVector q = cachedSurface_->ClosestSurfacePoint(p);
    if (WithinTrim(q)) return q;

    G4ThreeVector best;
    G4double bestT = kInfinity;

    for (const auto &curve : trimCurvesUV_)
    {
        G4ThreeVector candidatePoint;

        switch (curve.type)
        {
            case GeomAbs_Line:
                candidatePoint = G4HalfTrimUtils::ClosestPointToLineSegment(curve, q);
                break;
            default:
                throw std::logic_error("Unsupported curve type!");
        }

        const G4double t = (candidatePoint - p).mag();

        if (t < bestT)
        {
            best = candidatePoint;
            bestT = t;
        }
    }

    return best;
}

G4double G4HalfTrim::SignedDistance(const G4ThreeVector &p) const
{
    if (Inside(p) == kSurface) return 0.0;

    const G4ThreeVector q = ClosestSurfacePoint(p);

    return Inside(p) == kOutside ? (q - p).mag() : -(q - p).mag();
}

G4ThreeVector G4HalfTrim::SurfaceNormal(const G4ThreeVector &p) const
{
    return cachedSurface_->SurfaceNormal(p);
}

G4HalfTrim *G4HalfTrim::CopyTransform(const G4AffineTransform &t) const
{
    return nullptr;
}

void G4HalfTrim::Transform(const G4AffineTransform &t)
{
    cachedSurface_->Transform(t);

}

std::ostream &G4HalfTrim::StreamInfo(std::ostream &os) const
{
    os << "G4HalfTrim" << G4endl;
    return os;
}

G4SurfaceMeshCGAL* G4HalfTrim::GetSurfaceMesh()
{
    return G4HalfTrimUtils::ConvertToSurfaceMesh({face_}, 0.1, 0.5);
}
