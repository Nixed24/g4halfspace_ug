#include "G4HalfSolid.hh"
#include "G4VGraphicsScene.hh"
#include "G4Polyhedron.hh"

G4HalfSolid::G4HalfSolid()
    : G4VSolid("G4HalfSolid"), convexSolids_({})
{}

G4HalfSolid::G4HalfSolid(const std::vector<G4HalfConvexSolid *> &convexSolids, const G4String& name)
    : G4VSolid(name), convexSolids_(convexSolids)
{}

G4HalfSolid::~G4HalfSolid()
{
    delete cachedMesh_;

    for (const auto s : convexSolids_)
        delete s;
}

void G4HalfSolid::AddConvexSolid(G4HalfConvexSolid *convexSolid)
{
    convexSolids_.push_back(convexSolid);
}

G4double G4HalfSolid::ImplicitFunction(const G4ThreeVector &p) const
{
    G4double implicitFunction = kInfinity;

    for (const auto &s : convexSolids_)
    {
        implicitFunction = std::min(implicitFunction, s->ImplicitFunction(p));
    }

    return implicitFunction;
}

G4double G4HalfSolid::SignedDistance(const G4ThreeVector &p) const
{
    G4double distance = kInfinity;

    for (const auto &s : convexSolids_)
    {
        G4double candidateDistance = s->SignedDistance(p);
        distance = std::min(candidateDistance, distance);
    }

    return distance;
}

EInside G4HalfSolid::Inside(const G4ThreeVector &p) const
{
    for (const auto &component : convexSolids_)
    {
        const EInside state = component->Inside(p);

        if (state == kSurface) return kSurface;
        if (state == kInside) return kInside;
    }

    return kOutside;
}

std::vector<G4ThreeVector> G4HalfSolid::RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    if (v.mag() == 0) throw std::logic_error("Cannot pass zero magnitude unit vector");

    const G4ThreeVector vUnit = v.unit();

    std::vector<G4ThreeVector> intersections;

    for (const auto& solid : convexSolids_) {
        const std::vector<G4ThreeVector> componentIntersections = solid->RayIntersection(p, vUnit);
        intersections.insert(intersections.end(), componentIntersections.begin(), componentIntersections.end());
    }

    std::sort(intersections.begin(), intersections.end(),
              [&p](const G4ThreeVector& a, const G4ThreeVector& b)
              { return (a - p).mag2() < (b - p).mag2(); });

    return intersections;
}

G4double G4HalfSolid::DistanceToIn(const G4ThreeVector& p, const G4ThreeVector& v) const
{
    if (this->Inside(p) == kInside) return 0;

    if (v.mag() == 0) throw std::logic_error("Cannot pass zero magnitude unit vector.");

    const G4ThreeVector vUnit = v.unit();

    const std::vector<G4ThreeVector> hits = RayIntersection(p, vUnit);

    for (auto &hit : hits)
    {
        const G4ThreeVector before = hit - vUnit*kCarTolerance*2;
        const G4ThreeVector after = hit + vUnit*kCarTolerance*2;

        if (Inside(before) == kOutside  && Inside(after) == kInside)
            return (hit - p).mag();
    }

    return kInfinity;
}

G4double G4HalfSolid::DistanceToOut(const G4ThreeVector& p, const G4ThreeVector& v,
    const G4bool calcNorm, G4bool* validNorm, G4ThreeVector* n) const
{
    if (v.mag() == 0) throw std::logic_error("Cannot pass zero magnitude directional vector.");
    if (validNorm != nullptr) *validNorm = false;

    if (this->Inside(p) == kOutside) return 0;

    const G4ThreeVector vUnit = v.unit();

    const std::vector<G4ThreeVector> hits = RayIntersection(p, vUnit);

    for (auto &hit : hits)
    {
        const G4ThreeVector before = hit - vUnit*kCarTolerance*2;
        const G4ThreeVector after = hit + vUnit*kCarTolerance*2;

        if (Inside(before) == kOutside  && Inside(after) == kInside)
        {

            if (calcNorm && n != nullptr)
            {
                G4bool valid = false;
                for (const auto &s : convexSolids_)
                {
                    if (s->Inside(hit) == kSurface)
                    {
                        *n = s->SurfaceNormal(hit);
                        valid = true;
                    }
                }
                *validNorm = valid;
            }

            return (hit - p).mag();
        }
    }

    return kInfinity;
}

G4double G4HalfSolid::DistanceToIn(const G4ThreeVector& p) const
{
    return std::max(0.0, SignedDistance(p));
}


G4double G4HalfSolid::DistanceToOut(const G4ThreeVector& p) const
{
    return std::max(0.0, -SignedDistance(p));
}

G4HalfSolid *G4HalfSolid::CopyTransform(const G4AffineTransform &t) const
{
    std::vector<G4HalfConvexSolid*> transformedConvexSolids;

    for (const auto &s : convexSolids_)
    {
        transformedConvexSolids.push_back(s->CopyTransform(t));
    }

    return new G4HalfSolid(transformedConvexSolids, this->GetName());
}

void G4HalfSolid::Transform(const G4AffineTransform &t)
{
    for (auto &s : convexSolids_)
    {
        s->Transform(t);
    }
}

G4ThreeVector G4HalfSolid::ClosestSurfacePoint(const G4ThreeVector &p) const
{
    G4double distance = kInfinity;
    G4ThreeVector point;

    for (const auto &s : convexSolids_)
    {
        const G4ThreeVector candidatePoint = s->ClosestSurfacePoint(p);

        if (this->Inside(candidatePoint) != kSurface) continue;

        const G4double distanceToPoint = (p-candidatePoint).mag();
        if (distanceToPoint < distance)
        {
            distance = distanceToPoint;
            point = candidatePoint;
        }
    }

    return point;
}

G4ThreeVector G4HalfSolid::SurfaceNormal(const G4ThreeVector& p) const
{
    const G4ThreeVector closestSurfacePoint = ClosestSurfacePoint(p);

    for (const auto &s : convexSolids_)
    {
        if (s->Inside(closestSurfacePoint) == kSurface)
        {
            return s->SurfaceNormal(closestSurfacePoint);
        }
    }

    throw std::logic_error("Could not calculate normal");
}

void G4HalfSolid::DescribeYourselfTo(G4VGraphicsScene& scene) const {
    G4cout << "G4HalfConvexSolid::DescribeYourselfTo" << std::endl;

    if (!cachedMesh_)
    {
        G4cout << "No cached mesh detected, regenerating" << G4endl;
        cachedMesh_ = const_cast<G4HalfSolid*>(this)->GetSurfaceMesh();
    }

    const auto ph = cachedMesh_->GetG4Polyhedron();
    scene.AddPrimitive(*ph);
}

G4SurfaceMeshCGAL* G4HalfSolid::GetSurfaceMesh() {

    G4cout << "G4HalfUnionSolid::GetSurfaceMesh" << G4endl;

    G4SurfaceMeshCGAL *sm1 = new G4SurfaceMeshCGAL();
    // dont need a first here because union with a null mesh just gives you the mesh back
    for(const auto &s : convexSolids_)
    {
        auto sm2 = s->GetSurfaceMesh();
        G4bool valid;
        sm1 = sm1->Union(sm2, valid);
        G4cout << "G4HalfUnionSolid::GetSurfaceMesh post-union facets = " << sm1->NumberOfFaces() << std::endl;
    }

    return sm1;
}

std::ostream& G4HalfSolid::StreamInfo(std::ostream& os) const
{
    os << "G4HalfSolid" << G4endl;
    return os;
}

G4GeometryType G4HalfSolid::GetEntityType() const
{
    return "G4HalfSolid";
}
