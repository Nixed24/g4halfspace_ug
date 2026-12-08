#include "G4HalfIntersectionSolid.hh"
#include <algorithm>

#include "G4HalfPlane.hh"
#include "G4VGraphicsScene.hh"
#include "G4VoxelLimits.hh"

const G4ThreeVector ORIGIN = {0,0,0};

G4HalfIntersectionSolid::G4HalfIntersectionSolid(const G4String& name) : G4HalfSolid(name)
{
}

G4HalfIntersectionSolid::G4HalfIntersectionSolid(const std::vector<G4HalfSurface*>& intersectionSurfaces,
                                                 const std::vector<G4HalfSurface*>& subtractionSurfaces,
                                                 const G4String& name)
                                                     :  G4HalfSolid(name),
                                                        intersectionSurfaces_(intersectionSurfaces),
                                                        subtractionSurfaces_(subtractionSurfaces)
{
}

G4HalfIntersectionSolid::~G4HalfIntersectionSolid()
{
    for (const auto s : intersectionSurfaces_)
        if (s) delete s;


    for (const auto s : subtractionSurfaces_)
        if (s) delete s;

    delete cachedMesh_;
}

void G4HalfIntersectionSolid::AddIntersectionSurface(G4HalfSurface *surface)
{
    delete cachedMesh_;
    cachedMesh_ = nullptr;

    intersectionSurfaces_.push_back(surface);
}

void G4HalfIntersectionSolid::AddSubtractionSurface(G4HalfSurface *surface)
{
    delete cachedMesh_;
    cachedMesh_ = nullptr;

    subtractionSurfaces_.push_back(surface);
}

std::vector<G4HalfSurface *> G4HalfIntersectionSolid::GetIntersectionSurfaces() const
{
    return intersectionSurfaces_;
}

G4double G4HalfIntersectionSolid::ImplicitFunction(const G4ThreeVector &p) const
{
    G4double intersectionImplicitFunction = -kInfinity;
    G4double subtractionImplicitFunction = -kInfinity;

    for (const auto &s : intersectionSurfaces_)
    {
        intersectionImplicitFunction = std::max(intersectionImplicitFunction, s->ImplicitFunction(p));
    }

    for (const auto &s : subtractionSurfaces_)
    {
        subtractionImplicitFunction = std::max(subtractionImplicitFunction, s->ImplicitFunction(p));
    }

    if (subtractionSurfaces_.empty()) subtractionImplicitFunction = kInfinity;

    return std::max(intersectionImplicitFunction, -subtractionImplicitFunction);
}

void G4HalfIntersectionSolid::GetHits(const std::vector<G4HalfSurface*>& surfaces,
    const G4bool& subtraction, const G4ThreeVector &p, const G4ThreeVector &v,
    const G4bool& keepOnlySolidHits, std::vector<RayHit>& hits) const
{
    for (const auto &s : surfaces)
    {
        for (const G4ThreeVector& intersection : s->RayIntersection(p, v))
        {
            if (keepOnlySolidHits && this->Inside(intersection) != kSurface) continue;
            const G4double distance = (intersection - p).dot(v);
            if (distance < -kCarTolerance) continue; // Keep only forward-ray intersectionsinside

            RayHit hit;
            hit.intersection = intersection;
            hit.distance = std::max(0.0, distance);
            hit.targetSurface = s;
            hit.isSubtraction = subtraction;

            hits.push_back(hit);
        }
    }
}

void G4HalfIntersectionSolid::GetPotentialRayIntersections(const G4ThreeVector& p, const G4ThreeVector& v,
                                                           std::vector<RayHit>& hits, const G4bool keepOnlySolidHits) const
{
    if (v.mag() == 0) throw std::logic_error("Cannot pass zero magnitude directional vector.");

    const G4ThreeVector vUnit = v.unit();

    GetHits(intersectionSurfaces_, false, p, vUnit, keepOnlySolidHits, hits);
    GetHits(subtractionSurfaces_, true, p, vUnit, keepOnlySolidHits, hits);

    std::sort(hits.begin(), hits.end(),
        [](const RayHit& a, const RayHit& b)
        {
            return a.distance < b.distance;
        });
}

G4double G4HalfIntersectionSolid::SetDistance(const std::vector<G4HalfSurface*>& surfaces,
    const G4ThreeVector& p, G4HalfSurface*& s, const G4int& sign)
{
    G4double distance = -kInfinity;

    for (const auto &surface : surfaces)
    {
        G4double candidateDistance = surface->DistanceToSurface(p);
        if (sign*candidateDistance > distance)
        {
            distance = candidateDistance;
            s = surface;
        }
    }

    return distance;
}

G4double G4HalfIntersectionSolid::SignedDistance(const G4ThreeVector& p, G4ThreeVector *n, const G4bool calcNorm) const
{
    G4HalfSurface* intersectionSurface;
    G4HalfSurface* subtractionSurface;

    const G4double intersectionDistance = SetDistance(intersectionSurfaces_, p, intersectionSurface, +1);
    const G4double subtractionDistance = SetDistance(subtractionSurfaces_, p, subtractionSurface, -1);

    if (subtractionSurfaces_.empty())
    {
        if (calcNorm && n != nullptr)
            *n = intersectionSurface->SurfaceNormal(p);
        return intersectionDistance;
    }

    const G4double signedDistance = (intersectionDistance > -subtractionDistance) ? intersectionDistance : subtractionDistance;

    if (calcNorm &&  n != nullptr)
    {
        *n = (intersectionDistance > -subtractionDistance)
            ? intersectionSurface->SurfaceNormal(p) : -subtractionSurface->SurfaceNormal(p);
    }

    return signedDistance;
}

G4ThreeVector G4HalfIntersectionSolid::ClosestSurfacePoint(const G4ThreeVector &p, G4HalfSurface* closestSurface) const
{
    using VectorSurfacePair = std::pair<G4ThreeVector, G4HalfSurface*>;
    std::vector<VectorSurfacePair> intersectionPointsOnSurface;
    std::vector<VectorSurfacePair> subtractionPointsOnSurface;

    for (const auto& intersectionSurface : intersectionSurfaces_)
    {
        if (this->Inside(p) == kSurface && intersectionSurface->Inside(p) == kSurface)
            return p;

        VectorSurfacePair intersectionPoint;
        intersectionPoint.first = intersectionSurface->ClosestSurfacePoint(p);
        intersectionPoint.second = intersectionSurface;
        intersectionPointsOnSurface.push_back(intersectionPoint);
    }

    for (const auto& subtractionSurface : subtractionSurfaces_)
    {
        if (this->Inside(p) == kSurface && subtractionSurface->Inside(p) == kSurface)
            return p;

        VectorSurfacePair subtractionPoint;
        subtractionPoint.first = subtractionSurface->ClosestSurfacePoint(p);
        subtractionPoint.second = subtractionSurface;
        subtractionPointsOnSurface.push_back(subtractionPoint);
    }

    std::sort(intersectionPointsOnSurface.begin(), intersectionPointsOnSurface.end(),
            [&p](const VectorSurfacePair& a, const VectorSurfacePair& b)
            {
                const G4double distanceA = (p - a.first).mag();
                const G4double distanceB = (p - b.first).mag();

                return distanceA < distanceB;
            });

    std::sort(subtractionPointsOnSurface.begin(), subtractionPointsOnSurface.end(),
            [&p](const VectorSurfacePair& a, const VectorSurfacePair& b)
            {
                const G4double distanceA = (p - a.first).mag();
                const G4double distanceB = (p - b.first).mag();

                return distanceA < distanceB;
            });

    const G4bool useIntersection = (p - intersectionPointsOnSurface.begin()->first).mag()
                           < (p - subtractionPointsOnSurface.begin()->first).mag();

    if (useIntersection)
    {
        if (closestSurface) *closestSurface = *intersectionPointsOnSurface.begin()->second;
        return intersectionPointsOnSurface.begin()->first;
    }

    if (closestSurface) *closestSurface = *subtractionPointsOnSurface.begin()->second;
    return subtractionPointsOnSurface.begin()->first;
}

void G4HalfIntersectionSolid::GetOnSurfaceNormal(const G4ThreeVector& p, G4ThreeVector& norm) const
{
    const G4bool onSolid = this->Inside(p) == kSurface;
    if (not onSolid)
        throw std::logic_error("G4HalfIntersectionSolid::GetOnSurfaceNormal: Point passed in is not on the surface.");

    for (const auto &s : intersectionSurfaces_)
    {
        if (s->Inside(p) == kSurface)
        {
            norm = (onSolid) ? s->SurfaceNormal(p) : s->SurfaceNormal(s->ClosestSurfacePoint(p));
        }
    }
    for (const auto &s : subtractionSurfaces_)
    {
        if (s->Inside(p) == kSurface)
        {
            norm = (onSolid) ? -s->SurfaceNormal(p) : -s->SurfaceNormal(s->ClosestSurfacePoint(p));
        }
    }
}


G4HalfIntersectionSolid* G4HalfIntersectionSolid::Transform(const G4AffineTransform& t) const
{
    std::vector<G4HalfSurface*> transformedIntersectionSurfaces;
    std::vector<G4HalfSurface*> transformedSubtractionSurfaces;

    transformedIntersectionSurfaces.reserve(intersectionSurfaces_.size());
    transformedSubtractionSurfaces.reserve(subtractionSurfaces_.size());

    for (const auto &s : intersectionSurfaces_)
    {
        transformedIntersectionSurfaces.push_back(s->CopyTransform(t));
    }

    for (const auto &s : subtractionSurfaces_)
    {
        transformedSubtractionSurfaces.push_back(s->CopyTransform(t));
    }

    return new G4HalfIntersectionSolid(transformedIntersectionSurfaces, transformedSubtractionSurfaces, this->GetName());
}


G4GeometryType G4HalfIntersectionSolid::GetEntityType() const
{
    return "G4HalfIntersectionSolid";
}

G4bool G4HalfIntersectionSolid::CalculateExtent(const EAxis pAxis, const G4VoxelLimits& pVoxelLimit, const G4AffineTransform& pTransform, G4double& pMin, G4double& pMax) const
{
    return false;
}

std::ostream& G4HalfIntersectionSolid::StreamInfo(std::ostream& os) const
{
    os << "--- Half Intersection Solid: " << GetName() << " ---" << std::endl;
    os << "Surface Intersections: " << std::endl;
    for (const auto &s : intersectionSurfaces_)
    {
        s->StreamInfo(os);
    }
    os << "Surface Subtractions: " << std::endl;
    for (const auto &s : subtractionSurfaces_)
    {
        s->StreamInfo(os);
    }
    return os;
}

G4SurfaceMeshCGAL* G4HalfIntersectionSolid::GetSurfaceMesh() {

    G4cout << "G4HalfIntersectionSolid::GetSurfaceMesh" << G4endl;
    G4bool first = true;
    auto intersectionMesh = new G4SurfaceMeshCGAL();
    auto subtractionMesh = new G4SurfaceMeshCGAL();
    auto sm = new G4SurfaceMeshCGAL();
    G4bool valid;
    for(const auto &s : intersectionSurfaces_) {
        if (first)
        {
            intersectionMesh = s->GetSurfaceMesh();
            first = false;
            continue;
        }
        auto intersectionMesh2 = s->GetSurfaceMesh();
        intersectionMesh = intersectionMesh->Intersection(intersectionMesh2, valid);
        //G4cout << "G4HalfIntersectionSolid::GetSurfaceMesh post-intersection facets = " << sm1->NumberOfFaces() << G4endl;
        //G4cout << "valid variable output : " << valid << G4endl;
    }
    first = true;
    for(const auto &s : subtractionSurfaces_) {
        if (first)
        {
            subtractionMesh = s->GetSurfaceMesh();
            first = false;
            continue;
        }
        auto subtractionMesh2 = s->GetSurfaceMesh();
        subtractionMesh = subtractionMesh->Intersection(subtractionMesh2, valid);
        G4cout << "G4HalfIntersectionSolid::GetSurfaceMesh post-subtraction facets = " << subtractionMesh->NumberOfFaces() << G4endl;
        G4cout << "valid variable output : " << valid << G4endl;
    }

    if (subtractionSurfaces_.empty())
        return intersectionMesh;

    return sm;
}


