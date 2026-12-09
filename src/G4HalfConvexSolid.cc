#include "G4HalfConvexSolid.hh"
#include <algorithm>

#include "G4HalfPlane.hh"
#include "G4VGraphicsScene.hh"
#include "G4VoxelLimits.hh"


G4HalfConvexSolid::G4HalfConvexSolid(const std::vector<G4HalfSurface*>& intersectionSurfaces,
                                                 const std::vector<G4HalfSurface*>& subtractionSurfaces)
                                                     :  intersectionSurfaces_(intersectionSurfaces),
                                                        subtractionSurfaces_(subtractionSurfaces),
                                                        cachedMesh_(nullptr)
{}

G4HalfConvexSolid::G4HalfConvexSolid(const std::vector<G4HalfSurface *> &intersectionSurfaces)
                                                      : intersectionSurfaces_(intersectionSurfaces),
                                                        subtractionSurfaces_({}),
                                                        cachedMesh_(nullptr)
{}

G4HalfConvexSolid::~G4HalfConvexSolid()
{
    for (const auto s : intersectionSurfaces_)
        delete s;


    for (const auto s : subtractionSurfaces_)
        delete s;

    delete cachedMesh_;
}

void G4HalfConvexSolid::AddIntersectionSurface(G4HalfSurface *surface)
{
    delete cachedMesh_;
    cachedMesh_ = nullptr;

    intersectionSurfaces_.push_back(surface);
}

void G4HalfConvexSolid::AddSubtractionSurface(G4HalfSurface *surface)
{
    delete cachedMesh_;
    cachedMesh_ = nullptr;

    subtractionSurfaces_.push_back(surface);
}

std::vector<G4HalfSurface *> G4HalfConvexSolid::GetIntersectionSurfaces() const
{
    return intersectionSurfaces_;
}

G4double G4HalfConvexSolid::ImplicitFunction(const G4ThreeVector &p) const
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

void G4HalfConvexSolid::GetHits(const std::vector<G4HalfSurface*>& surfaces, const G4ThreeVector &p, const G4ThreeVector &v, std::vector<G4ThreeVector>& hits) const
{
    for (const auto &s : surfaces)
    {
        for (const G4ThreeVector& intersection : s->RayIntersection(p, v))
        {
            if (this->Inside(intersection) != kSurface) continue;
            const G4double distance = (intersection - p).dot(v);
            if (distance < -1e-9) continue;

            hits.push_back(intersection);
        }
    }
}

std::vector<G4ThreeVector> G4HalfConvexSolid::RayIntersection(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    if (v.mag() == 0) throw std::logic_error("Cannot pass zero magnitude directional vector.");

    const G4ThreeVector vUnit = v.unit();

    std::vector<G4ThreeVector> rayIntersections;

    GetHits(intersectionSurfaces_, p, vUnit, rayIntersections);
    GetHits(subtractionSurfaces_, p, vUnit, rayIntersections);

    std::sort(rayIntersections.begin(), rayIntersections.end(),
        [&p](const G4ThreeVector& a, const G4ThreeVector& b)
        {
            return (p - a).mag() < (p - b).mag();
        });

    return rayIntersections;
}

G4double G4HalfConvexSolid::ClosestDistanceAndSurface(const std::vector<G4HalfSurface*>& surfaces,
                                              const G4ThreeVector& p, const G4int& sign, G4HalfSurface*& surface)
{
    G4double distance = -kInfinity;

    for (const auto &s : surfaces)
    {
        const G4double candidateDistance = s->SignedDistance(p);
        if (sign*candidateDistance > distance)
        {
            distance = candidateDistance;
            surface = s;
        }
    }

    return distance;
}


G4double G4HalfConvexSolid::SignedDistance(const G4ThreeVector &p) const
{
    G4HalfSurface* throwAway;

    const G4double intersectionDistance = ClosestDistanceAndSurface(intersectionSurfaces_, p, +1, throwAway);
    const G4double subtractionDistance = ClosestDistanceAndSurface(subtractionSurfaces_, p, -1, throwAway);

    if (subtractionSurfaces_.empty())
        return intersectionDistance;

    if (intersectionSurfaces_.empty())
        return subtractionDistance;

    return std::max(intersectionDistance, -subtractionDistance);
}

G4ThreeVector G4HalfConvexSolid::ClosestSurfacePoint(const G4ThreeVector &p) const
{
    std::vector<G4ThreeVector> intersectionPointsOnSurface;
    std::vector<G4ThreeVector> subtractionPointsOnSurface;

    for (const auto& intersectionSurface : intersectionSurfaces_)
    {
        if (this->Inside(p) == kSurface && intersectionSurface->Inside(p) == kSurface)
            return p;

        intersectionPointsOnSurface.push_back(intersectionSurface->ClosestSurfacePoint(p));
    }

    for (const auto& subtractionSurface : subtractionSurfaces_)
    {
        if (this->Inside(p) == kSurface && subtractionSurface->Inside(p) == kSurface)
            return p;

        subtractionPointsOnSurface.push_back(subtractionSurface->ClosestSurfacePoint(p));
    }

    std::sort(intersectionPointsOnSurface.begin(), intersectionPointsOnSurface.end(),
            [&p](const G4ThreeVector& a, const G4ThreeVector& b)
            {
                const G4double distanceA = (p - a).mag();
                const G4double distanceB = (p - b).mag();

                return distanceA < distanceB;
            });

    std::sort(subtractionPointsOnSurface.begin(), subtractionPointsOnSurface.end(),
            [&p](const G4ThreeVector& a, const G4ThreeVector& b)
            {
                const G4double distanceA = (p - a).mag();
                const G4double distanceB = (p - b).mag();

                return distanceA < distanceB;
            });

    G4bool useIntersection = subtractionSurfaces_.empty();

    if (!useIntersection)
    {
        useIntersection = (p - intersectionPointsOnSurface[0]).mag() < (p - subtractionPointsOnSurface[0]).mag();
    }

    if (useIntersection)
    {
        return intersectionPointsOnSurface[0];
    }

    return subtractionPointsOnSurface[0];
}

G4ThreeVector G4HalfConvexSolid::SurfaceNormal(const G4ThreeVector& p) const
{
    G4HalfSurface* intersectionSurface;
    G4HalfSurface* subtractionSurface;

    const G4double intersectionDistance = ClosestDistanceAndSurface(intersectionSurfaces_, p, +1, intersectionSurface);
    const G4double subtractionDistance = ClosestDistanceAndSurface(subtractionSurfaces_, p, -1, subtractionSurface);

    if (subtractionSurfaces_.empty())
        return intersectionSurface->SurfaceNormal(p);

    if (intersectionSurfaces_.empty())
        return -subtractionSurface->SurfaceNormal(p);

    if (intersectionDistance > -subtractionDistance) return intersectionSurface->SurfaceNormal(p);

    return -subtractionSurface->SurfaceNormal(p);
}


G4HalfConvexSolid* G4HalfConvexSolid::CopyTransform(const G4AffineTransform& t) const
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

    return new G4HalfConvexSolid(transformedIntersectionSurfaces, transformedSubtractionSurfaces);
}

void G4HalfConvexSolid::Transform(const G4AffineTransform &t)
{
    for (auto &s : intersectionSurfaces_)
    {
        s->Transform(t);
    }
    for (auto &s : subtractionSurfaces_)
    {
        s->Transform(t);
    }
}

std::ostream& G4HalfConvexSolid::StreamInfo(std::ostream& os) const
{
    os << "--- Half Intersection Solid: ---" << std::endl;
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

G4SurfaceMeshCGAL* G4HalfConvexSolid::GetSurfaceMesh() {

    G4cout << "G4HalfConvexSolid::GetSurfaceMesh" << G4endl;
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
        //G4cout << "G4HalfConvexSolid::GetSurfaceMesh post-intersection facets = " << sm1->NumberOfFaces() << G4endl;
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
        G4cout << "G4HalfConvexSolid::GetSurfaceMesh post-subtraction facets = " << subtractionMesh->NumberOfFaces() << G4endl;
        G4cout << "valid variable output : " << valid << G4endl;
    }

    if (subtractionSurfaces_.empty())
        return intersectionMesh;

    return sm;
}


