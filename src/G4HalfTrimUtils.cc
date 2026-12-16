#include "G4HalfTrimUtils.hh"

#include "G4HalfSolid.hh"
#include "G4HalfPlane.hh"
#include "G4HalfSphere.hh"
#include "G4HalfTrim.hh"
#include "G4HalfBasicTrimSolid.hh"

#include "Geom_Surface.hxx"
#include "Geom_Plane.hxx"
#include "Geom_SphericalSurface.hxx"
#include <gp_Pln.hxx>
#include <gp_Ax3.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>

#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <Poly_Triangulation.hxx>
#include <TopLoc_Location.hxx>
#include <array>
#include <map>
#include <cmath>

G4HalfSurface *G4HalfTrimUtils::ConvertToHalfPlane(const TopoDS_Face& face)
{
    const Handle(Geom_Surface) geometry = BRep_Tool::Surface(face);
    const auto plane = Handle(Geom_Plane)::DownCast(geometry);

    if (plane.IsNull())
        throw std::invalid_argument("Passed in surface not a plane");

    G4ThreeVector normal =
    {
        plane->Axis().Direction().X(),
        plane->Axis().Direction().Y(),
        plane->Axis().Direction().Z()
    };

    if (face.Orientation() == TopAbs_REVERSED) {
        normal = -normal;
    }

    const G4ThreeVector planePoint =
    {
        plane->Location().X(),
        plane->Location().Y(),
        plane->Location().Z()
    };

    const G4double d = normal.dot(planePoint);

    return new G4HalfPlane(normal.unit(), d);
}

G4HalfSurface *G4HalfTrimUtils::ConvertToHalfSphere(const TopoDS_Face& face)
{
    const Handle(Geom_Surface) geometry = BRep_Tool::Surface(face);
    const Handle(Geom_SphericalSurface) sphere = Handle(Geom_SphericalSurface)::DownCast(geometry);

    if (sphere.IsNull())
        throw std::invalid_argument("Passed in surface is not a spherical surface.");

    const G4ThreeVector centre =
    {
        sphere->Location().X(),
        sphere->Location().Y(),
        sphere->Location().Z()
    };

    const G4double radius = sphere->Radius();

    return new G4HalfSphere(radius, centre);
}

G4TwoVector G4HalfTrimUtils::ProjectToPlaneUV(const Handle(Geom_Plane) &plane, const G4ThreeVector &p)
{
    if (plane.IsNull())
        throw std::invalid_argument("Passed in surface not a plane");

    const gp_Pln pln = plane->Pln();
    const gp_Ax3 pos = pln.Position(); // Plane coordinate system

    const gp_Vec d(pos.Location(), gp_Pnt(p.x(), p.y(), p.z())); // (P - O) vector

    const G4double u = d.Dot(gp_Vec(pos.XDirection()));
    const G4double v = d.Dot(gp_Vec(pos.YDirection()));

    return G4TwoVector{u, v};
}

G4HalfSolid *G4HalfTrimUtils::ConvertToHalfSolid(const TopoDS_Shape &loadedShape)
{
    std::vector<G4HalfConvexSolid*> convexSolids;

    for (TopExp_Explorer solidExp(loadedShape, TopAbs_SOLID); solidExp.More(); solidExp.Next())
    {
        std::vector<G4HalfTrim*> faceSurfaces;

        for (TopExp_Explorer faceExp(solidExp.Current(), TopAbs_FACE); faceExp.More(); faceExp.Next())
        {
            const TopoDS_Face face = TopoDS::Face(faceExp.Current());
            if (face.IsNull())
                throw std::logic_error("Something went wrong when exploring the face's shape!");

            faceSurfaces.push_back(new G4HalfTrim(face));
        }

        convexSolids.push_back(new G4HalfBasicTrimSolid(faceSurfaces));   // intersection of all its faces
    }

    auto* solid = new G4HalfSolid(convexSolids, "SolidOfG4HalfTrims");

    return solid;
}

G4ThreeVector G4HalfTrimUtils::ClosestPointToLineSegment(const TrimCurve &curve, const G4ThreeVector &p)
{
    if (curve.type != GeomAbs_Line)
        throw std::invalid_argument("G4HalfTrimUtils::ClosestPointToLineSegment : Passed curve must be straight line segement.");

    const G4ThreeVector a{curve.startXYZ.X(), curve.startXYZ.Y(), curve.startXYZ.Z()};
    const G4ThreeVector b{curve.endXYZ.X(), curve.endXYZ.Y(), curve.endXYZ.Z()};
    const G4ThreeVector d = b - a;
    const G4double dMag2 = (b - a).mag2();

    G4double t = (p - a).dot(b - a)/dMag2;
    t = std::min(1.0, std::max(0.0, t));

    return a + t*(b - a);
}

// Claude generated
G4SurfaceMeshCGAL* G4HalfTrimUtils::ConvertToSurfaceMesh(const std::vector<TopoDS_Face>& faces,
                                                         G4double linDeflection,
                                                         G4double angDeflection)
{
    TopoDS_Compound compound;
    BRep_Builder builder;
    builder.MakeCompound(compound);
    for (const auto& f : faces) builder.Add(compound, f);        // keeps each face's orientation

    BRepMesh_IncrementalMesh mesher(compound, linDeflection, /*isRelative*/ false,
                                    angDeflection, /*parallel*/ true);
    if (!mesher.IsDone()) throw std::runtime_error("ConvertToSurfaceMesh: meshing failed");

    std::vector<std::array<double,3>> points;
    std::vector<std::array<int,3>>    triangles;
    std::map<std::array<long long,3>, int> weld;                 // merge coincident nodes
    const double q = 1e-6;                                       // mm

    auto addPoint = [&](const gp_Pnt& p)
    {
        const std::array<long long,3> key{std::llround(p.X()/q), std::llround(p.Y()/q), std::llround(p.Z()/q)};
        const auto [it, inserted] = weld.try_emplace(key, static_cast<int>(points.size()));
        if (inserted) points.push_back({p.X(), p.Y(), p.Z()});
        return it->second;
    };

    for (const auto& face : faces)
    {
        TopLoc_Location loc;
        const Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(face, loc);
        if (tri.IsNull()) { G4cout << "ConvertToSurfaceMesh: face has no triangulation" << G4endl; continue; }

        const gp_Trsf trsf = loc.Transformation();               // nodes are stored in the face's local frame
        std::vector<int> id(tri->NbNodes() + 1);
        for (int i = 1; i <= tri->NbNodes(); ++i)
            id[i] = addPoint(tri->Node(i).Transformed(trsf));

        const bool flip = (face.Orientation() == TopAbs_REVERSED);   // keep outward winding
        for (int i = 1; i <= tri->NbTriangles(); ++i)
        {
            int a, b, c;
            tri->Triangle(i).Get(a, b, c);
            if (flip) std::swap(b, c);
            if (id[a] == id[b] || id[b] == id[c] || id[a] == id[c]) continue;   // collapsed by the weld
            triangles.push_back({id[a], id[b], id[c]});
        }
    }

    auto* mesh = new G4SurfaceMeshCGAL();
    for (const auto& p : points)    mesh->AddVertex(p[0], p[1], p[2]);
    for (const auto& t : triangles) mesh->AddFace(t[0], t[1], t[2]);
    return mesh;
}
