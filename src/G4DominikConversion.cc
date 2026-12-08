#include "G4DominikConversion.hh"

#include "G4CADTopology.hh"
#include "G4HalfPlane.hh"
#include "G4HalfSphere.hh"
#include "G4HalfIntersectionSolid.hh"
#include "G4HalfUnionSolid.hh"

#include "TopoDS.hxx"
#include "TopExp_Explorer.hxx"
#include "BRep_Tool.hxx"
#include "Geom_TrimmedCurve.hxx"
#include "Geom_Circle.hxx"
#include "Geom_SphericalSurface.hxx"
#include "Geom_Plane.hxx"

G4DominikConversion::G4DominikConversion(const TopoDS_Shape &solid_shape)
{
    LoadSurfaceData(solid_shape);
}

void G4DominikConversion::LoadSurfaceData(const TopoDS_Shape &solid_shape)
{
    G4CADTopology(solid_shape).Traverse(
        [this](const TopoDS_Shape &shape, std::size_t)
        {
            if (shape.ShapeType() != TopAbs_FACE) return;

            SurfaceData data;
            data.face = TopoDS::Face(shape);

            for (TopExp_Explorer wireExp(data.face, TopAbs_WIRE); wireExp.More(); wireExp.Next())
            {
                auto currentWire = TopoDS::Wire(wireExp.Current());
                data.wire.push_back(currentWire);

                for (TopExp_Explorer edgeExp(currentWire, TopAbs_EDGE); edgeExp.More(); edgeExp.Next())
                {
                    data.edge.push_back(TopoDS::Edge(edgeExp.Current()));
                }

            }

            surfaces_.push_back(data);
            std::cout << "Face: " << surfaces_.size()  <<
            " | " << BRep_Tool::Surface(data.face)->DynamicType()->Name() << std::endl;
            std::cout << "  Wires: " << data.wire.size() << std::endl;
            std::cout << "    Edges: " << data.edge.size() << std::endl;
        },
        1

    );
}

G4HalfSurface *G4DominikConversion::ConvertToHalfPlane(const SurfaceData &surface)
{
    const Handle_Geom_Surface geometry = BRep_Tool::Surface(surface.face);
    const auto plane = Handle_Geom_Plane::DownCast(geometry);

    if (plane.IsNull())
        throw std::invalid_argument("Passed in surface not a plane");

    G4ThreeVector normal =
    {
        plane->Axis().Direction().X(),
        plane->Axis().Direction().Y(),
        plane->Axis().Direction().Z()
    };

    if (surface.face.Orientation() == TopAbs_REVERSED) {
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

G4HalfSurface *G4DominikConversion::ConvertToHalfSphere(const SurfaceData &surface)
{
    const Handle_Geom_Surface geometry = BRep_Tool::Surface(surface.face);
    const Handle_Geom_SphericalSurface sphere = Handle_Geom_SphericalSurface::DownCast(geometry);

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

G4bool G4DominikConversion::ShareEdge(const SurfaceData &surface1, const SurfaceData &surface2)
{
    for (const auto& edge1 : surface1.edge)
    {
        for (const auto& edge2 : surface2.edge)
        {
            if (edge1.IsSame(edge2))
            {
                return true;
            }
        }
    }

    return false;
}

std::vector<G4HalfSolid*> G4DominikConversion::GetSolids()
{
    std::vector<std::pair<const SurfaceData*, G4HalfSurface*>> halfCADPair;
    halfCADPair.reserve(surfaces_.size());

    for (const auto& surface : surfaces_)
    {
        G4String surfaceName = BRep_Tool::Surface(surface.face)->DynamicType()->Name();
        std::pair<const SurfaceData*, G4HalfSurface*> newPair;
        newPair.first = &surface;

        if (surfaceName == "Geom_Plane")
        {
            newPair.second = ConvertToHalfPlane(surface);
        }
        if (surfaceName == "Geom_SphericalSurface")
        {
            newPair.second = ConvertToHalfSphere(surface);
        }

        halfCADPair.push_back(newPair);
    }

    std::vector<G4bool> visited(surfaces_.size(), false);
    std::vector<std::vector<G4HalfSurface*>> surfaceGroups;

    for (int i = 0; i < surfaces_.size(); ++i)
    {
        if (visited[i]) continue;
        visited[i] = true;

        std::vector<G4HalfSurface*> surfaces;
        std::vector<G4int> stack{i};

        std::cout << "i = " << i << std::endl;
        while (!stack.empty())
        {
            const G4int current = stack.back();

            surfaces.push_back(halfCADPair[current].second);
            stack.pop_back();
            for (int j = 0; j < surfaces_.size(); ++j)
            {
                std::cout << "j = " << j << std::endl;
                if (visited[j]) continue;

                if (ShareEdge(surfaces_[j], surfaces_[current]))
                {
                    visited[j] = true;
                    stack.push_back(j);
                }
            }
        }
        surfaceGroups.push_back(surfaces);
    }

    std::vector<G4HalfSolid*> solidList;

    for (const auto &surfaceList : surfaceGroups)
    {
        const auto solid = new G4HalfIntersectionSolid(surfaceList, {});
        solidList.push_back(solid);
    }

    return solidList;
}

void G4DominikConversion::PrintTrimCurves() const
{
    for (const auto& surface : surfaces_)
    {
        std::cout << "Face: " << BRep_Tool::Surface(surface.face)->DynamicType()->Name() << std::endl;
        for (const auto& edge : surface.edge)
        {
            double first = 0.0;
            double last = 0.0;

            Handle(Geom2d_Curve) curve = BRep_Tool::CurveOnSurface(edge, surface.face, first, last);
            Handle(Geom_Curve) curve3d = BRep_Tool::Curve(edge, first, last);

            if (curve.IsNull() || curve3d.IsNull()) continue;

            std::cout << "  UV Curve Name      : " << curve->DynamicType()->Name() << std::endl;
            std::cout << "  3D Curve Name      : " << curve3d->DynamicType()->Name() << std::endl;

            const Handle(Geom_TrimmedCurve) trimmed = Handle_Geom_TrimmedCurve::DownCast(curve3d);
            if (!trimmed.IsNull())
            {
                const Handle(Geom_Curve) basis = trimmed->BasisCurve();
                std::cout << "    3D Basis Curve     : " << basis->DynamicType()->Name() << std::endl;

                Handle(Geom_Circle) circle = Handle_Geom_Circle::DownCast(basis);

                gp_Ax2 position = circle->Position();

                gp_Pnt c = position.Location();
                gp_Dir xAxis = position.XDirection();
                gp_Dir yAxis = position.YDirection();
                double r = circle->Radius();

                std::cout << "    x(t) = "
                          << c.X() << " + "
                          << r * xAxis.X() << "*cos(t) + "
                          << r * yAxis.X() << "*sin(t)"
                          << std::endl;

                std::cout << "    y(t) = "
                          << c.Y() << " + "
                          << r * xAxis.Y() << "*cos(t) + "
                          << r * yAxis.Y() << "*sin(t)"
                          << std::endl;

                std::cout << "    z(t) = "
                          << c.Z() << " + "
                          << r * xAxis.Z() << "*cos(t) + "
                          << r * yAxis.Z() << "*sin(t)"
                          << std::endl;

                std::cout << "   where " << first
                          << " <= t <= " << last
                          << std::endl;
            }
        }
    }
}

G4HalfSolid* G4DominikConversion::GetUnionSolid()
{
    auto solidList = GetSolids();
    return new G4HalfUnionSolid(solidList, {});
}