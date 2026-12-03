#include "G4TrimSurface.hh"

#include "G4CADTopology.hh"

#include "TopoDS.hxx"
#include "TopExp_Explorer.hxx"
#include "BRep_Tool.hxx"
#include "Geom_TrimmedCurve.hxx"
#include "Geom_Circle.hxx"

G4TrimSurface::G4TrimSurface(const TopoDS_Shape &solid_shape)
{
    LoadSurfaceData(solid_shape);
}

void G4TrimSurface::LoadSurfaceData(const TopoDS_Shape &solid_shape)
{
    G4CADTopology(solid_shape).Traverse(
        [this](const TopoDS_Shape &shape, std::size_t)
        {
            if (shape.ShapeType() != TopAbs_FACE) return;

            FaceData data;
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

std::vector<G4HalfSurface*> G4TrimSurface::GetHalfSurfaceList() const
{
    for (const auto& surface : surfaces_)
    {

    }
}

void G4TrimSurface::PrintTrimCurves() const
{
    for (auto surface : surfaces_)
    {
        std::cout << "Face: " << BRep_Tool::Surface(surface.face)->DynamicType()->Name() << std::endl;
        for (const auto edge : surface.edge)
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
