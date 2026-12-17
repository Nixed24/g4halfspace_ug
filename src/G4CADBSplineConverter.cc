#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <Geom_Surface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <BRep_Tool.hxx>
#include <BRep_TVertex.hxx>
#include <TopoDS_Vertex.hxx>
#include <GeomConvert_BSplineSurfaceToBezierSurface.hxx>
#include "G4CADBSplineConverter.hh"
#include "G4CADTopology.hh"

TopoDS_Shape G4CADBSplineConverter::GetUnderlyingTopology(const TopoDS_Shape& head, TopAbs_ShapeEnum underlying_topological_type)
{
    TopoDS_Shape underlying_shape;
    G4CADTopology(head).Traverse(
    [&underlying_topological_type, &underlying_shape](const TopoDS_Shape& shape, std::size_t) {
        shape.DumpJson(G4cout);
        if (shape.ShapeType() == underlying_topological_type)
        {
            underlying_shape = shape;
        }
    },
    1);
    return underlying_shape;
}
G4HalfPlane G4CADBSplineConverter::ConvertBSplineToPlane(const TopoDS_Shape& bspline)
{
    TopoDS_Face top_face = TopoDS::Face(bspline);
    occ::handle<Geom_Surface> surf_obj = BRep_Tool::Surface(top_face);
    occ::handle<Geom_BSplineSurface> bspline_obj = occ::handle<Geom_BSplineSurface>::DownCast(surf_obj);
    GeomConvert_BSplineSurfaceToBezierSurface convert_instance = GeomConvert_BSplineSurfaceToBezierSurface(bspline_obj);
    if (convert_instance.NbUPatches() == 1 && convert_instance.NbVPatches() == 1) // and degrees = 1
    {
        // Convert to a single Bezier patch
        occ::handle<Geom_BezierSurface> bezier_obj = convert_instance.Patch(1, 1);
        gp_Vec d1u = bezier_obj->EvalD1(0,0).D1U; gp_Vec d1v = d1u = bezier_obj->EvalD1(0,0).D1V;
        d1u ^= d1v; // I have no idea why OCC makes it work like this, the cross product op is in-place for some reason in this class
        gp_Vec normal = d1u;
        TopoDS_Shape wire = GetUnderlyingTopology(bspline, TopAbs_WIRE);
        if (wire.Orientation() == TopAbs_REVERSED)
        {
            normal *= -1;
        }
        TopoDS_Shape vertex_p0 = GetUnderlyingTopology(bspline, TopAbs_VERTEX);
        TopoDS_Vertex vert_obj = TopoDS::Vertex(vertex_p0);
        gp_Pnt occ_p_0 = BRep_Tool::Pnt(vert_obj);
        G4ThreeVector cast_normal(normal.X(), normal.Y(), normal.Z());
        G4ThreeVector cast_p_0(occ_p_0.X(), occ_p_0.Y(), occ_p_0.Z());
        G4double d = cast_normal.dot(cast_p_0);
        return G4HalfPlane(cast_normal, d);
#if 0
        G4ThreeVector plane_n = {plane_obj->Axis().Direction().X(), plane_obj->Axis().Direction().Y(), plane_obj->Axis().Direction().Z()};
        G4ThreeVector plane_p0 = {plane_obj->Location().X(), plane_obj->Location().Y(), plane_obj->Location().Z()};
        G4double d = plane_n.dot(plane_p0);
        return G4HalfPlane(plane_n, d);
#endif
    }
    G4cout << "Error: G4CADBSplineConverter::ConvertBSplineToPlane(): Surface is not a plane!" << G4endl;
    return {};
}
