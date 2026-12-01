//
// Created by deck on 11/26/26.
//

#include "G4CADPlaneResolver.hh"
#include "G4CADTopology.hh"
#include "BRep_Tool.hxx"
#include "BRep_TFace.hxx"
#include "TopoDS.hxx"
#include "TopoDS_Face.hxx"
#include "Geom_Surface.hxx"
#include "Geom_ElementarySurface.hxx"
#include "Geom_Plane.hxx"

NCollection_List<TopoDS_Shape> G4CADPlaneResolver::GetSurfaces(const TopoDS_Shape& solid_shape)
{
    // Hierarchy: 0/special: Compound; 1: CompSolid; 2: Solid, 3: Shell, 4: Face, 5: Wire, 6: Edge, 7: Vertex
    // These might error out
    NCollection_List<TopoDS_Shape> surface_list;
    G4CADTopology(solid_shape).Traverse(
        [&surface_list](const TopoDS_Shape& shape, std::size_t) {
            if (shape.ShapeType() == TopAbs_FACE)
            {
                surface_list.Append(shape);
            }
        },
        1);
    return surface_list;
}

G4HalfPlane G4CADPlaneResolver::GetPlane(const TopoDS_Shape& face_shape, G4ThreeVector& p_0_buffer)
{
#if 0
    occ::handle<BRep_TFace> brep_face_obj = occ::handle<BRep_TFace>::DownCast(face_shape.TShape());
    if (brep_face_obj.IsNull())
    {
        std::cout << "Warning: G4CADPlaneResolver::GetPlane() received non-BRep_TFace object. This is not allowed yet." << std::endl;
        return G4HalfPlane();
    }
#endif
    TopoDS_Face top_face = TopoDS::Face(face_shape);
    occ::handle<Geom_Surface> surf_obj = BRep_Tool::Surface(top_face);
#if 0
    const occ::handle<Geom_Surface>& surf_member = occ::handle<Geom_Surface>::DownCast(brep_face_obj.Surface());
    occ::handle<Geom_Plane>& plane_obj = occ::handle<Geom_Plane>::DownCast(surf_obj);
#endif
    occ::handle<Geom_Plane> plane_obj = occ::handle<Geom_Plane>::DownCast(surf_obj);
    if (plane_obj.IsNull())
    {
        std::cout << "Warning: G4CADPlaneResolver::GetPlane() received non-plane surface" << std::endl;
    }
    G4ThreeVector plane_n = {plane_obj->Axis().Direction().X(), plane_obj->Axis().Direction().Y(), plane_obj->Axis().Direction().Z()};
    G4ThreeVector plane_p0 = {plane_obj->Location().X(), plane_obj->Location().Y(), plane_obj->Location().Z()};
    G4double d = plane_n.dot(plane_p0);
    p_0_buffer = plane_p0;
    return G4HalfPlane(plane_n, d);
}

struct G4CADPlaneResolver::G4CADPlaneDeck
{
    std::vector<std::pair<G4HalfPlane, G4ThreeVector>> planes_and_points;
    void AddPlane(const G4HalfPlane & plane, const G4ThreeVector& p_0)
    {
        planes_and_points.push_back(std::make_pair(plane, p_0));
    }
    void Tidy()
    {
        if (planes_and_points.size() < 3) return;

        for (auto& pairA : planes_and_points)
        {
            for (auto& pairB : planes_and_points)
            {
                auto current_point = pairB.second;
                if (pairA.first.Inside(current_point) == kOutside) // implicit function with an epsilon would also work
                {
                    pairA.first.set_normal(-pairA.first.get_normal());
                }
            }
            // now could try looping through each plane one more time on any surface point to check concavity
            // though TSolids do have a Convex() flag
        }
    }
};

std::vector<G4HalfPlane> G4CADPlaneResolver::MakeConvexPolyhedron(const TopoDS_Shape& solid_shape)
{
    if (solid_shape.ShapeType() != TopAbs_SOLID && solid_shape.ShapeType() != TopAbs_SHELL) {std::cout << "Warning: Input shape to G4CADPlaneResolver::MakeConvexPolyhedron() is not a solid or shell." << std::endl; return {};}
    if (!solid_shape.Convex()) {std::cout << "Info: Input shape to G4CADPlaneResolver::MakeConvexPolyhedron() is not specified as convex." << std::endl;}
    NCollection_List<TopoDS_Shape> surfs = GetSurfaces(solid_shape);
    G4CADPlaneDeck plane_deck;
    G4ThreeVector p_0_buffer;
    for (const auto& face : surfs)
    {
        G4HalfPlane plane = GetPlane(face, p_0_buffer);
        plane_deck.AddPlane(plane, p_0_buffer);
    }
    plane_deck.Tidy();
    std::vector<G4HalfPlane> plane_vec;
    for (auto& pair : plane_deck.planes_and_points)
    {
        plane_vec.push_back(pair.first);
    }
    return plane_vec;
}
