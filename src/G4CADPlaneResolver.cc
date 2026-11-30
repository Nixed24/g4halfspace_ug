//
// Created by deck on 11/26/26.
//

#include "G4CADPlaneResolver.hh"
#include "G4CADTopology.hh"
#include "BRep_TFace.hxx"
#include "Geom_Surface.hxx"
#include "Geom_ElementarySurface.hxx"
#include "Geom_Plane.hxx"

NCollection_List<TopoDS_Shape> G4CADPlaneResolver::GetSurfaces(const TopoDS_Shape& solid_shape)
{
    NCollection_List<TopoDS_Shape> surface_list;
    G4CADTopology(solid_shape).Traverse(
        [&surface_list](const TopoDS_Shape& shape, std::size_t) {
            if (shape.ShapeType() == 4)
            {
                surface_list.Append(shape);
            }
        },
        1);
    return surface_list;
}

G4HalfPlane G4CADPlaneResolver::GetPlane(const TopoDS_Shape& face_shape)
{
    occ::handle<BRep_TFace> brep_face_obj = occ::handle<BRep_TFace>::DownCast(face_shape.TShape());
    if (brep_face_obj.IsNull())
    {
        std::cout << "Warning: G4CADPlaneResolver::GetPlane() received non-BRep_TFace object. This is not allowed yet." << std::endl;
        return G4HalfPlane();
    }
    // These should be recognised...
    occ::handle<Geom_Plane>& plane_obj = brep_face_obj.Surface();
    if (plane_obj.IsNull())
    {
        std::cout << "Warning: G4CADPlaneResolver::GetPlane() received non-plane surface" << std::endl;
    }
    G4ThreeVector plane_n = {plane_obj.Axis().Direction().X(), plane_obj.Axis().Direction().Y(), plane_obj.Axis().Direction().Z()};
    G4ThreeVector plane_p0 = {plane_obj.Location().X(), plane_obj.Location().Y(), plane_obj.Location().Z()};
    G4double d = plane_n.dot(plane_p0);
    return G4HalfPlane(plane_n, d);
}

struct G4CADPlaneResolver::G4CADPlaneDeck
{
    std::vector<std::pair<G4HalfPlane, G4ThreeVector>> planes_and_points;
    void Tidy()
    {
        if (planes_and_points.size() < 3) return;
        //G4ThreeVector current_point = planes_and_points.begin();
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

G4HalfIntersectionSolid MakeConvexPolyhedron(const TopoDS_Shape& solid_shape)
{
    return G4HalfIntersectionSolid();
}
