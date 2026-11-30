//
// Created by deck on 11/26/26.
//

#include "G4CADPlaneResolver.hh"
#include "G4CADTopology.hh"

NCollection_List<TopoDS_Shape> G4CADPlaneResolver::GetSurfaces(const TopoDS_Shape& solid_shape)
{
    NCollection_List<TopoDS_Shape> surface_list;
    G4CADTopology(solid_shape).Traverse(
        [&surface_list](const TopoDS_Shape& shape, std::size_t) {
            if (shape.ShapeType() == 4)
            {
                surface_list.Append(shape);
            }
        });
    return surface_list;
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
        }
    }
};