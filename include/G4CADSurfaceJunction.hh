//
// Created by deck on 12/8/26.
//

#ifndef GEANT4HALFSPACE_G4CADSURFACEJUNCTION_HH
#define GEANT4HALFSPACE_G4CADSURFACEJUNCTION_HH
#include <G4ThreeVector.hh>
#include <TopoDS_Shape.hxx>

class G4CADSurfaceJunction // this could probably be its own class and not a struct
{
    public:
        G4CADSurfaceJunction() = default;
        G4CADSurfaceJunction(const G4CADSurfaceJunction& other) = default;
        // these can all be made pointers at refactor
        TopoDS_Shape head_edge {};
        TopoDS_Shape companion_edge {}; // companion edge to form a splitting surface with: we assume such an edge will not be parallel
        std::vector<TopoDS_Shape> adjacent_faces {};
        std::vector<TopAbs_Orientation> adjacent_face_orientations {};
        std::vector<G4ThreeVector> vertex_points {};
};
#endif //GEANT4HALFSPACE_G4CADSURFACEJUNCTION_HH
