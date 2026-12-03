//
// Created by deck on 11/26/26.
//

#ifndef GEANT4HALFSPACE_G4CADPLANERESOLVER_HH
#define GEANT4HALFSPACE_G4CADPLANERESOLVER_HH

#include "G4HalfPlane.hh"
#include "G4HalfIntersectionSolid.hh"
#include "TopoDS_Shape.hxx"
#include "NCollection_List.hxx"

class G4CADPlaneResolver
{
        struct G4CADPlaneDeck;
        static NCollection_List<TopoDS_Shape> GetSurfaces(const TopoDS_Shape& solid_shape);
        static G4HalfPlane GetPlane(const TopoDS_Shape& face_shape, G4ThreeVector& p_0_buffer); // BRep_TFace
    public:
        static std::vector<G4HalfPlane> MakeConvexPolyhedron(const TopoDS_Shape& solid_shape); // solid
};
#endif //GEANT4HALFSPACE_G4CADPLANERESOLVER_HH
