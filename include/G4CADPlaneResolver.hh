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
    static NCollection_List<TopoDS_Shape> GetSurfaces(const TopoDS_Shape& solid_shape);
    G4HalfPlane GetPlane(const TopoDS_Shape& face_shape); // BRep_TFace
    struct G4CADPlaneDeck;
    G4HalfIntersectionSolid MakeConvexPolyhedron(const TopoDS_Shape& solid_shape); // solid
};
#endif //GEANT4HALFSPACE_G4CADPLANERESOLVER_HH
