//
// Created by deck on 12/8/26.
//

#ifndef GEANT4HALFSPACE_G4CADCONCAVESPLITTER_HH
#define GEANT4HALFSPACE_G4CADCONCAVESPLITTER_HH

#include <G4Types.hh>
#include <TopoDS_Shape.hxx>
#include "G4CADSurfaceJunction.hh"

class G4CADConcaveSplitter
{
private:

    static std::vector<G4CADSurfaceJunction>::iterator GetEFCOfEdge(std::vector<G4CADSurfaceJunction>& juncts, const TopoDS_Shape& shape);
#if 0
    static void PopulateCompanionEdges(std::vector<G4CADSurfaceJunction>& juncts);
#endif
    static void TraverseVisitor(const TopoDS_Shape& shape, std::size_t depth, std::vector<G4CADSurfaceJunction>& juncts, TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer);
    static void ResolveNodeIntoJuncts(const TopoDS_Shape& shape, std::vector<G4CADSurfaceJunction>& junctions, TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer);
    static TopoDS_Shape FindCompanionEdge(const G4CADSurfaceJunction& junct);
    static std::vector<G4ThreeVector> GetEdgeVertices(const TopoDS_Shape & edge);
    static G4bool IsConcave(const std::vector<G4CADSurfaceJunction> & junctions, G4CADSurfaceJunction& offending_junction);
    static TopoDS_Shape SplitSolidAtJunct(const TopoDS_Shape& solid_shape, std::vector<G4CADSurfaceJunction>& allJunctions, const G4CADSurfaceJunction& junction, G4bool& valid);
public:

    static NCollection_List<TopoDS_Shape> DecomposeSolid(const TopoDS_Shape& solid_shape, G4double recursions = 0);
};
#endif //GEANT4HALFSPACE_G4CADCONCAVESPLITTER_HH
