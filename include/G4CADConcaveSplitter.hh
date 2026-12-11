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
    static std::vector<G4CADSurfaceJunction>::iterator _GetEFCOfEdge(std::vector<G4CADSurfaceJunction>& efc_vec, const TopoDS_Shape& shape);
    static void _PopulateCompanionEdges(std::vector<G4CADSurfaceJunction>& efc_vec);
    static std::vector<G4CADSurfaceJunction> _TraverseVisitor(const TopoDS_Shape& shape, std::size_t depth);

    static G4bool IsConcave(const std::vector<G4CADSurfaceJunction> & junctions, G4CADSurfaceJunction& offending_junction);
    static TopoDS_Shape SplitSolidAtJunct(const TopoDS_Shape& solid_shape, std::vector<G4CADSurfaceJunction>& allJunctions, const G4CADSurfaceJunction& junction, G4bool& valid);
public:
    static NCollection_List<TopoDS_Shape> DecomposeSolid(const TopoDS_Shape& solid_shape);
};
#endif //GEANT4HALFSPACE_G4CADCONCAVESPLITTER_HH
