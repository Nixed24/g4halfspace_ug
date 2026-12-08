//
// Created by deck on 12/8/26.
//

#ifndef GEANT4HALFSPACE_G4CADCONCAVESPLITTER_HH
#define GEANT4HALFSPACE_G4CADCONCAVESPLITTER_HH

#include <G4Types.hh>
#include <TopoDS_Shape.hxx>

class G4CADConcaveSplitter
{
private:
    struct G4EdgeFaceConnections // this could probably be its own class and not a struct
    {
        // these can all be made pointers at refactor
        G4bool initialised {false};
        TopoDS_Shape head_edge;
        TopoDS_Shape companion_edge; // companion edge to form a splitting surface with: we assume such an edge will not be parallel
        std::vector<TopoDS_Shape> adjacent_faces;
    };
    static G4EdgeFaceConnections _GetEFCOfEdge(const std::vector<G4EdgeFaceConnections>& efc_vec, const TopoDS_Shape& shape);
    static void _PopulateCompanionEdges(std::vector<G4CADConcaveSplitter::G4EdgeFaceConnections>& efc_vec);
public:
    static std::vector<G4EdgeFaceConnections> _TraverseVisitor(const TopoDS_Shape& shape, std::size_t depth);
    static G4bool IsConcave(const G4EdgeFaceConnections& junction);
    static TopoDS_Shape SplitSolidAtJunct(const G4EdgeFaceConnections& junction);
};
#endif //GEANT4HALFSPACE_G4CADCONCAVESPLITTER_HH
