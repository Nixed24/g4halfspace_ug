#include "G4CADConcaveSplitter.hh"

#if 0
G4bool G4CADConcaveSplitter::_EdgeIsNewToEFC(const std::vector<G4CADConcaveSplitter::G4EdgeFaceConnections>& efc_vec, const TopoDS_Shape& shape)
{
    if (efc_vec.empty()) {return true;}
    for (const auto& efc : efc_vec)
    {
        if (efc.head_edge.IsEqual(shape))
        {
            return false;
        }
    }
    return true;
}
#endif

G4CADConcaveSplitter::G4EdgeFaceConnections G4CADConcaveSplitter::_GetEFCOfEdge(const std::vector<G4CADConcaveSplitter::G4EdgeFaceConnections>& efc_vec, const TopoDS_Shape& shape)
{
    if (efc_vec.empty()) {return {};}
    for (const auto& efc : efc_vec)
    {
        if (efc.head_edge.IsEqual(shape))
        {
            return efc;
        }
    }
    return {};
}

void G4CADConcaveSplitter::_PopulateCompanionEdges(std::vector<G4CADConcaveSplitter::G4EdgeFaceConnections>& efc_vec)
// We rely on the assumption that adjacent edges in memory will share at least 1 vertex => wont realistically be parallel, which appears to be true
{
    G4bool first = true;
    for (auto it = efc_vec.begin(); it != efc_vec.end(); ++it)
    {
        if (first)
        {
            auto next_it = std::next(it);
            (*it).companion_edge = (*next_it).head_edge;
            first = false;
            continue;
        }
        auto prev_it = std::prev(it);
        (*it).companion_edge = (*prev_it).head_edge;
    }
    return;
}

std::vector<G4CADConcaveSplitter::G4EdgeFaceConnections> G4CADConcaveSplitter::_TraverseVisitor(const TopoDS_Shape& shape, std::size_t depth)
{
    // Could refactor this and the struct to make use of pointers, particularly for faces
    TopoDS_Shape face_buffer;
    std::vector<G4CADConcaveSplitter::G4EdgeFaceConnections> efc_vec;
    if (shape.ShapeType() == TopAbs_FACE)
    {
        face_buffer = shape;
    }
    if (shape.ShapeType() == TopAbs_EDGE)
    {
        G4EdgeFaceConnections cur_efc = _GetEFCOfEdge(efc_vec, shape);
        if (cur_efc.initialised == false)
        {
            cur_efc.initialised = true;
            cur_efc.head_edge = shape;
            cur_efc.adjacent_faces.push_back(face_buffer);
            efc_vec.push_back(cur_efc);
        }
        else
        {
            cur_efc.adjacent_faces.push_back(face_buffer);
            efc_vec.push_back(cur_efc);
        }
    }
    return efc_vec;
}
