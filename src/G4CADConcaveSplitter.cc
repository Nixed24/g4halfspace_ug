#include <TopoDS_Face.hxx>
#include <Geom_Plane.hxx>
#include <BRep_Tool.hxx>
#include <BRep_TFace.hxx>
#include <BRep_TVertex.hxx>
#include <TopoDS.hxx>
#include <G4ThreeVector.hh>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <gp_Pln.hxx>
#include "G4CADTopology.hh"
#include "G4CADConcaveSplitter.hh"
#include "G4CADPlaneResolver.hh"
#include "G4HalfPlane.hh"

#if 0
G4bool G4CADConcaveSplitter::_EdgeIsNewToEFC(const std::vector<G4CADConcaveSplitter::G4CADSurfaceJunction>& efc_vec, const TopoDS_Shape& shape)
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

std::vector<G4CADSurfaceJunction>::iterator G4CADConcaveSplitter::_GetEFCOfEdge(std::vector<G4CADSurfaceJunction>& efc_vec, const TopoDS_Shape& shape)
{
    if (efc_vec.empty()) {return {};}
    for (std::vector<G4CADSurfaceJunction>::iterator it = efc_vec.begin(); it != efc_vec.end(); ++it)
    {
        if (it->head_edge.IsEqual(shape))
        {
            return it;
        }
    }
    return {};
}

void G4CADConcaveSplitter::_PopulateCompanionEdges(std::vector<G4CADSurfaceJunction>& efc_vec)
// We rely on the assumption that adjacent edges in memory will share at least 1 vertex => wont realistically be parallel, which appears to be true
{
    G4bool first = true;
    for (auto it = efc_vec.begin(); it != efc_vec.end(); ++it)
    {
        if (first)
        {
            auto next_it = std::next(it);
            it->companion_edge = next_it->head_edge;
            first = false;
            continue;
        }
        auto prev_it = std::prev(it);
        it->companion_edge = prev_it->head_edge;
    }
    return;
}

std::vector<G4CADSurfaceJunction> G4CADConcaveSplitter::_TraverseVisitor(const TopoDS_Shape& shape, std::size_t depth)
{
    // Could refactor this and the struct to make use of pointers, particularly for faces
    TopoDS_Shape face_buffer;
    TopAbs_Orientation wire_orientation_buffer;
    std::vector<G4CADSurfaceJunction> efc_vec;
    if (shape.ShapeType() == TopAbs_FACE)
    {
        face_buffer = shape;
    }
    if (shape.ShapeType() == TopAbs_WIRE)
    {
        wire_orientation_buffer = shape.Orientation();
    }
    if (shape.ShapeType() == TopAbs_EDGE)
    {
        std::vector<G4CADSurfaceJunction>::iterator cur_ptr = _GetEFCOfEdge(efc_vec, shape);
        if (cur_ptr == efc_vec.end()) // "null iterator" in a sense
        {
            G4CADSurfaceJunction cur_efc;
            cur_efc.head_edge = shape;
            const std::pair<TopoDS_Shape, TopAbs_Orientation> new_pair = {face_buffer, wire_orientation_buffer};
            cur_efc.adjacent_faces.push_back(new_pair);
            efc_vec.push_back(cur_efc);
        }
        else
        {
            const std::pair<TopoDS_Shape, TopAbs_Orientation> new_pair = {face_buffer, wire_orientation_buffer};
            cur_ptr->adjacent_faces.push_back(new_pair);
        }
        if (shape.ShapeType() == TopAbs_VERTEX)
        {
            occ::handle<BRep_TVertex> vertex_obj = occ::handle<BRep_TVertex>::DownCast(shape.TShape());
            cur_ptr->vertex_points.push_back(G4ThreeVector(vertex_obj->Pnt().X(), vertex_obj->Pnt().Y(), vertex_obj->Pnt().Z()));
        }
    }
    return efc_vec;
}
#if 0
static G4bool IsConcave(const G4CADSurfaceJunction& junction)
{
    if (junction.adjacent_faces.size() != 2)
    {
        std::cout << "Warning: G4CADConcaveSplitter::IsConcave: weird number of faces (" << junction.adjacent_faces.size() << ") in junction" << std::endl;
    }
    std::vector<G4ThreeVector> norms;
    G4double counter = 0;
    for (auto& face : junction.adjacent_faces)
    {
        TopoDS_Face face_obj = TopoDS::Face(face.first);
        occ::handle<Geom_Surface> surf_obj = BRep_Tool::Surface(face_obj);
        occ::handle<Geom_Plane> plane_obj = occ::handle<Geom_Plane>::DownCast(surf_obj);
        if (plane_obj.IsNull())
        {
            std::cout << "Warning: G4CADConcaveSplitter::IsConcave received non-plane surface, not yet allowed" << std::endl;
        }
        G4ThreeVector plane_cur_n = {plane_obj->Axis().Direction().X(), plane_obj->Axis().Direction().Y(), plane_obj->Axis().Direction().Z()};
        if (face.second == TopAbs_REVERSED)
        {
            plane_cur_n *= -1;
        }
        norms.push_back(plane_cur_n);
    }
    return {};
}
#endif

G4bool G4CADConcaveSplitter::IsConcave(const std::vector<G4CADSurfaceJunction> & junctions, G4CADSurfaceJunction& offending_junction)
// we use the supporting hyperplane theorem to check for concavity
{
    std::vector<G4ThreeVector> norms;
    for (auto& junction : junctions)
    {
        if (junction.adjacent_faces.size() != 2)
        {
            std::cout << "Warning: G4CADConcaveSplitter::IsConcave: weird number of faces (" << junction.adjacent_faces.size() << ") in junction" << std::endl;
        }
        //G4double counter = 0;
        for (auto& face : junction.adjacent_faces)
        // make all faces point to the outside
        {
            TopoDS_Face face_obj = TopoDS::Face(face.first);
            occ::handle<Geom_Surface> surf_obj = BRep_Tool::Surface(face_obj);
            occ::handle<Geom_Plane> plane_obj = occ::handle<Geom_Plane>::DownCast(surf_obj);
            if (plane_obj.IsNull())
            {
                std::cout << "Warning: G4CADConcaveSplitter::IsConcave received non-plane surface, not yet allowed" << std::endl;
            }
            G4ThreeVector plane_cur_n = {plane_obj->Axis().Direction().X(), plane_obj->Axis().Direction().Y(), plane_obj->Axis().Direction().Z()};
            if (face.second == TopAbs_REVERSED)
            {
                plane_cur_n *= -1;
            }
            norms.push_back(plane_cur_n);
        }
    }
    G4double counterA = 0;
    G4double counterB = 0;
    for (auto& junctionA : junctions)
    {
        G4HalfPlane cur_plane = G4HalfPlane(norms[counterA], (norms[counterA] * junctionA.vertex_points[0]));
        for (auto& junctionB : junctions)
        {
            for (auto& vertex_point : junctionB.vertex_points)
            {
                if (cur_plane.Inside(vertex_point) == kOutside)
                {
                    offending_junction = junctionA;
                    return true;
                }
            }
            counterB++;
        }
        counterA++;
    }
    return false;
}

TopoDS_Shape G4CADConcaveSplitter::SplitSolidAtJunct(const TopoDS_Shape& solid_shape, std::vector<G4CADSurfaceJunction>& allJunctions, const G4CADSurfaceJunction& junction, G4bool& valid)
{

    // copilot generated this
    // get cross product of edge vectors to get normal
    G4CADSurfaceJunction& off_junct = *_GetEFCOfEdge(allJunctions, junction.companion_edge);
    G4ThreeVector off_junct_vector = off_junct.vertex_points[0] - off_junct.vertex_points[1];
    G4ThreeVector main_junct_vector = junction.vertex_points[0] - junction.vertex_points[1];
    G4ThreeVector plane_normal = main_junct_vector.cross(off_junct_vector);
    BRepBuilderAPI_MakeFace makeFace(gp_Pln(
        gp_Pnt(junction.vertex_points[0][0], junction.vertex_points[0][1], junction.vertex_points[0][2])
        ,gp_Dir(plane_normal[0], plane_normal[1], plane_normal[2])));
    if (!makeFace.IsDone())
    {
        valid = false;
        return {};
    }

    TopoDS_Face face = makeFace.Face();
    TopoDS_Shape shape = face; // shape.ShapeType() == TopAbs_FACE
    // copilot generated a skeleton of a box cutting another box that I then adapted
    // Splitting plane

    NCollection_List<TopoDS_Shape> objects;
    objects.Append(solid_shape);

    NCollection_List<TopoDS_Shape> tools;
    tools.Append(shape);

    BRepAlgoAPI_Splitter splitter;
    splitter.SetArguments(objects);
    splitter.SetTools(tools);
    splitter.Build();

    if (splitter.HasErrors() || !splitter.IsDone())
    {
        valid = false;
        return {};
    }

    const TopoDS_Shape result = splitter.Shape();
    valid = true;
    return result;
}

NCollection_List<TopoDS_Shape> G4CADConcaveSplitter::DecomposeSolid(const TopoDS_Shape& solid_shape, G4double recursions)
{
    if (solid_shape.ShapeType() != TopAbs_SOLID)
    {
        G4cout << "DecomposeSolid received non-solid shape, type (" << solid_shape.ShapeType() << ")" << G4endl;
        return NCollection_List({solid_shape});
    }
    G4CADTopology(solid_shape).Traverse(_TraverseVisitor(),1);
    return {};
}
