#include <TopoDS_Face.hxx>
#include <Geom_Plane.hxx>
#include <BRep_Tool.hxx>
#include <BRep_TFace.hxx>
#include <BRep_TVertex.hxx>
#include <TopoDS.hxx>
#include <G4ThreeVector.hh>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <TopExp_Explorer.hxx>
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

std::vector<G4CADSurfaceJunction>::iterator G4CADConcaveSplitter::GetEFCOfEdge(std::vector<G4CADSurfaceJunction>& efc_vec, const TopoDS_Shape& shape)
{
    if (shape.ShapeType() != TopAbs_EDGE) {G4cout<<"Warning: GetJunctOfEdge called with non-edge object!"<<G4endl; return efc_vec.end();}
    if (efc_vec.empty()) {return efc_vec.end();}
    for (std::vector<G4CADSurfaceJunction>::iterator it = efc_vec.begin(); it != efc_vec.end(); ++it)
    {
        if (it->head_edge.IsSame(shape))
        {
            G4cout<<"found"<<G4endl;
            return it;
        }
    }
    return efc_vec.end();
}

void G4CADConcaveSplitter::PopulateCompanionEdges(std::vector<G4CADSurfaceJunction>& junct_vec)
// We rely on the assumption that adjacent edges in memory will share at least 1 vertex => wont realistically be parallel, which appears to be true
{
    G4bool first = true;
    for (auto it = junct_vec.begin(); it != junct_vec.end(); ++it)
    {
        if (first)
        {
            const auto next_it = std::next(it);
            it->companion_edge = next_it->head_edge;
            first = false;
            continue;
        }
        const auto prev_it = std::prev(it);
        it->companion_edge = prev_it->head_edge;
    }
}

void G4CADConcaveSplitter::ResolveNodeIntoJuncts(const TopoDS_Shape& shape, std::vector<G4CADSurfaceJunction>& junctions, TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer)
{
    G4cout<<"shape type: "<< shape.ShapeType() <<G4endl;
    if (shape.ShapeType() == TopAbs_FACE)
    {
        face_buffer = shape.EmptyCopied();
    }
    if (shape.ShapeType() == TopAbs_WIRE)
    {
        wire_orientation_buffer = shape.Orientation();
        G4cout<<"wire orientation: "<< wire_orientation_buffer <<G4endl;
    }
    if (shape.ShapeType() == TopAbs_EDGE)
    {
        std::vector<G4CADSurfaceJunction>::iterator cur_ptr = GetEFCOfEdge(junctions, shape);
        if (cur_ptr == junctions.end()) // "null iterator" in a sense
        {
            G4CADSurfaceJunction cur_junct;
            cur_junct.head_edge = shape;
            cur_junct.adjacent_faces.push_back(face_buffer);
            cur_junct.adjacent_face_orientations.push_back(wire_orientation_buffer);
            junctions.push_back(cur_junct);
        }
        else
        {
            cur_ptr->adjacent_faces.push_back(face_buffer);
            cur_ptr->adjacent_face_orientations.push_back(wire_orientation_buffer);
        }
    }
    if (shape.ShapeType() == TopAbs_VERTEX)
    {
        //std::vector<G4CADSurfaceJunction>::iterator cur_ptr = GetEFCOfEdge(efc_vec, shape); // get efc of edge and you're putting a vertex in genius
        if (junctions.size() == 0) {throw std::invalid_argument("G4CADConcaveSplitter::TraverseVisitor: vertex with no edge");}
        const auto cur_junct = (junctions.end() - 1);
        const occ::handle<BRep_TVertex> vertex_obj = occ::handle<BRep_TVertex>::DownCast(shape.TShape());
        if (cur_junct->vertex_points.size() < 2)
        {
            cur_junct->vertex_points.push_back(G4ThreeVector(vertex_obj->Pnt().X(), vertex_obj->Pnt().Y(), vertex_obj->Pnt().Z()));
        }
    }
}

void G4CADConcaveSplitter::TraverseVisitor(const TopoDS_Shape& shape, std::size_t depth, std::vector<G4CADSurfaceJunction>& juncts, TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer)
{
    ResolveNodeIntoJuncts(shape, juncts, face_buffer, wire_orientation_buffer);
}
// there should be a replacement/version of this that takes a Topo solid not a surface juncts representing it
G4bool G4CADConcaveSplitter::IsConcave(const std::vector<G4CADSurfaceJunction> & junctions, G4CADSurfaceJunction& offending_junction)
// we use the supporting hyperplane theorem to check for concavity
{
    G4cout<<"juncts: " << junctions.size() <<G4endl;
    std::vector<G4ThreeVector> norms;
    for (auto& junction : junctions)
    {
        if (junction.adjacent_faces.size() != 2)
        {
            std::cout << "Warning: G4CADConcaveSplitter::IsConcave: weird number of faces (" << junction.adjacent_faces.size() << ") in junction" << std::endl;
        }
        if (junction.adjacent_face_orientations.size() != 2)
        {
            std::cout << "Warning: G4CADConcaveSplitter::IsConcave: weird number of face orientations (" << junction.adjacent_face_orientations.size() << ") in junction" << std::endl;
        }
        if (junction.vertex_points.size() != 2)
        {
            std::cout << "Warning: G4CADConcaveSplitter::IsConcave: weird number of vertex points (" << junction.vertex_points.size() << ") in junction" << std::endl;
        }
        G4double counter = 0;


        for (auto& face : junction.adjacent_faces)
        // make all faces point to the outside
        {
            TopoDS_Face face_obj = TopoDS::Face(face);
            occ::handle<Geom_Surface> surf_obj = BRep_Tool::Surface(face_obj);
            occ::handle<Geom_Plane> plane_obj = occ::handle<Geom_Plane>::DownCast(surf_obj);
            if (plane_obj.IsNull())
            {
                std::cout << "Warning: G4CADConcaveSplitter::IsConcave received non-plane surface, not yet allowed" << std::endl;
            }
            G4ThreeVector plane_cur_n = {plane_obj->Axis().Direction().X(), plane_obj->Axis().Direction().Y(), plane_obj->Axis().Direction().Z()};
            if (junction.adjacent_face_orientations[counter] == TopAbs_REVERSED)
            {
                G4cout<<"flipped " << counter << G4endl;
                plane_cur_n *= -1;
            }
            norms.push_back(plane_cur_n);
            counter++;
        }
    }
    G4double counterA = 0;
    G4double counterB = 0;
    for (auto& junctionA : junctions)
    {
        // 2 * counterA: we want the first adjacent face of each junction
        G4HalfPlane cur_plane = G4HalfPlane(norms[2 * counterA], std::abs(norms[2 * counterA] * junctionA.vertex_points[0]));
#if 0
        G4cout<<"plane eqn: "<< norms[2 * counterA] <<"dot xyz - (" << (norms[2 * counterA] * junctionA.vertex_points[0]) << ") = 0 "<< G4endl;
#endif
        for (auto& junctionB : junctions)
        {
            for (auto& vertex_point : junctionB.vertex_points)
            {
                if (cur_plane.Inside(vertex_point) == kOutside)
                {
                    offending_junction = junctionA;
                    G4cout<<"concave: "<<2 * counterA << ", " << counterB << G4endl;
                    return true;
                }
            }
            counterB++;
        }
        counterA++;
    }
    G4cout<<"convex"<<G4endl;
    return false;
}

TopoDS_Shape G4CADConcaveSplitter::SplitSolidAtJunct(const TopoDS_Shape& solid_shape, std::vector<G4CADSurfaceJunction>& allJunctions, const G4CADSurfaceJunction& junction, G4bool& valid)
{

    // copilot generated this
    // get cross product of edge vectors to get normal
    PopulateCompanionEdges(allJunctions);
    G4CADSurfaceJunction& off_junct = *GetEFCOfEdge(allJunctions, junction.companion_edge); // i dont have to do this it just makes it easier to write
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
    if (recursions > 5) {G4cout << "Recursion depth too big (5 ; magic number)" << G4endl;}
    std::vector<G4CADSurfaceJunction> juncts;
    NCollection_List<TopoDS_Shape> convex_solids;
    TopoDS_Shape face_buffer;
    TopAbs_Orientation wire_orientation_buffer;
    G4CADTopology(solid_shape).Traverse(TraverseVisitor, 1, juncts,
        face_buffer,  wire_orientation_buffer);
    if (G4CADSurfaceJunction bad_junct; IsConcave(juncts, bad_junct))
    {
        G4bool split_successful = false;
        G4cout<<"please2"<<G4endl;
        TopoDS_Shape compsolid = SplitSolidAtJunct(solid_shape, juncts, bad_junct, split_successful);
        G4cout<<"please3"<<G4endl;
        if (split_successful == false)
        {
            G4cout << "G4CADConcaveSplitter::DecomposeSolid: failed to split solid at junction, ignoring..." << G4endl;
            return {solid_shape};
        }
        // expect COMPSOLID type to return from a successful cut
        //thanks copilot
        for (TopExp_Explorer ex(compsolid, TopAbs_SOLID); ex.More(); ex.Next())
        {
            std::vector<G4CADSurfaceJunction> subsolid_juncts;
            G4CADTopology(ex.Current()).Traverse(TraverseVisitor, 1, subsolid_juncts, face_buffer,  wire_orientation_buffer);
            if (!IsConcave(subsolid_juncts, bad_junct))
            {
                convex_solids.Append(ex.Current());
            }
            else
            {
                auto recursive_convex_solids = DecomposeSolid(ex.Current(), recursions + 1);
                convex_solids.Append(recursive_convex_solids);
            }
        }
    }
    else {return NCollection_List({solid_shape});}
    return convex_solids;
}
