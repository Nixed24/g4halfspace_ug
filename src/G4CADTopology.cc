#include "G4CADTopology.hh"

#include <TopoDS_Iterator.hxx>

#include <stdexcept>

G4CADTopology::G4CADTopology(const TopoDS_Shape& shape) : shape_(shape)
{
  if (shape_.IsNull()) {
    throw std::invalid_argument("G4CADTopology requires a non-null shape");
  }
}

void G4CADTopology::Traverse(const Visitor& visitor, const std::size_t depth) const
{
  if (!visitor) {
    throw std::invalid_argument("G4CADTopology requires a traversal visitor");
  }

  TraverseShape(shape_, depth, visitor);
}

void G4CADTopology::Traverse(const DecompVisitor& visitor, std::size_t depth, std::vector<G4CADSurfaceJunction>& juncts, TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer) const
{
  if (!visitor) {
    throw std::invalid_argument("G4CADTopology requires a traversal visitor");
  }
  TraverseShape(shape_, depth, juncts, face_buffer, wire_orientation_buffer, visitor);
}

void G4CADTopology::TraverseShape(const TopoDS_Shape& shape,
                                  const std::size_t depth,
                                  const Visitor& visitor)
{
  visitor(shape, depth);

  for (TopoDS_Iterator iterator(shape); iterator.More(); iterator.Next()) {
    TraverseShape(iterator.Value(), depth + 1, visitor);
  }
}

void G4CADTopology::TraverseShape(const TopoDS_Shape& shape,
                                  const std::size_t depth,
                                  std::vector<G4CADSurfaceJunction>& juncts,
                                  TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer,
                                  const DecompVisitor& visitor)
{
  visitor(shape, depth, juncts, face_buffer, wire_orientation_buffer);

  for (TopoDS_Iterator iterator(shape); iterator.More(); iterator.Next()) {
    TraverseShape(iterator.Value(), depth + 1, juncts, face_buffer, wire_orientation_buffer, visitor);
  }
}
