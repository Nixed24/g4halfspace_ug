#ifndef GEANT4_G4CADTOPOLOGY_HH
#define GEANT4_G4CADTOPOLOGY_HH

#include <cstddef>
#include <functional>

#include "TopoDS_Shape.hxx"
#include "G4CADSurfaceJunction.hh"

class G4CADTopology
{
public:
  using Visitor = std::function<void(const TopoDS_Shape&, std::size_t)>;
    using DecompVisitor = std::function<void(const TopoDS_Shape&, std::size_t, std::vector<G4CADSurfaceJunction>&,
                            TopoDS_Shape&, TopAbs_Orientation&)>;

  explicit G4CADTopology(const TopoDS_Shape& shape);

  void Traverse(const Visitor& visitor, std::size_t depth) const;

    void Traverse(const DecompVisitor& visitor, std::size_t depth, std::vector<G4CADSurfaceJunction>& juncts,
        TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer) const;

private:
  static void TraverseShape(const TopoDS_Shape& shape,
                            std::size_t depth,
                            const Visitor& visitor);
  static void TraverseShape(const TopoDS_Shape& shape,
                            std::size_t depth,
                            std::vector<G4CADSurfaceJunction>& juncts,
                            TopoDS_Shape& face_buffer, TopAbs_Orientation& wire_orientation_buffer,
                            const DecompVisitor& visitor);
  TopoDS_Shape shape_;
};

#endif
