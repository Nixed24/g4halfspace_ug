#ifndef GEANT4HALFSPACE_G4CADBSPLINECONVERTER_HH
#define GEANT4HALFSPACE_G4CADBSPLINECONVERTER_HH

#include "G4HalfPlane.hh"
#include <TopoDS_Shape.hxx>

class G4CADBSplineConverter
{
    static TopoDS_Shape GetUnderlyingTopology(const TopoDS_Shape& head, TopAbs_ShapeEnum underlying_topological_type);
public:
    static G4HalfPlane ConvertBSplineToPlane(const TopoDS_Shape& bspline);
};

#endif //GEANT4HALFSPACE_G4CADBSPLINECONVERTER_HH
