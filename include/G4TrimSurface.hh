#ifndef G4_TRIM_SURFACE_HH
#define G4_TRIM_SURFACE_HH

#include "TopoDS_Shape.hxx"
#include "TopoDS_Face.hxx"
#include "TopoDS_Wire.hxx"
#include "TopoDS_Edge.hxx"
#include "G4HalfSurface.hh"
#include <vector>

struct FaceData
{
    TopoDS_Face face;
    std::vector<TopoDS_Wire> wire;
    std::vector<TopoDS_Edge> edge;
};

class G4TrimSurface
{
    std::vector<FaceData> surfaces_;

public:
    G4TrimSurface(const TopoDS_Shape & solid_shape);

    void LoadSurfaceData(const TopoDS_Shape& solid_shape);
    void PrintTrimCurves() const;
    std::vector<G4HalfSurface*> GetHalfSurfaceList() const;
};

#endif