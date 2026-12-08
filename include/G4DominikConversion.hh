#ifndef G4_DOMINIK_CONVERSION_HH
#define G4_DOMINIK_CONVERSION_HH

#include <vector>

#pragma push_macro("Handle")
#undef Handle

#include "G4HalfSolid.hh"
#include "G4HalfSurface.hh"

#pragma pop_macro("Handle")

#include "TopoDS_Shape.hxx"
#include "TopoDS_Face.hxx"
#include "TopoDS_Wire.hxx"
#include "TopoDS_Edge.hxx"

struct SurfaceData
{
    TopoDS_Face face;
    std::vector<TopoDS_Wire> wire;
    std::vector<TopoDS_Edge> edge;
};

class G4DominikConversion
{
    std::vector<SurfaceData> surfaces_;

    static G4bool ShareEdge(const SurfaceData& surface1, const SurfaceData& surface2);

public:
    G4DominikConversion(const TopoDS_Shape & solid_shape);

    void LoadSurfaceData(const TopoDS_Shape& solid_shape);
    void PrintTrimCurves() const;

    static G4HalfSurface* ConvertToHalfPlane(const SurfaceData& surface);
    static G4HalfSurface* ConvertToHalfSphere(const SurfaceData& surface);

    std::vector<G4HalfSolid*> GetSolids();
    G4HalfSolid* GetUnionSolid();
};

#endif