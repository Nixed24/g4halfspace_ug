#include "DetectorConstruction.hh"

#include "G4Box.hh"
#include "G4ios.hh"
#include "G4NistManager.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"


#include "G4CADLoader.hh"
#include "G4CADTopology.hh"

#pragma push_macro("Handle")
#undef Handle

#include "G4HalfConvexSolid.hh"
#include "G4CADPlaneResolver.hh"

#pragma pop_macro("Handle")

#include "G4HalfRRP.hh"
#include "G4HalfSolid.hh"
#include "G4HalfTrim.hh"
#include "G4HalfTrimUtils.hh"

DetectorConstruction::DetectorConstruction(const G4String& cadFilename)
    : fCADFilename(cadFilename)
{}

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  const TopoDS_Shape cadShape = G4CADLoader().Load(fCADFilename);

    auto solid = G4HalfTrimUtils::ConvertToHalfSolid(cadShape);

    std::cout << "Is inside (0,0,0) : " << solid->Inside(G4ThreeVector{0.5*m,0.5*m,0.5*m}) << std::endl;
    std::cout << "Is inside (2,2,2) : " << solid->Inside(G4ThreeVector{5*m,5*m,5*m}) << std::endl;
#if 0
  std::size_t topologyNodeCount = 0;
  G4CADTopology(cadShape).Traverse(
      [&topologyNodeCount](const TopoDS_Shape& shape, std::size_t) {
          shape.DumpJson(G4cout);
          G4cout << G4endl << G4endl;
        ++topologyNodeCount;
      },
      1);
  G4cout << "Loaded CAD topology with " << topologyNodeCount << " nodes"
         << G4endl;
    G4CADTopology(cadShape).Traverse(
        [&solids](const TopoDS_Shape& shape, std::size_t) {
            if (shape.ShapeType() == TopAbs_SOLID) // solids
            {
                auto* new_solid = new G4HalfConvexSolid();
                std::vector<G4HalfPlane> plane_vec = G4CADPlaneResolver::MakeConvexPolyhedron(shape);
                for (auto& plane : plane_vec)
                {
                    G4HalfSurface* new_plane = new G4HalfPlane(plane);
                    new_solid->AddIntersectionSurface(new_plane);
                }
                solids.push_back(new_solid);
            }
        },
        1);
    std::cout<< "Number of solids in cadShape: " << solids.size() << std::endl;

    G4TrimSurface trimTest(cadShape);
    trimTest.PrintTrimCurves();
    const auto solidTrims = trimTest.GetSolids();

    for (const auto& solid : solidTrims)
    {
        solid->StreamInfo(G4cout);
    }
#endif

  G4NistManager* nist = G4NistManager::Instance();
  G4Material* world_mat = nist->FindOrBuildMaterial("G4_Galactic");

  auto* worldSolid = new G4Box("World", 5.0 * m, 5.0 * m, 5.0 * m);
  auto* worldLogical = new G4LogicalVolume(worldSolid, world_mat, "World");
  auto* worldPhysical = new G4PVPlacement(
      nullptr, G4ThreeVector(), worldLogical, "World", nullptr, false, 0);

  // CAD-derived solids will be placed here once the geometry conversion
  // classes are available.
  auto* placeholderLogical = new G4LogicalVolume(
      solid, nist->FindOrBuildMaterial("G4_Al"), "CADPlaceholder");
  new G4PVPlacement(nullptr, G4ThreeVector(), placeholderLogical,
                    "CADPlaceholder", worldLogical, false, 0);

  return worldPhysical;
}

