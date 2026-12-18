#include "DetectorConstruction.hh"

#include "G4Box.hh"
#include "G4CADConcaveSplitter.hh"
#include "G4ios.hh"
#include "G4NistManager.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"

#include "G4CADLoader.hh"
#include "G4CADTopology.hh"
#include "G4CADPlaneResolver.hh"
#include "G4HalfUnionSolid.hh"
#include "G4HalfIntersectionSolid.hh"

DetectorConstruction::DetectorConstruction(const G4String& cadFilename)
    : fCADFilename(cadFilename)
{}

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  const TopoDS_Shape cadShape = G4CADLoader().Load(fCADFilename);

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
#endif

    // WARNING: ONLY 1 SOLID RECOMMENDED CURRENTLY WITH THE WAY THIS DETECTORCONSTRUCTION IS WRITTEN

    G4HalfUnionSolid* loaded_cad_solid;
    std::vector<G4HalfIntersectionSolid*> subsolids;
    G4CADTopology(cadShape).Traverse(

        [&subsolids](const TopoDS_Shape& shape, std::size_t) {
            if (shape.ShapeType() == TopAbs_SOLID) // solids
            {
                NCollection_List<TopoDS_Shape> convex_solids = G4CADConcaveSplitter::DecomposeSolid(shape);
                G4cout<<"subsolids: "<< convex_solids.Size() << G4endl;
                for (std::size_t i = 0; i < convex_solids.Length(); ++i)
                {
                    subsolids.push_back(new G4HalfIntersectionSolid());
                }
                int counter = 0;
                for (auto& solid : convex_solids)
                {
                    // When adding surface types beyond planes, make a class like G4CADConvexResolver
                    auto cur_solid = G4CADPlaneResolver::MakeConvexPolyhedron(solid);
                    for (auto & plane : cur_solid)
                    {
                        subsolids[counter]->AddIntersectionSurface(new G4HalfPlane(plane));
                    }
                    counter++;
                }
            }
        },

        1);
    std::cout<< "Number of solids in cadShape: " << subsolids.size() << std::endl;
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* world_mat = nist->FindOrBuildMaterial("G4_Galactic");

  auto* worldSolid = new G4Box("World", 5.0 * m, 5.0 * m, 5.0 * m);
  auto* worldLogical = new G4LogicalVolume(worldSolid, world_mat, "World");
  auto* worldPhysical = new G4PVPlacement(
      nullptr, G4ThreeVector(), worldLogical, "World", nullptr, false, 0);

  // CAD-derived solids will be placed here once the geometry conversion
  // classes are available.
  auto* placeholderSolid = new G4HalfUnionSolid();
    for (auto& solid : subsolids)
    {
        placeholderSolid->AddUnionSolid(solid);
    }
  auto* placeholderLogical = new G4LogicalVolume(
     placeholderSolid, nist->FindOrBuildMaterial("G4_Al"), "CADPlaceholder");
  new G4PVPlacement(nullptr, G4ThreeVector(), placeholderLogical,
                    "CADPlaceholder", worldLogical, false, 0);

  return worldPhysical;
}

