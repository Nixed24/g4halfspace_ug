#include "G4HalfRRP.hh"
#include "G4HalfIntersectionSolid.hh"
#include "G4HalfSurface.hh"
#include "G4HalfPlane.hh"

G4HalfRRP::G4HalfRRP(G4double xmin, G4double xmax, G4double ymin, G4double ymax, G4double zmin, G4double zmax)
    :CachedSolid{nullptr}
{
    const std::vector<G4HalfSurface*> faceList({
        new G4HalfPlane(G4ThreeVector(1,0,0), xmax),
        new G4HalfPlane(G4ThreeVector(0,1,0), ymax),
        new G4HalfPlane (G4ThreeVector(0,0,1), zmax),
        new G4HalfPlane (G4ThreeVector(-1,0,0), xmin),
        new G4HalfPlane (G4ThreeVector(0,-1,0), ymin),
        new G4HalfPlane (G4ThreeVector(0,0,-1), zmin)
    });


    this->CachedSolid = new G4HalfIntersectionSolid(faceList, {}, "G4HalfRRP");
}

G4HalfRRP::~G4HalfRRP()
{
    delete CachedSolid;
}
