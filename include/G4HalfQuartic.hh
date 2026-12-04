//
// Created by deck on 12/3/26.
//

#ifndef GEANT4HALFSPACE_G4HALFQUARTIC_HH
#define GEANT4HALFSPACE_G4HALFQUARTIC_HH

#include <CLHEP/Matrix/Matrix.h>
#include <CLHEP/Matrix/Vector.h>

#include "G4HalfSurface.hh"

class G4HalfQuartic : public G4HalfSurface {
  private:
    static G4RotationMatrix _transpose(const G4RotationMatrix & M);

    CLHEP::HepMatrix S {CLHEP::HepMatrix(3,3,1)};
    CLHEP::HepMatrix O {CLHEP::HepMatrix(3,3,1)};
    CLHEP::HepMatrix Q {CLHEP::HepMatrix(3,3,1)};
    CLHEP::HepMatrix U {CLHEP::HepMatrix(3,3,1)};
    CLHEP::HepVector P {CLHEP::HepVector(3,0)};
    G4double R {-1};
    // default constructor is a weird apple-looking surface at the origin
  public:
    CLHEP::HepMatrix get_S() const;
    CLHEP::HepMatrix get_O() const;
    CLHEP::HepMatrix get_Q() const;
    CLHEP::HepMatrix get_U() const;
    CLHEP::HepVector get_P() const;
    G4double get_R() const;
    void set_S(const CLHEP::HepMatrix& new_S);
    void set_O(const CLHEP::HepVector& new_O);
    void set_Q(const CLHEP::HepMatrix& new_Q);
    void set_U(const CLHEP::HepMatrix& new_U);
    void set_P(const CLHEP::HepVector& new_P);
    void set_R(G4double new_R);

    G4HalfQuartic() = default;
    G4HalfQuartic(const CLHEP::HepMatrix& S, const CLHEP::HepMatrix& O,
                  const CLHEP::HepMatrix& Q, const CLHEP::HepMatrix& U,
                  const CLHEP::HepVector& P, G4double R); // generic constructor
    G4HalfQuartic(G4double R); // apple at the origin radial parameter -R

    G4HalfQuartic(const G4HalfQuartic& other) = default;
    ~G4HalfQuartic() override = default;

    G4double ImplicitFunction(const G4ThreeVector& p) const override;

    std::vector<G4ThreeVector> RayIntersection(const G4ThreeVector& p, const G4ThreeVector& v) const override;

    G4double DistanceToSurface(const G4ThreeVector& p, const G4ThreeVector& v) const override;
    G4double DistanceToSurface(const G4ThreeVector& p) const override;

    G4RotationMatrix GetRotationMatrix(G4ThreeVector &QEigenvalues) const;
    void GetExtent(G4ThreeVector& maxBounds, G4ThreeVector& minBounds, const G4ThreeVector& boundLimit) const override;

    // This will involve taking a gradient of the implicit function and evaluating it at p
    G4ThreeVector SurfaceNormal(const G4ThreeVector& p) const override;
    G4ThreeVector ClosestSurfacePoint(const G4ThreeVector& p) const override;

    void Transform(const G4AffineTransform& t) override;
    G4HalfSurface* CopyTransform(const G4AffineTransform& t) const override;

    std::ostream& StreamInfo(std::ostream&) const override;

    G4SurfaceMeshCGAL* GetSurfaceMesh() override;

};

#endif //GEANT4HALFSPACE_G4HALFQUARTIC_HH
