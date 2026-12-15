#ifndef G4_HALF_BASIC_TRIM_HH
#define G4_HALF_BASIC_TRIM_HH

#include "G4HalfConvexSolid.hh"
#include "G4HalfTrim.hh"

class G4HalfBasicTrimSolid : public G4HalfConvexSolid
{
    std::vector<G4HalfTrim*> trimSurfaces_;

    G4int CountCrossings(const G4ThreeVector& p) const;

public:
    G4HalfBasicTrimSolid();
    G4HalfBasicTrimSolid(const std::vector<G4HalfTrim*>& trimSurfaces);
    ~G4HalfBasicTrimSolid() override;

    EInside Inside(const G4ThreeVector& p) const override;
};

#endif