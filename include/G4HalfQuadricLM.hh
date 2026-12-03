//
// Created by deck on 12/1/26.
//

#ifndef GEANT4HALFSPACE_G4HALFQUADRICLM_HH
#define GEANT4HALFSPACE_G4HALFQUADRICLM_HH

#include "G4HalfQuadric.hh"
#include <vector>

class G4HalfQuadricLM
{
public:

    G4HalfQuadricLM() = default;
    ~G4HalfQuadricLM() = default;
    static std::vector<G4ThreeVector> GetLMContourIntersections(const G4HalfQuadric & quadric, const G4ThreeVector& p);
};
#endif //GEANT4HALFSPACE_G4HALFQUADRICLM_HH
