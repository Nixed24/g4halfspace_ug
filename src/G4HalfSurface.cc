#include "G4HalfSurface.hh"


EInside G4HalfSurface::Inside(const G4ThreeVector& p) const
{
    const G4double kCarTolerance = G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();

    if (this->ImplicitFunction(p) < -kCarTolerance) return kInside;
    if (this->ImplicitFunction(p) > kCarTolerance) return kOutside;
    return kSurface;
}

G4double G4HalfSurface::DistanceToSurface(const G4ThreeVector &p, const G4ThreeVector &v) const
{
    if (v.mag() == 0)
        throw std::invalid_argument("Cannot pass 0 magnitude directional vector!");

    G4ThreeVector vUnit = v.unit();

    const std::vector<G4ThreeVector> intersections = this->RayIntersection(p, vUnit);

    if (intersections.empty()) return kInfinity;

    std::vector<G4double> distances;
    G4double best = kInfinity;

    for (const auto &intersection : intersections)
    {
        const G4double distance = (intersection - p).dot(v);
        if (distance < -1e-9) continue;

        best = std::min(best, std::max(distance, 0.0));
    }

    return best;
}

std::ostream& G4HalfSurface::StreamInfo(std::ostream& os) const
{
    os << "--- Half Surface ---" << std::endl;
    return os;
}