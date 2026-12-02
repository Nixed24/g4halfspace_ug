#include "G4HalfHyperbolicParaboloid.hh"
#include "G4SystemOfUnits.hh"

#include "G4PolynomialSolve.hh"
#include "G4ImplicitSurfaceCGAL.hh"

G4HalfHyperbolicParaboloid::G4HalfHyperbolicParaboloid(const G4double& a, const G4double& b, const G4double& c)
: a_(a), b_(b), c_(c)
{
    if (a == 0 || b == 0 || c == 0)
        throw std::invalid_argument("G4HalfHyperbolicParaboloid: Constructor only takes non-zero values of a, b, and c.");

    quadricForm_ = GetQuadric();
}

G4HalfHyperbolicParaboloid::G4HalfHyperbolicParaboloid(const G4HalfHyperbolicParaboloid &other)
{
    this->a_ = other.a_;
    this->b_ = other.b_;
    this->c_ = other.c_;
    this->transform_ = other.transform_;
    this->quadricForm_ = other.GetQuadric();
}

G4HalfHyperbolicParaboloid::~G4HalfHyperbolicParaboloid()
{
    delete quadricForm_;
}

G4HalfQuadric* G4HalfHyperbolicParaboloid::GetQuadric() const
{
    CLHEP::HepMatrix Q(3,3,0);
    Q[0][0] = 1/(a_*a_);
    Q[1][1] = -1/(b_*b_);

    CLHEP::HepVector P(3,0);
    P[2] = -1/c_;


    auto HyperbolicParaboloid = new G4HalfQuadric(Q, P, 0);
    HyperbolicParaboloid->Transform(transform_.Inverse());

    return HyperbolicParaboloid;
}

#if 0
std::vector<G4double> G4HalfHyperbolicParaboloid::GetLambdas(const G4ThreeVector& p) const
{
    G4ThreeVector q = transform_.Inverse().TransformPoint(p);

    // Coefficients of the Lagrange Multiplier polynomial to get lambda
    const G4double p5 = 1;
    const G4double p4 = -2*std::pow(a_, 2) + 2*std::pow(b_, 2) - 2*c_*q[2];
    const G4double p3 = std::pow(a_, 4) - 4*std::pow(a_, 2)*std::pow(b_, 2) + std::pow(b_, 4) +
                        q[2]*(4*std::pow(a_, 2)*c_ - 4*std::pow(b_, 2)*c_);
    const G4double p2 = 2*std::pow(a_, 4)*std::pow(b_, 2) - 2*std::pow(a_, 2)*std::pow(b_, 4)
                        + 2*std::pow(a_, 2)*c_*std::pow(q[0], 2) - 2*std::pow(b_, 2)*c_*std::pow(q[1], 2)
                        + q[2]*(-2*std::pow(a_, 4)*c_ + 8*std::pow(a_, 2)*std::pow(b_, 2)*c_ - 2*std::pow(b_, 4)*c_);
    const G4double p1 = std::pow(a_, 4)*std::pow(b_, 4) + 4*std::pow(a_, 2)*std::pow(b_, 2)*c_*std::pow(q[0], 2) + 4*std::pow(a_, 2)*std::pow(b_, 2)*c_*std::pow(q[1], 2) + q[2]*(-4*std::pow(a_, 4)*std::pow(b_, 2)*c_ + 4*std::pow(a_, 2)*std::pow(b_, 4)*c_);
    const G4double p0 = -2*std::pow(a_, 4)*std::pow(b_, 4)*c_*q[2] - 2*std::pow(a_, 4)*std::pow(b_, 2)*c_*std::pow(q[1], 2) + 2*std::pow(a_, 2)*std::pow(b_, 4)*c_*std::pow(q[0], 2);

    const std::vector coefficients{p5, p4, p3, p2, p1, p0};
    const std::vector<G4double> lambdas = G4PolynomialSolve::SolvePolynomial(coefficients);
    if (lambdas.empty())
        throw std::logic_error("G4PolynomialSolve::SolvePolynomial: Lambda solve failed!");
    return lambdas;
}


std::vector<G4ThreeVector> G4HalfHyperbolicParaboloid::GetLMIntersections(const G4ThreeVector& p) const
{
    G4ThreeVector q = transform_.Inverse().TransformPoint(p);

    std::vector<G4double> lambdas = GetLambdas(p);
    std::vector<G4ThreeVector> points;
    for (const auto& lambda : lambdas)
    {
        const G4double determinant = (1 - lambda/(a_*a_))*(1 + lambda/(b_*b_));
        if (determinant == 0) continue;
        G4ThreeVector localPoint = {
            q[0]*a_*a_/(a_*a_ - lambda),
            q[1]*b_*b_/(b_*b_ + lambda),
            q[2] - lambda/(2*c_)
        };
        points.push_back(transform_.TransformPoint(localPoint));
    }
    return points;
}
#endif

G4double G4HalfHyperbolicParaboloid::ImplicitFunction(const G4ThreeVector& p) const
{
    const G4ThreeVector q = transform_.Inverse().TransformPoint(p);

    return q[0]*q[0]/(a_*a_) - q[1]*q[1]/(b_*b_) - q[2]/c_;
}


std::vector<G4ThreeVector> G4HalfHyperbolicParaboloid::RayIntersection(
    const G4ThreeVector& p, const G4ThreeVector& v) const
{
#if 0
    if (v.mag() == 0)
        throw std::logic_error("G4HalfHyperbolicParaboloid::RayIntersection: v magnitude cannot be 0.");
    const G4ThreeVector q = transform_.Inverse().TransformPoint(p);
    const G4ThreeVector vUnit = transform_.Inverse().TransformAxis(v.unit());
    const G4double A = vUnit[0]*vUnit[0]/(a_*a_) - vUnit[1]*vUnit[1]/(b_*b_);
    const G4double B = 2*(vUnit[0]*q[0]/(a_*a_) - vUnit[1]*q[1]/(b_*b_)) - vUnit[2]/c_;
    const G4double C = ImplicitFunction(p);

    // Need this while trailing 0s are not removed at the start of the polynomial solver
    if (A == 0)
    {
        if (B == 0) return {};
        return {transform_.TransformPoint(q - (C/B)*vUnit)};
    }
    const std::vector coefficients{A, B, C};
    std::vector<G4double> distances = G4PolynomialSolve::SolvePolynomial(coefficients);
    std::sort(distances.begin(), distances.end());
    std::vector<G4ThreeVector> intersections;
    for (const auto distance : distances)
    {
        intersections.push_back(transform_.TransformPoint(q + vUnit*distance));
    }

    return intersections;
#endif
    return quadricForm_->RayIntersection(p, v);
}


G4double G4HalfHyperbolicParaboloid::DistanceToSurface(
    const G4ThreeVector& p, const G4ThreeVector& v) const
{
    const auto intersections = RayIntersection(p, v);
    if (intersections.empty()) return kInfinity;
    return (p - intersections[0]).mag();
}

G4double G4HalfHyperbolicParaboloid::DistanceToSurface(const G4ThreeVector& p) const
{
    const G4double sign = Inside(p) == kInside ? -1 : 1;
    return sign*(p - ClosestSurfacePoint(p)).mag();
}

void G4HalfHyperbolicParaboloid::GetExtent(
    G4ThreeVector& maxBounds, G4ThreeVector& minBounds, const G4ThreeVector& boundLimit) const
{
    maxBounds = boundLimit;
    minBounds = -boundLimit;
}

G4ThreeVector G4HalfHyperbolicParaboloid::SurfaceNormal(const G4ThreeVector& p) const
{
    const G4ThreeVector q = transform_.Inverse().TransformPoint(p);
    G4ThreeVector localNormal = {2*q[0]/(a_*a_), -2*q[1]/(b_*b_), -1/c_};
    return transform_.TransformAxis(localNormal).unit();
}

G4ThreeVector G4HalfHyperbolicParaboloid::ClosestSurfacePoint(const G4ThreeVector& p) const
{
   return quadricForm_->ClosestSurfacePoint(p);
}

void G4HalfHyperbolicParaboloid::Transform(const G4AffineTransform& t)
{
    this->transform_ *= t;

    delete this->quadricForm_;
    this->quadricForm_ = this->GetQuadric();
}

G4HalfSurface *G4HalfHyperbolicParaboloid::CopyTransform(const G4AffineTransform &t) const
{
    auto transformed = new G4HalfHyperbolicParaboloid(*this);

    transformed->Transform(t);

    return transformed;
}

std::ostream& G4HalfHyperbolicParaboloid::StreamInfo(std::ostream& os) const
{
    os << ">>> G4HalfHyperbolicParaboloid <<<" << G4endl;
    os << "a = " << a_ << G4endl;
    os << "b = " << b_ << G4endl;
    return os;
}

G4SurfaceMeshCGAL* G4HalfHyperbolicParaboloid::GetSurfaceMesh()
{
    return make_mesh(*quadricForm_, 5*5*m*m);
}
