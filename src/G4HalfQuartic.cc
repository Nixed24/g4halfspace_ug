#include "G4HalfQuartic.hh"

CLHEP::HepMatrix G4HalfQuartic::get_S() const {return S;}
CLHEP::HepMatrix G4HalfQuartic::get_O() const {return O;}
CLHEP::HepMatrix G4HalfQuartic::get_Q() const {return Q;}
CLHEP::HepMatrix G4HalfQuartic::get_U() const {return U;}
CLHEP::HepVector G4HalfQuartic::get_P() const {return P;}
G4double G4HalfQuartic::get_R() const {return R;}
void G4HalfQuartic::set_S(const CLHEP::HepMatrix& new_S) {S = new_S;}
void G4HalfQuartic::set_O(const CLHEP::HepVector& new_O) {O = new_O;}
void G4HalfQuartic::set_Q(const CLHEP::HepMatrix& new_Q) {Q = new_Q;}
void G4HalfQuartic::set_U(const CLHEP::HepMatrix& new_U) {U = new_U;}
void G4HalfQuartic::set_P(const CLHEP::HepVector& new_P) {P = new_P;}
void G4HalfQuartic::set_R(G4double new_R) {R = new_R;}

G4HalfQuartic::G4HalfQuartic(const CLHEP::HepMatrix& S, const CLHEP::HepMatrix& O,
                             const CLHEP::HepMatrix& Q, const CLHEP::HepMatrix& U,
                             const CLHEP::HepVector& P, G4double R)
{
    this->set_S(S); this->set_O(O); this->set_Q(Q);
    this->set_U(U); this->set_P(P); this->set_R(R);
}
G4HalfQuartic::G4HalfQuartic(G4double R) {this->set_R(R);}

G4double G4HalfQuartic::ImplicitFunction(const G4ThreeVector& p) const
{
    CLHEP::HepVector _p_squared(3);
    CLHEP::HepVector _p(3);
    _p[0] = p.x();
    _p[1] = p.y();
    _p[2] = p.z();
    _p_squared[0] = _p[0] * _p[0];
    _p_squared[1] = _p[1] * _p[1];
    _p_squared[2] = _p[2] * _p[2];
    G4double S_term = dot((_p_squared.T() * this->S).T(), _p_squared);
    G4double O_term = 2 * dot((_p.T() * this->O).T(), _p_squared);
    G4double Q_term = dot((_p.T() * this->Q).T(), _p);
    G4double U_term = 3 * dot(this->U, _p_squared);
    G4double P_term = 2 * dot(this->P, _p);
    return S_term + O_term + Q_term + U_term + P_term + this->R;
}

std::vector<G4ThreeVector> G4HalfQuartic::RayIntersection(const G4ThreeVector& p, const G4ThreeVector& v) const
{
    CLHEP::HepVector _p_squared(3);
    CLHEP::HepVector _p(3);
    _p[0] = p.x();
    _p[1] = p.y();
    _p[2] = p.z();
    _p_squared[0] = _p[0] * _p[0];
    _p_squared[1] = _p[1] * _p[1];
    _p_squared[2] = _p[2] * _p[2];
    CLHEP::HepVector _v_squared(3);
    CLHEP::HepVector _v(3);
    _v[0] = v.x();
    _v[1] = v.y();
    _v[2] = v.z();
    _v_squared[0] = _v[0] * _v[0];
    _v_squared[1] = _v[1] * _v[1];
    _v_squared[2] = _v[2] * _v[2];
    G4double power_4_term = dot((_v_squared.T() * this->S).T(), _v_squared);
#if 0
    G4double power_3_term = pow(v.x(), 3) * (4*this->S[0][0]*p.x()+2*this->O[0][0])
    + pow(v.y(), 3) * (4*this->S[1][1]*p.y()+2*this->O[1][1])
    + pow(v.z(), 3) * (4*this->S[2][2]*p.z()+2*this->O[2][2]);
#endif
    G4double power_3_term = 0;
    return {};
}

G4double G4HalfQuartic::DistanceToSurface(const G4ThreeVector& p, const G4ThreeVector& v) const
{
    std::vector<G4ThreeVector> intersections = this->RayIntersection(p,v);
    std::vector<G4double> distances;
    for (const auto& intersection : intersections)
    {
        distances.push_back((intersection - p).mag());
    }
    return *(std::min_element(distances.begin(), distances.end()));
}

G4ThreeVector G4HalfQuartic::SurfaceNormal(const G4ThreeVector& p) const
{
    return {};
}

void G4HalfQuartic::Transform(const G4AffineTransform &t)
{
 return;
}

G4HalfSurface* G4HalfQuartic::CopyTransform(const G4AffineTransform& t) const
{
#if 0
  G4RotationMatrix rotate = t.NetRotation(); // M_ij
  G4ThreeVector translate = t.NetTranslation(); // T_j
  CLHEP::HepMatrix rotate_cast(3,3);
  CLHEP::HepVector translate_cast(3);
  for (auto i : {0,1,2})
  {
    // Process each lambda value
    // Will run into div by zero here if determinant is equal to zero
    G4double det_denom = ((1-cur_lambda*a)*((1-cur_lambda*e)*(1-cur_lambda*i)-pow(cur_lambda,2)*pow(f,2))
                     -cur_lambda*b*(cur_lambda*b*(1-cur_lambda*i)+pow(cur_lambda,2)*c*f)-cur_lambda*c*(pow(cur_lambda,2)*b*f+cur_lambda*c*(1-cur_lambda*e)));
    if (det_denom == 0)
    {
      continue;
    }
  }
  // this is the vector that the ORIGIN moves by, if a minus sign is missed then that is because the translation is of the object and not its occupied space.

  CLHEP::HepMatrix Q_prime = rotate_cast.T() * this->Q * rotate_cast;
  CLHEP::HepVector P_prime = 2 * (rotate_cast.T() * this->Q * translate_cast) + (rotate_cast.T() * (this->P));
  G4double R_prime = dot(this->P, translate_cast) + dot(this->Q.T() * translate_cast, translate_cast) + this->R; // was missing this->R
#endif
  auto transformedQuadric = new G4HalfQuartic(*this);
  transformedQuadric->Transform(t);

  return transformedQuadric;
}
