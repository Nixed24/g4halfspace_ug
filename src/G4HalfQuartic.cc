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
    G4double S_term = dot((_p_squared.T() * this->Q).T(), _p_squared);
    G4double O_term = 2 * dot((_p.T() * this->O).T(), _p_squared);
    G4double Q_term = dot((_p.T() * this->Q).T(), _p);
    G4double U_term = 3 * dot(this->U, _p_squared);
    G4double P_term = 2 * dot(this->P, _p);
    return S_term + O_term + Q_term + U_term + P_term + this->R;
}
