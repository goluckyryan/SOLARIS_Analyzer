#ifndef ClassHelix_H
#define ClassHelix_H

#include <cmath>

/// The helix of a charged particle in the field B along z, from the reaction vertex (x0, y0, 0).
/// theta, phi: the lab direction at the vertex (rad); rho: orbit radius (mm); sign: sign of B.
/// Clockwise rotation for sign = 1. Shared by HELIOS (arrays, recoil) and Elum (greatPlan.md S8),
/// so the orbit maths exists once. cleopatra/elum.py has the same formulas.
namespace helix {

inline double Phase(double z, double theta, double phi, double rho, int sign){
  return std::tan(theta) * z / rho - sign * phi;
}
inline double X(double z, double theta, double phi, double rho, int sign, double x0 = 0){
  return rho * ( std::sin(Phase(z, theta, phi, rho, sign)) + sign * std::sin(phi) ) + x0;
}
inline double Y(double z, double theta, double phi, double rho, int sign, double y0 = 0){
  return rho * sign * ( std::cos(Phase(z, theta, phi, rho, sign)) - std::cos(phi) ) + y0;
}
/// dX/dz and dY/dz
inline double DXDZ(double z, double theta, double phi, double rho, int sign){
  return std::tan(theta) * std::cos(Phase(z, theta, phi, rho, sign));
}
inline double DYDZ(double z, double theta, double phi, double rho, int sign){
  return -sign * std::tan(theta) * std::sin(Phase(z, theta, phi, rho, sign));
}

}

#endif
