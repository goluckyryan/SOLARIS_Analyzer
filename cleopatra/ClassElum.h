#ifndef ClassElum_H
#define ClassElum_H

/// The luminosity detector (elum), greatPlan.md S8: one per experiment, downstream of the target.
///   disk : a Si disk with a solid disk blocker in front (target side)
///   S1   : the Micron S1 annulus (rings x sectors) with an annular blocker in front
///   stub : a PSD near the magnet wall, facing the axis, long side along z (like one array detector)
/// CalHit follows the light particle's helix (ClassHelix.h) from the vertex. Elastic scattering in the
/// Rutherford range is what it measures (Rutherford helpers below). cleopatra/elum.py is the Python mirror
/// (the Elastic tab), checked against this class by tests/elum.

#include <cmath>
#include <limits>
#include <string>

#include "ClassDetGeo.h"
#include "ClassHelix.h"
#include "ClassTargetScattering.h"

class Elum{
public:
  /// CalHit codes
  enum Code { Hit = 1, Upstream = -1, Stopped = -2, Blocked = -3, Missed = -4, TooManyLoops = -5 };
  static const char * CodeMsg(int code){
    switch( code ){
      case Hit:      return "hit the elum";
      case Upstream: return "goes upstream (never reaches the elum)";
      case Stopped:  return "stopped before the elum (array, recoil detector or bore)";
      case Blocked:  return "stopped by the elum blocker";
      case Missed:   return "passes the elum without hitting it";
      case TooManyLoops: return "reaches the elum after more than maxLoops turns (slow, near the axis)";
    }
    return "?";
  }

  static constexpr double SiDensity = 2.329;   /// g/cm3

  Elum(){}
  /// bore: config "bore_mm", compared with the orbit's distance from the axis as HELIOS does
  void SetGeometry(const ElumGeo & g, double bore){ geo = g; this->bore = bore; }
  const ElumGeo & GetGeometry() const { return geo; }
  bool IsEnabled() const { return geo.enable; }

  /// Light particle with lab direction (theta, phi) [rad] and orbit radius rho [mm] from the vertex
  /// (x0, y0); sign = sign of B. zStop: z where something else stopped it first (NaN: nothing).
  int CalHit(double theta, double phi, double rho, int sign, double x0 = 0, double y0 = 0,
             double zStop = std::numeric_limits<double>::quiet_NaN());

  double GetX() const { return x; }
  double GetY() const { return y; }
  double GetRho() const { return r; }          /// distance from the axis at the hit (stub: from the axis too)
  double GetZ() const { return z; }
  int GetRing() const { return ring; }         /// S1: 0 = innermost
  int GetSector() const { return sector; }     /// S1: 0 starts at phi = 0, counter-clockwise
  double GetTurns() const { return turns; }    /// turns of the helix from the vertex to the elum plane / hit
  double GetCosIncidence() const { return cosInc; }

  /// Energy deposited by a particle of kinetic energy E [MeV] crossing the Si at the last hit's incidence;
  /// tab = its stopping table in Si. punchThrough tells whether it left the detector.
  double Deposit(const TargetScattering & tab, double E, bool * punchThrough = nullptr) const;
  double ThicknessMgCm2() const { return geo.thickness * 1e-4 * SiDensity * 1000; }

  //----------------------------------------------------------- Rutherford (CM)
  /// (dsigma/dOmega) * sin^4(theta/2) [mb/sr] for charges Z1, Z2 at CM kinetic energy Ecm [MeV]
  static double RutherfordA(double Z1, double Z2, double Ecm){
    const double e2 = 1.439964547;                 /// MeV fm
    double a = Z1 * Z2 * e2 / (4 * Ecm);           /// fm
    return a * a * 10;                             /// fm2 -> mb
  }
  static double Rutherford(double A, double thetaCM){ double s = std::sin(thetaCM / 2); return A / (s * s * s * s); }
  /// integral over thetaCM in [t1, t2] (rad) of Rutherford dOmega, mb
  static double RutherfordSigma(double A, double t1, double t2){
    double u1 = std::sin(t1 / 2), u2 = std::sin(t2 / 2);
    return A * 4 * M_PI * (1 / (u1 * u1) - 1 / (u2 * u2));
  }
  /// thetaCM (rad) in [t1, t2] distributed as Rutherford, from a uniform random number in [0, 1)
  static double RutherfordSample(double t1, double t2, double rnd){
    double a = 1 / std::pow(std::sin(t1 / 2), 2), b = 1 / std::pow(std::sin(t2 / 2), 2);
    double u = 1 / (a - rnd * (a - b));            /// sin^2(theta/2)
    return 2 * std::asin(std::sqrt(u));
  }

private:
  ElumGeo geo;
  double bore = 1e9;
  double x = 0, y = 0, r = 0, z = 0, cosInc = 1, turns = 0;
  int ring = -1, sector = -1;

  void Clear(){
    x = y = r = z = turns = std::numeric_limits<double>::quiet_NaN();
    cosInc = 1; ring = sector = -1;
  }
  /// first z > 0 where the orbit reaches the bore (on-axis orbit: R = 2 rho |sin(k z / 2)|); NaN if never
  double WallZ(double theta, double rho) const {
    if( 2 * rho < bore ) return std::numeric_limits<double>::quiet_NaN();
    double k = std::tan(theta) / rho;
    return 2 / k * std::asin(bore / (2 * rho));
  }
};

inline int Elum::CalHit(double theta, double phi, double rho, int sign, double x0, double y0, double zStop){
  Clear();
  if( !(theta < M_PI / 2) || !(rho > 0) ) return Upstream;     /// theta >= 90 deg: never reaches z > 0
  double zEnd = zStop;
  double zw = WallZ(theta, rho);
  if( !std::isnan(zw) && (std::isnan(zEnd) || zw < zEnd) ) zEnd = zw;
  auto X = [&](double zz){ return helix::X(zz, theta, phi, rho, sign, x0); };
  auto Y = [&](double zz){ return helix::Y(zz, theta, phi, rho, sign, y0); };

  if( geo.type != ElumGeo::Stub ){
    const double zb = geo.BlockerPos(), zd = geo.pos;
    if( !std::isnan(zEnd) && zEnd < zb ) return Stopped;
    double xb = X(zb), yb = Y(zb), rb = std::sqrt(xb * xb + yb * yb);
    if( geo.blockerInnerR <= rb && rb <= geo.blockerOuterR ) return Blocked;
    if( !std::isnan(zEnd) && zEnd < zd ) return Stopped;
    x = X(zd); y = Y(zd); r = std::sqrt(x * x + y * y); z = zd;
    cosInc = std::cos(theta);
    turns = std::tan(theta) * zd / rho / (2 * M_PI);
    bool in = geo.type == ElumGeo::Disk ? r <= geo.radius : (geo.innerR <= r && r <= geo.outerR);
    if( !in ) return Missed;                                  /// x, y, r: where it crossed the detector plane
    if( geo.type == ElumGeo::S1 ){
      ring = std::min(geo.rings - 1, (int) std::floor((r - geo.innerR) / (geo.outerR - geo.innerR) * geo.rings));
      double ph = std::atan2(y, x);
      if( ph < 0 ) ph += 2 * M_PI;
      sector = std::min(geo.sectors - 1, (int) std::floor(ph / (2 * M_PI) * geo.sectors));
    }
    if( turns > geo.maxLoops ) return TooManyLoops;
    return Hit;
  }

  //---- stub: the plane s = x cos(phi0) + y sin(phi0) = perpDist, reached from inside (facing the axis)
  const double c0 = std::cos(geo.phi * M_PI / 180), s0 = std::sin(geo.phi * M_PI / 180);
  const double d = geo.perpDist;
  if( 2 * rho + std::hypot(x0, y0) < d ) return Missed;
  const double zLast = geo.pos + geo.length;
  double zMax = zLast;
  bool cut = false;
  if( !std::isnan(zEnd) && zEnd < zMax ){ zMax = zEnd; cut = true; }
  auto S = [&](double zz){ return X(zz) * c0 + Y(zz) * s0 - d; };
  const double k = std::tan(theta) / rho;
  const double dz = std::min(2.0, 0.05 / k);
  double za = 0, fa = S(0);
  while( za < zMax ){
    double zb = std::min(za + dz, zMax), fb = S(zb);
    if( fa < 0 && fb >= 0 ){                                  /// crosses the plane outward
      double lo = za, hi = zb;
      for( int it = 0; it < 50; it++ ){ double m = (lo + hi) / 2; if( S(m) < 0 ) lo = m; else hi = m; }
      double zc = (lo + hi) / 2;
      double xc = X(zc), yc = Y(zc), u = -xc * s0 + yc * c0;
      if( zc >= geo.pos && std::fabs(u) <= geo.width / 2 ){
        x = xc; y = yc; z = zc; r = std::sqrt(x * x + y * y);
        double vx = helix::DXDZ(zc, theta, phi, rho, sign), vy = helix::DYDZ(zc, theta, phi, rho, sign);
        cosInc = std::fabs(vx * c0 + vy * s0) / std::sqrt(vx * vx + vy * vy + 1);
        turns = std::tan(theta) * zc / rho / (2 * M_PI);
        return turns > geo.maxLoops ? TooManyLoops : Hit;
      }
    }
    za = zb; fa = fb;
  }
  return cut ? Stopped : Missed;
}

inline double Elum::Deposit(const TargetScattering & tab, double E, bool * punchThrough) const {
  if( punchThrough ) *punchThrough = false;
  if( !(E > 0) || !(cosInc > 0) ) return 0;
  double path = ThicknessMgCm2() / cosInc;
  double R = tab.Range(E);
  if( R <= path ) return E;                       /// stops in the Si
  if( punchThrough ) *punchThrough = true;
  return E - tab.EnergyFromRange(R - path);
}

#endif
