#ifndef targetScattering_h
#define targetScattering_h

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "TLorentzVector.h"
#include "TVector3.h"
#include "TMath.h"
#include "TRandom.h"

//=======================================================
// A particle crossing (part of) the target: energy loss, energy straggling, angular straggling.
//
// Tables, one per ion in the target material, in either format (detected from the file):
//  - solaris format, written by `Solaris stopping` (cleopatra/stopping.py, pycatima/CATIMA):
//    '#' header lines, then rows
//      E[MeV]  dE/dx[MeV/(mg/cm2)]  range[mg/cm2]  ang_power[rad^2/(mg/cm2)]  E_strag[MeV^2/(mg/cm2)]
//  - SRIM output ("Stopping/Range Tables", SR Module). It has no angular scattering power or energy
//    straggling, so a particle with a SRIM table gets ENERGY LOSS ONLY (said when it is loaded). Its
//    "projected range" is not the path-length range energy loss needs, so the range is rebuilt by
//    integrating dE/dx. Stopping units: MeV/mm, keV/micron, eV/Angstrom, MeV/(mg/cm2), keV/(mg/cm2),
//    keV/(ug/cm2); the SRIM target density converts linear units to mass units.
//
//   TargetScattering ts;
//   ts.LoadTable("stopping/p_in_12C_d2.txt");     // false (and a message) if missing or unreadable
//   ts.SetTarget(density_gcm3, depth_cm);          // the thickness to cross, along the target normal (z)
//   TLorentzVector P2 = ts.Scattering(P);          // after the target
//
// The path is depth / |cos(theta)|. Energy loss comes from the range table: E_out = E(R(E_in) - path),
// exact for a CSDA particle. Along the path (20 steps) the angular variance and the energy-straggling
// variance are summed with the local energy; then E_out gets a Gaussian of that energy spread, and the
// direction is turned by two independent projected angles with that angular spread (small-angle
// multiple scattering, as CATIMA's sigma_a). The charge (UniqueID, used by HELIOS) is kept.
//=======================================================
class TargetScattering{

public:
  TargetScattering(){}

  bool LoadTable(const std::string & file);
  bool IsLoaded() const { return !lnE.empty(); }
  bool HasStraggling() const { return hasStraggling; }   /// false for SRIM tables
  const std::string & GetTableName() const { return tableName; }

  void SetTarget(double density_gcm3, double depth_cm){ density = density_gcm3; depth = depth_cm; }
  void SetStraggling(bool energy, bool angle){ useEnergyStraggling = energy; useAngularStraggling = angle; }

  TLorentzVector Scattering(TLorentzVector P);

  double GetKE0()   const { return KE0; }
  double GetKE()    const { return KE; }
  double GetKELoss()const { return KE0 - KE; }
  double GetDepth() const { return depth; }
  double GetPathLength() const { return length; }      /// cm
  double GetAngleSigma() const { return sigmaAngle; }  /// projected angular spread of the last call, rad
  double GetDeflection() const { return deflection; }  /// angle actually turned in the last call, rad

  double Range(double E) const;            /// mg/cm2
  double EnergyFromRange(double R) const;  /// MeV
  double AngPower(double E) const { return Interp(lnE, angPow, std::log(E)); }
  double EStrag(double E) const   { return Interp(lnE, eStrag, std::log(E)); }

private:
  std::string tableName;
  std::vector<double> lnE, lnR, angPow, eStrag;
  bool hasStraggling = true;

  bool LoadSRIM(std::ifstream & in, const std::string & file);

  double density = 1.0;   /// g/cm3
  double depth = 0;       /// cm along z
  double length = 0;      /// cm along the path
  double KE0 = 0, KE = 0;
  double sigmaAngle = 0, deflection = 0;
  bool useEnergyStraggling = true;
  bool useAngularStraggling = true;

  /// linear interpolation of y(x) with x increasing (clamped at the ends)
  static double Interp(const std::vector<double> & x, const std::vector<double> & y, double v){
    if( v <= x.front() ) return y.front();
    if( v >= x.back() ) return y.back();
    size_t hi = std::upper_bound(x.begin(), x.end(), v) - x.begin();
    size_t lo = hi - 1;
    double f = (v - x[lo]) / (x[hi] - x[lo]);
    return y[lo] + f * (y[hi] - y[lo]);
  }
};

inline bool TargetScattering::LoadTable(const std::string & file){
  tableName = file;
  lnE.clear(); lnR.clear(); angPow.clear(); eStrag.clear();
  hasStraggling = true;
  std::ifstream in(file);
  if( !in.good() ){
    printf("\e[31m !!!!!! stopping table %s not found (pycatima tables: make them with `Solaris stopping`)\e[0m\n", file.c_str());
    return false;
  }
  { /// SRIM output?
    std::string head, l;
    for( int i = 0; i < 40 && std::getline(in, l); i++ ) head += l + "\n";
    in.clear(); in.seekg(0);
    if( head.find("SRIM version") != std::string::npos || head.find("Stopping Units") != std::string::npos ) return LoadSRIM(in, file);
  }
  std::string line;
  while( std::getline(in, line) ){
    if( line.empty() || line[0] == '#' ) continue;
    std::istringstream ss(line);
    double e, s, r, a, v;
    if( !(ss >> e >> s >> r >> a >> v) || !(e > 0) || !(r > 0) ){
      printf("\e[31m !!!!!! %s: cannot read the line \"%s\"\e[0m\n", file.c_str(), line.c_str());
      lnE.clear();
      return false;
    }
    if( !lnR.empty() && !(std::log(r) > lnR.back()) ){
      printf("\e[31m !!!!!! %s: range is not increasing at %g MeV\e[0m\n", file.c_str(), e);
      lnE.clear();
      return false;
    }
    lnE.push_back(std::log(e)); lnR.push_back(std::log(r)); angPow.push_back(a); eStrag.push_back(v);
  }
  if( lnE.size() < 2 ){
    printf("\e[31m !!!!!! %s: no data rows\e[0m\n", file.c_str());
    lnE.clear();
    return false;
  }
  return true;
}

/// SRIM "Stopping/Range Tables" output: energy loss only (see the class comment)
inline bool TargetScattering::LoadSRIM(std::ifstream & in, const std::string & file){
  double density = 0;          /// g/cm3, from "Target Density = 9.1800E-01 g/cm3"
  double toMassUnit = 0;       /// factor: stopping in the file's unit -> MeV/(mg/cm2)
  std::vector<double> E, S;
  std::string line;
  while( std::getline(in, line) ){
    size_t k = line.find("Target Density");
    if( k != std::string::npos && density == 0 ){
      size_t eq = line.find('=', k);
      if( eq != std::string::npos ) density = atof(line.c_str() + eq + 1);
      continue;
    }
    k = line.find("Stopping Units");
    if( k != std::string::npos && toMassUnit == 0 && line.find('=', k) != std::string::npos ){
      std::string u = line.substr(line.find('=', k) + 1);
      /// linear units need the density (g/cm3): MeV/cm / (1000 * density) = MeV/(mg/cm2)
      if(      u.find("MeV / (mg/cm2)") != std::string::npos ) toMassUnit = 1.0;
      else if( u.find("keV / (mg/cm2)") != std::string::npos ) toMassUnit = 1e-3;
      else if( u.find("keV / (ug/cm2)") != std::string::npos ) toMassUnit = 1.0;
      else if( u.find("MeV / mm")       != std::string::npos ) toMassUnit = -10.0;    /// MeV/cm per unit, sign = linear
      else if( u.find("keV / micron")   != std::string::npos ) toMassUnit = -10.0;
      else if( u.find("eV / Angstrom")  != std::string::npos ) toMassUnit = -100.0;
      else{
        printf("\e[31m !!!!!! %s: stopping units \"%s\" not supported; use MeV/mm, keV/micron, eV/Angstrom, MeV/(mg/cm2), keV/(mg/cm2) or keV/(ug/cm2)\e[0m\n", file.c_str(), u.c_str());
        return false;
      }
      continue;
    }
    std::istringstream ss(line);
    double e, se, sn; std::string unit;
    if( !(ss >> e >> unit >> se >> sn) ) continue;
    double scale = unit == "keV" ? 1e-3 : unit == "MeV" ? 1.0 : unit == "GeV" ? 1e3 : 0;
    if( scale == 0 ) continue;
    E.push_back(e * scale);
    S.push_back(se + sn);
  }
  if( toMassUnit == 0 ){ printf("\e[31m !!!!!! %s: no \"Stopping Units\" line (not SRIM output?)\e[0m\n", file.c_str()); return false; }
  if( toMassUnit < 0 ){
    if( !(density > 0) ){ printf("\e[31m !!!!!! %s: no \"Target Density\" to convert linear stopping units\e[0m\n", file.c_str()); return false; }
    toMassUnit = -toMassUnit / (1000. * density);
  }
  if( E.size() < 2 ){ printf("\e[31m !!!!!! %s: no data rows\e[0m\n", file.c_str()); return false; }

  /// path-length range from dE/dx: R(E0) = E0/S(E0), then the trapezoid rule in E
  double R = E[0] / (S[0] * toMassUnit);
  for( size_t i = 0; i < E.size(); i++ ){
    double Si = S[i] * toMassUnit;
    if( !(Si > 0) || (i > 0 && !(E[i] > E[i-1])) ){ printf("\e[31m !!!!!! %s: bad row at %g MeV\e[0m\n", file.c_str(), E[i]); lnE.clear(); return false; }
    if( i > 0 ) R += (E[i] - E[i-1]) * 0.5 * (1.0 / (S[i-1] * toMassUnit) + 1.0 / Si);
    lnE.push_back(std::log(E[i])); lnR.push_back(std::log(R)); angPow.push_back(0); eStrag.push_back(0);
  }
  hasStraggling = false;
  printf("  %s: SRIM table (density %g g/cm3): energy loss only, no energy/angular straggling for this particle\n", file.c_str(), density);
  return true;
}

/// range in mg/cm2; below the first table energy, R grows linearly with E (ions there stop in nm)
inline double TargetScattering::Range(double E) const {
  if( E <= 0 ) return 0;
  double lnEv = std::log(E);
  if( lnEv < lnE.front() ) return std::exp(lnR.front()) * E / std::exp(lnE.front());
  return std::exp(Interp(lnE, lnR, lnEv));
}

inline double TargetScattering::EnergyFromRange(double R) const {
  if( R <= 0 ) return 0;
  double lnRv = std::log(R);
  if( lnRv < lnR.front() ) return std::exp(lnE.front()) * R / std::exp(lnR.front());
  return std::exp(Interp(lnR, lnE, lnRv));
}

inline TLorentzVector TargetScattering::Scattering(TLorentzVector P){
  const double mass = P.M();
  const UInt_t charge = P.GetUniqueID();
  KE0 = P.E() - mass;
  KE = KE0;
  sigmaAngle = 0;
  deflection = 0;
  length = std::fabs(depth / std::cos(P.Theta()));

  if( !IsLoaded() || depth <= 0 || KE0 <= 0 ) return P;

  const double path = length * density * 1000.;     /// mg/cm2
  const double R0 = Range(KE0);

  /// angular and energy variances accumulated with the local energy along the path
  double varAngle = 0, varE = 0;
  const double travel = std::min(path, R0);
  const int nStep = 20;
  const double dx = travel / nStep;
  for( int i = 0; i < nStep; i++ ){
    double Emid = EnergyFromRange(R0 - (i + 0.5) * dx);
    if( Emid <= 0 ) break;
    varAngle += AngPower(Emid) * dx;
    varE     += EStrag(Emid) * dx;
  }

  KE = (path >= R0) ? 0.0 : EnergyFromRange(R0 - path);
  if( KE > 0 && useEnergyStraggling && hasStraggling ){
    KE += gRandom->Gaus(0, std::sqrt(varE));
    if( KE < 0 ) KE = 0;
  }

  TLorentzVector Pnew;
  if( KE <= 0 ){
    KE = 0;
    Pnew.SetXYZM(0, 0, 0, mass);       /// stopped in the target
    Pnew.SetUniqueID(charge);
    return Pnew;
  }

  TVector3 dir = P.Vect().Unit();
  if( useAngularStraggling && hasStraggling ){
    sigmaAngle = std::sqrt(varAngle);
    double tx = gRandom->Gaus(0, sigmaAngle);   /// two projected angles
    double ty = gRandom->Gaus(0, sigmaAngle);
    deflection = std::sqrt(tx * tx + ty * ty);
    TVector3 local(std::sin(deflection) * std::cos(std::atan2(ty, tx)),
                   std::sin(deflection) * std::sin(std::atan2(ty, tx)),
                   std::cos(deflection));
    local.RotateUz(dir);
    dir = local;
  }
  const double pNew = std::sqrt((mass + KE) * (mass + KE) - mass * mass);
  Pnew.SetVectM(dir * pNew, mass);
  Pnew.SetUniqueID(charge);
  return Pnew;
}

#endif
