#ifndef ClassReactionConfig_H
#define ClassReactionConfig_H

#include <stdio.h> /// for FILE
#include <cstdlib>
#include <string>
#include <vector>
#include <unistd.h>

#include "TMath.h"
#include "TString.h"
#include "TMacro.h"

#include "AnalysisLib.h"
#include "../cleopatra/ClassIsotope.h"

/// One entry of config.jsonc "beam.isotopes" (with its "Ex_MeV" and "fractions" entries). Every beam
/// property that may differ between beams lives here, so a per-beam energy later is a parse-only change.
struct BeamSpec {
  Isotope iso;
  std::string label = "";       /// name in channel names: "32Si", or "26Al[0.228]" for a repeated isotope
  unsigned short A = 0, Z = 0;
  double Ex = 0;                /// excitation energy, MeV
  double fraction = 1;          /// relative beam intensity
  std::string stoppingPowerFile = "";
};

/// One channel = (beam entry, config reaction): config.jsonc runs every reaction with every beam.
struct Recoil {

  std::string name = "";        /// e.g. "32Si(d,p)33Si", generated from the isotopes
  bool enabled = true;          /// config.jsonc: "enabled"
  std::string side = "both";    /// config.jsonc: "both" | "upstream" | "downstream"
  double weight = 1.0;          /// config.jsonc: relative yield in the simulation (the beam fraction not included)

  int reactionIndex = 0;        /// index in config.jsonc "reactions"
  int beamIndex = 0;            /// index in config.jsonc "beam.isotopes"
  Isotope beam;
  unsigned short beamA = 0, beamZ = 0;
  double beamEx = 0;            /// MeV
  double beamFraction = 1;
  std::string beamStoppingPowerFile = "";

  Isotope light;
  unsigned short lightA, lightZ; 
  unsigned short heavyA, heavyZ; 

  std::string lightStoppingPowerFile = "";  ///stopping_power_for_light_recoil
  std::string heavyStoppingPowerFile = "";  ///stopping_power_for_heavy_recoil

  bool isDecay = false;        ///isDacay
  unsigned short decayLightA = 0, decayLightZ = 0;   /// config.jsonc "decay.light": the light daughter
  unsigned short decayA = 0;     ///the heavy daughter = heavy - decay light
  unsigned short decayZ = 0;

  void Print() const {
    printf("   beam : A = %3d, Z = %2d, Ex = %.3f MeV, fraction %g\n", beamA, beamZ, beamEx, beamFraction);
    printf("  light : A = %3d, Z = %2d \n", lightA, lightZ);
    printf("  heavy : A = %3d, Z = %2d \n", heavyA, heavyZ);

    printf(" light stopping file : %s \n", lightStoppingPowerFile.c_str());
    printf(" heavy stopping file : %s \n", heavyStoppingPowerFile.c_str());
    printf("   is simulate decay : %s \n", isDecay ? "Yes" : "No");
    if( isDecay ){
      printf("         heavy decay : A = %d, Z = %d \n", decayA, decayZ);
    }
  }

};

struct EnergyLevel{

  float Ex, xsec, SF, sigma;

  EnergyLevel(float Ex, float xsec, float SF, float sigma) {
    this->Ex = Ex;
    this->xsec = xsec;
    this->SF = SF;
    this->sigma = sigma;
  }

  void Print(std::string str) const {
    printf("%11.3f  %8.1f  %5.1f  %5.3f%s", Ex, xsec, SF, sigma, str.c_str() );
  }

};


struct ExcitedEnergies {

  std::vector<EnergyLevel> ExList;

  void Clear(){
    ExList.clear();
  }

  void Add(float Ex, float xsec, float SF, float sigma){
    ExList.push_back( EnergyLevel(Ex, xsec, SF, sigma));
  }

  void Print() const {
    printf("Energy[MeV]  Rel.Xsec     SF  sigma\n");
    for( size_t i = 0; i < ExList.size(); i++){
      ExList[i].Print("\n");
    }
  }

};

class ReactionConfig {

public:
  ReactionConfig(){}
  ~ReactionConfig(){}

  std::vector<BeamSpec> beams;   ///config.jsonc "beam.isotopes": the beams; each channel (recoil) has its own

  /// The beam of ONE TransferReaction: TransferReaction sets them from its channel; config.jsonc
  /// leaves them 0 (use recoil[i].beam* or beams[]).
  unsigned short beamA = 0, beamZ = 0;
  float beamEx = 0;         ///excitation_energy_of_A[MeV]
  float beamEnergy;         ///MeV/u
  float beamEnergySigma;    ///beam-energy_sigma_in_MeV/u
  float beamTheta;          ///beam-angle_in_mrad
  float beamThetaSigma;     ///beam-emittance_in_mrad (spread in both x' and y')
  float beamPhi;            ///beam tilt in the y-z plane, mrad (beamTheta: tilt in the x-z plane)
  float beamX;              ///x_offset_of_Beam_in_mm
  float beamY;              ///y_offset_of_Beam_in_mm
  float beamXSigma = 0;     ///config.jsonc: beam spot width in x, mm
  float beamYSigma = 0;     ///config.jsonc: beam spot width in y, mm

  Isotope target;
  unsigned short targetA, targetZ;     
  bool isTargetScattering;  ///isTargetScattering
  double targetUgcm2 = 0;   ///config.jsonc target thickness_ugcm2: areal density, ug/cm2
  double targetMgcm2() const { return targetUgcm2 * 1e-3; }   /// the same in mg/cm2 (stopping tables)

  std::vector<Recoil> recoil;
  std::vector<ExcitedEnergies> exList;

  int numEvents;            ///number_of_Event_being_generated
  bool isRedo;         ///isReDo
  long long seed = -1;      ///config.jsonc: random seed (<0 ROOT default, 0 new each run, >0 fixed)

  void SetReactionSimple(int beamA, int beamZ,
                         int targetA, int targetZ,
                         int recoilA, int recoilZ, 
                         float beamEnergy_AMeV);


  void Print(int ID = -1, bool withEx = true) const;
  
private:

};

inline void ReactionConfig::SetReactionSimple(int beamA, int beamZ,
                                              int targetA, int targetZ,
                                              int recoilA, int recoilZ, 
                                              float beamEnergy_AMeV){

  this->beamA = beamA;
  this->beamZ = beamZ;
  this->targetA = targetA;
  this->targetZ = targetZ;

  this->recoil.push_back(Recoil());

  this->recoil.back().lightA = recoilA;
  this->recoil.back().lightZ = recoilZ;
  recoil.back().heavyA = this->beamA + this->targetA - recoil.back().lightA;
  recoil.back().heavyZ = this->beamZ + this->targetZ - recoil.back().lightZ;

  beamEnergy = beamEnergy_AMeV;
  beamEnergySigma = 0;
  beamTheta = 0;    
  beamThetaSigma = 0;   
  beamPhi = 0;
  beamX = 0;            
  beamY = 0;            

}

inline void ReactionConfig::Print(int ID, bool withEx) const{

  printf("#####################################################\n");

  printf("number of Simulation Events : %d \n", numEvents);
  printf("    is Redo until hit array : %s \n", isRedo ? "Yes" : "No");
  
  printf("================================= Beam\n");
  for( const auto & b : beams ) printf("   beam : %s, A = %3d, Z = %2d, Ex = %.3f MeV, fraction %g\n", b.label.c_str(), b.A, b.Z, b.Ex, b.fraction);
  if( beams.empty() ) printf("   beam : A = %3d, Z = %2d, Ex = %.2f MeV\n", beamA, beamZ, beamEx);
  printf(" beam Energy : %.2f +- %.2f MeV/u, dE/E = %5.2f %%\n", beamEnergy, beamEnergySigma, beamEnergySigma/beamEnergy);
  printf("       Angle : x-z %.2f, y-z %.2f, +- %.2f mrad\n", beamTheta, beamPhi, beamThetaSigma);
  printf("      offset : (x,y) = (%.2f, %.2f) mmm \n", beamX, beamY);

  printf("================================= Target\n");
  printf("            target : A = %3d, Z = %2d \n", targetA, targetZ);
  printf(" enable scattering : %s \n", isTargetScattering ? "Yes" : "No");
  if(isTargetScattering){
    printf("         thickness : %.4g ug/cm2\n", targetUgcm2);
  }
  
  printf("================================= Number of recoil reactions : %zu\n", recoil.size());
  for( int i = 0; i < (int)recoil.size(); i ++ ){
    if( ID == i || ID < 0  ){
      printf("------------------------------------------ Recoil-%d\n", i); 
      recoil[i].Print();
      if( withEx ) exList[i].Print();
    }
  }
  
  
  printf("#####################################################\n");
}

#endif