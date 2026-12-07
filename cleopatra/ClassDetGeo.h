#ifndef ClassDetGeo_H
#define ClassDetGeo_H

#include <stdio.h> /// for FILE
#include <cstdlib>
#include <string>
#include <vector>
#include <unistd.h>

#include "TMath.h"
#include "TString.h"
#include "TMacro.h"

#include "AnalysisLib.h"

struct Array{

  std::string name = "";  /// config.jsonc: the array's name, e.g. "upstream"
  int firstDetID = -1;    /// config.jsonc: Mapping.h detIDs firstDetID .. firstDetID + numDet - 1
  bool enable;

  double detPerpDist;    /// distance from axis
  double detWidth;       /// width   
  double detLength;      /// length
  double blocker;
  double firstPos;       /// meter
  double eSigma;         /// intrinsic energy resolution MeV
  double zSigma;         /// intrinsic position resolution mm  
  bool  detFaceOut;      ///detector_facing_Out_or_In
  std::vector<double> pos;  /// realtive position in meter
  int colDet, rowDet;      /// colDet = number of different pos, rowDet, number of same pos
  std::vector<double> detPos; ///absolute position of detector
  int numDet;  /// colDet * rowDet

  double zMin, zMax;
  
  void DeduceAbsolutePos(){
    
    colDet = pos.size();
    numDet = colDet * rowDet;
    detPos.clear();
    
    for(int id = 0; id < colDet; id++){
      if( firstPos > 0 ) detPos.push_back(firstPos + pos[id]);
      if( firstPos < 0 ) detPos.push_back(firstPos - pos[colDet - 1 - id]);
      // printf("%d | %f, %f \n", id, pos[id], detPos[id]);
    }

    zMin = TMath::Min(detPos.front(), detPos.back()) - (firstPos < 0 ? detLength : 0);
    zMax = TMath::Max(detPos.front(), detPos.back()) + (firstPos > 0 ? detLength : 0);
  }

  void Print() const{

    printf("------------------------------- Array\n");
    
    for(int i = 0; i < colDet ; i++){
      if( firstPos > 0 ){
        printf("%d, %8.2f mm - %8.2f mm \n", i, detPos[i], detPos[i] + detLength);
      }else{
        printf("%d, %8.2f mm - %8.2f mm \n", i, detPos[i] - detLength , detPos[i]);
      }
    }

    printf("   Blocker Position: %8.2f mm \n", firstPos > 0 ? firstPos - blocker : firstPos + blocker );
    printf("     First Position: %8.2f mm \n", firstPos);
    printf("     number of det : %d = %d x %d (side x col) \n", numDet, rowDet, colDet);
    printf("   detector facing : %s\n", detFaceOut ? "Out" : "In");
    printf("      energy resol.: %f MeV\n", eSigma);
    printf("       pos-Z resol.: %f mm \n", zSigma);
  }

};

struct Auxillary{

  //========== recoil
  double detPos; //
  double outerRadius;
  double innerRadius;

  bool isCoincident;

  double detPos1 = 0; // virtual recoil
  double detPos2 = 0; // virtual recoil

  void Print() const {
    printf("------------------------------- Auxillary\n");
    printf("     Recoil detector pos: %8.2f mm, radius: %6.2f - %6.2f mm \n", detPos, innerRadius, outerRadius);

    if( detPos1 != 0 || detPos2 != 0){
      printf("=================================== Virtual Detectors\n");
      if( detPos1  != 0 ) printf(" Recoil 1 pos.: %f mm \n", detPos1);
      if( detPos2  != 0 ) printf(" Recoil 2 pos.: %f mm \n", detPos2);
      printf("=====================================================\n");
    }
  }

};

/// config.jsonc "detectors.elum": the luminosity detector (one per experiment, downstream), greatPlan.md S8.
/// Not simulated by SimTransfer: SolSim's Elastic tab (cleopatra/elum.py) uses it. Validated here so the
/// C++ and Python read the same config. Geometry per type; the defaults are the real detectors (Ryan, 2026-12-07):
///   disk : Si disk 400 mm2 (R 11.28 mm), 500 um; blocker = solid disk R 15 mm in front (target side)
///   S1   : Micron S1, 24 - 48 mm, 16 rings x 16 sectors, 530 um; blocker = annulus 15 - 60 mm in front
///   stub : 50 x 10 mm PSD near the magnet wall, facing in, long axis along z, 80 um; 100 mm from the axis, z 10 - 60 mm
struct ElumGeo{
  enum Type { Disk = 0, S1 = 1, Stub = 2 };

  bool enable = false;
  int type = Disk;
  std::string typeName = "disk";
  double pos = 0;               /// mm; disk / S1: detector plane; stub: start of the detector along z
  double thickness = 0;         /// um of Si

  double radius = 0;            /// disk: active radius, mm
  double innerR = 0, outerR = 0;/// S1: active radii, mm
  int rings = 16, sectors = 16; /// S1 segmentation
  double blockerGap = 0;        /// disk / S1: blocker at pos - blockerGap
  double blockerInnerR = 0;     /// disk: 0 (solid); S1: the hole
  double blockerOuterR = 0;
  double perpDist = 0, phi = 0; /// stub: distance from the axis (mm) and azimuth (deg)
  double length = 0, width = 0; /// stub: along z and across, mm

  int maxLoops = 3;             /// a hit after more turns than this is not counted (as the arrays, HELIOS -13)

  double BlockerPos() const { return pos - blockerGap; }

  void Print() const {
    if( !enable ){ printf("     elum : off\n"); return; }
    if( type == Disk ) printf("     elum : disk R %.2f mm, %.0f um, z = %.1f mm; blocker R %.1f mm at z = %.1f mm\n", radius, thickness, pos, blockerOuterR, BlockerPos());
    if( type == S1   ) printf("     elum : S1 %.1f - %.1f mm (%d rings x %d sectors), %.0f um, z = %.1f mm; blocker %.1f - %.1f mm at z = %.1f mm\n",
                              innerR, outerR, rings, sectors, thickness, pos, blockerInnerR, blockerOuterR, BlockerPos());
    if( type == Stub ) printf("     elum : stub %.0f x %.0f mm, %.0f um, z = %.1f - %.1f mm, %.1f mm from the axis at phi %.1f deg\n",
                              length, width, thickness, pos, pos + length, perpDist, phi);
    printf("            hits within %d turn(s)\n", maxLoops);
  }
};

class DetGeo {

public:
  DetGeo(){};
  ~DetGeo(){};

  double Bfield;      /// T
  int BfieldSign ;    /// sign of B-field
  double bore;        /// bore , mm

  unsigned short numGeo;
  double zMin, zMax;   /// total range span of all arrays


  //=================== array
  std::vector<Array> array;
  std::vector<Auxillary> aux;
  ElumGeo elum;

  void Print( int printArray = 0) ; // 0 = no print, -1 = print all, 1 = print only enabled
  void Finalize();                   // derived quantities after array[] / aux[] are filled

  /// config.jsonc: the array whose detID range [firstDetID, firstDetID + numDet) holds detID, or -1
  short GetArrayIDByDetID(int detID) const {
    for( size_t i = 0; i < array.size(); i++ ){
      if( array[i].firstDetID >= 0 && array[i].firstDetID <= detID && detID < array[i].firstDetID + array[i].numDet ) return i;
    }
    return -1;
  }

  short GetArrayID(int id){
    int detCount = 0;
    for( int i = 0; i < numGeo; i ++ ){
      detCount += array[i].numDet;
      if( id < detCount ) return i;
    }
    return -1;
  }

private:

};

/// absolute detector positions, the z-range of the enabled arrays, and numGeo
inline void DetGeo::Finalize(){
  zMin =  99999;
  zMax = -99999;
  numGeo = 0;

  for( size_t i = 0; i < array.size(); i ++ ){
    array[i].DeduceAbsolutePos();
    if (array[i].enable ) {
      numGeo ++;
      double zmax = TMath::Max(array[i].zMin, array[i].zMax);
      double zmin = TMath::Min(array[i].zMin, array[i].zMax);
      if( zmax > zMax ) zMax = zmax;
      if( zmin < zMin ) zMin = zmin;
    }
  }
}

inline void DetGeo::Print(int printArray){

  printf("#####################################################\n");
  printf("           B-field : %8.2f T, %s\n", Bfield, Bfield > 0 ? "out of plan" : "into plan");
  printf("              Bore : %8.2f mm\n", bore);
  printf("  No. of det. Set. : %zu \n", array.size());
  
  printf("             z-Min : %8.2f mm\n", zMin);
  printf("             z-Max : %8.2f mm\n", zMax);
  if( printArray != 0 ) {
    for( size_t i = 0; i < array.size() ; i++){
      if( printArray > 0 && !array[i].enable ) continue;
      printf("================================= %zu-th Detector Info (%s)\n", i, array[i].enable ? "enabled" : "disabled");
      array[i].Print();
      aux[i].Print();
    }
  }
  printf("#####################################################\n");

}

#endif