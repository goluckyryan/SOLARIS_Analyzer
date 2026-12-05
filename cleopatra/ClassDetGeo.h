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

  //========== enum
  double elumPos1 = 0;
  double elumPos2 = 0;

  void Print() const {
    printf("------------------------------- Auxillary\n");
    printf("     Recoil detector pos: %8.2f mm, radius: %6.2f - %6.2f mm \n", detPos, innerRadius, outerRadius);

    if( elumPos1 != 0 || elumPos2 != 0 || detPos1 != 0 || detPos2 != 0){
      printf("=================================== Virtual Detectors\n");
      if( elumPos1 != 0 ) printf("   Elum 1 pos.: %f mm \n", elumPos1);
      if( elumPos2 != 0 ) printf("   Elum 2 pos.: %f mm \n", elumPos2);
      if( detPos1  != 0 ) printf(" Recoil 1 pos.: %f mm \n", detPos1);
      if( detPos2  != 0 ) printf(" Recoil 2 pos.: %f mm \n", detPos2);
      printf("=====================================================\n");
    }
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