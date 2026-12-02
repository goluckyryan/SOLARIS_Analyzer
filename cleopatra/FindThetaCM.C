/***********************************************************************
 * 
 *  This is FindThetaCM.C, To calculate the thetaCM convrage for each detector
 *  
 *  Input: config.jsonc
 * 
 *-------------------------------------------------------
 *  created by Ryan (Tsz Leung) Tang, Nov-18, 2018
 *  email: goluckyryan@gmail.com
 * ********************************************************************/

#include <fstream>
#include <stdlib.h>     /* atof */
#include <cmath>
#include <vector>
#include "FindThetaCM.h"

int main(int argc, char *argv[]){
   
  printf("=================================================================\n");
  printf("===     Find ThetaCM convrage for each detector at Ex        ====\n");
  printf("=================================================================\n");

  if(argc < 2 || argc > 7) { 
    printf("Usage: ./FindThetaCM Ex [nDiv] [X-Ratio] [config.jsonc] [reactionID] [arrayName]\n");
    printf("   reactionID : index in \"reactions\" (default 0)\n");
    printf("   arrayName  : default = the first enabled array on the reaction's side\n");
    exit(0);
  }  
  
  double Ex = 0;
  double xRatio = 0.95;
  int nDiv = 1;
  std::string configFile = "config.jsonc";
  int reactionID = 0;
  std::string arrayName = "";

  if ( argc >= 2 ) Ex = atof(argv[1]);
  if ( argc >= 3 ) nDiv = atoi(argv[2]);
  if ( argc >= 4 ) xRatio = atof(argv[3]);
  if ( argc >= 5 ) configFile = argv[4];
  if ( argc >= 6 ) reactionID = atoi(argv[5]);
  if ( argc >= 7 ) arrayName = argv[6];

  if( nDiv < 1 ) {
    printf(" nDiv must be >= 1 \n");
    return -1;
  }
  
  FindThetaCM(Ex, nDiv, xRatio, configFile, reactionID, arrayName);
  
  return 0;
}
