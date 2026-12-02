#include "TROOT.h"
#include "TBenchmark.h"
#include "TLorentzVector.h"
#include "TMath.h"
#include "TFile.h"
#include "TF1.h"
#include "TTree.h"
#include "TRandom.h"
#include "TGraph.h"
#include "TMacro.h"
#include <stdlib.h>
#include <vector>
#include <algorithm>
#include <fstream>
#include <TObjArray.h>

#include "../cleopatra/ClassConfig.h"
#include "ClassTargetScattering.h"
#include "ClassDecay.h"
#include "ClassTransfer.h"
#include "ClassHelios.h"

void PrintEZPlotPara(TransferReaction tran, HELIOS helios){

  printf("==================================== E-Z plot slope\n");
  double  betaRect = tran.GetReactionBeta() ;
  double     gamma = tran.GetReactionGamma();
  double        mb = tran.GetMass_b();
  double       pCM = tran.GetMomentumbCM();
  double         q = TMath::Sqrt(mb*mb + pCM*pCM); ///energy of light recoil in center of mass
  double     slope = tran.GetEZSlope(helios.GetBField()); /// MeV/mm
  printf("                       e-z slope : %f MeV/mm\n", slope);   
  // double intercept = q/gamma - mb; // MeV
  // printf("    e-z intercept (ground state) : %f MeV\n", intercept); 
}

void Transfer(
         std::string   configFile = "config.jsonc",
         TString      ptolemyRoot = "DWBA.root",
         TString     saveFileName = "transfer.root",
         Long64_t            seed = -1){

  //*############################################# Load config.jsonc
  Config cfg;
  try{
    cfg = Config::LoadFile(configFile);
  }catch( const jsonc::Error & e ){
    printf("\e[31m !!!!!! %s\e[0m\n", e.what());
    printf("Abort\n");
    return;
  }
  cfg.Print();

  DetGeo & detGeoConfig = cfg.detGeo;
  ReactionConfig & reactionConfig = cfg.reaction;

  /// target energy loss / straggling is not implemented in this simulation yet (the code is
  /// commented out and the SRIM tables are not in the repo); refuse rather than ignore the switch
  if( reactionConfig.isTargetScattering ){
    printf("\e[31m !!!!!! target.scattering = true is not implemented in SimTransfer yet; set it to false. Abort.\e[0m\n");
    return;
  }
  const std::string & basicConfig = configFile;   /// for messages

  /// seed : the argument when given (>= 0), else "simulation.seed" from config.jsonc
  ///   0 = a different seed every run (TRandom3: clock/UUID), > 0 = that seed, reproducible
  if( seed < 0 ) seed = reactionConfig.seed;
  gRandom->SetSeed( (UInt_t) seed );
  printf("----- random seed : %u%s\n", gRandom->GetSeed(), seed == 0 ? " (new every run)" : "");

  //*############################################# Set Reaction

  /// Every enabled reaction is tracked against every enabled array on its "side"; the light
  /// particle is recorded on the first array its helix reaches (greatPlan.md §1.3). Reactions and
  /// arrays are not paired.
  const unsigned short numArray = detGeoConfig.array.size();
  std::vector<HELIOS> heliosArr(numArray);   /// one per array; only enabled ones are set up
  int firstArray = -1;
  for( unsigned short a = 0; a < numArray; a++ ){
    if( !detGeoConfig.array[a].enable ) continue;
    heliosArr[a].SetDetectorGeometry(detGeoConfig, a);
    if( firstArray < 0 ) firstArray = a;
  }

  std::vector<int> reactIdx;                 /// k -> index in config "reactions"
  for( size_t i = 0; i < reactionConfig.recoil.size(); i++ ){
    if( reactionConfig.recoil[i].enabled ) reactIdx.push_back(i);
  }
  const unsigned short numTransfer = reactIdx.size();

  TransferReaction * transfer = new TransferReaction[numTransfer];
  Decay * decay = new Decay[numTransfer];
  std::vector<std::vector<int>> allowedArrays(numTransfer);   /// enabled arrays on the reaction's side

  for( unsigned short k = 0 ; k < numTransfer; k++){
    const int i = reactIdx[k];
    transfer[k].SetReactionFromReactionConfigClass(reactionConfig, i);
    if(transfer[k].GetRecoil().isDecay) {
      decay[k].SetMotherDaugther(transfer[k].GetRecoil());
    }
    const std::string & side = reactionConfig.recoil[i].side;
    for( unsigned short a = 0; a < numArray; a++ ){
      const Array & arr = detGeoConfig.array[a];
      if( !arr.enable ) continue;
      if( side == "both" || (side == "upstream" && arr.firstPos < 0) || (side == "downstream" && arr.firstPos > 0) ) allowedArrays[k].push_back(a);
    }
    /// Config::Fill() guarantees at least one, but be explicit
    if( allowedArrays[k].empty() ){ printf("\e[31m !!!!!! %s has no enabled array on side %s. Abort.\e[0m\n", reactionConfig.recoil[i].name.c_str(), side.c_str()); return; }
  }

  /// The nominal reaction per reaction: config beam energy, on axis. The real analysis can only
  /// reconstruct with this, so ExCal uses it; the per-event (true) reaction gives ExCal_E.
  TransferReaction * nominal = new TransferReaction[numTransfer];
  for( unsigned short k = 0; k < numTransfer; k++ ) nominal[k].SetReactionFromReactionConfigClass(reactionConfig, reactIdx[k]);

  /// beam effects that change what reconstruction can know (greatPlan.md §1.5)
  const bool isBeamESpread = reactionConfig.beamEnergySigma != 0;
  const bool isBeamOffset  = reactionConfig.beamX != 0 || reactionConfig.beamY != 0 ||
                             reactionConfig.beamXSigma != 0 || reactionConfig.beamYSigma != 0;

  int count = 0;

  printf("----- loading setting from %s. \n", configFile.c_str());
 
  printf("\e[32m#################################### Reaction & HELIOS configuration\e[0m\n");   

  //*############################################# Load DWBAroot for thetaCM distribution
  TFile * distFile = new TFile(ptolemyRoot, "read");
  TObjArray * distList = nullptr;
  TMacro * dwbaExList = nullptr;
  TMacro * dwbaReactList = nullptr;

  TMacro dwbaExList_Used;
  TMacro dwbaReactList_Used;

  bool *useDWBA = new bool[numTransfer];
  for( int i = 0; i < numTransfer; i++ ) useDWBA[i] = false;

  /// dwbaFuncIndex[reaction][ExID] = index of that level's thetaCM TF1 in the DWBA file's
  /// thetaCM_TF1 list. The list holds every DWBA calculation of every reaction in file order, so
  /// a reaction's ExID is NOT an index into it once more than one reaction is in the DWBA file.
  std::vector<std::vector<int>> dwbaFuncIndex(numTransfer);
  
  if( distFile->IsOpen() ) {
    printf("\e[32m#################################### Load DWBA input : %s  \e[0m\n", ptolemyRoot.Data());
    printf("--------- Found DWBA thetaCM distributions.\n"); 
    printf("          Checking DWBA matches withe %s.\n",  basicConfig.c_str()); 

    distList = (TObjArray *) distFile->FindObjectAny("thetaCM_TF1"); // the function List
    dwbaExList = (TMacro *) distFile->FindObjectAny("ExList");   
    dwbaExList_Used.AddLine(dwbaExList->GetListOfLines()->At(0)->GetName());
    dwbaReactList = (TMacro *) distFile->FindObjectAny("ReactionList");   

    int numEx = dwbaExList->GetListOfLines()->GetSize() - 1 ;
    
    ExcitedEnergies * dwbaExTemp = new ExcitedEnergies[numTransfer];

    for( int i = 1; i <= numEx ; i++){
      std::string reactionName = dwbaReactList->GetListOfLines()->At(i-1)->GetName();
      printf(" %d | Checking %s from DWBA \n", i, reactionName.c_str());
      for( int j = 0; j < numTransfer; j++){
        //Check DWBA reaction is same as transfer setting
        if( reactionName.find( transfer[j].GetReactionName().Data() ) != std::string::npos) {
          printf("    >>> found %s in %s\n", transfer[j].GetReactionName().Data(), basicConfig.c_str());
          std::string temp = dwbaExList->GetListOfLines()->At(i)->GetName();
          dwbaReactList_Used.AddLine((reactionName + " | " + std::to_string(j)).c_str());
          dwbaExList_Used.AddLine(temp.c_str());
          if( temp[0] == '/' ) continue;
          std::vector<std::string> tempStr = AnalysisLib::SplitStr(temp, " ");
          dwbaExTemp[j].Add( atof(tempStr[0].c_str()), atof(tempStr[1].c_str()), 1.0, 0.00);
          dwbaFuncIndex[j].push_back(i-1); /// ExList line i (line 0 is the header) <-> TF1 i-1
        }else{
          printf("    XXX Not found\n");
        }
      }
    }

    for( int i = 0; i < numTransfer; i++ ){
      if( dwbaExTemp[i].ExList.size() > 0 ) {
        transfer[i].GetExList()->Clear();
        for( size_t j = 0 ; j < dwbaExTemp[i].ExList.size(); j ++ ){
          transfer[i].GetExList()->Add( dwbaExTemp[i].ExList[j].Ex, dwbaExTemp[i].ExList[j].xsec, 1.0, 0.00);
        }
        useDWBA[i] = true;
      }else{
        printf("Cannot match %s with DWBA, use Reaction Ex List\n", transfer[i].GetReactionName().Data());
        useDWBA[i] = false;
      }
    }

    delete [] dwbaExTemp;

  }else{
    printf("------- no DWBA input. Use the ExList from %s\n", basicConfig.c_str()); 
  }

  std::vector<bool> listOfTransfer(numTransfer, false);
  std::vector<int> activeTransfer; /// reactions with at least one Ex; the event loop draws from these only

  for( int i = 0; i < numTransfer; i++){
    if( transfer[i].GetExList()->ExList.size() > 0 ){

      listOfTransfer[i] = true;
      activeTransfer.push_back(i);

      transfer[i].PrintReaction(false);
      transfer[i].GetExList()->Print();
      printf("  tracked against array(s):");
      for( int a : allowedArrays[i] ) printf(" %s", detGeoConfig.array[a].name.c_str());
      printf("\n");
      transfer[i].CreateExDistribution();
      // PrintEZPlotPara(transfer[i], helios[i]);
    }else{
      printf(" Reaction : %s has no excited energy. Skipped. \n", transfer[i].GetReactionName().Data());
    }
  }

  if( activeTransfer.empty() ){
    printf("\e[31m !!!!!! no reaction has any excited state. Nothing to simulate. Abort.\e[0m\n");
    delete [] transfer; delete [] decay; delete [] useDWBA;
    return;
  }

  /// how often each reaction is generated: "weight" in config.jsonc, a number or "DWBA"
  /// (the reaction's integrated DWBA cross-section: sum of xsec * SF over its DWBA levels)
  std::vector<double> cumWeight;
  double totalWeight = 0;
  printf("----- reaction weights\n");
  for( int k : activeTransfer ){
    const Recoil & rc = reactionConfig.recoil[reactIdx[k]];
    double w = rc.weight;
    if( rc.weightFromDWBA ){
      if( !useDWBA[k] ){
        printf("\e[31m !!!!!! %s: \"weight\": \"DWBA\" but this reaction is not in the DWBA file (%s). Abort.\e[0m\n", rc.name.c_str(), ptolemyRoot.Data());
        delete [] transfer; delete [] decay; delete [] useDWBA;
        return;
      }
      w = 0;
      for( const auto & lv : transfer[k].GetExList()->ExList ) w += lv.xsec * lv.SF;
    }
    if( !(w > 0) ){
      printf("\e[31m !!!!!! %s: weight %g is not > 0. Abort.\e[0m\n", rc.name.c_str(), w);
      delete [] transfer; delete [] decay; delete [] useDWBA;
      return;
    }
    totalWeight += w;
    cumWeight.push_back(totalWeight);
    printf("   %-20s %s %10.4g\n", rc.name.c_str(), rc.weightFromDWBA ? "(DWBA)" : "      ", w);
  }

  //*############################################# build tree
  printf("\e[32m#################################### building Tree in %s\e[0m\n", saveFileName.Data());
  TFile * saveFile = new TFile(saveFileName, "recreate");
  TTree * tree = new TTree("tree", "tree");

  /// the config as written, so the output says exactly what produced it
  TMacro configMacro;
  {
    std::stringstream ss(cfg.text);
    std::string line;
    while( std::getline(ss, line) ) configMacro.AddLine(line.c_str());
  }
  configMacro.SetName("config");
  configMacro.Write("config");

  TMacro seedMacro;
  seedMacro.AddLine(Form("%u", gRandom->GetSeed()));
  seedMacro.Write("randomSeed");

  if( distList != NULL ) distList->Write("DWBA", 1);
  if( dwbaExList != NULL ) {
    dwbaExList_Used.Write("DWBA_ExList", 1);
    dwbaReactList_Used.Write("DWBA_ReactionList", 1);
  }

  TMacro allExList;
  allExList.AddLine("#---Ex   relative_xsec   SF   sigma_in_MeV");
  TMacro exIDReactIDList; //list of all ex and corresponding Reaction ID
  exIDReactIDList.AddLine("#-- ExID  ReactionID");
  for( int i = 0; i < numTransfer; i++){
    std::vector<EnergyLevel> tempExList = transfer[i].GetExList()->ExList;
    for( size_t j = 0; j < tempExList.size(); j++){
      allExList.AddLine(Form("%9.5f     %9.5f  %3.1f  %5.3f", tempExList[j].Ex, tempExList[j].xsec, tempExList[j].SF, tempExList[j].sigma));
      exIDReactIDList.AddLine(Form("%ld   %d", j, reactIdx[i]));
    }
  }

  allExList.Write("AllExList");
  exIDReactIDList.Write("ExID_ReactID_List");

  TMacro hitMeaning;
  hitMeaning.AddLine("======================= meaning of Hit\n"); 
  for( int code = -15 ; code <= 1; code ++ ){
    hitMeaning.AddLine( Form( "%4d = %s", code, heliosArr[firstArray].AcceptanceCodeToMsg(code).Data() ));
  }
  hitMeaning.AddLine(" other = unknown\n");
  hitMeaning.AddLine("===========================================\n");  
  hitMeaning.Write("hitMeaning");

  int hit; /// the output of Helios.CalHit
  tree->Branch("hit", &hit, "hit/I");

  int rID;     /// internal reaction index k (transfer[], decay[], ...)
  int rIDout;  /// written to the tree: the reaction's index in config.jsonc "reactions"
  tree->Branch("rID", &rIDout, "reactionID/I");
  int arrayID; /// index in config.jsonc "detectors.arrays" of the array hit, -1 = none
  tree->Branch("arrayID", &arrayID, "arrayID/I");
  
  double thetab, phib, Tb;
  double thetaB, phiB, TB;
  tree->Branch("thetab", &thetab, "thetab/D");
  tree->Branch("phib",     &phib, "phib/D");
  tree->Branch("Tb",         &Tb, "Tb/D");
  tree->Branch("thetaB", &thetaB, "thetaB/D");
  tree->Branch("phiB",     &phiB, "phiB/D");
  tree->Branch("TB",         &TB, "TB/D");
  
  double thetaCM;
  tree->Branch("thetaCM", &thetaCM, "thetaCM/D");
  
  double e, z, detX, t, z0, tB;
  tree->Branch("e",    &e, "energy_light/D");
  tree->Branch("x", &detX, "detector_x/D");
  tree->Branch("z",    &z, "array_hit_z/D");
  tree->Branch("z0",  &z0, "z-cycle/D");
  tree->Branch("t",    &t, "cycle_time_light/D");
  tree->Branch("tB",  &tB, "recoil_hit_time/D");   /// hit time for recoil on the recoil detector
  
  int loop, detID, detRowID;
  tree->Branch("detID",       &detID, "detID/I");
  tree->Branch("detRowID", &detRowID, "detRowID/I");
  tree->Branch("loop",         &loop, "loop/I");
  
  double rho, rhoB; ///orbit radius
  tree->Branch("rho",   &rho, "orbit_radius_light/D");
  tree->Branch("rhoB", &rhoB, "orbit_radius_heavy/D");

  int ExID;
  double Ex;
  tree->Branch("ExID", &ExID, "ExID/I");
  tree->Branch("Ex",     &Ex, "Ex/D");

  /// Ex and thetaCM reconstructed from (e, z), in up to four flavours (digios Transfer.h):
  ///   ExCal      nominal beam energy, vertex on axis   <-- what the real analysis can do
  ///   ExCal_E    true event-by-event beam energy, on axis           (only with an energy spread)
  ///   ExCal_XY   nominal beam energy, true vertex (beam spot)       (only with a beam offset/spot)
  ///   ExCal_EXY  true beam energy and true vertex                   (only with both)
  /// ExCal vs ExCal_E is the Ex resolution lost to the beam-energy spread; ExCal vs ExCal_XY the
  /// resolution lost to the beam spot.
  double ExCal, thetaCMCal;
  double ExCal_E = TMath::QuietNaN(), thetaCMCal_E = TMath::QuietNaN();
  double ExCal_XY = TMath::QuietNaN(), thetaCMCal_XY = TMath::QuietNaN();
  double ExCal_EXY = TMath::QuietNaN(), thetaCMCal_EXY = TMath::QuietNaN();
  tree->Branch("ExCal",           &ExCal, "ExCal/D");
  tree->Branch("thetaCMCal", &thetaCMCal, "thetaCMCal/D");
  if( isBeamESpread ){
    tree->Branch("ExCal_E",           &ExCal_E, "ExCal_E/D");
    tree->Branch("thetaCMCal_E", &thetaCMCal_E, "thetaCMCal_E/D");
  }
  if( isBeamOffset ){
    tree->Branch("ExCal_XY",           &ExCal_XY, "ExCal_XY/D");
    tree->Branch("thetaCMCal_XY", &thetaCMCal_XY, "thetaCMCal_XY/D");
    if( isBeamESpread ){
      tree->Branch("ExCal_EXY",           &ExCal_EXY, "ExCal_EXY/D");
      tree->Branch("thetaCMCal_EXY", &thetaCMCal_EXY, "thetaCMCal_EXY/D");
    }
  }
  
  // double TbLoss; /// energy loss of particle-b from target scattering
  // double KEAnew; ///beam energy after target scattering
  // double depth;  /// reaction depth;
  // double Ecm;
  // if( reactConfig.isTargetScattering ){
  //   tree->Branch("depth",   &depth, "depth/D");
  //   tree->Branch("TbLoss", &TbLoss, "TbLoss/D");
  //   tree->Branch("KEAnew", &KEAnew, "KEAnew/D");
  //   tree->Branch("Ecm",       &Ecm, "Ecm/D");
  // }

  double decayTheta; /// the change of thetaB due to decay
  double xRecoil_d, yRecoil_d, rhoRecoil_d, Td;

  bool isAnyDecay = false;
  for( int i = 0; i < numTransfer; i++ ){
    if( !listOfTransfer[i] ) continue;
    isAnyDecay |= transfer[i].GetRecoil().isDecay;
  }

  if( isAnyDecay ) {
    tree->Branch("decayTheta",   &decayTheta, "decayTheta/D");
    tree->Branch("xRecoil_d",     &xRecoil_d, "xRecoil_d/D");
    tree->Branch("yRecoil_d",     &yRecoil_d, "yRecoil_d/D");
    tree->Branch("rhoRecoil_d", &rhoRecoil_d, "rhoRecoil_d/D");
    tree->Branch("Td",                   &Td, "Td/D");
  }
  
  double xArray, yArray, rhoArray; ///x, y, rho positon of particle-b on PSD
  tree->Branch("xArray",     &xArray, "xArray/D");
  tree->Branch("yArray",     &yArray, "yArray/D");
  tree->Branch("rhoArray", &rhoArray, "rhoArray/D");
  
  double xRecoil, yRecoil, rhoRecoil; /// x, y, rho position of particle-B on recoil-detector
  tree->Branch("xRecoil",     &xRecoil, "xRecoil/D");
  tree->Branch("yRecoil",     &yRecoil, "yRecoil/D");
  tree->Branch("rhoRecoil", &rhoRecoil, "rhoRecoil/D");
  

  ///in case need ELUM
  double xElum1, yElum1, rhoElum1;
  bool isAnyElum1 = false;
  for( int i = 0; i < numTransfer; i++ ){
    if( !listOfTransfer[i] ) continue;
    isAnyElum1 |=  (heliosArr[firstArray].GetAuxGeometry().elumPos1 != 0); 
  }
  if( isAnyElum1 ) {
    tree->Branch("xElum1",     &xElum1, "xElum1/D");
    tree->Branch("yElum1",     &yElum1, "yElum1/D");
    tree->Branch("rhoElum1", &rhoElum1, "rhoElum1/D");
  }
  
  double xElum2, yElum2, rhoElum2;
  bool isAnyElum2 = false;
  for( int i = 0; i < numTransfer; i++ ){
    if( !listOfTransfer[i] ) continue;
    isAnyElum2 |=  (heliosArr[firstArray].GetAuxGeometry().elumPos2 != 0); 
  }
  if( isAnyElum2 ) {
    tree->Branch("xElum2",     &xElum2, "xElum2/D");
    tree->Branch("yElum2",     &yElum2, "yElum2/D");
    tree->Branch("rhoElum2", &rhoElum2, "rhoElum2/D");
  }
  
  ///in case need other recoil detector. 
  double xRecoil1, yRecoil1, rhoRecoil1;
  bool isAnyRecoil1 = false;
  for( int i = 0; i < numTransfer; i++ ){
    if( !listOfTransfer[i] ) continue;
    isAnyRecoil1 |=  (heliosArr[firstArray].GetAuxGeometry().detPos1 != 0); 
  }
  if( isAnyRecoil1 != 0 ){
    tree->Branch("xRecoil1",     &xRecoil1, "xRecoil1/D");
    tree->Branch("yRecoil1",     &yRecoil1, "yRecoil1/D");
    tree->Branch("rhoRecoil1", &rhoRecoil1, "rhoRecoil1/D");
  }

  double xRecoil2, yRecoil2, rhoRecoil2;
  bool isAnyRecoil2 = false;
  for( int i = 0; i < numTransfer; i++ ){
    if( !listOfTransfer[i] ) continue;
    isAnyRecoil2 |=  (heliosArr[firstArray].GetAuxGeometry().detPos2 != 0); 
  }
  if( isAnyRecoil2 != 0 ){
    tree->Branch("xRecoil2",     &xRecoil2, "xRecoil2/D");
    tree->Branch("yRecoil2",     &yRecoil2, "yRecoil2/D");
    tree->Branch("rhoRecoil2", &rhoRecoil2, "rhoRecoil2/D");
  }

  //======= list of reaction used.
  TMacro listOfReaction;
  for( int i = 0; i < numTransfer ; i++){
    if( !listOfTransfer[i] ) continue;
    listOfReaction.AddLine(Form("%2d | %s", reactIdx[i], transfer[i].GetReactionName_Latex().Data()));
  }

  listOfReaction.Write("ListOfReactions");
  
  //======= function for e-z plot for ideal case
  printf("++++ generate functions\n");
  TObjArray * gList = new TObjArray();
  gList->SetName("Constant thetaCM = 0 lines");
  const int gxSize = numTransfer;
  TF1 ** gx = new TF1*[gxSize];
  TString name;

  for( int i = 0; i < gxSize; i++){
    double mb = transfer[i].GetMass_b();
    double betaRect = transfer[i].GetReactionBeta();
    double gamma = transfer[i].GetReactionGamma();
    double slope = transfer[i].GetEZSlope(detGeoConfig.Bfield); /// MeV/mm

    name.Form("g%d", i);     
    gx[i] = new TF1(name, "([0]*TMath::Sqrt([1]+[2]*x*x)+[5]*x)/([3]) - [4]", -1000, 1000);      
    double thetacm = i * TMath::DegToRad();
    double gS2 = TMath::Power(TMath::Sin(thetacm)*gamma,2);
    gx[i]->SetParameter(0, TMath::Cos(thetacm));
    gx[i]->SetParameter(1, mb*mb*(1-gS2));
    gx[i]->SetParameter(2, TMath::Power(slope/betaRect,2));
    gx[i]->SetParameter(3, 1-gS2);
    gx[i]->SetParameter(4, mb);
    gx[i]->SetParameter(5, -gS2*slope);
    gx[i]->SetNpx(1000);
    gList->Add(gx[i]);
    printf("/");
    if( i > 1 && i % 40 == 0 ) printf("\n");
  }
  gList->Write("EZ_thetaCM", TObject::kSingleKey);
  printf(" %d constant thetaCM functions\n", gxSize);

  for( int i = 0; i < gxSize; i++){
    delete gx[i];
  }
  delete [] gx;
  delete gList;

  //--- cal E-Z curve with finite detector correction
  int numEx = 0;
  for( int i = 0; i < numTransfer; i++){
    if( !listOfTransfer[i] ) continue;
    numEx += transfer[i].GetExList()->ExList.size();
  }

  TObjArray * fxList = new TObjArray();
  TGraph ** fx = new TGraph*[numEx];
  std::vector<double> px, py;
  int countfx = 0;

  count = 0;
  for( int i = 0; i < numTransfer; i++ ){
    if( !listOfTransfer[i] ) continue;
    double mb = transfer[i].GetMass_b();
    double betaRect = transfer[i].GetReactionBeta();
    double gamma = transfer[i].GetReactionGamma();
    double slope = transfer[i].GetEZSlope(detGeoConfig.Bfield); /// MeV/mm

    for( size_t j = 0 ; j < transfer[i].GetExList()->ExList.size(); j++){
      double Ex = transfer[i].GetExList()->ExList[j].Ex;
      double kbCM = transfer[i].CalkCM(Ex);
      double a = heliosArr[allowedArrays[i][0]].GetDetRadius();   /// the first array the reaction can reach
      double q = TMath::Sqrt(mb*mb + kbCM * kbCM );
      px.clear();
      py.clear();
      countfx = 0;
      for(int i = 0; i < 100; i++){
        double thetacm = TMath::Pi()/TMath::Log(100) * (TMath::Log(100) - TMath::Log(100-i)) ;//using log scale, for more point in small angle.
        double temp = TMath::TwoPi() * slope / betaRect / kbCM * a / TMath::Sin(thetacm); 
        double pxTemp = betaRect /slope * (gamma * betaRect * q - gamma * kbCM * TMath::Cos(thetacm)) * (1 - TMath::ASin(temp)/TMath::TwoPi()) ;
        double pyTemp = gamma * q - mb - gamma * betaRect * kbCM * TMath::Cos(thetacm);   
        if( TMath::IsNaN(pxTemp) || TMath::IsNaN(pyTemp) ) continue;
        px.push_back(pxTemp);
        py.push_back(pyTemp);
        countfx ++;
      }

      fx[count] = new TGraph(countfx, &px[0], &py[0]);
      name.Form("fx%d_%ld", i, j);
      fx[count]->SetName(name);
      fx[count]->SetLineColor(4);
      fxList->Add(fx[count]);
      printf(",");
      count ++;
    }
  }
  fxList->Write("EZCurve", TObject::kSingleKey);
  printf(" %d (%d) e-z finite-size detector functions\n", numEx, count);

  for( int i = 0 ; i < numEx; i++) delete fx[i];
  delete [] fx;
  delete fxList;

  // //--- cal modified thetaCM vs z
  // TObjArray * txList = new TObjArray();
  // TGraph ** tx = new TGraph*[numEx];
  // for( int j = 0 ; j < numEx; j++){
  //   double a = helios.GetDetRadius();
  //   double q = TMath::Sqrt(mb*mb + kbCM[j] * kbCM[j] );
  //   px.clear();
  //   py.clear();
  //   countfx = 0;
  //   for(int i = 0; i < 100; i++){
  //     double thetacm = (i + 8.) * TMath::DegToRad();
  //     double temp = TMath::TwoPi() * slope / betaRect / kbCM[j] * a / TMath::Sin(thetacm); 
  //     double pxTemp = betaRect /slope * (gamma * betaRect * q - gamma * kbCM[j] * TMath::Cos(thetacm)) * (1 - TMath::ASin(temp)/TMath::TwoPi());
  //     double pyTemp = thetacm * TMath::RadToDeg();   
  //     if( TMath::IsNaN(pxTemp) || TMath::IsNaN(pyTemp) ) continue;
  //     px.push_back(pxTemp);
  //     py.push_back(pyTemp);
  //     countfx ++;
  //   }

  //   tx[j] = new TGraph(countfx, &px[0], &py[0]);
  //   name.Form("tx%d", j);
  //   tx[j]->SetName(name);
  //   tx[j]->SetLineColor(4);
  //   txList->Add(tx[j]);
  //   printf("*");
  // }
  // txList->Write("thetaCM_Z", TObject::kSingleKey);
  // printf(" %d thetaCM-z for finite-size detector functions\n", numEx);
  
  //========timer
  TBenchmark clock;
  bool shown ;   
  clock.Reset();
  clock.Start("timer");
  shown = false;
  
  //change the number of event into human easy-to-read form
  int numEvent = reactionConfig.numEvents;
  int digitLen = TMath::Floor(TMath::Log10(numEvent));
  TString numEventStr;
  if( 3 <= digitLen && digitLen < 6 ){
    numEventStr.Form("%5.1f kilo", numEvent/1000.);
  }else if ( 6<= digitLen && digitLen < 9 ){
    numEventStr.Form("%6.2f million", numEvent/1e6);    
  }else if ( 9<= digitLen ){
    numEventStr.Form("%6.2f billion", numEvent/1e9);    
  }
  printf("\e[32m#################################### generating %s events \e[0m\n", numEventStr.Data());

  double KEA = reactionConfig.beamEnergy;
  double theta = reactionConfig.beamTheta;
  double  phi = 0.0;
  double vertexX = reactionConfig.beamX;   /// reaction vertex = beam position, mm
  double vertexY = reactionConfig.beamY;
  tree->Branch("beamKEA",     &KEA, "beamKEA/D");
  tree->Branch("beamTheta", &theta, "beamTheta/D");
  if( isBeamOffset ){
    tree->Branch("beamX", &vertexX, "beamX/D");
    tree->Branch("beamY", &vertexY, "beamY/D");
  }
  
  TF1 * angDist = nullptr;

  //*====================================================== calculate event
  count = 0;
  for( int i = 0; i < numEvent; i++){
    bool redoFlag = true;
    if( !reactionConfig.isRedo ) redoFlag = false;
    do{

      /// Draw only among reactions that have levels. The old code drew from all and `continue`d
      /// on a skipped one, which jumps to while(redoFlag) and, without redo, filled the tree
      /// with the previous event's values. With every reaction active this is the same draw.
      /// Weighted draw. With equal weights it consumes one Rndm() and picks the same reaction as
      /// the old uniform gRandom->Integer(n), so the random sequence is unchanged.
      {
        double u = gRandom->Rndm() * totalWeight;
        size_t pick = std::lower_bound(cumWeight.begin(), cumWeight.end(), u) - cumWeight.begin();
        if( pick >= cumWeight.size() ) pick = cumWeight.size() - 1;
        rID = activeTransfer[pick];
      }
      rIDout = reactIdx[rID];
      ExCal_E = ExCal_XY = ExCal_EXY = TMath::QuietNaN();
      thetaCMCal_E = thetaCMCal_XY = thetaCMCal_EXY = TMath::QuietNaN();
      int A = allowedArrays[rID][0];  /// the array whose values go to the tree
      
      //==== Set Ex of B
      ExID = transfer[rID].GetRandomExID();
      double sigma = transfer[rID].GetExList()->ExList[ExID].sigma;
      Ex = transfer[rID].GetExList()->ExList[ExID].Ex + gRandom->Gaus(0, sigma);

      transfer[rID].SetExB(Ex);
  
      //==== Set incident beam
      if( reactionConfig.beamEnergySigma != 0 ){
        KEA = gRandom->Gaus(reactionConfig.beamEnergy, reactionConfig.beamEnergySigma);
      }
      if( reactionConfig.beamThetaSigma != 0 ){
        theta = gRandom->Gaus(reactionConfig.beamTheta, reactionConfig.beamThetaSigma);
      }
      /// beam spot: the vertex of this event. No draw without a spot width, so the random
      /// sequence is unchanged when the spot is off.
      if( reactionConfig.beamXSigma > 0 ) vertexX = gRandom->Gaus(reactionConfig.beamX, reactionConfig.beamXSigma);
      if( reactionConfig.beamYSigma > 0 ) vertexY = gRandom->Gaus(reactionConfig.beamY, reactionConfig.beamYSigma);
      if( isBeamOffset ) for( int a : allowedArrays[rID] ) heliosArr[a].SetBeamPosition(vertexX, vertexY);
  
      //==== for taregt scattering
      transfer[rID].SetIncidentEnergyAngle(KEA, theta, 0.);
      transfer[rID].CalReactionConstant();

      // TLorentzVector PA = transfer.GetPA();            
      //depth = 0;
      // if( isTargetScattering ){
      //   //==== Target scattering, only energy loss
      //   depth = targetThickness * gRandom->Rndm();
      //   msA.SetTarget(density, depth); 
      //   TLorentzVector PAnew = msA.Scattering(PA);
      //   KEAnew = msA.GetKE()/reactConfig.beamA;
      //   transfer.SetIncidentEnergyAngle(KEAnew, theta, phi);
      //   transfer.CalReactionConstant();
      //   Ecm = transfer.GetCMTotalKE();
      // }

      //==== Calculate thetaCM, phiCM
      if( distFile->IsOpen() && useDWBA[rID] ){
        angDist = (TF1 *) distList->At( dwbaFuncIndex[rID][ExID] );
        thetaCM = angDist->GetRandom() / 180. * TMath::Pi();
      }else{
        thetaCM = TMath::ACos(2 * gRandom->Rndm() - 1) ; 
      }

      double phiCM = TMath::TwoPi() * gRandom->Rndm(); 

      //==== Calculate reaction
      transfer[rID].Event(thetaCM, phiCM);
      TLorentzVector Pb = transfer[rID].GetPb();
      TLorentzVector PB = transfer[rID].GetPB();

      // //==== Calculate energy loss of scattered and recoil in target
      // if( isTargetScattering ){
      //   if( Pb.Theta() < TMath::PiOver2() ){
      //     msb.SetTarget(density, targetThickness - depth);
      //   }else{
      //     msb.SetTarget(density, depth);
      //   }
      //   Pb = msb.Scattering(Pb);
      //   TbLoss = msb.GetKELoss();
      //   msB.SetTarget(density, targetThickness - depth);
      //   PB = msB.Scattering(PB);
      // }else{
      //   TbLoss = 0;
      // }

    //======= Decay of particle-B
    int decayID = 0;
    if( transfer[rID].GetRecoil().isDecay){
      
      decayID = decay[rID].CalDecay(PB, Ex, 0, phiCM + TMath::Pi()/2); // decay to ground state
      if( decayID == 1 ){
        PB = decay[rID].GetDaugther_D();
        //decayTheta = decay.GetAngleChange();
        decayTheta = decay[rID].GetThetaCM();
        PB.SetUniqueID(transfer[rID].GetRecoil().decayZ);
      }else{
        decayTheta = TMath::QuietNaN();
      }
    }

    //################################### tree branches
    //===== reaction
    thetab = Pb.Theta() * TMath::RadToDeg();
    thetaB = PB.Theta() * TMath::RadToDeg();

    Tb = Pb.E() - Pb.M();
    TB = PB.E() - PB.M();

    phib = Pb.Phi() * TMath::RadToDeg();
    phiB = PB.Phi() * TMath::RadToDeg();

    //==== Helios
    
    // printf(" thetaCM : %f, Tb : %f\n", thetaCM * TMath::RadToDeg(), Pb.M());
    
    if( Tb > 0  || TB > 0 ){

      /// track the light particle against every array the reaction may reach; it is recorded on
      /// the first one it hits (earliest time). Without a hit, report the array on the side it
      /// went to (the sign of its momentum along z), else the first allowed one.
      int best = -1;
      double bestT = 1e300;
      int reportA = -1;
      std::vector<int> codes(numArray, 0);
      for( int a : allowedArrays[rID] ){
        HELIOS & h = heliosArr[a];
        h.CalArrayHit(Pb);
        h.CalRecoilHit(PB);
        int code = 2;
        while( code > 1 ){ code = h.CheckDetAcceptance(); } /// while code > 1, goto next loop
        codes[a] = code;
        if( code == 1 && h.GetTrajectory_b().t < bestT ){ bestT = h.GetTrajectory_b().t; best = a; }
        if( reportA < 0 && (detGeoConfig.array[a].firstPos > 0) == (Pb.Pz() > 0) ) reportA = a;
      }
      A = best >= 0 ? best : (reportA >= 0 ? reportA : allowedArrays[rID][0]);
      hit = codes[A];
      
      trajectory orb_b = heliosArr[A].GetTrajectory_b();
      trajectory orb_B = heliosArr[A].GetTrajectory_B();
      
      e = heliosArr[A].GetEnergy() + gRandom->Gaus(0, heliosArr[A].GetArrayGeometry().eSigma );

      double ranX = gRandom->Gaus(0, heliosArr[A].GetArrayGeometry().zSigma);
      z = orb_b.z + ranX;
      detX = heliosArr[A].GetDetX() + ranX;
 
      z0 = orb_b.z0;
      t = orb_b.t;
      loop = orb_b.loop;
      detID = orb_b.detID;
      detRowID = orb_b.detRowID;
      rho = orb_b.rho;
      rhoArray = orb_b.R;
      
      xArray = orb_b.x;
      yArray = orb_b.y;
      
      //ELUM
      double elumPos1 = heliosArr[A].GetAuxGeometry().elumPos1;
      if( elumPos1 != 0 ){
        xElum1   = heliosArr[A].GetXPos(elumPos1);
        yElum1   = heliosArr[A].GetYPos(elumPos1);
        rhoElum1 = heliosArr[A].GetR   (elumPos1);
      }
      double elumPos2 = heliosArr[A].GetAuxGeometry().elumPos2;
      if( elumPos2 ){
        xElum2   = heliosArr[A].GetXPos(elumPos2);
        yElum2   = heliosArr[A].GetYPos(elumPos2);
        rhoElum2 = heliosArr[A].GetR   (elumPos2);
      }

      //Recoil
      rhoRecoil = orb_B.R;
      tB = orb_B.t;
      xRecoil = orb_B.x;
      yRecoil = orb_B.y;
      rhoB = orb_B.rho;

      //other recoil detectors
      double recoilPos1 = heliosArr[A].GetAuxGeometry().detPos1;
      if ( recoilPos1 != 0 ){
        xRecoil1   = heliosArr[A].GetRecoilXPos(recoilPos1);
        yRecoil1   = heliosArr[A].GetRecoilYPos(recoilPos1);
        rhoRecoil1 = heliosArr[A].GetRecoilR   (recoilPos1);
      }
      double recoilPos2 = heliosArr[A].GetAuxGeometry().detPos2;
      if ( recoilPos2 != 0 ){
        xRecoil2   = heliosArr[A].GetRecoilXPos(recoilPos2);
        yRecoil2   = heliosArr[A].GetRecoilYPos(recoilPos2);
        rhoRecoil2 = heliosArr[A].GetRecoilR   (recoilPos2);
      }
      
      {
        const double B  = heliosArr[A].GetBField();
        const double aR = heliosArr[A].GetDetRadius();
        const int   row = heliosArr[A].GetNumberOfDetectorsInSamePos();
        std::pair<double,double> r = nominal[rID].CalExThetaCM(e, z, B, aR);
        ExCal = r.first; thetaCMCal = r.second;
        if( isBeamESpread ){
          r = transfer[rID].CalExThetaCM(e, z, B, aR);
          ExCal_E = r.first; thetaCMCal_E = r.second;
        }
        if( isBeamOffset ){
          r = nominal[rID].CalExThetaCM(e, z, B, aR, detRowID, row, vertexX, vertexY);
          ExCal_XY = r.first; thetaCMCal_XY = r.second;
          if( isBeamESpread ){
            r = transfer[rID].CalExThetaCM(e, z, B, aR, detRowID, row, vertexX, vertexY);
            ExCal_EXY = r.first; thetaCMCal_EXY = r.second;
          }
        }
      }

      //change thetaCM into deg
      thetaCM = thetaCM * TMath::RadToDeg();
      
      //if decay, get the light decay particle on the recoil;
      if( transfer[rID].GetRecoil().isDecay ){
        if( decayID == 1 ){
          TLorentzVector Pd = decay[rID].GetDaugther_d();
          
          Td = Pd.E() - Pd.M();
          
          heliosArr[A].CalRecoilHit(Pd);
          
          trajectory orb_d = heliosArr[A].GetTrajectory_B();
          rhoRecoil_d = orb_d.R;
          xRecoil_d = orb_d.x;
          yRecoil_d = orb_d.y;
          
        }else{
          rhoRecoil_d = TMath::QuietNaN();
          xRecoil_d = TMath::QuietNaN();
          yRecoil_d = TMath::QuietNaN();
        }
      }
    
    }else{
      hit = -404;
    }

    arrayID = (hit == 1) ? A : -1;
    if( hit == 1)  count ++;

    if( reactionConfig.isRedo ){
      if( hit == 1) {
        redoFlag = false;
      }else{
        redoFlag = true;
        //printf("%d, %2d, thetaCM : %f, theta : %f, z0: %f \n", i, hit, thetaCM * TMath::RadToDeg(), thetab, helios.GetZ0());
      }
    }else{
      redoFlag = false;
    }

    }while( redoFlag );
    tree->Fill();

    //#################################################################### Timer  
    clock.Stop("timer");
    Double_t time = clock.GetRealTime("timer");
    clock.Start("timer");

    if ( !shown ) {
      if (fmod(time, 10) < 1 ){
        printf( "%10d[%2d%%]| %8.2f sec | expect: %5.1f min \n", i, TMath::Nint((i+1)*100./numEvent), time , numEvent*time/(i+1)/60);
        shown = 1;
      }
    }else{
      if (fmod(time, 10) > 9 ){
        shown = 0;
      }
    }
    
  }

  saveFile->Write();
  saveFile->Close();
  
  distFile->Close();
  delete angDist;

  printf("=============== done. saved as %s. count(hit==1) : %d\n", saveFileName.Data(), count);
  //gROOT->ProcessLine(".q");

  delete [] transfer;
  delete [] nominal;
  delete [] decay;
  delete [] useDWBA;

  distFile->Close();
  delete distFile;
  delete distList;
  delete dwbaExList;
  delete dwbaReactList;

  return;

}


int main (int argc, char *argv[]) {
  
  printf("=================================================================\n");
  printf("==========     Simulate Transfer reaction in HELIOS    ==========\n");
  printf("=================================================================\n");
  
  if( argc > 6 || (argc == 2 && (std::string(argv[1]) == "-h" || std::string(argv[1]) == "--help")) ) {
    printf("Usage: ./SimTransfer [1] [2] [3] [4] [5]\n");
    printf("       default file name \n");
    printf("   [1] config.jsonc       (input) the experiment: field, beam, target, detectors, reactions\n");
    printf("   [2] DWBA.root          (input) thetaCM distribution from DWBA \n");
    printf("   [3] transfer.root      (output) rootFile name for output \n");
    printf("   [4] 1                  (input) 0 = no plot, 1 = plot \n");
    printf("   [5] seed               (input) random seed; default: \"simulation.seed\" in config.jsonc\n");

    printf("-----------------------------------------------------------------\n");
    printf(" When DWBA.root provided.\n");
    printf(" The excitation energies from the DWBA are used.\n");
    printf(" And the levels in config.jsonc are ignored for the reactions it matches\n");
    printf("=================================================================\n");
    return 0 ; 
  }

  std::string   configFile = "config.jsonc";
  TString      ptolemyRoot = "DWBA.root"; // when no file, use isotropic distribution of thetaCM
  TString     saveFileName = "transfer.root";
  bool           isPlot = true;
  Long64_t         seed = -1;             // -1 = take it from config.jsonc

  if( argc >= 2) configFile = argv[1];
  if( argc >= 3) ptolemyRoot = argv[2];
  if( argc >= 4) saveFileName = argv[3];
  if( argc >= 5) isPlot = atoi(argv[4]);
  if( argc >= 6) seed = atoll(argv[5]);

  Transfer( configFile, ptolemyRoot, saveFileName, seed);

  //run cleopatra/SimChecker.C
  if( isPlot ){
    std::ifstream file_in;
    file_in.open("../cleopatra/SimChecker.C", std::ios::in);
    if( file_in){
      printf("---- running ../cleopatra/SimChecker.C on %s \n", saveFileName.Data());
      TString cmd;
      cmd.Form("root -l '../cleopatra/SimChecker.C(\"%s\")'", saveFileName.Data());
      
      system(cmd.Data());
    }else{
      printf("cannot find ../cleopatra/SimChecker.C \n");
    }
  }

  return 0;
  
}

