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
#include "ClassElum.h"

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

int Transfer(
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
    return 1;
  }
  cfg.Print();

  DetGeo & detGeoConfig = cfg.detGeo;
  ReactionConfig & reactionConfig = cfg.reaction;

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
    if( allowedArrays[k].empty() ){ printf("\e[31m !!!!!! %s has no enabled array on side %s. Abort.\e[0m\n", reactionConfig.recoil[i].name.c_str(), side.c_str()); return 1; }
  }

  /// The nominal reaction per reaction: config beam energy, on axis. The real analysis can only
  /// reconstruct with this, so ExCal uses it; the per-event (true) reaction gives ExCal_E.
  TransferReaction * nominal = new TransferReaction[numTransfer];
  for( unsigned short k = 0; k < numTransfer; k++ ) nominal[k].SetReactionFromReactionConfigClass(reactionConfig, reactIdx[k]);

  /// beam effects that change what reconstruction can know (greatPlan.md §1.5)
  const bool isBeamESpread = reactionConfig.beamEnergySigma != 0;
  const bool isScattering  = reactionConfig.isTargetScattering;
  const bool isTrueBeamDiff = isBeamESpread || isScattering;   /// the true beam at the vertex differs from the nominal

  /// Target scattering: energy loss, energy straggling and angular straggling of the beam before the
  /// vertex and of the light and heavy particle after it, from the tables of `Solaris stopping`
  /// (stopping/<ion>_in_<material>.txt next to the config).
  const size_t slash = configFile.rfind('/');
  const std::string dir = slash == std::string::npos ? "" : configFile.substr(0, slash + 1);   /// the config's folder
  TargetScattering msA;
  std::vector<TargetScattering> msb(numTransfer), msB(numTransfer);
  if( isScattering ){
    bool ok = msA.LoadTable(dir + reactionConfig.beamStoppingPowerFile);
    for( unsigned short k = 0; k < numTransfer; k++ ){
      const Recoil & rc = reactionConfig.recoil[reactIdx[k]];
      if( !msb[k].LoadTable(dir + rc.lightStoppingPowerFile) ) ok = false;
      if( !msB[k].LoadTable(dir + rc.heavyStoppingPowerFile) ) ok = false;
    }
    if( !ok ){
      printf("\e[31m !!!!!! target scattering needs the stopping tables above: run `Solaris stopping %s`. Abort.\e[0m\n", configFile.c_str());
      delete [] transfer; delete [] nominal; delete [] decay;
      return 1;
    }
    std::string lossOnly;   /// particles whose table (SRIM) has no straggling data
    if( !msA.HasStraggling() ) lossOnly += " " + reactionConfig.beam.Name;
    for( unsigned short k = 0; k < numTransfer; k++ ){
      const Recoil & rc = reactionConfig.recoil[reactIdx[k]];
      if( !msb[k].HasStraggling() ) lossOnly += " " + rc.light.Name;
      if( !msB[k].HasStraggling() ) lossOnly += " " + rc.name + ":heavy";
    }
    printf("----- target scattering on: %s, %.4g g/cm3 x %.4g um; energy loss + energy and angular straggling%s%s\n",
           cfg.materialName.c_str(), reactionConfig.targetDensity, reactionConfig.targetThickness * 1e4,
           lossOnly.empty() ? "" : "; energy loss only (SRIM table) for:", lossOnly.c_str());
  }
  //*############################################# elum (greatPlan.md S8)
  /// The luminosity detector: every light particle is followed to it (Elum::CalHit) and its energy
  /// deposit in the Si taken from stopping/<light>_in_Si.txt. With the elum on, Config has appended the
  /// beam's elastic scattering on each target nucleus (Recoil::isElastic): simulated after the
  /// reactions, Rutherford in the thetaCM range that can reach the elum, "elum.events" events each.
  const ElumGeo & elumGeo = detGeoConfig.elum;
  const bool isElum = elumGeo.enable;
  Elum elum;
  std::vector<TargetScattering> elumTab(numTransfer);
  std::vector<int> elasticK;   /// k of the elastic channels
  for( unsigned short k = 0; k < numTransfer; k++ ) if( reactionConfig.recoil[reactIdx[k]].isElastic ) elasticK.push_back(k);
  if( isElum ){
    elum.SetGeometry(elumGeo, detGeoConfig.bore);
    bool ok = true;
    for( unsigned short k = 0; k < numTransfer; k++ ){
      if( !elumTab[k].LoadTable(dir + Config::ElumTable(reactionConfig.recoil[reactIdx[k]].light.Name)) ) ok = false;
    }
    if( !ok ){
      printf("\e[31m !!!!!! the elum needs the Si tables above: run `Solaris stopping %s`. Abort.\e[0m\n", configFile.c_str());
      delete [] transfer; delete [] nominal; delete [] decay;
      return 1;
    }
  }else{
    printf("----- elum disabled: elastic scattering is not computed (enable \"elum\" in \"detectors\" to get it)\n");
  }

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
  bool isDWBARun = false;   /// at least one config level got a DWBA channel

  /// dwbaFuncIndex[reaction][ExID] = index of that level's thetaCM TF1 in the DWBA file's
  /// thetaCM_TF1 list, or -1 (no channel: isotropic). The list holds every DWBA calculation of every
  /// reaction in file order, so a reaction's ExID is NOT an index into it.
  std::vector<std::vector<int>> dwbaFuncIndex(numTransfer);
  for( int j = 0; j < numTransfer; j++ ) dwbaFuncIndex[j].assign(transfer[j].GetExList()->ExList.size(), -1);

  if( distFile->IsOpen() ) {
    printf("\e[32m#################################### Load DWBA input : %s  \e[0m\n", ptolemyRoot.Data());

    distList = (TObjArray *) distFile->FindObjectAny("thetaCM_TF1"); // the function List
    dwbaExList = (TMacro *) distFile->FindObjectAny("ExList");
    dwbaReactList = (TMacro *) distFile->FindObjectAny("ReactionList");
    if( !distList || !dwbaExList || !dwbaReactList ){
      printf("\e[31m%s has no thetaCM_TF1 / ExList / ReactionList (made by ExtractXSec or ExtractXSecFromText).\e[0m\n", ptolemyRoot.Data());
      delete [] transfer; delete [] nominal; delete [] decay;
      return 1;
    }
    dwbaExList_Used.AddLine(dwbaExList->GetListOfLines()->At(0)->GetName());

    /// The levels of config.jsonc decide what is simulated (greatPlan.md S6b). DWBA gives the thetaCM
    /// distribution and the cross-section of the levels it has a channel for (same reaction, |dEx| <= 1 keV).
    ///  - a config level without a channel: isotropic, xsec = config xsec x mean DWBA xsec of the
    ///    reaction's matched levels (its config xsec is relative to an average DWBA level);
    ///  - a channel without a config level: not simulated;
    ///  - elastic / inelastic channels: never used;
    ///  - two channels for one level, or a reaction without any channel while others have one: refused
    ///    (there is no right choice to make here; SolSim's Simulate dialog resolves them).
    struct Chan { int func; double Ex, xsec; std::string line; };
    std::vector<std::vector<Chan>> chans(numTransfer);
    const int numEx = dwbaExList->GetListOfLines()->GetSize() - 1;
    for( int i = 1; i <= numEx; i++ ){
      const std::string line = dwbaReactList->GetListOfLines()->At(i-1)->GetName();
      const std::string temp = dwbaExList->GetListOfLines()->At(i)->GetName();
      if( temp.empty() || temp[0] == '/' ) continue;
      /// "30Si(d,p)31Si(1/2+ 0.000) ELAB= 20.000" (transfer); "d + 32Si" (elastic); "32Si(d,d)32Si(2+ 1.9) ..."
      const size_t c1 = line.find(')');
      const size_t o1 = line.find('(');
      const size_t o2 = c1 == std::string::npos ? std::string::npos : line.find('(', c1);
      std::string name = o2 == std::string::npos ? line.substr(0, line.find(' ')) : line.substr(0, o2);
      bool transferCh = false;
      if( o1 != std::string::npos && c1 != std::string::npos && c1 > o1 ){
        const std::string ab = line.substr(o1 + 1, c1 - o1 - 1);
        const size_t comma = ab.find(',');
        transferCh = comma != std::string::npos && ab.substr(0, comma) != ab.substr(comma + 1);
      }
      if( !transferCh ){ printf("  DWBA %2d | %-40s not a transfer: not used\n", i, line.c_str()); continue; }
      int j = -1;
      for( int k = 0; k < numTransfer; k++ ) if( name == transfer[k].GetReactionName().Data() ){ j = k; break; }
      if( j < 0 ){ printf("  DWBA %2d | %-40s not an enabled reaction of %s: not used\n", i, line.c_str(), basicConfig.c_str()); continue; }
      std::vector<std::string> tempStr = AnalysisLib::SplitStr(temp, " ");
      chans[j].push_back({i - 1, atof(tempStr[0].c_str()), atof(tempStr[1].c_str()), line});
    }

    std::vector<bool> chanUsed;
    for( int j = 0; j < numTransfer; j++ ){
      std::vector<EnergyLevel> & lv = transfer[j].GetExList()->ExList;
      std::vector<bool> used(chans[j].size(), false);
      double sumX = 0; int nMatch = 0;
      std::vector<double> dwbaX(lv.size(), 0);
      for( size_t k = 0; k < lv.size(); k++ ){
        int hit = -1, nHit = 0;
        for( size_t c = 0; c < chans[j].size(); c++ ){
          if( std::fabs(chans[j][c].Ex - lv[k].Ex) <= 0.0011 ){ hit = c; nHit++; }
        }
        if( nHit > 1 ){
          printf("\e[31m !!!!!! %s Ex = %.3f MeV: %d DWBA channels (different spin / orbital). Keep one in the DWBA file. Abort.\e[0m\n",
                 transfer[j].GetReactionName().Data(), lv[k].Ex, nHit);
          delete [] transfer; delete [] nominal; delete [] decay; delete [] useDWBA;
          return 1;
        }
        if( hit >= 0 ){
          used[hit] = true;
          dwbaFuncIndex[j][k] = chans[j][hit].func;
          dwbaX[k] = chans[j][hit].xsec;
          sumX += dwbaX[k]; nMatch++;
          dwbaReactList_Used.AddLine((chans[j][hit].line + " | " + std::to_string(j)).c_str());
          dwbaExList_Used.AddLine(dwbaExList->GetListOfLines()->At(chans[j][hit].func + 1)->GetName());
        }
      }
      for( size_t c = 0; c < chans[j].size(); c++ ){
        if( !used[c] ) printf("  %s: DWBA channel Ex = %.3f MeV is not a level in %s: not simulated\n",
                              transfer[j].GetReactionName().Data(), chans[j][c].Ex, basicConfig.c_str());
      }
      if( nMatch == 0 ) continue;
      useDWBA[j] = true;
      isDWBARun = true;
      const double mean = sumX / nMatch;
      for( size_t k = 0; k < lv.size(); k++ ){
        if( dwbaFuncIndex[j][k] >= 0 ){
          printf("  %s Ex = %.3f MeV: DWBA, xsec %.4g mb\n", transfer[j].GetReactionName().Data(), lv[k].Ex, dwbaX[k]);
          lv[k].xsec = dwbaX[k];
        }else{
          printf("  %s Ex = %.3f MeV: no DWBA channel: isotropic, xsec %.4g x mean DWBA %.4g mb\n",
                 transfer[j].GetReactionName().Data(), lv[k].Ex, lv[k].xsec, mean);
          lv[k].xsec *= mean;
        }
      }
    }

    if( !isDWBARun ){
      printf("\e[33m------- %s has no transfer channel for any level of %s: DWBA not applied (isotropic, \"weight\" numbers).\e[0m\n",
             ptolemyRoot.Data(), basicConfig.c_str());
    }else{
      for( int j = 0; j < numTransfer; j++ ){
        if( !useDWBA[j] && !reactionConfig.recoil[reactIdx[j]].isElastic && !transfer[j].GetExList()->ExList.empty() ){
          printf("\e[31m !!!!!! %s has no DWBA channel while other reactions have: its yield relative to theirs is unknown.\n"
                 "        Add its channels to the DWBA file, disable it, or simulate without DWBA. Abort.\e[0m\n",
                 transfer[j].GetReactionName().Data());
          delete [] transfer; delete [] nominal; delete [] decay; delete [] useDWBA;
          return 1;
        }
      }
    }

  }else{
    printf("------- no DWBA input. Use the ExList from %s\n", basicConfig.c_str()); 
  }

  std::vector<bool> listOfTransfer(numTransfer, false);
  std::vector<int> activeTransfer; /// reactions with at least one Ex; the event loop draws from these only

  for( int i = 0; i < numTransfer; i++){
    if( transfer[i].GetExList()->ExList.size() > 0 ){

      listOfTransfer[i] = true;
      if( !reactionConfig.recoil[reactIdx[i]].isElastic ) activeTransfer.push_back(i);   /// elastic: own events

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

  if( activeTransfer.empty() && elasticK.empty() ){
    printf("\e[31m !!!!!! no reaction has any excited state. Nothing to simulate. Abort.\e[0m\n");
    delete [] transfer; delete [] decay; delete [] useDWBA;
    return 1;
  }

  /// how often each reaction is generated: without DWBA, "weight" in config.jsonc; with DWBA, the
  /// reaction's cross-section (sum of xsec * SF over its levels, mb), and "weight" is not used
  std::vector<double> cumWeight;
  double totalWeight = 0;
  printf("----- reaction weights%s\n", isDWBARun ? " (DWBA cross-sections, mb; \"weight\" not used)" : "");
  for( int k : activeTransfer ){
    const Recoil & rc = reactionConfig.recoil[reactIdx[k]];
    double w = rc.weight;
    if( isDWBARun ){
      w = 0;
      for( const auto & lv : transfer[k].GetExList()->ExList ) w += lv.xsec * lv.SF;
    }
    if( !(w > 0) ){
      printf("\e[31m !!!!!! %s: weight %g is not > 0. Abort.\e[0m\n", rc.name.c_str(), w);
      delete [] transfer; delete [] decay; delete [] useDWBA;
      return 1;
    }
    totalWeight += w;
    cumWeight.push_back(totalWeight);
    printf("   %-20s %10.4g\n", rc.name.c_str(), w);
  }

  //*############################################# elastic channels: the thetaCM range that reaches the elum
  /// Scan the nominal reaction (config beam energy, on axis) in thetaCM steps of 0.05 deg (and in phiCM
  /// for the stub; the disk and the S1 are round), ignoring the arrays and the recoil detector, which only
  /// stop more. The range is widened to [0.8 x lowest, 1.2 x highest] for the beam spread, spot and target
  /// scattering (multiplicative: Rutherford is steep at small angles). Rutherford is sampled in it; sigma = its integral, so (elum hits / N) x sigma is the
  /// cross-section the elum sees, the number a luminosity needs.
  struct ElasticRun { int k; double thMin, thMax, A, sigma; long long n = 0, nHit = 0; };
  std::vector<ElasticRun> elasticRuns;
  for( int k : elasticK ){
    const Recoil & rc = reactionConfig.recoil[reactIdx[k]];
    TransferReaction tr;
    tr.SetReactionFromReactionConfigClass(reactionConfig, reactIdx[k]);
    tr.SetExB(0);
    tr.SetIncidentEnergyAngle(reactionConfig.beamEnergy, 0, 0);
    tr.CalReactionConstant();
    HELIOS hs;
    hs.SetDetectorGeometry(detGeoConfig, allowedArrays[k][0]);
    const int nPhi = elumGeo.type == ElumGeo::Stub ? 72 : 1;
    const double step = 0.05 * TMath::DegToRad();
    double lo = -1, hi = -1;
    for( int it = 1; it * step < TMath::Pi(); it++ ){
      const double th = it * step;
      for( int p = 0; p < nPhi; p++ ){
        tr.Event(th, TMath::TwoPi() * p / nPhi);
        hs.CalTrajectoryPara(tr.GetPb(), true);
        const trajectory o = hs.GetTrajectory_b();
        if( elum.CalHit(o.theta, o.phi, o.rho, detGeoConfig.BfieldSign) == Elum::Hit ){
          if( lo < 0 ) lo = th;
          hi = th;
          break;
        }
      }
    }
    if( lo < 0 ){
      printf("\e[33m----- elum: %s never reaches the elum (thetaCM scan): no elastic events.\e[0m\n", rc.name.c_str());
      continue;
    }
    ElasticRun run;
    run.k = k;
    run.thMin = std::max(0.01 * TMath::DegToRad(), 0.8 * (lo - step));
    run.thMax = std::min(179.99 * TMath::DegToRad(), 1.2 * (hi + step));
    run.A = Elum::RutherfordA(reactionConfig.beamZ, rc.targetZ, tr.GetCMTotalKE());
    run.sigma = Elum::RutherfordSigma(run.A, run.thMin, run.thMax);
    elasticRuns.push_back(run);
    printf("----- elum: %-20s thetaCM %.2f - %.2f deg reach it; Rutherford in %.2f - %.2f deg, %.4g mb (Ecm %.3f MeV)\n",
           rc.name.c_str(), lo * TMath::RadToDeg(), hi * TMath::RadToDeg(), run.thMin * TMath::RadToDeg(),
           run.thMax * TMath::RadToDeg(), run.sigma, tr.GetCMTotalKE());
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
  ///   ExCal_E    true event-by-event beam energy at the vertex, on axis (with an energy spread or target scattering)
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
  if( isTrueBeamDiff ){
    tree->Branch("ExCal_E",           &ExCal_E, "ExCal_E/D");
    tree->Branch("thetaCMCal_E", &thetaCMCal_E, "thetaCMCal_E/D");
  }
  if( isBeamOffset ){
    tree->Branch("ExCal_XY",           &ExCal_XY, "ExCal_XY/D");
    tree->Branch("thetaCMCal_XY", &thetaCMCal_XY, "thetaCMCal_XY/D");
    if( isTrueBeamDiff ){
      tree->Branch("ExCal_EXY",           &ExCal_EXY, "ExCal_EXY/D");
      tree->Branch("thetaCMCal_EXY", &thetaCMCal_EXY, "thetaCMCal_EXY/D");
    }
  }
  
  double depthUm = 0;        /// reaction depth in the target, um
  double KEAvertex = 0;      /// beam energy at the vertex, MeV/u
  double thetaVertex = 0;    /// beam angle at the vertex, mrad
  double TbLoss = 0, TBLoss = 0;   /// energy lost in the target by the light / heavy particle, MeV
  if( isScattering ){
    tree->Branch("depth",              &depthUm, "depth_um/D");
    tree->Branch("beamKEAvertex",    &KEAvertex, "beamKEAvertex/D");
    tree->Branch("beamThetaVertex", &thetaVertex, "beamThetaVertex_mrad/D");
    tree->Branch("TbLoss",              &TbLoss, "TbLoss/D");
    tree->Branch("TBLoss",              &TBLoss, "TBLoss/D");
  }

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
  

  /// elum: the light particle at the elum (Elum::CalHit), only with the elum enabled
  int elumHit = 0, elumRing = -1, elumSector = -1, elumPunch = 0;
  double xElum, yElum, rhoElum, zElum, eElum;
  if( isElum ){
    tree->Branch("elumHit",       &elumHit, "elumHit/I");          /// Elum::Code, see "elumHitMeaning"
    tree->Branch("xElum",           &xElum, "xElum/D");
    tree->Branch("yElum",           &yElum, "yElum/D");
    tree->Branch("rhoElum",       &rhoElum, "rhoElum/D");
    tree->Branch("zElum",           &zElum, "zElum/D");
    tree->Branch("elumRing",     &elumRing, "elumRing/I");          /// S1 only
    tree->Branch("elumSector", &elumSector, "elumSector/I");        /// S1 only
    tree->Branch("eElum",           &eElum, "eElum/D");             /// energy deposited in the Si, MeV
    tree->Branch("elumPunch",   &elumPunch, "elumPunch/I");         /// 1 = passed through the Si
    TMacro elumMeaning;
    for( int code : {1, -1, -2, -3, -4, -5} ) elumMeaning.AddLine(Form("%4d = %s", code, Elum::CodeMsg(code)));
    elumMeaning.AddLine("   0 = not tracked (Tb = TB = 0)");
    elumMeaning.Write("elumHitMeaning");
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
  
  //======= e-z lines of constant thetaCM (ideal detector), for drawing by hand
  ///  EZ_thetaCM: per reaction, TF1 "g_r<reaction>_th<deg>" for thetaCM = 0, 10, ..., 50 deg; x = z [mm], y = e [MeV]
  ///  (the old loop used its index as both thetaCM in degrees and reaction number)
  printf("++++ generate functions\n");
  TObjArray * gList = new TObjArray();
  gList->SetName("e-z lines of constant thetaCM");
  TString name;
  int nG = 0;
  for( int i = 0; i < numTransfer; i++){
    if( !listOfTransfer[i] ) continue;
    double mb = transfer[i].GetMass_b();
    double betaRect = transfer[i].GetReactionBeta();
    double gamma = transfer[i].GetReactionGamma();
    double slope = transfer[i].GetEZSlope(detGeoConfig.Bfield); /// MeV/mm
    for( int thDeg = 0; thDeg <= 50; thDeg += 10 ){
      name.Form("g_r%d_th%d", reactIdx[i], thDeg);
      TF1 * g = new TF1(name, "([0]*TMath::Sqrt([1]+[2]*x*x)+[5]*x)/([3]) - [4]", -1000, 1000);
      double thetacm = thDeg * TMath::DegToRad();
      double gS2 = TMath::Power(TMath::Sin(thetacm)*gamma,2);
      g->SetParameter(0, TMath::Cos(thetacm));
      g->SetParameter(1, mb*mb*(1-gS2));
      g->SetParameter(2, TMath::Power(slope/betaRect,2));
      g->SetParameter(3, 1-gS2);
      g->SetParameter(4, mb);
      g->SetParameter(5, -gS2*slope);
      g->SetNpx(1000);
      gList->Add(g);
      nG++;
    }
  }
  gList->Write("EZ_thetaCM", TObject::kSingleKey);
  printf(" %d constant thetaCM functions\n", nG);
  gList->Delete();
  delete gList;

  //--- e-z curve of each level with the finite detector distance, one per array the reaction can
  ///   reach (the distance differs between arrays): TGraph "fx_r<reaction>_ex<level>_a<array>"
  TObjArray * fxList = new TObjArray();
  std::vector<double> px, py;
  int numEx = 0;
  count = 0;
  for( int i = 0; i < numTransfer; i++ ){
    if( !listOfTransfer[i] ) continue;
    double mb = transfer[i].GetMass_b();
    double betaRect = transfer[i].GetReactionBeta();
    double gamma = transfer[i].GetReactionGamma();
    double slope = transfer[i].GetEZSlope(detGeoConfig.Bfield); /// MeV/mm

    for( size_t j = 0 ; j < transfer[i].GetExList()->ExList.size(); j++){
      numEx++;
      double Ex = transfer[i].GetExList()->ExList[j].Ex;
      double kbCM = transfer[i].CalkCM(Ex);
      double q = TMath::Sqrt(mb*mb + kbCM * kbCM );
      for( int arr : allowedArrays[i] ){
        double a = heliosArr[arr].GetDetRadius();
        px.clear();
        py.clear();
        for(int k = 0; k < 100; k++){
          double thetacm = TMath::Pi()/TMath::Log(100) * (TMath::Log(100) - TMath::Log(100-k)) ;//using log scale, for more point in small angle.
          double temp = TMath::TwoPi() * slope / betaRect / kbCM * a / TMath::Sin(thetacm);  /// = a / rho; a first-loop hit at distance a is short of a full turn by 2 asin(a / 2 rho)
          double pxTemp = betaRect /slope * (gamma * betaRect * q - gamma * kbCM * TMath::Cos(thetacm)) * (1 - TMath::ASin(temp/2)/TMath::Pi()) ;
          double pyTemp = gamma * q - mb - gamma * betaRect * kbCM * TMath::Cos(thetacm);
          if( TMath::IsNaN(pxTemp) || TMath::IsNaN(pyTemp) ) continue;
          px.push_back(pxTemp);
          py.push_back(pyTemp);
        }
        TGraph * fx = new TGraph(px.size(), px.data(), py.data());
        name.Form("fx_r%d_ex%ld_a%d", reactIdx[i], j, arr);
        fx->SetName(name);
        fx->SetLineColor(4);
        fxList->Add(fx);
        count ++;
      }
    }
  }
  fxList->Write("EZCurve", TObject::kSingleKey);
  printf(" %d levels, %d e-z finite-size detector curves\n", numEx, count);

  fxList->Delete();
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
  //     double pxTemp = betaRect /slope * (gamma * betaRect * q - gamma * kbCM[j] * TMath::Cos(thetacm)) * (1 - TMath::ASin(temp/2)/TMath::Pi());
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
  int numEvent = activeTransfer.empty() ? 0 : reactionConfig.numEvents;   /// only elastic channels: none
  int digitLen = TMath::Floor(TMath::Log10(std::max(numEvent, 1)));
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
  tree->Branch("beamTheta", &theta, "beamTheta/D");   /// polar angle of the beam, mrad
  double phiBeam = 0;
  tree->Branch("beamPhi", &phiBeam, "beamPhi/D");       /// azimuth of the beam direction, rad
  if( isBeamOffset ){
    tree->Branch("beamX", &vertexX, "beamX/D");
    tree->Branch("beamY", &vertexY, "beamY/D");
  }
  
  TF1 * angDist = nullptr;

  //*====================================================== calculate event
  /// One event of reaction rID: beam, vertex, reaction, target, decay, tracking; sets the branch
  /// variables (the caller fills the tree). elastic: thetaCM from Rutherford in [elThMin, elThMax] (rad).
  double elThMin = 0, elThMax = 0;
  auto simulateEvent = [&](bool elastic){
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
      /// beam direction: theta_mrad tilts the beam in the x-z plane, phi_mrad in the y-z plane;
      /// theta_sigma_mrad spreads it in BOTH planes (independent x' and y' Gaussians)
      double thetaX = reactionConfig.beamTheta, thetaY = reactionConfig.beamPhi;   /// mrad
      if( reactionConfig.beamThetaSigma != 0 ){
        thetaX = gRandom->Gaus(reactionConfig.beamTheta, reactionConfig.beamThetaSigma);
        thetaY = gRandom->Gaus(reactionConfig.beamPhi,   reactionConfig.beamThetaSigma);
      }
      phiBeam = 0;
      if( thetaY == 0 ){
        theta = thetaX;                 /// keeps the sign, phi = 0 (same as before for a fixed tilt)
      }else{
        double tx = TMath::Tan(thetaX * 1e-3), ty = TMath::Tan(thetaY * 1e-3);
        theta   = TMath::ATan(TMath::Sqrt(tx*tx + ty*ty)) * 1e3;
        phiBeam = TMath::ATan2(ty, tx);
      }
      /// beam spot: the vertex of this event. No draw without a spot width, so the random
      /// sequence is unchanged when the spot is off.
      if( reactionConfig.beamXSigma > 0 ) vertexX = gRandom->Gaus(reactionConfig.beamX, reactionConfig.beamXSigma);
      if( reactionConfig.beamYSigma > 0 ) vertexY = gRandom->Gaus(reactionConfig.beamY, reactionConfig.beamYSigma);
      if( isBeamOffset ) for( int a : allowedArrays[rID] ) heliosArr[a].SetBeamPosition(vertexX, vertexY);
  
      //==== the beam at the reaction vertex. theta is in mrad (config, tree); TransferReaction
      ///    takes radians (the old code passed mrad as radians, hidden while every config had 0)
      double depth = 0;                  /// reaction depth in the target, cm
      double thetaV = theta * 1e-3, phiV = phiBeam;
      KEAvertex = KEA;
      if( isScattering ){
        depth = reactionConfig.targetThickness * gRandom->Rndm();
        transfer[rID].SetIncidentEnergyAngle(KEA, thetaV, phiV);
        transfer[rID].CalReactionConstant();
        msA.SetTarget(reactionConfig.targetDensity, depth);
        TLorentzVector PAv = msA.Scattering(transfer[rID].GetPA());   /// energy loss + straggling to the vertex
        KEAvertex = msA.GetKE() / reactionConfig.beamA;
        if( PAv.P() > 0 ){ thetaV = PAv.Theta(); phiV = PAv.Phi(); }
      }
      depthUm = depth * 1e4;
      thetaVertex = thetaV * 1e3;
      transfer[rID].SetIncidentEnergyAngle(KEAvertex, thetaV, phiV);
      transfer[rID].CalReactionConstant();

      //==== Calculate thetaCM, phiCM
      if( elastic ){
        thetaCM = Elum::RutherfordSample(elThMin, elThMax, gRandom->Rndm());
      }else if( dwbaFuncIndex[rID][ExID] >= 0 ){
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

      //==== the light and heavy particle on their way out of the target (forward: the rest of the
      ///    thickness; backward: back through the depth), before the heavy recoil decays
      TbLoss = TBLoss = 0;
      if( isScattering ){
        const double t = reactionConfig.targetThickness;
        msb[rID].SetTarget(reactionConfig.targetDensity, Pb.Theta() < TMath::PiOver2() ? t - depth : depth);
        Pb = msb[rID].Scattering(Pb);
        TbLoss = msb[rID].GetKELoss();
        msB[rID].SetTarget(reactionConfig.targetDensity, PB.Theta() < TMath::PiOver2() ? t - depth : depth);
        PB = msB[rID].Scattering(PB);
        TBLoss = msB[rID].GetKELoss();
      }

    //======= Decay of particle-B
    int decayID = 0;
    decayTheta = TMath::QuietNaN();   /// stays NaN for a reaction without decay (was the previous event's)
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
    
    thetaCM = thetaCM * TMath::RadToDeg();   /// degrees in the tree, for every event (was left in rad when hit = -404)

    /// values that only exist when the particles are tracked: NaN / -1 unless set below. Without this,
    /// an event with hit = -404 carried every value of the previous event.
    {
      const double nan = TMath::QuietNaN();
      e = z = detX = z0 = t = rho = rhoArray = xArray = yArray = nan;
      rhoRecoil = tB = xRecoil = yRecoil = rhoB = nan;
      xElum = yElum = rhoElum = zElum = eElum = nan;
      elumHit = 0; elumRing = elumSector = -1; elumPunch = 0;
      xRecoil1 = yRecoil1 = rhoRecoil1 = xRecoil2 = yRecoil2 = rhoRecoil2 = nan;
      ExCal = thetaCMCal = nan;
      Td = rhoRecoil_d = xRecoil_d = yRecoil_d = nan;
      loop = detID = detRowID = -1;
    }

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
      detX = heliosArr[A].GetDetX() + 2 * ranX / heliosArr[A].GetArrayGeometry().detLength;  /// detX is in [-1, 1], ranX in mm
 
      z0 = orb_b.z0;
      t = orb_b.t;
      loop = orb_b.loop;
      detID = orb_b.detID;
      detRowID = orb_b.detRowID;
      rho = orb_b.rho;
      rhoArray = orb_b.R;
      
      xArray = orb_b.x;
      yArray = orb_b.y;
      
      //ELUM: stopped first by a downstream array it hits, or by the recoil detector it crosses
      if( isElum && Tb > 0 ){
        double zStop = TMath::QuietNaN();
        for( int a : allowedArrays[rID] ){
          const double za = heliosArr[a].GetTrajectory_b().z;
          if( codes[a] == 1 && za > 0 && !(zStop <= za) ) zStop = za;
        }
        const Auxillary aux = heliosArr[A].GetAuxGeometry();
        if( aux.detPos > 0 && !(zStop <= aux.detPos) ){
          const double rr = heliosArr[A].GetR(aux.detPos);
          if( aux.innerRadius <= rr && rr < aux.outerRadius ) zStop = aux.detPos;
        }
        elumHit = elum.CalHit(orb_b.theta, orb_b.phi, orb_b.rho, detGeoConfig.BfieldSign, vertexX, vertexY, zStop);
        xElum = elum.GetX(); yElum = elum.GetY(); rhoElum = elum.GetRho(); zElum = elum.GetZ();
        elumRing = elum.GetRing(); elumSector = elum.GetSector();
        if( elumHit == Elum::Hit ){
          bool punch = false;
          eElum = elum.Deposit(elumTab[rID], Tb, &punch);
          elumPunch = punch;
        }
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
        if( isTrueBeamDiff ){
          r = transfer[rID].CalExThetaCM(e, z, B, aR);
          ExCal_E = r.first; thetaCMCal_E = r.second;
        }
        if( isBeamOffset ){
          r = nominal[rID].CalExThetaCM(e, z, B, aR, detRowID, row, vertexX, vertexY);
          ExCal_XY = r.first; thetaCMCal_XY = r.second;
          if( isTrueBeamDiff ){
            r = transfer[rID].CalExThetaCM(e, z, B, aR, detRowID, row, vertexX, vertexY);
            ExCal_EXY = r.first; thetaCMCal_EXY = r.second;
          }
        }
      }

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
  };

  auto progress = [&](long long i, long long n){
    clock.Stop("timer");
    Double_t time = clock.GetRealTime("timer");
    clock.Start("timer");
    if ( !shown ) {
      if (fmod(time, 10) < 1 ){
        printf( "%10lld[%2d%%]| %8.2f sec | expect: %5.1f min \n", i, TMath::Nint((i+1)*100./n), time , n*time/(i+1)/60);
        fflush(stdout);                 // live progress when piped (Solaris sim from SolSim)
        shown = 1;
      }
    }else{
      if (fmod(time, 10) > 9 ){
        shown = 0;
      }
    }
  };

  count = 0;
  for( int i = 0; i < numEvent; i++){
    bool redoFlag = reactionConfig.isRedo;
    do{
      /// Draw only among reactions that have levels (elastic channels have their own events below).
      /// Weighted draw. With equal weights it consumes one Rndm() and picks the same reaction as
      /// the old uniform gRandom->Integer(n), so the random sequence is unchanged.
      {
        double u = gRandom->Rndm() * totalWeight;
        size_t pick = std::lower_bound(cumWeight.begin(), cumWeight.end(), u) - cumWeight.begin();
        if( pick >= cumWeight.size() ) pick = cumWeight.size() - 1;
        rID = activeTransfer[pick];
      }
      simulateEvent(false);
      if( hit == 1 ) count++;
      redoFlag = reactionConfig.isRedo && hit != 1;   /// redo until the light particle hits an array
    }while( redoFlag );
    tree->Fill();
    progress(i, numEvent);
  }

  //*====================================================== elastic channels of the elum
  /// "elum.events" events each, no redo; the counts and sigma go to the TMacro "elumElastic"
  for( ElasticRun & run : elasticRuns ){
    rID = run.k;
    elThMin = run.thMin; elThMax = run.thMax;
    run.n = elumGeo.events;
    printf("\e[32m#################################### elastic %s: %lld events\e[0m\n",
           reactionConfig.recoil[reactIdx[run.k]].name.c_str(), run.n);
    clock.Reset(); clock.Start("timer"); shown = false;
    for( long long i = 0; i < run.n; i++ ){
      simulateEvent(true);
      if( hit == 1 ) count++;
      if( elumHit == Elum::Hit ) run.nHit++;
      tree->Fill();
      progress(i, run.n);
    }
  }
  if( !elasticRuns.empty() ){
    TMacro elumElastic;
    elumElastic.AddLine("#rID  name  thetaCM_min_deg  thetaCM_max_deg  A_mb_sr  sigma_mb  events  elum_hits");
    printf("=============== elum, elastic: (hits / events) x sigma = the cross-section the elum sees\n");
    for( const ElasticRun & run : elasticRuns ){
      const std::string & nm = reactionConfig.recoil[reactIdx[run.k]].name;
      elumElastic.AddLine(Form("%d %s %.6g %.6g %.6g %.6g %lld %lld", reactIdx[run.k], nm.c_str(), run.thMin * TMath::RadToDeg(),
                               run.thMax * TMath::RadToDeg(), run.A, run.sigma, run.n, run.nHit));
      printf("   %-20s %lld / %lld hits x %.4g mb = %.4g mb\n", nm.c_str(), run.nHit, run.n, run.sigma,
             run.n > 0 ? run.sigma * run.nHit / run.n : 0.);
    }
    elumElastic.Write("elumElastic");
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

  return 0;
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

  if( Transfer( configFile, ptolemyRoot, saveFileName, seed) != 0 ) return 1;   /// aborted: say so to the caller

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

