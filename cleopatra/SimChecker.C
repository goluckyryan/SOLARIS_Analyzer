#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TROOT.h>
#include <TObjArray.h>
#include <TStyle.h>
#include <TH2F.h>
#include <TH1F.h>
#include <TF1.h>
#include <TArc.h>
#include <TMath.h>
#include <TLine.h>
#include <TSpectrum.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TMacro.h>
#include <TObjArray.h>
#include <fstream>
#include <TCutG.h>
#include "../cleopatra/AnalysisLib.h"
#include "../cleopatra/ClassConfig.h"
#include "../cleopatra/ClassIsotope.h"
#include "../cleopatra/ClassTransfer.h"
#include "../cleopatra/ClassSimPlotter.h"
#include <vector>

plotID StringToPlotID(TString str, bool * ok = nullptr);

void SimChecker(TString filename = "transfer.root",
                TString configFile = "../working/simChecker.jsonc",
                Int_t padSize = 500,
                bool outputCanvas = false){

  printf("=================================================================\n");
  printf("====================       Simulate Checker    ==================\n");
  printf("=================================================================\n");   

  TFile * file = new TFile(filename, "read");
  TTree * tree = (TTree*) file->Get("tree");

  //*================= Get reactions and Ex
  TMacro * ListOfReactions = (TMacro *) file->FindObjectAny("ListOfReactions");
  const short numReact = ListOfReactions->GetListOfLines()->GetEntries();

  printf(">>>>> %d reactions found.\n", numReact);

  /// each line: "<index in config.jsonc reactions> | <LaTeX name>"; the tree's rID is that index
  std::vector<std::string> reactionList(numReact);
  std::vector<int> reactionIndex(numReact);
  for( int i = 0; i < numReact; i++ ){
    std::string haha = ListOfReactions->GetListOfLines()->At(i)->GetName();
    std::vector<std::string> kaka = AnalysisLib::SplitStr(haha, "|");
    reactionIndex[i] = atoi(kaka[0].c_str());
    reactionList[i]= kaka[1];
  }
  auto PositionOf = [&](int configIndex){
    for( int i = 0; i < numReact; i++ ) if( reactionIndex[i] == configIndex ) return i;
    return -1;
  };

  std::vector<ExcitedEnergies> reactEx(numReact); //2-D array [i][j] = i-reaction, j-Ex
  TMacro * AllExList = (TMacro *) file->FindObjectAny("AllExList");

  TMacro * ExID_ReactID_List = (TMacro *) file->FindObjectAny("ExID_ReactID_List");
  const short numEx = ExID_ReactID_List->GetListOfLines()->GetEntries()-1;
  
  for( int i = 1; i <= numEx; i++){
    std::string haha = ExID_ReactID_List->GetListOfLines()->At(i)->GetName();
    std::vector<std::string> kaka = AnalysisLib::SplitStr(haha, " ");
    
    std::string dudu = AllExList->GetListOfLines()->At(i)->GetName();
    std::vector<std::string> dada = AnalysisLib::SplitStr(dudu, " ");
    
    short rID = PositionOf(atoi(kaka[1].c_str()));
    if( rID < 0 ) continue;
    reactEx[rID].Add(atof(dada[0].c_str()), 
                     atof(dada[1].c_str()), 
                     atof(dada[2].c_str()),
                     atof(dada[3].c_str()));
  }

  for( int i = 0; i < numReact; i++ ){
    printf("=========== %s\n", reactionList[i].c_str());
    reactEx[i].Print();
  }

  //*================== the config that made this file
  Config cfg;
  try{
    cfg = Config::LoadMacro((TMacro *) file->FindObjectAny("config"), std::string(filename.Data()) + ":config");
  }catch( const jsonc::Error & e ){
    printf("\e[31m !!!!!! %s\e[0m\n", e.what());
    return;
  }
  DetGeo detGeo = cfg.detGeo;
  detGeo.Print(true);

  /// the arrays each reaction can reach: enabled and on its "side" (as in SimTransfer)
  std::vector<std::vector<int>> reactArrays(numReact);
  for( int i = 0; i < numReact; i++ ){
    const std::string & side = cfg.reaction.recoil[reactionIndex[i]].side;
    for( size_t a = 0; a < detGeo.array.size(); a++ ){
      const Array & arr = detGeo.array[a];
      if( arr.enable && (side == "both" || (side == "upstream" && arr.firstPos < 0) || (side == "downstream" && arr.firstPos > 0)) ) reactArrays[i].push_back(a);
    }
  }

  //*================== Get EZ-curve
  TObjArray * ezList = (TObjArray *) file->FindObjectAny("EZCurve");

  //*================== Get thetaCM = 0
  TObjArray * thetaCM0List = (TObjArray *) file->FindObjectAny("thetaCM_Z");

  //^################################################ Find e-range, z-range

  std::vector<std::vector<double>> zRange(numReact, std::vector<double>(2));
  std::vector<double> eMax(numReact);
  
  int count = 0;
  for( int i = 0; i < numReact; i++ ){
    /// z-range over all the arrays the reaction can reach
    zRange[i][0] =  1e9;
    zRange[i][1] = -1e9;
    for( int a : reactArrays[i] ){
      zRange[i][0] = TMath::Min(zRange[i][0], detGeo.array[a].zMin - 50);
      zRange[i][1] = TMath::Max(zRange[i][1], detGeo.array[a].zMax + 50);
    }

    eMax[i] = -1;
    for( size_t j = 0; j < reactEx[i].ExList.size() ; j ++){
      TGraph * func = (TGraph *) ezList->At(count);
      double aaa = func->Eval(zRange[i][1]);
      // printf(" xxxxxxxxxxxx %d, %d | %d %.3f\n", i, j, count, aaa);
      if( aaa > eMax[i] ) eMax[i] = aaa; 
      count++;
    }

    eMax[i] = TMath::Ceil( eMax[i] * 1.1 );
  }

  // for( int i = 0; i < numReact; i++ ){
  //   printf(" %d | eMax : %.2f, zRange : %.2f, %.2f \n", i, eMax[i], zRange[i][0], zRange[i][1]);
  // }

  //^################################################ plot settings: simChecker.jsonc
  TString gate;
  std::vector<plotID> padPlotID;
  float elumMax = 60;
  float thetaCMMax = 60;
  int rowCount = 0;
  int colCount = 0;
  try{
    jsonc::json root = jsonc::ParseFile(configFile.Data());
    configcheck::Obj top(root, "", configFile.Data());
    if( top.Str("type") != "simChecker" ) top.FailKey("type", "is \"" + top.Str("type") + "\", SimChecker needs a \"simChecker\" file");

    const jsonc::json & canvas = top.Array("canvas");
    if( canvas.empty() ) top.FailKey("canvas", "needs at least one row");
    for( size_t r = 0; r < canvas.size(); r++ ){
      if( !canvas[r].is_array() || canvas[r].empty() ) top.FailKey("canvas[" + std::to_string(r) + "]", "must be a non-empty row [ \"pEZ\", ... ]");
      if( (int) canvas[r].size() > colCount ) colCount = canvas[r].size();
    }
    rowCount = canvas.size();
    for( size_t r = 0; r < canvas.size(); r++ ){
      for( int c = 0; c < colCount; c++ ){
        if( c >= (int) canvas[r].size() ){ padPlotID.push_back(plotID::pEmpty); continue; }  /// short rows are padded
        const jsonc::json & name = canvas[r][c];
        std::string where = "canvas[" + std::to_string(r) + "][" + std::to_string(c) + "]";
        if( !name.is_string() ) top.FailKey(where, "must be a plot name string");
        bool ok = true;
        plotID id = StringToPlotID(name.get<std::string>().c_str(), &ok);
        if( !ok ) top.FailKey(where, "\"" + name.get<std::string>() + "\" is not a plot name (see the list at the top of the file)");
        padPlotID.push_back(id);
      }
    }
    gate       = top.Str("gate", "hit == 1").c_str();
    elumMax    = top.Num("elumMax_mm", 60);
    thetaCMMax = top.Num("thetaCMMax_deg", 60);
    top.Done();
  }catch( const jsonc::Error & e ){
    printf("\e[31m !!!!!! %s\e[0m\n", e.what());
    return;
  }

  gStyle->SetOptStat("");
  gStyle->SetStatY(0.9);
  gStyle->SetStatX(0.9);
  gStyle->SetStatW(0.4);
  gStyle->SetStatH(0.2);
  gStyle->SetLabelSize(0.05, "XY");
  gStyle->SetTitleFontSize(0.1);

  printf(" Canvas division | col : %d, row : %d \n", colCount, rowCount);
  count = 0;
  for( int i = 0; i < rowCount; i++){
    for( int j = 0; j < colCount; j++){
      printf("%6d", padPlotID[count]);
      count++;
    }
    printf("\n");
  }

  printf("Gate : %s \n", gate.Data());
  printf("elum Max : %.2f mm\n", elumMax);
  printf("thetaCM Max : %.2f deg\n", thetaCMMax);

  printf("#####################################################\n");

  Plotter ** plotter = new Plotter*[numReact];
  
  for( int i = 0; i < numReact; i++){
    plotter[i] = new Plotter(tree, reactionIndex[i], reactionList[i], detGeo, reactArrays[i], reactEx[i], gate, padPlotID);
    plotter[i]->SetRanges(zRange[i][0], zRange[i][1], eMax[i], elumMax, thetaCMMax);
    plotter[i]->SetCanvas(colCount, rowCount, 500, padPlotID);
    plotter[i]->Plot();

  }

  return;

}


plotID StringToPlotID(TString str, bool * ok){
  if( ok ) *ok = true;

  if( str == "pEZ")              return plotID::pEZ;              /// 0
  if( str == "pRecoilXY")        return plotID::pRecoilXY;        /// 1
  if( str == "pThetaCM" )        return plotID::pThetaCM;         /// 2
  if( str == "pExCal" )          return plotID::pExCal;           /// 3
  if( str == "pArrayXY" )        return plotID::pArrayXY;         /// 4
  if( str == "pInfo" )           return plotID::pInfo;            /// 5
  if( str == "pElum1XY" )        return plotID::pElum1XY;         /// 6
  if( str == "pRecoilXY1" )      return plotID::pRecoilXY1;       /// 7
  if( str == "pRecoilXY2" )      return plotID::pRecoilXY2;       /// 8
  if( str == "pTDiffZ" )         return plotID::pTDiffZ;          /// 9
  if( str == "pRecoilRThetaCM" ) return plotID::pRecoilRThetaCM;  /// 10
  if( str == "pRecoilRZ" )       return plotID::pRecoilRZ;        /// 11
  if( str == "pEElum1R" )        return plotID::pEElum1R;         /// 12
  if( str == "pRecoilRTR" )      return plotID::pRecoilRTR;       /// 13
  if( str == "pThetaCM_Z" )      return plotID::pThetaCM_Z;       /// 14
  if( str == "pElum1RThetaCM" )  return plotID::pElum1RThetaCM;   /// 15
  if( str == "pBeamXY" )         return plotID::pBeamXY;          /// 16
  if( str == "pExCalBudget" )    return plotID::pExCalBudget;     /// 17
  if( str == "pEmpty" )          return plotID::pEmpty ;          /// 18

  if( ok ) *ok = false;
  return plotID::pEmpty;
}