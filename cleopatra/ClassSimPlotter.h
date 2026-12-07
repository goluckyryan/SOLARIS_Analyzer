#ifndef SimPlotter_h
#define SimPlotter_h

#include <TTree.h>
#include <TH2F.h>
#include <TH1F.h>
#include <TString.h>
#include <TCanvas.h>
#include <TArc.h>
#include <TLegend.h>
#include <TF1.h>
#include <TLine.h>
#include <TLatex.h>
#include <TFile.h>
#include <TGraph.h>
#include <TObjArray.h>
#include <TVirtualPad.h>
#include <TMath.h>
#include <TMacro.h>
#include <TObjString.h>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>
#include <map>
#include "../cleopatra/ClassDetGeo.h"
#include "../cleopatra/ClassReactionConfig.h"
#include "../cleopatra/ClassIsotope.h"

enum plotID { pEZ,               /// 0
              pRecoilXY,         /// 1
              pRecoilXY1,        /// 2
              pRecoilXY2,        /// 3
              pRecoilRZ,         /// 4
              pRecoilRTR,        /// 5
              pTDiffZ,           /// 6
              pThetaCM,          /// 7
              pThetaCM_Z,        /// 8
              pExCal,            /// 9
              pRecoilRThetaCM,   /// 10
              pArrayXY,          /// 11
              pInfo,             /// 12
              pElumXY,           /// 13 elum hit position (disk, S1: x-y; stub: along z vs across)
              pElumE,            /// 14 energy deposited in the elum vs r (disk, S1) or z (stub)
              pElumThetaCM,      /// 15 thetaCM of the events that hit the elum
              pBeamXY,           /// 16 reaction vertex (beam spot)
              pExCalBudget,      /// 17 Ex resolution budget: ExCal(_E,_XY,_EXY) - Ex
              pHitID,            /// 18 hit codes of all events (why events miss the array)
              pEmpty };          /// 19

class Plotter{
public:
  Plotter(TTree * tree, short reactionID, std::string reactionName, DetGeo detGeo, std::vector<int> arrays, ExcitedEnergies exList, TString gate, std::vector<plotID> padPlotID);
  ~Plotter();

  void SetRanges(double zMin, double zMax, double eMax, double thetaCM_Max){
    this->zRange[0] = zMin;
    this->zRange[1] = zMax;
    this->eMax = eMax;
    this->thetaCM_Max = thetaCM_Max;
  }
  /// simChecker.jsonc "pExCal_option" (ExCal variants overlaid on pExCal), "kinematicLines", "exRange_MeV"
  void SetOptions(std::vector<std::string> exCalOptions, bool kinematicLines, bool exRangeAuto, double exMin, double exMax){
    this->exCalOptions = exCalOptions;
    this->kinematicLines = kinematicLines;
    this->exRangeAuto = exRangeAuto;
    this->exRange[0] = exMin;
    this->exRange[1] = exMax;
  }
  void SetCanvas( int colSize, int rowSize , int padSize, std::vector<plotID> padPlotID ){    
    cCheck = new TCanvas(Form("SimChecker-%d", rID), 
                         "Simulation Checker", 
                         200 * rID, 
                         200 * rID, 
                         padSize*colSize, 
                         padSize*rowSize);

    if(cCheck->GetShowEditor() ) cCheck->ToggleEditor();
    if(cCheck->GetShowToolBar() )cCheck->ToggleToolBar();
    cCheck->Divide(colSize,rowSize);

    numPad = colSize * rowSize;
  }

  void Plot();

private:

  TTree * tree;
  DetGeo detGeo;
  std::vector<int> arrays;   /// indices in detGeo.array that this reaction can reach
  double maxPerpDist;        /// largest detector distance among them, for the array x-y range
  std::string arrayNames;    /// e.g. "upstream @ -121 mm, downstream @ 500 mm"
  std::string reactionName;
  short rID;
  ExcitedEnergies exList;
  int numEx;
  TString gate;
  TString gateTrue;
  std::vector<plotID> padPlotID;

  double zRange[2];
  double eMax;
  double recoilOut;
  double recoilIn;
  double thetaCM_Max;
  std::vector<std::string> exCalOptions;
  bool kinematicLines = false;
  bool exRangeAuto = true;
  double exRange[2] = {0, 0};

  int numPad;
  TCanvas * cCheck;
  TH2F * hez;
  TH2F * hArrayXY;
  TH2F * heavyXY;
  TH1F ** hThetaCM;
  TH1F * hExCal;
  TH1F * hHit;
  TH2F * hRecoilXY1;
  TH2F * hRecoilXY2;
  TH2F * hTDiffZ;
  TH2F * hRecoilRThetaCM;
  TH2F * hRecoilRZ;
  TH2F * hRecoilRTR;
  TH2F * hThetaCM_Z;
  
  Isotope heavy;

  std::vector<double> FindRange(TString branch);
  void ElumPad(plotID pID);

}; 

Plotter::Plotter(TTree * tree, short reactionID, std::string reactionName, DetGeo detGeo, std::vector<int> arrays, ExcitedEnergies exList, TString gate, std::vector<plotID> padPlotID){
  this->tree = tree;
  this->rID = reactionID;
  this->reactionName = reactionName;
  this->exList = exList;
  numEx = this->exList.ExList.size();

  this->detGeo = detGeo;
  this->arrays = arrays;
  maxPerpDist = 0;
  arrayNames = "";
  for( int a : arrays ){
    maxPerpDist = TMath::Max(maxPerpDist, detGeo.array[a].detPerpDist);
    arrayNames += (arrayNames.empty() ? "" : ", ") + detGeo.array[a].name + Form(" @ %.0f mm", detGeo.array[a].firstPos);
  }

  /// the recoil detector and the extra planes are one shared set (aux[] holds the same in every entry)
  this->recoilOut = detGeo.aux[0].outerRadius;
  this->recoilIn = detGeo.aux[0].innerRadius;

  this->gate = gate;
  /// brackets: a gate with || must not leak other reactions in; an empty gate selects everything
  this->gateTrue = (gate.IsWhitespace() ? TString("1") : "(" + gate + ")") + Form(" && rID == %d", rID);

  this->padPlotID = padPlotID;

  cCheck = nullptr;
  hez = nullptr;
  hArrayXY = nullptr;
  heavyXY = nullptr;
  hThetaCM = nullptr;
  hExCal = nullptr;
  hHit = nullptr;
  hRecoilXY1 = nullptr;
  hRecoilXY2 = nullptr;
  hTDiffZ = nullptr;
  hRecoilRThetaCM = nullptr;
  hRecoilRZ = nullptr;
  hRecoilRTR = nullptr;
  hThetaCM_Z = nullptr;

  std::size_t pos1 = reactionName.find(")") + 1;
  std::size_t pos2 = reactionName.find(" ", pos1);
  std::string result = reactionName.substr(pos1, pos2 - pos1);

  pos1 = result.find("{") + 1;
  pos2 = result.find("}", pos1);

  std::string massHeavy = result.substr(pos1, pos2-pos1);
  std::string symHeavy = result.substr(pos2+1);

  heavy.SetIsoByName(massHeavy + symHeavy);

}

Plotter::~Plotter(){

  if( cCheck ) delete cCheck;
  if( hez ) delete hez;
  if( hArrayXY ) delete hArrayXY;
  if( heavyXY ) delete heavyXY;
  if( hExCal ) delete hExCal;
  if( hRecoilXY1 ) delete hRecoilXY1;
  if( hRecoilXY2 ) delete hRecoilXY2;
  if( hTDiffZ ) delete hTDiffZ;
  if( hRecoilRThetaCM ) delete hRecoilRThetaCM;
  if( hRecoilRZ ) delete hRecoilRZ;
  if( hRecoilRTR ) delete hRecoilRTR;
  if( hThetaCM_Z ) delete hThetaCM_Z;

  if(hThetaCM ){
    for( int i = 0; i < numEx; i++) delete hThetaCM[i];
    delete [] hThetaCM;
  }

}

inline void Plotter::Plot(){

  for( int i = 1; i <= numPad; i++ ){
    cCheck->cd(i);
    plotID  pID = padPlotID[i-1];

    //&======================================= 0 
    if( pID == pEZ){
      hez = new TH2F(Form("hez%d",rID), //need unqie name in root.
                     Form("e-z [gated] %s; z [mm]; e [MeV]", arrayNames.c_str()), 
                     400, zRange[0], zRange[1], 
                     400, 0, eMax);

      tree->Draw(Form("e:z>>hez%d", rID), gateTrue , "colz");
      if( kinematicLines ){
        /// the levels' e-z curves SimTransfer saved: TGraph "fx_r<reaction>_ex<level>_a<array>" in "EZCurve"
        TFile * f = tree->GetCurrentFile();
        TObjArray * fx = f ? (TObjArray *) f->Get("EZCurve") : nullptr;
        TString prefix = Form("fx_r%d_", rID);
        for( int k = 0; fx && k < fx->GetEntriesFast(); k++ ){
          TGraph * g = (TGraph *) fx->At(k);
          if( g && TString(g->GetName()).BeginsWith(prefix) ){ g->SetLineColor(kRed); g->SetLineWidth(1); g->Draw("L same"); }
        }
      }
    }

    //&======================================= 1
    if( pID == pRecoilXY  ){
      heavyXY = new TH2F(Form("heavyXY%d",rID), 
                           Form("RecoilXY [gated] @ %4.0f mm; X [mm]; Y [mm]", detGeo.aux[0].detPos ), 
                           400, -recoilOut, recoilOut, 
                           400, -recoilOut, recoilOut);
      tree->Draw(Form("yRecoil:xRecoil>>heavyXY%d", rID), gateTrue, "colz");
      
      // printf("%f, %f\n", recoilOut, recoilIn);
      TArc * detArc1 = new TArc(0, 0, recoilOut);
      detArc1->SetLineColor(kBlue-8);
      detArc1->SetFillStyle(0);
      detArc1->Draw("same");  
      TArc * detArc2 = new TArc(0, 0, recoilIn);
      detArc2->SetLineColor(kBlue-8);
      detArc2->SetFillStyle(0);
      detArc2->Draw("same");  
        
      // if( reactionConfig.beamX != 0. || reactionConfig.beamY != 0. ){
      //   TArc * arc = new TArc(reactionConfig.beamX, reactionConfig.beamY, 1);
      //   arc->SetLineColor(2);
      //   detArc1->SetFillStyle(0);
      //   arc->Draw("same");
      // }
    }

    //&======================================= 2
    if( pID == pThetaCM   ){
      hThetaCM = new TH1F *[numEx]; 
      TLegend * legend = new TLegend(0.8,0.2,0.99,0.8);
      double maxCount = 0;
      for( int h = 0; h < numEx; h++){
        hThetaCM[h] = new TH1F(Form("hThetaCM%d-%d", rID, h), Form("thetaCM [gated] (ExID=%d); thetaCM [deg]; count", h), 200, 0, thetaCM_Max);
        hThetaCM[h]->SetLineColor(h+1);
        hThetaCM[h]->SetFillColor(h+1);
        hThetaCM[h]->SetFillStyle(3000+h);
        tree->Draw(Form("thetaCM>>hThetaCM%d-%d", rID, h), gateTrue + Form("&& ExID==%d", h), "");
        legend->AddEntry(hThetaCM[h], Form("Ex=%5.1f MeV", exList.ExList[h].Ex));
        double max = hThetaCM[h]->GetMaximum();
        if( max > maxCount ) maxCount = max;
      }

      for( int h = 0; h < numEx; h++){
        hThetaCM[h]->GetYaxis()->SetRangeUser(1, maxCount * 1.2);
        if( h == 0 ) {
          hThetaCM[h]->Draw();
        }else{
          hThetaCM[h]->Draw("same");
        }
      }   
      legend->Draw();
    }

    //&======================================= 3
    if( pID == pExCal  ){
      double exMin = 9999;
      double exMax = -1;
      for( size_t k = 0 ; k < exList.ExList.size(); k++){
        double kuku = exList.ExList[k].Ex;
        if( kuku > exMax ) exMax = kuku;
        if( kuku < exMin ) exMin = kuku;
      }

      double exPadding = (exMax - exMin) < 1 ? 1 : (exMax - exMin) * 0.3;

      exMin = exMin - exPadding ;
      exMax = exMax + exPadding ;
      if( !exRangeAuto ){ exMin = exRange[0]; exMax = exRange[1]; }

      hExCal = new TH1F(Form("hExCal%d",rID),
                            Form("calculated Ex [gated]; Ex [MeV]; count / %.2f keV",  (exMax-exMin)/400.*1000),
                            400, exMin, exMax);
      tree->Draw(Form("ExCal>>hExCal%d", rID), gateTrue, "");

      /// "pExCal_option": ExCal variants overlaid on the same axis (the same colours as pExCalBudget);
      /// "fit": a Gaussian on each level's peak of every spectrum drawn, FWHM in the legend
      if( !exCalOptions.empty() ){
        bool doFit = false;
        for( const std::string & o : exCalOptions ) if( o == "fit" ) doFit = true;

        /// fit each level: window +- min(0.5 MeV, half the gap to the nearest level); returns ", FWHM a, b, c keV"
        auto fitPeaks = [&](TH1F * h, int col) -> std::string {
          std::string s;
          for( size_t k = 0; k < exList.ExList.size(); k++ ){
            double ex = exList.ExList[k].Ex, half = 0.5;
            for( size_t j = 0; j < exList.ExList.size(); j++ ){
              double gap = TMath::Abs(exList.ExList[j].Ex - ex);
              if( j != k && gap > 0 ) half = TMath::Min(half, gap / 2);
            }
            double a = ex - half, b = ex + half;
            std::string v = "-";
            if( h->Integral(h->FindBin(a), h->FindBin(b)) >= 10 ){
              h->GetXaxis()->SetRangeUser(a, b);
              double mean = h->GetMean(), rms = h->GetRMS(), top = h->GetMaximum();
              h->GetXaxis()->SetRange();
              TF1 * f = new TF1(Form("fit_%s_%zu", h->GetName(), k), "gaus", a, b);
              f->SetParameters(top, mean, rms > 0 ? rms : 0.01);
              if( h->Fit(f, "QRN0") == 0 && TMath::Abs(f->GetParameter(2)) < half ){
                v = Form("%.0f", 2.3548 * TMath::Abs(f->GetParameter(2)) * 1000);
                f->SetLineColor(col); f->SetLineWidth(1); f->SetLineStyle(2); f->SetNpx(200);
                f->Draw("same");
              }
            }
            s += (s.empty() ? "" : ", ") + v;
          }
          return ", FWHM " + s + " keV";
        };

        TLegend * leg = new TLegend(doFit ? 0.14 : 0.38, 0.70, 0.90, 0.90);
        leg->SetTextSize(doFit ? 0.025 : 0.03);
        double yTop = hExCal->GetMaximum();
        std::vector<TH1F*> hv;
        std::vector<std::string> labels;
        labels.push_back("ExCal (nominal, analysis)");
        for( const std::string & o : exCalOptions ){
          if( o == "fit" ) continue;
          std::string b = "ExCal_" + o;
          int col = (o == "E") ? kBlue : (o == "XY" ? kRed : kGreen+2);
          const char * what = (o == "E") ? "true beam E" : (o == "XY" ? "true vertex" : "true E + vertex");
          if( tree->GetBranch(b.c_str()) == nullptr ){
            const char * need = (o == "E") ? "beam E_sigma_MeVu > 0 or scattering"
                              : (o == "XY" ? "a beam offset or spot" : "both");
            hv.push_back(nullptr);
            labels.push_back(Form("%s: not in file (needs %s)", b.c_str(), need));
            continue;
          }
          TH1F * h = new TH1F(Form("hExCal%d_%s", rID, o.c_str()), "", 400, exMin, exMax);
          tree->Draw(Form("%s>>hExCal%d_%s", b.c_str(), rID, o.c_str()), gateTrue, "goff");
          h->SetLineColor(col);
          h->SetDirectory(0);
          labels.push_back(Form("%s (%s)", b.c_str(), what));
          yTop = TMath::Max(yTop, h->GetMaximum());
          hv.push_back(h);
        }
        hExCal->SetMaximum(yTop * 1.6);   /// headroom for the legend
        if( doFit ) labels[0] += fitPeaks(hExCal, kGray+2);
        leg->AddEntry(hExCal, labels[0].c_str(), "l");
        for( size_t i = 0; i < hv.size(); i++ ){
          if( hv[i] == nullptr ){ leg->AddEntry((TObject*) nullptr, labels[i+1].c_str(), ""); continue; }
          hv[i]->Draw("same");
          if( doFit ) labels[i+1] += fitPeaks(hv[i], hv[i]->GetLineColor());
          leg->AddEntry(hv[i], labels[i+1].c_str(), "l");
        }
        leg->Draw();
      }


      double Sn = heavy.CalSp(0,1);
      double Sp = heavy.CalSp(1,0);
      double Sa = heavy.CalSp2(4,2);
      double S2n = heavy.CalSp(0, 2);

      printf("======= Heavy recoil: %s \n", heavy.Name.c_str());
      printf("Sn  : %6.2f MeV/u \n", Sn);
      printf("Sp  : %6.2f MeV/u \n", Sp);
      printf("Sa  : %6.2f MeV/u \n", Sa);
      printf("S2n : %6.2f MeV/u \n", S2n);

      double yMax = hExCal->GetMaximum();
      TLatex * text = new TLatex();
      text->SetTextFont(82);
      text->SetTextSize(0.06);
      
      if(  Sn < exMax ) {TLine * lineSn  = new TLine(Sn,  0,  Sn, yMax); lineSn->SetLineColor(2);  lineSn->Draw("");      text->SetTextColor(2); text->DrawLatex(Sn,  yMax*0.9, "S_{n}");}
      if(  Sp < exMax ) {TLine * lineSp  = new TLine(Sp,  0,  Sp, yMax); lineSp->SetLineColor(4);  lineSp->Draw("same");  text->SetTextColor(4); text->DrawLatex(Sp,  yMax*0.9, "S_{p}");}
      if(  Sa < exMax ) {TLine * lineSa  = new TLine(Sa,  0,  Sa, yMax); lineSa->SetLineColor(6);  lineSa->Draw("same");  text->SetTextColor(6); text->DrawLatex(Sa,  yMax*0.9, "S_{a}");}
      if( S2n < exMax ) {TLine * lineS2n = new TLine(S2n, 0, S2n, yMax); lineS2n->SetLineColor(8); lineS2n->Draw("same"); text->SetTextColor(8); text->DrawLatex(S2n, yMax*0.9, "S_{2n}");}
      
    }

    //&======================================= 4
    if( pID == pArrayXY ){

      hArrayXY = new TH2F(Form("hArrayXY%d", rID), 
                              "Array-XY [gated]; X [mm]; Y [mm]", 
                              400, -maxPerpDist*1.5, maxPerpDist*1.5, 
                              400, -maxPerpDist*1.5, maxPerpDist*1.5);
      tree->Draw(Form("yArray:xArray>>hArrayXY%d", rID), gateTrue, "colz");
    }

    //&======================================= 5
    if( pID == pInfo ){
      TLatex text;
      text.SetNDC();
      text.SetTextFont(82);
      text.SetTextSize(0.06);
      text.SetTextColor(2);

      text.DrawLatex(0., 0.9, reactionName.c_str());
      text.DrawLatex(0., 0.8, detGeo.Bfield > 0 ? "out of plan" : "into plan");
      text.SetTextColor(1);
      text.DrawLatex(0., 0.7, "gate:");
      
      text.SetTextColor(2);
      //check gate text length, if > 30, break by "&&" 
      int ll = gate.Length();
      if( ll > 30 ) {
        std::vector<std::string> strList = AnalysisLib::SplitStr( (std::string) gate.Data(), "&&");
        for( int i = 0; i < strList.size(); i++){
          text.DrawLatex(0., 0.6 - 0.05*i, (TString) strList[i]);
        }
      }else{
        text.DrawLatex(0., 0.6, gate);
      }

      // if( reactionConfig.beamX != 0.0 || reactionConfig.beamY != 0.0 ){
      //   text.DrawLatex(0.0, 0.1, Form("Bema pos: (%4.1f, %4.1f) mm", reactionConfig.beamX, reactionConfig.beamY));
      // }
    }

    //&======================================= 6: elum pads, see ElumPad()
    if( pID == pElumXY || pID == pElumE || pID == pElumThetaCM ) ElumPad(pID);

    //&======================================= 7
    if( pID == pRecoilXY1       ){
      TH2F * hRecoilXY1 = new TH2F(Form("hRecoilXY1-%d", rID), 
                                   Form("RecoilXY-1 [gated] @ %4.0f mm; X [mm]; Y [mm]", detGeo.aux[0].detPos1 ), 
                                   400, -detGeo.aux[0].outerRadius, detGeo.aux[0].outerRadius, 
                                   400, -detGeo.aux[0].outerRadius, detGeo.aux[0].outerRadius);
      tree->Draw(Form("yRecoil1:xRecoil1>>hRecoilXY1-%d", rID), gateTrue, "colz");
    }

    //&======================================= 8
    if( pID == pRecoilXY2       ){
      hRecoilXY2 = new TH2F(Form("hRecoilXY2-%d", rID),
                                   Form("RecoilXY-2 [gated] @ %4.0f mm; X [mm]; Y [mm]", detGeo.aux[0].detPos2 ), 
                                  400, -detGeo.aux[0].outerRadius, detGeo.aux[0].outerRadius, 
                                  400, -detGeo.aux[0].outerRadius, detGeo.aux[0].outerRadius);
      tree->Draw(Form("yRecoil2:xRecoil2>>hRecoilXY2-%d", rID), gateTrue, "colz");
    }

    //&======================================= 9
    if( pID == pTDiffZ         ){
      std::vector<double> tDiffRange = FindRange("t-tB");
      hTDiffZ = new TH2F(Form("hTDiffZ%d", rID), 
                         "time(Array) - time(Recoil) vs Z [gated]; z [mm]; time diff [ns]", 
                         400, zRange[0], zRange[1],  
                         400, tDiffRange[0], tDiffRange[1]);
      tree->Draw(Form("t - tB : z >> hTDiffZ%d", rID), gateTrue, "colz");
    }

    //&======================================= 10
    if( pID == pRecoilRThetaCM ){
      hRecoilRThetaCM = new TH2F(Form("hRecoilRThetaCM%d", rID), 
                                 "RecoilR - thetaCM [gated]; thetaCM [deg]; RecoilR [mm]", 
                                 400, 0, 60, 
                                 400, 0, detGeo.aux[0].outerRadius);
      tree->Draw(Form("rhoRecoil:thetaCM>>hRecoilRThetaCM%d", rID), gateTrue, "colz");
    }

    //&======================================= 11
    if( pID == pRecoilRZ       ){
      hRecoilRZ = new TH2F(Form("hRecoilRZ%d", rID), 
                           "RecoilR - Z [gated]; z [mm]; RecoilR [mm]",  
                           400, zRange[0], zRange[1], 
                           400,0, detGeo.aux[0].outerRadius);
      tree->Draw(Form("rhoRecoil:z>>hRecoilRZ%d", rID), gateTrue, "colz");
    }

    //&======================================= 13
    if( pID == pRecoilRTR      ){
      std::vector<double> recoilERange =  FindRange("TB");
      hRecoilRTR = new TH2F(Form("hRecoilRTR%d", rID), 
                            "RecoilR - recoilE [gated]; recoil Energy [MeV]; RecoilR [mm]", 
                            500, recoilERange[0], recoilERange[1], 
                            500, 0, detGeo.aux[0].outerRadius);
      tree->Draw(Form("rhoRecoil:TB>>hRecoilRTR%d", rID), gateTrue, "colz");
    }

    //&======================================= 14
    if( pID == pThetaCM_Z      ){
      hThetaCM_Z = new TH2F(Form("hThetaCM_Z%d", rID),
                            "ThetaCM vs Z ; Z [mm]; thetaCM [deg]",
                            400, zRange[0], zRange[1], 
                            400, 0, thetaCM_Max);
      tree->Draw(Form("thetaCM:z>>hThetaCM_Z%d", rID), gateTrue,"col");
    }

    //&======================================= beam spot
    if( pID == pBeamXY ){
      if( tree->GetBranch("beamX") == nullptr ){
        TLatex text; text.SetNDC(); text.SetTextFont(82); text.SetTextSize(0.06);
        text.DrawLatex(0.05, 0.5, "beam on axis, no spot");
        text.DrawLatex(0.05, 0.4, "(beam x_mm, y_mm, *_sigma_mm = 0)");
      }else{
        TH2F * h = new TH2F(Form("hBeamXY%d", rID), "reaction vertex (beam spot) [gated]; x [mm]; y [mm]", 200, -10, 10, 200, -10, 10);
        tree->Draw(Form("beamY:beamX>>hBeamXY%d", rID), gateTrue, "colz");
        h->SetDirectory(0);
      }
    }

    //&======================================= Ex resolution budget
    if( pID == pExCalBudget ){
      /// residual (reconstructed - true Ex) for each reconstruction that exists in the tree;
      /// the legend gives its sigma: what each beam effect costs in Ex resolution
      const char * names[4]  = {"ExCal", "ExCal_E", "ExCal_XY", "ExCal_EXY"};
      const char * labels[4] = {"nominal (analysis)", "true beam E", "true vertex", "true E + vertex"};
      const int colors[4] = {kBlack, kBlue, kRed, kGreen+2};
      TLegend * legend = new TLegend(0.55, 0.65, 0.99, 0.9);
      double yMax = 0;
      std::vector<TH1F*> hs;
      for( int k = 0; k < 4; k++ ){
        if( tree->GetBranch(names[k]) == nullptr ) continue;
        TH1F * h = new TH1F(Form("hBudget%d_%d", rID, k), "Ex resolution budget [gated]; Ex_{rec} - Ex [MeV]; count", 200, -0.5, 0.5);
        tree->Draw(Form("%s - Ex>>hBudget%d_%d", names[k], rID, k), gateTrue, "goff");
        h->SetLineColor(colors[k]);
        h->SetDirectory(0);
        legend->AddEntry(h, Form("%s: #sigma = %.0f keV", labels[k], h->GetStdDev() * 1000), "l");
        yMax = TMath::Max(yMax, h->GetMaximum());
        hs.push_back(h);
      }
      for( size_t k = 0; k < hs.size(); k++ ){
        hs[k]->SetMaximum(yMax * 1.2);
        hs[k]->Draw(k == 0 ? "" : "same");
      }
      legend->Draw();
    }

    //&======================================= hit codes
    if( pID == pHitID ){
      /// every event of this reaction (not gated: the gate usually asks for hit == 1), log y. The meaning
      /// of each code: the "hitMeaning" text SimTransfer writes (HELIOS::AcceptanceCodeToMsg), "-404" here
      std::vector<std::pair<int, std::string>> codes = {{-404, "no kinetic energy (kinematically forbidden)"}};
      TFile * f = tree->GetCurrentFile();
      TMacro * hm = f ? (TMacro *) f->Get("hitMeaning") : nullptr;
      if( hm ){
        TIter next(hm->GetListOfLines());
        while( TObjString * l = (TObjString *) next() ){
          int code; char msg[256] = "";
          if( sscanf(l->GetString().Data(), " %d = %255[^\n]", &code, msg) >= 1 ) codes.push_back({code, msg});
        }
      }else{
        for( int code = -15; code <= 1; code++ ) codes.push_back({code, ""});
      }
      /// one pass over the reaction's events; every code present gets a bar (no meaning known: "?")
      std::map<int, std::string> meaning(codes.begin(), codes.end());
      std::map<int, Long64_t> count;
      if( tree->GetEstimate() <= tree->GetEntries() ) tree->SetEstimate(tree->GetEntries() + 1);
      Long64_t tot = tree->Draw("hit", Form("rID == %d", rID), "goff");
      for( Long64_t e = 0; e < tot; e++ ) count[(int) TMath::Nint(tree->GetV1()[e])]++;
      std::vector<std::pair<int, Long64_t>> seen(count.begin(), count.end());
      std::vector<std::string> whats;
      for( const auto & c : seen ) whats.push_back(meaning.count(c.first) && !meaning[c.first].empty() ? meaning[c.first] : "?");
      int nb = TMath::Max((int) seen.size(), 1);
      hHit = new TH1F(Form("hHit%d", rID), "hit codes [all events]; ; count", nb, 0, nb);
      for( size_t k = 0; k < seen.size(); k++ ){
        hHit->SetBinContent(k + 1, seen[k].second);
        hHit->GetXaxis()->SetBinLabel(k + 1, Form("%d", seen[k].first));
      }
      hHit->SetDirectory(0);
      hHit->SetFillColor(kAzure - 9);
      hHit->SetMinimum(0.5);
      /// room above the bars for the list of meanings: on log y, top = max x 10^(rows / 3 + 1)
      hHit->SetMaximum(TMath::Max(hHit->GetMaximum(), 1.) * TMath::Power(10., seen.size() / 3. + 1));
      gPad->SetLogy();
      hHit->Draw("hist");
      TLatex text; text.SetNDC(); text.SetTextFont(42); text.SetTextSize(0.03);
      for( size_t k = 0; k < seen.size(); k++ ){
        text.DrawLatex(0.14, 0.86 - 0.04 * k, Form("%4d: %s (%.1f%%)", seen[k].first, whats[k].c_str(),
                                                    tot ? 100. * seen[k].second / tot : 0.));
      }
    }

  }///===== end of pad loop

  cCheck->Update();
}

/// The elum pads (greatPlan.md S8). Gate: the events of this reaction that hit the elum (elumHit == 1),
/// not the pad gate: the elum is read on its own, whatever the array saw.
inline void Plotter::ElumPad(plotID pID){
  TLatex text; text.SetNDC(); text.SetTextFont(82); text.SetTextSize(0.05);
  const ElumGeo & g = detGeo.elum;
  if( !g.enable || tree->GetBranch("elumHit") == nullptr ){
    text.DrawLatex(0.05, 0.5, "elum not enabled");
    text.DrawLatex(0.05, 0.4, "(\"elum\" in config.jsonc \"detectors\")");
    return;
  }
  const TString cut = Form("elumHit == 1 && rID == %d", rID);
  const bool stub = g.type == ElumGeo::Stub;
  const double c0 = TMath::Cos(g.phi * TMath::DegToRad()), s0 = TMath::Sin(g.phi * TMath::DegToRad());
  const TString across = Form("(-xElum * %.10g + yElum * %.10g)", s0, c0);   /// stub: across the detector
  const double rMax = g.type == ElumGeo::Disk ? std::max(g.radius, g.blockerOuterR) * 1.2 : g.outerR * 1.2;
  const TString where = stub ? Form("stub @ z %.0f - %.0f mm", g.pos, g.pos + g.length) : Form("%s @ %.0f mm", g.typeName.c_str(), g.pos);

  if( pID == pElumXY ){
    TH2F * h;
    if( stub ){
      h = new TH2F(Form("hElumXY%d", rID), Form("elum hits, %s; z [mm]; across [mm]", where.Data()),
                   200, g.pos, g.pos + g.length, 100, -g.width * 0.6, g.width * 0.6);
      tree->Draw(across + Form(":zElum>>hElumXY%d", rID), cut, "colz");
    }else{
      h = new TH2F(Form("hElumXY%d", rID), Form("elum hits, %s; x [mm]; y [mm]", where.Data()), 400, -rMax, rMax, 400, -rMax, rMax);
      tree->Draw(Form("yElum:xElum>>hElumXY%d", rID), cut, "colz");
      const double rs[3] = { g.type == ElumGeo::Disk ? g.radius : g.innerR, g.type == ElumGeo::Disk ? 0 : g.outerR, g.blockerOuterR };
      for( int k = 0; k < 3; k++ ){
        if( rs[k] <= 0 ) continue;
        TArc * a = new TArc(0, 0, rs[k]);
        a->SetFillStyle(0); a->SetLineColor(k == 2 ? kGray + 1 : kBlue - 8); if( k == 2 ) a->SetLineStyle(2);
        a->Draw("same");
      }
    }
    h->SetDirectory(0);
  }

  if( pID == pElumE ){
    if( tree->GetEstimate() <= tree->GetEntries() ) tree->SetEstimate(tree->GetEntries() + 1);
    Long64_t ne = tree->Draw("eElum", cut, "goff");
    double eTop = ne > 0 ? TMath::MaxElement(ne, tree->GetV1()) * 1.1 : 1;
    if( !(eTop > 0) ) eTop = 1;
    TH2F * h = stub ? new TH2F(Form("hElumE%d", rID), Form("elum deposited energy, %s; z [mm]; E_{dep} [MeV]", where.Data()),
                                200, g.pos, g.pos + g.length, 200, 0, eTop)
                    : new TH2F(Form("hElumE%d", rID), Form("elum deposited energy, %s; r [mm]; E_{dep} [MeV]", where.Data()),
                                200, 0, rMax, 200, 0, eTop);
    tree->Draw(Form("eElum:%s>>hElumE%d", stub ? "zElum" : "rhoElum", rID), cut, "colz");
    h->SetDirectory(0);
    text.SetTextSize(0.04);
    text.DrawLatex(0.15, 0.85, Form("%.0f um Si; punch-through: %lld", g.thickness, tree->GetEntries(cut + " && elumPunch == 1")));
  }

  if( pID == pElumThetaCM ){
    if( tree->GetEstimate() <= tree->GetEntries() ) tree->SetEstimate(tree->GetEntries() + 1);
    Long64_t n = tree->Draw("thetaCM", cut, "goff");
    double top = n > 0 ? std::min(180., 5. * std::ceil(TMath::MaxElement(n, tree->GetV1()) / 5. + 1e-9)) : 50.;
    TH1F * h = new TH1F(Form("hElumThetaCM%d", rID), "#theta_{CM} of the elum hits; #theta_{CM} [deg]; count", 200, 0, top);
    tree->Draw(Form("thetaCM>>hElumThetaCM%d", rID), cut, "");
    h->SetDirectory(0);
    /// elastic channel: the cross-section the elum sees, from SimTransfer's "elumElastic"
    TFile * f = tree->GetCurrentFile();
    TMacro * m = f ? (TMacro *) f->Get("elumElastic") : nullptr;
    text.SetTextSize(0.04);
    text.DrawLatex(0.15, 0.85, Form("%lld hits", n));
    TIter next(m ? m->GetListOfLines() : nullptr);
    while( m ){
      TObjString * l = (TObjString *) next();
      if( !l ) break;
      int r; char nm[128]; double t1, t2, A, sig; long long N, nh;
      if( sscanf(l->GetString().Data(), "%d %127s %lf %lf %lf %lf %lld %lld", &r, nm, &t1, &t2, &A, &sig, &N, &nh) == 8 && r == rID ){
        text.DrawLatex(0.15, 0.79, Form("Rutherford %.1f - %.1f deg: %.4g mb", t1, t2, sig));
        text.DrawLatex(0.15, 0.73, Form("elum sees %lld / %lld x #sigma = %.4g mb", nh, N, N > 0 ? sig * nh / N : 0.));
      }
    }
  }
}

std::vector<double> Plotter::FindRange(TString branch){

  /// {min, max} of the branch for the gated events; {0, 1} when nothing passes the gate
  tree->Draw(Form("%s>>temp1", branch.Data()), gateTrue, "goff");
  TH1F * temp1 = (TH1F *) gROOT->FindObjectAny("temp1");

  std::vector<double> output = {0, 1};
  if( temp1 != nullptr){
    if( temp1->GetEntries() > 0 ) output = { temp1->GetXaxis()->GetXmin(), temp1->GetXaxis()->GetXmax() };
    delete temp1;
  }
  return output;
}


#endif