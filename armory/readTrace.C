/// Step through the traces of a SolBuilder gen_runXXX.root (built with --trace save|fit), one per Enter.
///
///   root 'readTrace.C("../root_data/gen_run012.root")'                   every group, every ID
///   root 'readTrace.C("../root_data/gen_run012.root", "array", 0, 23)'   array IDs 0..23 only
///   root 'readTrace.C("../root_data/gen_run012.root", "", 0, 999, true)' only traces with a good fit
///
/// Keys: Enter = next, w = back one, q = quit. Reads through ClassGroup (armory/ClassGroup.h): the groups
/// and their kinds come from the file's TMacro "info". With --trace fit, the fit (amplitude, start, rise,
/// chi2) is shown and the start is marked; isGoodOnly skips traces whose fit is missing or whose start is
/// off the trace.

#include <TCanvas.h>
#include <TChain.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTreeReader.h>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "ClassGroup.h"

namespace readtrace {
/// Enter = next, w = back, q = quit; returns the key.
inline char Ask(){
  char s[80] = {0};
  if( fgets(s, sizeof s, stdin) == nullptr ) return 'q';
  return s[0];
}
}

void readTrace(TString fileName, TString group = "", int minID = 0, int maxID = 100000, bool isGoodOnly = false){

  TChain chain("gen_tree");
  if( chain.Add(fileName) == 0 || chain.GetEntries() <= 0 ){ printf("no gen_tree entries in %s\n", fileName.Data()); return; }
  std::vector<GenInfo> info;
  try{ info = GenInfo::Load(&chain); }
  catch( const std::exception & e ){ printf("%s\n", e.what()); return; }

  TTreeReader reader(&chain);
  std::vector<std::unique_ptr<ClassGroup>> groups;
  for( const std::string & g : info[0].GetAll("group") ){
    if( group.Length() && g != group.Data() ) continue;
    groups.emplace_back(new ClassGroup(reader, g));
    if( !groups.back()->HasTrace() ){ printf(" %s: no traces (built without --trace save|fit)\n", g.c_str()); groups.pop_back(); }
  }
  if( groups.empty() ){ printf("no group with traces%s in %s\n", group.Length() ? (" named " + std::string(group.Data())).c_str() : "", fileName.Data()); return; }

  const Long64_t nEntry = chain.GetEntries();
  printf("========== %lld entries; groups with traces:", nEntry);
  for( auto & g : groups ) printf(" %s%s", g->Prefix().c_str(), g->HasFit() ? " (fit)" : "");
  printf("\n");

  TCanvas * cRead = new TCanvas("cRead", "Read Trace", 0, 1500, 800, 300);
  cRead->SetGrid();
  gStyle->SetOptFit(0);
  TLine timeVLine;
  timeVLine.SetLineColor(4);
  TLatex text;
  text.SetNDC();
  text.SetTextFont(62);
  text.SetTextSize(0.06);
  text.SetTextColor(2);
  TGraph * gr = new TGraph();

  struct Pos { Long64_t ev; size_t g; int i; };
  std::vector<Pos> shown;            /// traces already shown, for "back"
  Pos p{0, 0, 0};
  while( p.ev < nEntry ){
    reader.SetEntry(p.ev);
    bool back = false;
    for( ; p.g < groups.size(); p.g++, p.i = 0 ){
      ClassGroup & G = *groups[p.g];
      const int row = G.TraceRowLength();
      for( ; p.i < G.N(); p.i++ ){
        const int i = p.i, id = G.ID(i);
        if( id < minID || id > maxID ) continue;
        const int n = TMath::Min(G.TraceLen(i), row);
        if( n <= 0 ) continue;

        double tStart = NAN;
        TString fitText;
        if( G.HasFit() ){
          const float A = G.TraceE(i);
          if( TMath::Finite(A) ){
            tStart = G.TraceT(i);
            fitText.Form("A %8.1f, start %6.1f, rise %6.2f | chi2/ndf %8.1f", A, G.TraceT(i), G.TraceRise(i), G.TraceChi2(i));
          }
          if( isGoodOnly && !(0 <= tStart && tStart < n) ) continue;
        }

        gr->Set(n);
        for( int s = 0; s < n; s++ ) gr->SetPoint(s, s, G.Trace(i, s));
        const int kd = G.Kd(i);
        const std::string kind = kd >= 0 && kd < G.NKind() ? G.KindName(kd) : "?";
        gr->SetTitle(Form("entry %lld, %s %s ID %d, E %.0f, length %d", p.ev, G.Prefix().c_str(), kind.c_str(), id, G.E(i), n));
        cRead->cd();
        gr->Draw("AL");
        if( TMath::Finite(tStart) ){
          timeVLine.DrawLine(tStart, TMath::MinElement(n, gr->GetY()), tStart, TMath::MaxElement(n, gr->GetY()));
          text.DrawText(0.11, 0.85, fitText.Data());
        }
        cRead->Update();
        gSystem->ProcessEvents();
        printf("entry %lld %s %s ID %d %s |(Enter = next, w = back, q = quit) ", p.ev, G.Prefix().c_str(), kind.c_str(), id, fitText.Data());
        shown.push_back(p);

        const char key = readtrace::Ask();
        if( key == 'q' ) return;
        if( key == 'w' && shown.size() >= 2 ){
          shown.pop_back();
          p = shown.back();
          shown.pop_back();
          back = true;
          break;
        }
      }
      if( back ) break;
    }
    if( back ) continue;
    p.ev++; p.g = 0; p.i = 0;
  }
}
