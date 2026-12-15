/// Step through the traces of a gen_runXXX.root, one trace per Enter (q = quit, w = back one).
///
///   root 'readTrace.C("root_data/gen_run012.root")'            all detectors
///   root 'readTrace.C("root_data/gen_run012.root", 0, 59)'     detID 0..59 only
///
/// Reads both layouts:
///   SolBuilder (--trace save|fit): traceCount, traceDetID[], traceLen[], trace[][N]; with --trace fit the
///     results w<name>, w<name>T, w<name>R, w<name>Chi2 are shown and the start time is marked.
///   GeneralSort (old): a TClonesArray of TGraph named "trace", the detID in each title ("id:NNN").
/// isGoodOnly (SolBuilder fit only): skip traces whose fit is missing or whose start is off the trace.

#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TClonesArray.h>
#include <TMath.h>
#include <TLatex.h>
#include <TLine.h>
#include <TF1.h>
#include <TMacro.h>
#include <TLeaf.h>
#include <TBranch.h>
#include <cstdio>
#include <string>
#include <vector>

namespace readtrace {

/// "type name for detID" from the TMacro "mapping" (Mapping.h text): detTypeName and detMaxID lines.
struct Types {
  std::vector<std::string> name;
  std::vector<int> maxID;
  int Index(int detID) const {
    for( size_t k = 0; k < maxID.size(); k++ ){
      int lo = k == 0 ? 0 : maxID[k-1];
      if( lo <= detID && detID < maxID[k] ) return (int) k;
    }
    return -1;
  }
  int Base(int k) const { return k == 0 ? 0 : maxID[k-1]; }
};

std::vector<std::string> Braced(const std::string & text, const std::string & key){
  std::vector<std::string> out;
  size_t p = text.find(key);
  if( p == std::string::npos ) return out;
  size_t a = text.find('{', p), b = text.find('}', a);
  if( a == std::string::npos || b == std::string::npos ) return out;
  std::string s = text.substr(a + 1, b - a - 1), cur;
  for( char c : s ){
    if( c == ',' ){ out.push_back(cur); cur.clear(); }
    else if( c != ' ' && c != '"' && c != '\t' ) cur += c;
  }
  if( !cur.empty() ) out.push_back(cur);
  return out;
}

Types ReadTypes(TFile * f){
  Types t;
  TMacro * m = (TMacro *) f->Get("mapping");
  if( m == nullptr ) return t;
  std::string text;
  TIter next(m->GetListOfLines());
  while( TObject * o = next() ){
    std::string line = o->GetName();
    size_t c = line.find("//");
    if( c != std::string::npos ) line.erase(c);
    text += line + "\n";
  }
  t.name = Braced(text, "detTypeName");
  for( auto & s : Braced(text, "detMaxID") ) t.maxID.push_back(atoi(s.c_str()));
  if( t.name.size() != t.maxID.size() ){ t.name.clear(); t.maxID.clear(); }
  return t;
}

/// Enter = next, w = back, q = quit; returns the key.
char Ask(){
  char s[80] = {0};
  if( fgets(s, sizeof s, stdin) == nullptr ) return 'q';
  return s[0];
}

}  // namespace readtrace

void readTrace(TString fileName, int minDetID = 0, int maxDetID = 1000, bool isGoodOnly = false){

  TFile * f1 = new TFile(fileName, "read");
  if( f1->IsZombie() ) return;
  TTree * tree = (TTree *) f1->Get("gen_tree");
  if( tree == nullptr ){ printf("no gen_tree in %s\n", fileName.Data()); return; }

  Long64_t nEntry = tree->GetEntries();
  printf("========== total Entry : %lld\n", nEntry);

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

  //======================================================== SolBuilder layout
  if( tree->GetBranch("traceCount") ){
    TLeaf * leaf = tree->GetLeaf("trace");
    const int rowLen = leaf ? leaf->GetLenStatic() : 0;
    std::vector<Int_t> detID(1), len(1), buf(rowLen);
    Int_t count = 0;
    tree->SetBranchStatus("*", 0);
    for( const char * b : {"traceCount", "traceDetID", "traceLen", "trace"} ) tree->SetBranchStatus(b, 1);
    tree->SetBranchAddress("traceCount", &count);

    readtrace::Types types = readtrace::ReadTypes(f1);
    const bool hasFit = !types.name.empty() && tree->GetBranch(("w" + types.name[0]).c_str());
    /// fit results: one array per type, sized from the branch
    std::vector<std::vector<Float_t>> wE(types.name.size()), wT(types.name.size()), wR(types.name.size()), wC(types.name.size());
    if( hasFit ){
      for( size_t k = 0; k < types.name.size(); k++ ){
        std::string w = "w" + types.name[k];
        TLeaf * l = tree->GetLeaf(w.c_str());
        if( l == nullptr ) continue;
        int n = l->GetLenStatic();
        wE[k].resize(n); wT[k].resize(n); wR[k].resize(n); wC[k].resize(n);
        for( auto p : { std::make_pair(w, &wE[k]), std::make_pair(w + "T", &wT[k]), std::make_pair(w + "R", &wR[k]), std::make_pair(w + "Chi2", &wC[k]) } ){
          tree->SetBranchStatus(p.first.c_str(), 1);
          tree->SetBranchAddress(p.first.c_str(), p.second->data());
        }
      }
    }

    TGraph * g = new TGraph();
    std::vector<std::pair<Long64_t, int>> shown;    /// (entry, trace) already shown, for "back"
    Long64_t ev = 0;
    int j = 0;
    while( ev < nEntry ){
      /// the arrays must hold this entry's traceCount rows before GetEntry fills them
      tree->GetBranch("traceCount")->GetEntry(ev);
      if( (int) detID.size() < count ){
        detID.resize(count); len.resize(count); buf.resize((size_t) count * rowLen);
      }
      tree->SetBranchAddress("traceDetID", detID.data());
      tree->SetBranchAddress("traceLen", len.data());
      tree->SetBranchAddress("trace", buf.data());
      tree->GetEntry(ev);

      bool back = false;
      for( ; j < count; j++ ){
        if( detID[j] < minDetID || detID[j] > maxDetID ) continue;
        const int n = TMath::Min(len[j], rowLen);
        g->Set(n);
        for( int k = 0; k < n; k++ ) g->SetPoint(k, k, buf[(size_t) j * rowLen + k]);
        g->SetTitle(Form("ev %lld, trace %d, detID %d, length %d", ev, j, detID[j], n));

        TString kTitle;
        double tStart = NAN;
        if( hasFit ){
          int k = types.Index(detID[j]);
          int slot = k < 0 ? -1 : detID[j] - types.Base(k);
          if( k >= 0 && slot >= 0 && slot < (int) wE[k].size() && TMath::Finite(wE[k][slot]) ){
            tStart = wT[k][slot];
            kTitle.Form("detID %d: A %8.1f, start %6.1f, rise %6.2f | chi2/ndf %8.1f", detID[j], wE[k][slot], wT[k][slot], wR[k][slot], wC[k][slot]);
          }else if( isGoodOnly ) continue;
          if( isGoodOnly && !(0 <= tStart && tStart < n) ) continue;
        }

        cRead->cd();
        g->Draw("AL");
        if( TMath::Finite(tStart) ){
          timeVLine.DrawLine(tStart, TMath::MinElement(n, g->GetY()), tStart, TMath::MaxElement(n, g->GetY()));
          text.DrawText(0.11, 0.85, kTitle.Data());
        }
        cRead->Update();
        gSystem->ProcessEvents();
        printf("ev %lld trace %d detID %d %s |(Enter = next, w = back, q = quit) ", ev, j, detID[j], kTitle.Data());
        shown.emplace_back(ev, j);

        char key = readtrace::Ask();
        if( key == 'q' ) return;
        if( key == 'w' && shown.size() >= 2 ){
          shown.pop_back();
          ev = shown.back().first;
          j = shown.back().second;
          shown.pop_back();
          back = true;
          break;
        }
      }
      if( back ) continue;
      ev++;
      j = 0;
    }
    return;
  }

  //======================================================== GeneralSort layout (TClonesArray of TGraph)
  TClonesArray * arr = new TClonesArray("TGraph");
  if( tree->SetBranchAddress("trace", &arr) < 0 ){ printf("no traces in %s\n", fileName.Data()); return; }
  for( Long64_t ev = 0; ev < nEntry; ev++ ){
    tree->GetEntry(ev);
    for( int j = 0; j < arr->GetEntriesFast(); j++ ){
      TGraph * g = (TGraph *) arr->At(j);
      TString title = g->GetTitle();
      int pos = title.Index("id:");
      int id = pos < 0 ? -1 : TString(title(pos + 3, title.Length())).Atoi();
      if( id < minDetID || id > maxDetID ) continue;
      cRead->cd();
      g->Draw("AL");
      TF1 * fit = (TF1 *) g->FindObject("gFit");
      if( fit ){
        double t = fit->GetParameter(1);
        timeVLine.DrawLine(t, TMath::MinElement(g->GetN(), g->GetY()), t, TMath::MaxElement(g->GetN(), g->GetY()));
      }
      cRead->Update();
      gSystem->ProcessEvents();
      printf("ev %lld %s |(Enter = next, q = quit) ", ev, title.Data());
      if( readtrace::Ask() == 'q' ) return;
    }
  }
}
