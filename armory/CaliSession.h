#ifndef CaliSession_H
#define CaliSession_H

/// The calibration sessions of the array (greatPlan 5.2), on gen_runXXX.root files: run the steps, review
/// and fix at the ROOT prompt, then save. Compiled into armory/libSolMonitor.so; started by armory/Cali.C
/// (`Solaris cali e|xf RUNS`, or the panel's Calibration group). Run from working/: the files go there.
///
///   StartCali("a.root,b.root", "mode=e,source=228Th,threshold=0.05")    /// e gain: alpha-source runs
///   StartCali("c.root,d.root", "mode=xf,eTag=228Th")                    /// xf-xn, xf+xn = e, x-scale: any runs
///
/// mode=e   the e gain match to a source's lines (ClassCali step 1) -> correction_e_<source>.dat
///          options: source=NAME (CaliRef::Sources(); default 228Th), threshold= sigma= (peak search: fraction
///          of the tallest, bins; default 0.05, 4)
/// mode=xf  xf-xn (every event: xf/e against xn/e), xf + xn = e, x-scale (steps 2 - 4) -> correction_xf_xn.dat,
///          correction_xfxn_e.dat, correction_scaleX.dat. None needs the e gain (x uses the raw e); it only
///          sets the energy cut: eTag=T loads correction_e_<T>.dat, then minE= is in MeV (default 1.5); without
///          it minE= is in raw channels (default 5 % of the raw e range)
/// both:    bins=N (raw e histogram; default 2000; at most N: each bin is a whole number of ADC channels, so
///          N and emax are rounded to fit), emax=CH (its top; default from the data), entries=N,
///          corrDir=D (default here), png=DIR (batch: the canvases go there), batch, save (batch: write the files;
///          save=xfxn+x: only those steps' files),
///          config=F (default config.jsonc): the canvas layout, one canvas per enabled detectors.arrays entry,
///          rowDet rows x size of relPos_mm columns, its detIDs from firstDetID (rows = sides, columns =
///          positions); without a readable config, one canvas with a near-square grid
///
/// At the prompt (the steps of the session's mode):
///   show("e")  show("xfxn")  show("xfxne")  show("x")     review: the calibrated histograms of a step
///   redo(7, "e", "threshold=0.02")    redo(7, "e", "peaks=1210 1480 1630")    redo(7, "e", "tol=0.005")
///   redo(7, "xfxn", "minE=2,nsigma=2")  redo(7, "xfxne", "nsigma=2.5")
///   redo(7, "x", "peak=-0.9")         redo(7, "x", "threshold=0.3,width=0.04")
///                                     a channel again with other settings, its later steps recomputed
///   skip(7)  unskip(7)                the identity for detector 7 (not calibrated), or back
///   summary()                         the table; failed channels in yellow
///   save()                            the files of the mode (a file replaced is kept as .prev)
///   save("xfxn")  save("xfxne")  save("x")  save("e")
///                                     one step's file only: each step is saved on its own

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TFile.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TTreeReader.h"

#include "ClassCali.h"
#include "../cleopatra/Jsonc.h"

namespace caliDetail {
  inline std::vector<std::string> Split(const std::string & s, const char * seps = ","){
    std::vector<std::string> out;
    std::string cur;
    for( char c : s ){
      if( std::string(seps).find(c) != std::string::npos ){ if( !cur.empty() ) out.push_back(cur); cur.clear(); }
      else cur += c;
    }
    if( !cur.empty() ) out.push_back(cur);
    for( auto & t : out ){
      while( !t.empty() && t.front() == ' ' ) t.erase(t.begin());
      while( !t.empty() && t.back() == ' ' ) t.pop_back();
    }
    return out;
  }
  /// "a=1,b=x y" -> {a: 1, b: "x y"}; a word without = -> {word: ""}
  inline std::map<std::string, std::string> Options(const std::string & s){
    std::map<std::string, std::string> m;
    for( auto & t : Split(s) ){
      const size_t eq = t.find('=');
      m[t.substr(0, eq)] = eq == std::string::npos ? "" : t.substr(eq + 1);
    }
    return m;
  }
  inline int StepOf(const std::string & s){
    if( s == "e" || s == "gain" ) return ClassCali::kStepE;
    if( s == "xfxn" || s == "xf-xn" ) return ClassCali::kStepXfXn;
    if( s == "xfxne" || s == "xf+xn=e" ) return ClassCali::kStepXfXnE;
    if( s == "x" || s == "scalex" || s == "x-scale" ) return ClassCali::kStepX;
    return -1;
  }
}

class CaliSession {
public:
  //--- settings (options)
  std::string mode = "", source = "228Th", eTag = "", corrDir = "", pngDir = "", configFile = "config.jsonc";
  double threshold = 0.05, sigma = 4, eMax = 0, minE = NAN;
  int bins = 2000;
  long long entries = -1;
  bool batch = false, saveFiles = false;
  std::string saveSteps = "";      /// save=a+b: the steps written in batch ("" = all of the mode)

  bool Setup(const std::string & files, const std::string & options){
    for( auto & kv : caliDetail::Options(options) ){
      const std::string & k = kv.first, & v = kv.second;
      if( k == "mode" ) mode = v;
      else if( k == "source" ) source = v;
      else if( k == "threshold" ) threshold = atof(v.c_str());
      else if( k == "sigma" ) sigma = atof(v.c_str());
      else if( k == "eTag" ) eTag = v == "none" ? "" : v;
      else if( k == "minE" ) minE = atof(v.c_str());
      else if( k == "bins" ) bins = atoi(v.c_str());
      else if( k == "emax" ) eMax = atof(v.c_str());
      else if( k == "entries" ) entries = atoll(v.c_str());
      else if( k == "corrDir" ) corrDir = v;
      else if( k == "png" ) pngDir = v;
      else if( k == "config" ) configFile = v;
      else if( k == "batch" ) batch = true;
      else if( k == "save" ){ saveFiles = true; saveSteps = v; }
      else { printf("\033[31m Cali: unknown option \"%s\"\033[m (mode= source= threshold= sigma= eTag= minE= bins= emax= entries= corrDir= png= config= batch save)\n", k.c_str()); return false; }
    }
    /// batch = the option only: ROOT without a display (gROOT->IsBatch()) still gives a session at the prompt
    if( mode != "e" && mode != "xf" ){ printf("\033[31m Cali: mode=e (e gain, alpha runs) or mode=xf (xf-xn, xf+xn=e, x-scale; any runs)\033[m\n"); return false; }
    if( mode == "e" ){
      try{
        ref = CaliRef::Source(source);
      }catch( const std::exception & e ){
        printf("\033[31m Cali: %s\033[m\n", e.what());
        return false;
      }
    }else if( !eTag.empty() ){
      gainFile = corrFile::Path(corrDir, "correction_e_" + eTag + ".dat");
      if( gSystem->AccessPathName(gainFile.c_str()) ){ printf("\033[31m Cali: eTag %s: no %s\033[m\n", eTag.c_str(), gainFile.c_str()); return false; }
    }
    chain.reset(new TChain("gen_tree"));
    for( auto & f : caliDetail::Split(files) ){
      if( gSystem->AccessPathName(f.c_str()) ){ printf("\033[33m Cali: %s not found: skipped\033[m\n", f.c_str()); continue; }
      chain->Add(f.c_str());
      runFiles.push_back(f);
    }
    if( chain->GetEntries() <= 0 ){ printf("\033[31m Cali: no entries\033[m\n"); return false; }
    reader.reset(new TTreeReader(chain.get()));
    try{
      arr.reset(new ClassArray(*reader, "array"));
    }catch( const std::exception & e ){
      printf("\033[31m Cali: %s\033[m\n", e.what());
      return false;
    }
    if( !arr->Present() || arr->NDet() <= 0 ){ printf("\033[31m Cali: no array branches in the tree\033[m\n"); return false; }
    return true;
  }

  /// fill, then the steps of the mode on every channel
  bool Run(){
    const int nCh = arr->NDet();
    if( bins <= 0 ){ printf("\033[31m Cali: bins must be > 0\033[m\n"); return false; }
    if( !(eMax > 0) ) eMax = AutoEMax();
    /// the raw e is an integer ADC value: each bin holds the same whole number of channels, edges on the
    /// half-integers (a 1.65-channel bin holds 1 or 2 values in turn, a comb TSpectrum takes for peaks)
    const int width = std::max(1, (int) std::ceil(eMax / bins));
    bins = (int) std::ceil(eMax / width);
    eMax = (double) bins * width;
    printf("=================== Cali %s: %zu file(s), %lld entries, %d array channels, raw e 0 - %.0f in %d bins of %d ch\n",
           mode == "e" ? "e gain" : "xf-xn, xf+xn=e, x-scale", runFiles.size(), chain->GetEntries(), nCh, eMax, bins, width);
    fflush(stdout);                                /// the panel shows the progress (a pipe is block buffered)
    cal.reset(new ClassCali(nCh, bins, -0.5, eMax - 0.5, "cali"));
    cal->SetPanels(ArrayPanels());
    if( CaliFillArray(*reader, *arr, *cal, entries) <= 0 ){ printf("\033[31m Cali: no Simple() array hits\033[m\n"); return false; }
    if( mode == "e" ){
      printf("e gain match to %s (%zu lines): peaks threshold %g, sigma %g bins\n", source.c_str(), ref.levels.size(), threshold, sigma);
      cal->FindPeaks(threshold, sigma, ClassCali::kGaus);
      printf("   %d / %d channels matched\n", cal->Match(ref), nCh);
    }else{
      const char * unit = "ch (raw e)";
      if( !gainFile.empty() ){
        cal->LoadGain(gainFile);
        if( std::isnan(minE) ) minE = 1.5;            /// Cali_scale_x.C's cut
        unit = "MeV";
        printf("energy cut with the gain of %s\n", gainFile.c_str());
      }else if( std::isnan(minE) ){
        minE = 0.05 * eMax;
      }
      printf("1. xf - xn: every event with e > %g %s, xf/e against xn/e\n", minE, unit);
      fflush(stdout);
      printf("   %d channels\n", cal->MatchXnToXfRatio(minE));
      printf("2. xf + xn = e\n   %d channels\n", cal->MatchXfXnToE());
      fflush(stdout);
      printf("3. x-scale: e > %g %s\n   %d channels\n", minE, unit, cal->ScaleX(minE));
    }
    cal->PrintSummary();
    return true;
  }

  /// the steps of this session's mode
  bool HasStep(int s) const { return mode == "e" ? s == ClassCali::kStepE : (s >= ClassCali::kStepXfXn && s <= ClassCali::kStepX); }
  std::vector<std::string> Steps() const { return mode == "e" ? std::vector<std::string>{"e"} : std::vector<std::string>{"xfxn", "xfxne", "x"}; }

  //--- review
  void Show(const std::string & step){
    if( !cal ) return;
    const int s = caliDetail::StepOf(step);
    if( s < 0 ){ printf("show(\"e\" | \"xfxn\" | \"xfxne\" | \"x\")\n"); return; }
    if( !HasStep(s) ){ printf("\033[33m Cali: \"%s\" is not a step of this session (%s)\033[m\n", step.c_str(), StepList().c_str()); return; }
    if( gROOT->IsBatch() && !batch ){ printf(" Cali: no display: show() draws nothing\n"); return; }
    if( s == ClassCali::kStepE ){ cal->DrawECal(); cal->DrawGain(); }
    else if( s == ClassCali::kStepXfXn ) cal->DrawXfXn();
    else if( s == ClassCali::kStepXfXnE ) cal->DrawXfXnE();
    else cal->DrawScaleX();
    shown[s] = true;
  }

  //--- fix one channel
  void Redo(int ch, const std::string & step, const std::string & options){
    if( !cal ) return;
    if( ch < 0 || ch >= cal->NCh() ){ printf("\033[31m redo: detector %d: 0 - %d\033[m\n", ch, cal->NCh() - 1); return; }
    const int s = caliDetail::StepOf(step);
    if( s < 0 || !HasStep(s) ){ printf("\033[31m redo: step \"%s\": this session has %s\033[m\n", step.c_str(), StepList().c_str()); return; }
    auto o = caliDetail::Options(options);
    auto num = [&](const char * k){ return o.count(k) ? atof(o[k].c_str()) : NAN; };
    static const std::map<int, std::vector<std::string>> known = {
      {ClassCali::kStepE, {"threshold", "sigma", "peaks", "tol"}}, {ClassCali::kStepXfXn, {"minE", "nsigma"}},
      {ClassCali::kStepXfXnE, {"nsigma"}}, {ClassCali::kStepX, {"peak", "threshold", "width"}}};
    const auto & keys = known.at(s);
    for( auto & kv : o ){
      if( std::find(keys.begin(), keys.end(), kv.first) == keys.end() ){
        std::string list;
        for( auto & k : keys ) list += " " + k + "=";
        printf("\033[31m redo: \"%s\" is not an option of step %s (%s )\033[m\n", kv.first.c_str(), step.c_str(), list.c_str());
        return;
      }
    }
    if( cal->Skipped(ch) ) Unskip(ch);
    if( s == ClassCali::kStepE ){
      if( o.count("peaks") ){
        std::vector<double> p;
        for( auto & w : caliDetail::Split(o["peaks"], " ;") ) p.push_back(atof(w.c_str()));
        cal->SetPeaks(ch, p);
      }else{
        cal->FindPeaksCh(ch, num("threshold"), num("sigma"), ClassCali::kGaus);
      }
      cal->MatchCh(ch, num("tol"));
    }else if( s == ClassCali::kStepXfXn ){
      cal->MatchXnToXfRatioCh(ch, num("minE"), num("nsigma"));
      cal->Redo(ch, ClassCali::kStepXfXnE);
    }else if( s == ClassCali::kStepXfXnE ){
      cal->MatchXfXnToECh(ch, num("nsigma"));
      cal->Redo(ch, ClassCali::kStepX);
    }else{
      if( o.count("peak") ) cal->ScaleXAt(ch, num("peak"), num("width"));
      else cal->ScaleXCh(ch, num("threshold"), num("width"));
    }
    cal->PrintCh(ch);
    Refresh(ch, s);
  }
  void Skip(int ch, bool skip){
    if( !cal ) return;
    if( ch < 0 || ch >= cal->NCh() ){ printf("\033[31m skip: detector %d: 0 - %d\033[m\n", ch, cal->NCh() - 1); return; }
    if( skip ) cal->Skip(ch, true);
    else Unskip(ch);
    cal->PrintCh(ch);
    for( int s = 0; s < 4; s++ ) if( shown[s] ) Show(std::vector<std::string>{"e", "xfxn", "xfxne", "x"}[s]);
  }
  void Summary(){ if( cal ) cal->PrintSummary(); }
  /// keepPrev: a replaced file is kept as <name>.prev; false (the panel's Save): overwritten, old .prev deleted.
  /// step: "" = every file of the mode; else one step's file only ("e" | "xfxn" | "xfxne" | "x"), or several
  /// joined by '+' ("xfxn+x"): each step is saved on its own.
  std::vector<std::string> Save(bool keepPrev = true, const std::string & step = ""){
    if( !cal ) return {};
    std::vector<int> steps;
    if( step.empty() ){
      steps.push_back(-1);
    }else{
      for( auto & t : caliDetail::Split(step, "+ ") ){
        const int s = caliDetail::StepOf(t);
        if( s < 0 || !HasStep(s) || !cal->StepDone(s) ){
          printf("\033[31m Cali: save(\"%s\"): not a step of this session (%s); nothing written\033[m\n", t.c_str(), StepList().c_str());
          return {};
        }
        steps.push_back(s);
      }
    }
    std::vector<std::string> out;
    for( int s : steps ){
      const auto bad = cal->Failed(s);
      if( !bad.empty() ){
        std::string list;
        for( int c : bad ) list += " " + std::to_string(c);
        const std::string what = s < 0 ? "step" : std::string("step ") + StepName(s);
        printf("\033[1;33m Cali: channel(s)%s have a failed %s: the identity is written for it (redo, or skip to say so)\033[m\n",
               list.c_str(), what.c_str());
      }
      /// mode e: the e file only (no step 2 - 4 run); xf: no tag, so not the e file
      for( auto & f : cal->Save("e", corrDir, keepPrev, s) ) out.push_back(f);
    }
    return out;
  }
  static const char * StepName(int s){
    switch( s ){ case ClassCali::kStepE: return "e"; case ClassCali::kStepXfXn: return "xfxn";
                 case ClassCali::kStepXfXnE: return "xfxne"; case ClassCali::kStepX: return "x"; default: return ""; }
  }
  /// batch: the review canvases of the mode to PNG in pngDir
  void SavePNG(){
    if( pngDir.empty() || !cal ) return;
    gSystem->mkdir(pngDir.c_str(), true);
    std::vector<TCanvas *> cs;
    auto add = [&](const std::vector<TCanvas *> & v){ cs.insert(cs.end(), v.begin(), v.end()); };
    if( mode == "e" ){ add(cal->DrawPeaks()); add(cal->DrawECal()); cs.push_back(cal->DrawGain()); }
    else { add(cal->DrawXfXn()); add(cal->DrawXfXnE()); add(cal->DrawScaleX()); }
    for( TCanvas * c : cs ) c->SaveAs((pngDir + "/" + c->GetName() + ".png").c_str());   /// cali_<what>[_<array>].png
    printf(" Cali: %zu PNGs in %s\n", cs.size(), pngDir.c_str());
  }

  /// the canvas layout from configFile's enabled detectors.arrays (ClassCali::SetPanels); {} = one square canvas.
  /// Reads only that block, so a problem elsewhere in the config does not stop a calibration.
  std::vector<ClassCali::Panel> ArrayPanels() const {
    std::vector<ClassCali::Panel> out;
    try{
      const jsonc::json root = jsonc::ParseFile(configFile);
      const jsonc::json & arrs = root.at("detectors").at("arrays");
      for( size_t i = 0; i < arrs.size(); i++ ){
        const jsonc::json & a = arrs[i];
        if( !a.value("enabled", true) ) continue;
        ClassCali::Panel p;
        p.name  = a.value("name", "array" + std::to_string(i));
        p.first = a.at("firstDetID").get<int>();
        p.rows  = a.at("rowDet").get<int>();
        p.cols  = (int) a.at("relPos_mm").size();
        if( p.first < 0 || p.rows <= 0 || p.cols <= 0 ) throw std::runtime_error("array \"" + p.name + "\": firstDetID, rowDet or relPos_mm");
        out.push_back(p);
      }
    }catch( const std::exception & e ){
      printf("\033[33m Cali: canvas layout: %s; one canvas, square grid\033[m\n", e.what());
      return {};
    }
    for( auto & p : out ) printf(" Cali: canvas \"%s\": detIDs %d - %d, %d rows (sides) x %d columns (positions)\n",
                                p.name.c_str(), p.first, p.first + p.rows * p.cols - 1, p.rows, p.cols);
    return out;
  }

  ClassCali * Cali(){ return cal.get(); }
  bool Batch() const { return batch; }
  std::string StepList() const {
    std::string out;
    for( auto & t : Steps() ) out += (out.empty() ? "" : ", ") + t;
    return out;
  }

private:
  /// the raw e of the top line + 15 %: the 99.5 % point of the first 200 k Simple() e hits
  double AutoEMax(){
    std::vector<float> e;
    reader->Restart();
    long long n = 0;
    while( reader->Next() && n < 200000 ){
      for( auto & d : arr->Detectors() ) if( d.Simple() ){ const double v = d.Best().E(); if( v > 0 ) e.push_back(v); }
      n++;
    }
    reader->Restart();
    if( e.empty() ) return 65536;
    std::sort(e.begin(), e.end());
    return std::ceil(1.15 * e[(size_t) (0.995 * (e.size() - 1))]);
  }
  /// back from skip: Skip() cleared the channel's gain, so a loaded one is loaded again first
  void Unskip(int ch){
    if( !gainFile.empty() ) cal->LoadGain(gainFile);
    cal->Skip(ch, false);
  }
  void Refresh(int ch, int step){
    if( batch || gROOT->IsBatch() ) return;
    for( int s = 0; s < 4; s++ ) if( shown[s] ) Show(std::vector<std::string>{"e", "xfxn", "xfxne", "x"}[s]);
    cal->DrawCh(ch, step);
  }

  CaliRef ref;
  std::string gainFile;
  std::vector<std::string> runFiles;
  std::unique_ptr<TChain> chain;
  std::unique_ptr<TTreeReader> reader;
  std::unique_ptr<ClassArray> arr;
  std::unique_ptr<ClassCali> cal;
  bool shown[4] = {false, false, false, false};
};

inline CaliSession * gCali = nullptr;

/// the session: fill + the steps of the mode; interactive: the first review shown, the prompt commands
/// printed; batch: PNGs (png=), the files when "save", then the caller quits
inline CaliSession * StartCali(const std::string & files, const std::string & options){
  delete gCali;
  gCali = new CaliSession();
  if( !gCali->Setup(files, options) || !gCali->Run() ){ delete gCali; gCali = nullptr; fflush(stdout); return nullptr; }
  if( gCali->Batch() ){
    gCali->SavePNG();
    if( gCali->saveFiles ) gCali->Save(true, gCali->saveSteps);
    fflush(stdout);
    return gCali;
  }
  const bool e = gCali->mode == "e";
  if( gROOT->IsBatch() ) printf("\033[33m Cali: no display: the canvases are not shown (the prompt commands work)\033[m\n");
  else gCali->Show(e ? "e" : "xfxn");
  printf("------------------- Cali: review, fix, save -------------------\n");
  if( e ) printf("  show(\"e\")   redo(7, \"e\", \"threshold=0.02\")   redo(7, \"e\", \"peaks=1210 1480 1630\")\n");
  else printf("  show(\"xfxn\")  show(\"xfxne\")  show(\"x\")   redo(7, \"xfxn\", \"minE=2\")   redo(7, \"x\", \"peak=-0.9\")\n");
  printf("  skip(7)  unskip(7)  summary()  save()%s\n", e ? "" : "   save(\"xfxn\")  save(\"xfxne\")  save(\"x\")   (each step on its own)");
  fflush(stdout);                                  /// a pipe (the panel) is block buffered: show the prompt's text now
  return gCali;
}

//--- the prompt commands (each flushes: through a pipe the output would wait for the buffer to fill)
inline void show(const char * step = "e"){ if( gCali ) gCali->Show(step); fflush(stdout); }
inline void redo(int det, const char * step = "e", const char * options = ""){ if( gCali ) gCali->Redo(det, step, options); fflush(stdout); }
inline void skip(int det){ if( gCali ) gCali->Skip(det, true); fflush(stdout); }
inline void unskip(int det){ if( gCali ) gCali->Skip(det, false); fflush(stdout); }
inline void summary(){ if( gCali ) gCali->Summary(); fflush(stdout); }
inline void save(bool keepPrev = true){ if( gCali ) gCali->Save(keepPrev); fflush(stdout); }
/// one step's file only ("e" | "xfxn" | "xfxne" | "x", or "xfxn+x"): each step is saved on its own
inline void save(const char * step, bool keepPrev = true){ if( gCali ) gCali->Save(keepPrev, step); fflush(stdout); }

#endif
