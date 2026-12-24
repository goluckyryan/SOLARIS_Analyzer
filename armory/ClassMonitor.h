#ifndef ClassMonitor_H
#define ClassMonitor_H

/// The Monitor engine (greatPlan Phase 7a): histograms, filling and canvases for SolBuilder's gen_tree.
/// Common to every experiment branch (B5): working/Monitor.C keeps only the hooks (extra histograms and
/// filling), then calls StartMonitor(). `Solaris monitor` loads libSolMonitor.so (this header compiled once, SolMonitor.cpp)
/// and runs Monitor.C interpreted, so an edit of Monitor.C needs no compilation. By hand, from working/
/// (ACLiC; or interpreted after gSystem->Load("../armory/libSolMonitor.so")):
///
///   root -l 'Monitor.C+("42")'                         one run: ../root_data/gen_run042.root
///   root -l 'Monitor.C+("42-60,64", "eTag=228Th")'     a TChain of runs 42..60 and 64
///   root -l 'Monitor.C+("last", "online")'             the run in data_raw/expInfo.jsonc, refilled when its file changes
///   root -l -b -q 'Monitor.C+("42", "batch")'          no screen: canvases to PNG, then exit
///
/// Settings (ranges, gates, recoil cuts, correction tags) come from working/analysis.jsonc "monitor" (see
/// armory/anaconf.py TEMPLATE); the options override them. Options (comma or space separated; commas inside
/// () and [] are kept): analysis=F (default analysis.jsonc; "analysis=" = none), eTag=T (the
/// correction_e_T.dat; "none" = raw e), xfxnCorr=0|1 xfxneCorr=0|1 xScaleCorr=0|1 (use
/// correction_xf_xn.dat / correction_xfxn_e.dat / correction_scaleX.dat), recoilCut=NAME=SPEC (one
/// recoil cut, repeatable; NAME= removes it), corrDir=D (default: here), config=F (default
/// config.jsonc), dir=D (where gen_runXXX.root are; default $SOLARISANADIR/root_data, else ../root_data),
/// online, every=S (online check period, s), batch, nosave, entries=N (stop after N entries).
/// Run tokens: N, N-M, last, or a path to a .root file.
///
/// What is filled, per entry:
///   array (ClassArray): per detector, every raw hit (he, hxf, hxn and vs ID); then ONE combination,
///     Best() in the event window (or only Simple() detectors with simpleOnly), calibrated with the loaded
///     correction_*.dat: eCal, X, Z. Gates: skipDetID, eCalCut, |X - 0.5| <= xGate / 2. Each hit's array
///     comes from config.jsonc's firstDetID; E-z is per array.
///   recoil (ClassRecoil): every hit (raw values); the
///     telescopes as Best() pairs, E = ID 2s, dE = ID 2s+1; dE-E per sector.
///   recoil cuts: named, not tied to a reaction (analysis.jsonc monitor.recoilCuts, name : spec, in that
///     order). Spec "file.root:name" (a TCutG for every sector, or a TObjArray of TCutG, one per sector;
///     x = E, y = dE, as hrdt2D), "file.root" (object "cutList"), or "none" = no recoil requirement. A hit
///     is in a cut when a telescope pair inside it is in the time gate (t_recoil - t_e, the dE time when
///     there is one). The FIRST cut is the main one: E-Z gated and the detailed Ex plots use it.
///   Ex / Q, per array: the enabled config.jsonc channels (reaction x beam) whose side reaches the array.
///     One: Ex with it. Several: Q = Q0 - Ex with the first of them (the reference), as solSim's pQCal,
///     the levels of each marked at Q0(c) - Ex. Every cut gets its own Ex (or Q) histogram per array,
///     drawn overlaid.
///   beam: config.jsonc beam x_mm, y_mm, E_MeVu, set once before the loop. When Mapping.h maps a
///     BTracker (ClassBeamTracker, 2 MCPs) x, y, E come from it per entry (config when a track is not ok).
///     The energy is taken at mid-target (beamAtMidTarget) from the beam's stopping table (`Solaris stopping`).
///
/// Prompt functions after a run: raw(), cal(), rdt(), ez(), excite(), Plot(), and Process() to refill.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TCutG.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TKey.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMacro.h"
#include "TObjArray.h"
#include "TROOT.h"
#include "TStopwatch.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTimer.h"
#include "TTreeReader.h"

#include "ClassArray.h"
#include "ClassRecoil.h"
#include "ClassBeamTracker.h"
#include "../cleopatra/ClassConfig.h"
#include "../cleopatra/ClassTransfer.h"
#include "../cleopatra/ClassTargetScattering.h"
#include "../cleopatra/Jsonc.h"
#include "../working/Mapping.h"    /// the experiment's map: how many recoil detectors (a change rebuilds the library)

class ClassMonitor;

/// the online timer's target: TTimer calls HandleTimer() directly (no gROOT->ProcessLine, which makes
/// cling compile a new wrapper on every tick, ~1 MB each)
class MonitorTick : public TObject {
public:
  explicit MonitorTick(ClassMonitor * m) : mon(m) {}
  Bool_t HandleTimer(TTimer *) override;
  int ticks = 0;
private:
  ClassMonitor * mon;
};

/// The engine's settings. Setup() fills them from working/analysis.jsonc "monitor" (analysisFile; the one
/// file of user settings, also written by the panel), then the options string overrides; Monitor.C only
/// sets the hooks. The defaults below match armory/anaconf.py DEFAULTS["monitor"].
struct MonSettings {
  //--- histograms: {nBin, low, high}; nBin for every histogram axis of that quantity (1D and 2D)
  std::array<double, 3> rawEnergyRange = {400, 0, 3000};     /// e, xf, xn [ch]
  std::array<double, 3> energyRange    = {400, 0, 10};       /// eCal [MeV], E-z
  std::array<double, 3> rdtERange      = {500, 0, 8000};     /// recoil E (raw)
  std::array<double, 3> rdtDERange     = {500, 0, 8000};     /// recoil dE
  std::array<double, 3> thetaCMRange   = {200, 0, 50};       /// deg
  std::array<double, 3> exRange        = {100, -2, 10};      /// Ex: bin [keV], low, high [MeV]
  std::array<double, 3> qRange         = {0, 0, 0};          /// Q: bin [keV], low, high [MeV]; bin 0 = auto (levels' Q, padded)
  std::array<double, 3> coinTimeRange  = {400, -200, 200};   /// t_recoil - t_e [ns]

  //--- which hits (Best() within SolBuilder's event window; rebuild with a smaller windowNs if crowded)
  bool simpleOnly = false;        /// only detectors with exactly 1 e, 1 xf, 1 xn

  //--- gates
  bool isTimeGateOn = true;
  std::array<double, 2> timeGate = {-50, 50};  /// t_recoil - t_e [ns]
  std::array<double, 2> eCalCut  = {0.5, 20};  /// MeV
  double xGate       = 0.9;                    /// keep |X - 0.5| <= xGate / 2
  double thetaCMGate = 10;                     /// deg; Ex filled above it
  std::vector<int> skipDetID;
  std::vector<std::pair<std::string, std::string>> recoilCuts;  /// {cut name, "cuts.root:name" | "none"}, in order; the first is the main cut
  bool beamAtMidTarget = true;

  //--- files (options override)
  std::string analysisFile = "analysis.jsonc";   /// "" = do not read one (tests set every field)
  std::string configFile = "config.jsonc";
  std::string corrDir    = "";
  std::string eTag       = "none";
  bool xfxnCorr          = true;     /// correction_xf_xn.dat
  bool xfxneCorr         = true;     /// correction_xfxn_e.dat
  bool xScaleCorr        = true;     /// correction_scaleX.dat
  std::string rootDir    = "";       /// "" = $SOLARISANADIR/root_data, else ../root_data
  double onlineEverySec  = 30;

  //--- hooks (all optional)
  std::function<void(ClassMonitor &)> onCreateHistograms;   /// once: create extra histograms (m.Add(h) to save / reset them)
  std::function<void(ClassMonitor &)> onAttach;  /// after every (re)open of the chain: bind extra readers to m.Reader()
  std::function<void(ClassMonitor &)> onEvent;   /// every entry, after the engine filled its own
  std::function<void(ClassMonitor &)> onDraw;    /// draw your canvases with the standard ones (batch: into the PNGs)
};

/// one file of the chain (m.Spans(), in chain order): its run and timestamps, from SolBuilder's "timeStamp"
struct MonSpan {
  std::string file;
  int runID = -1;                 /// -1: the file has no timeStamp
  ULong64_t first = 0, last = 0;  /// [ns]
  double startSec = 0;            /// where it starts on the chain's time axis (the files laid end to end)
  double Sec() const { return last > first ? (last - first) * 1e-9 : 0; }
};

/// one good array hit of the current entry (m.Hits(), for onEvent): passed simpleOnly, skipDetID,
/// eCalCut and xGate, z valid. Failed hits are not kept (m.ArrayReader() has every hit).
struct MonHit {
  int id = -1, geo = -1;          /// detector ID, config.jsonc array index
  double e = NAN, eCal = NAN, x = NAN, z = NAN;
  ULong64_t tE = 0;
  double ex = NAN, thetaCM = NAN; /// under the array's reference reaction (NaN: no reaction reaches the array)
  double q = NAN;                 /// Q0(ref) - ex, when the array is shown in Q (several reactions reach it)
  std::vector<char> inCut;        /// per recoil cut (m.Cuts()): a pair inside it is in the time gate; "none" = always
};

namespace monDetail {
  /// split on , space tab ; outside () and [] (so "recoilCut=16N(d,p)17N=cuts.root" stays one token)
  inline std::vector<std::string> Split(const std::string & s){
    std::vector<std::string> out;
    std::string cur;
    int depth = 0;
    for( char c : s ){
      if( c == '(' || c == '[' ) depth++;
      else if( (c == ')' || c == ']') && depth > 0 ) depth--;
      if( depth == 0 && (c == ',' || c == ' ' || c == '\t' || c == ';') ){ if( !cur.empty() ) out.push_back(cur); cur.clear(); }
      else cur += c;
    }
    if( !cur.empty() ) out.push_back(cur);
    return out;
  }
  inline std::string RangeString(std::vector<int> v){
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    std::string out;
    for( size_t i = 0; i < v.size(); ){
      size_t j = i;
      while( j + 1 < v.size() && v[j + 1] == v[j] + 1 ) j++;
      if( !out.empty() ) out += ",";
      out += j == i ? std::to_string(v[i]) : std::to_string(v[i]) + "-" + std::to_string(v[j]);
      i = j + 1;
    }
    return out;
  }
  /// colour of recoil cut k (RDT and Ex/Q plots)
  inline int CutColor(int k){
    static const int c[8] = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kViolet + 1, kGray + 2};
    return c[k % 8];
  }
  /// detectors of a Mapping.h group ("recoil": groupName, any case): its largest ID in the map + 1, as
  /// SolBuilder's NDet; 0 = the group has no mapped channel
  inline int MappingNDet(const std::string & group){
    namespace M = mapping;                   /// not "using": cling's std::map would make "map" ambiguous
    int n = 0;
    for( const auto & row : M::map ) for( int id : row ){
      const int k = id < 0 ? -1 : M::FindDetTypeIndex(id);
      if( k < 0 || M::detGroupID[k] < 0 || M::detGroupID[k] >= (int) M::groupName.size() ) continue;
      std::string g = M::groupName[M::detGroupID[k]];
      for( auto & c : g ) c = (char) std::tolower((unsigned char) c);
      if( g == group ) n = std::max(n, id - (k == 0 ? 0 : M::detMaxID[k - 1]) + 1);
    }
    return n;
  }
  inline std::string DirOf(const std::string & path){
    size_t s = path.rfind('/');
    return s == std::string::npos ? "" : path.substr(0, s + 1);
  }
}

class ClassMonitor {
public:
  //=========================================================== per-array histograms
  struct ArrayHists {
    int geo = -1, firstDetID = 0, numDet = 0, colDet = 1, rowDet = 1;
    std::string name;
    TH2F * he_ID = nullptr, * hxf_ID = nullptr, * hxn_ID = nullptr;
    TH1I * hArrayMulti = nullptr;
    std::vector<TH1F *> he, hxf, hxn, heCal;
    std::vector<TH2F *> hxf_xn, he_xs, he_x, hxfCal_xnCal, he_xsCal;
    TH2F * heCal_ID = nullptr, * heCal_z = nullptr, * heCal_zGC = nullptr;
    TH1F * htDiff = nullptr, * htDiffg = nullptr;
    //--- Ex or Q (SetUpReactChannels)
    std::vector<int> reach;          /// reactChannels index of every enabled reaction reaching this array
    int ref = -1;                    /// the one Ex is computed with (reach[0]); -1 = no reaction: no Ex
    bool useQ = false;               /// several reach it: Q = q0 - Ex
    double q0 = 0;                   /// ref's ground-state Q value [MeV]
    int nBin = 1; double lo = 0, hi = 1;        /// the Ex or Q axis
    std::vector<double> qLines;      /// useQ: Q0(c) - Ex of every level of every reaching reaction
    TH2F * hExQ_ThetaCM = nullptr;   /// main cut
    std::vector<TH1F *> hExQi;       /// main cut, per detector
    std::vector<TH2F *> hExQ_x;
    const char * Var() const { return useQ ? "Q" : "Ex"; }
  };
  /// a config.jsonc channel (reaction x beam): Ex reference of an array, or one of its Q lines
  struct ReactChannel {
    int index = -1;                  /// in cfg.reaction.recoil
    std::string name;
    bool active = false;             /// enabled and reaches an enabled array
    bool isRef = false;              /// Ex is computed with it for some array: its beam is set per entry
    TransferReaction reaction;
    double q0 = 0;                   /// ground-state Q value, beam Ex included [MeV]
    double meanEMeVu = 0;            /// the config beam energy at the vertex (no beam tracker, or no track)
    bool atMean = true;
    TargetScattering beamTable;
    bool hasTable = false;
  };
  /// a named recoil cut (analysis.jsonc monitor.recoilCuts), independent of the reactions
  struct RecoilCut {
    std::string name, spec;
    bool none = false;               /// "none": every hit is in it (no recoil requirement)
    std::vector<TCutG *> cuts;       /// per sector (nullptr = that sector never passes); one entry = every sector
    int color = 1;
    std::vector<TH1F *> hExQ;        /// per arrayHists entry: Ex or Q (nullptr: no reaction reaches it)
    TCutG * Sector(int s) const { return cuts.size() == 1 ? cuts[0] : (s >= 0 && s < (int) cuts.size() ? cuts[s] : nullptr); }
  };

  explicit ClassMonitor(const MonSettings & s) : monSettings(s) {}
  ~ClassMonitor(){
    if( timer ){ timer->TurnOff(); delete timer; }
    delete tick;
    for( TH1 * h : hists ) delete h;
    for( auto & c : recoilCuts ) for( TCutG * g : c.cuts ) delete g;
  }

  //=========================================================== set-up
  /// parse runs and options, load config.jsonc, create the histograms. false = nothing to do (message printed).
  bool Setup(const std::string & runs, const std::string & options){
    const std::vector<std::string> opts = monDetail::Split(options);
    for( const std::string & o : opts ) if( o.rfind("analysis=", 0) == 0 ) monSettings.analysisFile = o.substr(9);
    if( !LoadAnalysis(monSettings.analysisFile) ) return false;
    for( const std::string & o : opts ){
      size_t eq = o.find('=');
      std::string k = o.substr(0, eq), v = eq == std::string::npos ? "" : o.substr(eq + 1);
      if( k == "analysis" ) continue;
      else if( k == "recoilCut" ){      /// recoilCut=NAME=SPEC adds or replaces a cut; NAME= (empty) removes it
        size_t e2 = v.rfind('=');
        if( e2 == std::string::npos || e2 == 0 ){ printf("\033[31m Monitor: recoilCut=NAME=SPEC, got \"%s\"\033[m\n", o.c_str()); return false; }
        SetRecoilCut(v.substr(0, e2), v.substr(e2 + 1));
      }
      else if( k == "eTag" ) monSettings.eTag = v;
      else if( k == "xfxnCorr" ) monSettings.xfxnCorr = v != "0";
      else if( k == "xfxneCorr" ) monSettings.xfxneCorr = v != "0";
      else if( k == "xScaleCorr" ) monSettings.xScaleCorr = v != "0";
      else if( k == "corrDir" ) monSettings.corrDir = v;
      else if( k == "config" ) monSettings.configFile = v;
      else if( k == "dir" ) monSettings.rootDir = v;
      else if( k == "online" ) online = true;
      else if( k == "every" ) monSettings.onlineEverySec = atof(v.c_str());
      else if( k == "batch" ) batch = true;
      else if( k == "nosave" ) save = false;
      else if( k == "entries" ) maxEntries = atoll(v.c_str());
      else { printf("\033[31m Monitor: unknown option \"%s\"\033[m (analysis= eTag= xfxnCorr= xfxneCorr= xScaleCorr= recoilCut=NAME=SPEC corrDir= config= dir= online every= batch nosave entries=)\n", o.c_str()); return false; }
    }
    if( gROOT->IsBatch() ) batch = true;
    if( batch ) online = false;

    if( monSettings.rootDir.empty() ){
      const char * ana = gSystem->Getenv("SOLARISANADIR");
      monSettings.rootDir = ana ? std::string(ana) + "/root_data" : "../root_data";
    }
    if( !ParseRuns(runs) ) return false;

    try{
      cfg.reset(new Config(Config::LoadFile(monSettings.configFile)));
    }catch( const std::exception & e ){
      printf("\033[31m Monitor: %s\033[m\n", e.what());
      return false;
    }
    detGeo = &cfg->detGeo;
    CreateHistograms();
    SetUpReactChannels();
    SetUpCuts();
    if( monSettings.onCreateHistograms ) monSettings.onCreateHistograms(*this);
    return true;
  }

  //^=========================================================== processing
  /// (re)open the chain, reset every histogram and fill. Safe to call again (online, or by hand).
  bool Process(){
    nFill++;
    for( TH1 * h : hists ) h->Reset();
    monHits.clear();
    arr.reset();  //array class
    rdt.reset();  //rdt class
    btr.reset();  //beam tracker

    reader.reset(); 
    chain.reset();
    chain.reset(new TChain("gen_tree"));
    runIDs.clear();

    //--- add the files to the chain, get their runIDs and timestamps
    minutes = 0;
    spans.clear();
    for( const std::string & f : files ){
      if( gSystem->AccessPathName(f.c_str()) ){ printf("\033[33m Monitor: %s not found: skipped\033[m\n", f.c_str()); continue; }
      std::unique_ptr<TFile> tf(TFile::Open(f.c_str()));
      if( !tf || tf->IsZombie() || !tf->Get("gen_tree") ){ printf("\033[33m Monitor: %s has no gen_tree: skipped\033[m\n", f.c_str()); continue; }
      MonSpan sp;
      sp.file = f;
      sp.startSec = minutes * 60;
      if( TMacro * ts = (TMacro *) tf->Get("timeStamp") ){
        TList * L = ts->GetListOfLines();
        if( L->GetSize() >= 3 ){
          /// first, last [ns], runID
          sp.runID = atoi(L->At(2)->GetName());
          runIDs.push_back(sp.runID);
          sp.first = std::stoull(L->At(0)->GetName());
          sp.last = std::stoull(L->At(1)->GetName());
          minutes += sp.Sec() / 60.;
        }
      }
      spans.push_back(sp);
      chain->Add(f.c_str());
    }
    title = "Run:" + (runIDs.empty() ? std::string("?") : monDetail::RangeString(runIDs)) + Form(" | %.1f min", minutes);

    const Long64_t nEntries = chain->GetEntries();
    printf("=================== Monitor: %d file(s), %lld entries | %s\n", chain->GetNtrees(), nEntries, title.c_str());
    if( nEntries <= 0 ){ printf("\033[31m Monitor: no entries\033[m\n"); return false; }

    //--- bind the readers to the chain's gen_tree, then the ClassArray and ClassRecoil to the reader
    reader.reset(new TTreeReader(chain.get()));
    try{  // reader needs to be alive while the ClassArray and ClassRecoil are alive
      arr.reset(new ClassArray(*reader, "array"));
      rdt.reset(new ClassRecoil(*reader, "recoil"));
    }catch( const std::exception & e ){
      printf("\033[31m Monitor: %s\033[m\n", e.what());
      arr.reset(); rdt.reset(); btr.reset();
      return false;
    }
    //--- beam tracker: Mapping.h maps a BTracker (ClassBeamTracker, 2 MCPs) x, y, E come from it per entry
    if( monDetail::MappingNDet("btracker") > 0 ){
      try{
        btr.reset(new ClassBeamTracker(*reader, "btracker"));
      }catch( const std::exception & e ){
        printf("\033[31m Monitor: %s\033[m\n", e.what());
        btr.reset();
      }
      if( btr && !btr->Present() ){
        printf("\033[33m Monitor: Mapping.h maps a BTracker but the tree has no btracker branches: config beam\033[m\n");
        btr.reset();
      }
    }
    if( !arr->Present() ) printf("\033[33m Monitor: no array branches in the tree\033[m\n");
    if( !rdt->Present() ) printf("\033[33m Monitor: no recoil branches: only \"none\" cuts get Ex\033[m\n");
    arr->LoadCorrections(monSettings.corrDir, monSettings.eTag, false, monSettings.xfxnCorr, monSettings.xfxneCorr, monSettings.xScaleCorr);

    if( monSettings.onAttach ) monSettings.onAttach(*this);

    std::set<int> skip(monSettings.skipDetID.begin(), monSettings.skipDetID.end());
    const int nCut = (int) recoilCuts.size();
    std::vector<char> pairInTime;
    
    //--- beam: config.jsonc, set once; a mapped beam tracker overrides it per entry
    double bx = cfg->reaction.beamX, by = cfg->reaction.beamY;
    for( auto & c : reactChannels ) if( c.isRef && !c.atMean ){ SetBeam(c, c.meanEMeVu); c.atMean = true; }
    /// recoil used only when Mapping.h maps one (hrdtID) and the tree has it
    const bool useRdt = rdt->Present() && hrdtID != nullptr;
    nBeamTrack = 0;
    nBeamTrackOK = 0;
    nEntry = 0;

    //^=============================================== looping events
    TStopwatch watch; watch.Start();
    double frac = 0.1;
    const Long64_t stopAt = maxEntries > 0 ? std::min(maxEntries, nEntries) : nEntries;
    while( reader->Next() ){ // the arr and rdt readers are bound to the gen_tree, so they advance automatically
      if( nEntry >= stopAt ) break;
      nEntry++;
      monHits.clear();

      //--- beam tracker: x, y, E of this entry (no tracker: the config beam set above stays)
      if( btr ) TrackBeam(bx, by);

      //--- recoil
      if( useRdt ){
        const int n = rdt->N();
        for( int i = 0; i < n; i++ ){
          const int id = rdt->ID(i);
          const double v = rdt->E(i);
          hrdtID->Fill(id, v);
          if( id >= 0 && id < (int) hrdt.size() ) hrdt[id]->Fill(v);
        }
        hrdtMulti->Fill(n);
        for( auto & p : rdt->Pairs() ){        /// Best() of the entry, kept in rdt
          if( p.HasE() && p.HasDE() && p.sector < (int) hrdt2D.size() ) hrdt2D[p.sector]->Fill(p.E(), p.DE());
        }
      }
      pairInTime.assign(useRdt ? rdt->Pairs().size() : 0, 0);   /// a pair in time with some good array hit

      //--- array
      std::vector<int> multi(arrayHists.size(), 0);
      if( arr->Present() ){
        for( const ArrayDetector & d : arr->Detectors() ){
          const int id = d.ID();
          const int g = detGeo->GetArrayIDByDetID(id); // incase there are multiple arrays. 
          if( g < 0 || geoToHist[g] < 0 ) continue; // guard against a digitizer channels that is not mapped to an array.
          ArrayHists & A = arrayHists[geoToHist[g]];
          const int k = id - A.firstDetID;
          for( int i : d.EHits()  ){  A.he_ID->Fill(id, arr->E(i));  A.he[k]->Fill(arr->E(i)); }
          for( int i : d.XfHits() ){ A.hxf_ID->Fill(id, arr->E(i)); A.hxf[k]->Fill(arr->E(i)); }
          for( int i : d.XnHits() ){ A.hxn_ID->Fill(id, arr->E(i)); A.hxn[k]->Fill(arr->E(i)); }

          if( monSettings.simpleOnly && !d.Simple() ) continue;
          ArrayHit c = d.Best();
          if( !c.Valid() || skip.count(id) ) continue;
          if( !c.HasXf() && !c.HasXn() ) continue;
          multi[geoToHist[g]]++;
          
          if( c.HasXf() && c.HasXn() ){
            A.hxf_xn[k]->Fill(c.Xf(), c.Xn());
            A.he_xs[k]->Fill(c.Xf() + c.Xn(), c.E());
            A.hxfCal_xnCal[k]->Fill(c.XfCal(), c.XnCal());
            A.he_xsCal[k]->Fill(c.XfCal() + c.XnCal(), c.E());
          }
          A.he_x[k]->Fill(c.E(), c.X(nullptr));
          
          //--- fill the MonHit for this detector, to be used by onEvent()
          MonHit h;
          h.id = id; 
          h.geo = g; 
          h.e = c.E(); 
          h.tE = c.TE();
          h.eCal = c.ECal();

          //--- additional user gates on e, x, and  z
          if( h.eCal < monSettings.eCalCut[0] || monSettings.eCalCut[1] < h.eCal ) continue;
          A.heCal[k]->Fill(h.eCal);
          h.x = c.X();
          if( std::isnan(h.x) || std::fabs(h.x - 0.5) > monSettings.xGate / 2 ) continue;
          h.z = c.Z(*detGeo);
          if( std::isnan(h.z) ) continue;
          A.heCal_ID->Fill(id, h.eCal);
          A.heCal_z->Fill(h.z, h.eCal);

          //--- recoil coincidence: which cuts have a pair in the time gate ("none" always)
          h.inCut.assign(nCut, 0);
          for( int ki = 0; ki < nCut; ki++ ) if( recoilCuts[ki].none ) h.inCut[ki] = 1;
          if( useRdt ){
            const std::vector<RecoilPair> & P = rdt->Pairs();
            for( size_t ip = 0; ip < P.size(); ip++ ){
              const RecoilPair & p = P[ip];
              //--- t_recoil - t_e, the dE time when there is one
              const ULong64_t tr = p.HasDE() ? p.TDE() : p.TE();
              const double dt = (double) tr - (double) h.tE;
              A.htDiff->Fill(dt);
              const bool inTime = !monSettings.isTimeGateOn || (monSettings.timeGate[0] <= dt && dt <= monSettings.timeGate[1]);
              if( !inTime ) continue;
              pairInTime[ip] = 1;                /// hrdt2Dg: once per pair, however many hits are in time with it
              bool inAny = false;
              for( int ki = 0; ki < nCut; ki++ )
                if( !recoilCuts[ki].none && InCut(recoilCuts[ki], p) ){ h.inCut[ki] = 1; inAny = true; }
              if( inAny ) A.htDiffg->Fill(dt);
            }
          }

          //--- Ex (or Q) with the array's reference reaction, once; each cut the hit is in gets it
          if( A.ref >= 0 ){
            const Array & G = detGeo->array[g];
            const int row = (id - G.firstDetID) / G.colDet;
            auto r = reactChannels[A.ref].reaction.CalExThetaCM(h.eCal, h.z, detGeo->Bfield, G.detPerpDist, row, G.rowDet, bx, by);
            h.ex = r.first;
            h.thetaCM = r.second;
            if( A.useQ ) h.q = A.q0 - h.ex;
            const double v = A.useQ ? h.q : h.ex;
            if( !std::isnan(v) && h.thetaCM > monSettings.thetaCMGate ){
              const int ai = geoToHist[g];
              for( int ki = 0; ki < nCut; ki++ ) if( h.inCut[ki] ) recoilCuts[ki].hExQ[ai]->Fill(v);
              if( nCut > 0 && h.inCut[0] ){      /// the main cut: the detailed plots
                A.hExQ_ThetaCM->Fill(h.thetaCM, v);
                A.hExQi[k]->Fill(v);
                A.hExQ_x[k]->Fill(h.x, v);
              }
            }
          }
          if( nCut > 0 && h.inCut[0] ) A.heCal_zGC->Fill(h.z, h.eCal);
          monHits.push_back(h);
        }
      }
      for( size_t a = 0; a < arrayHists.size(); a++ ) arrayHists[a].hArrayMulti->Fill(multi[a]);
      if( useRdt ){
        const std::vector<RecoilPair> & P = rdt->Pairs();
        for( size_t ip = 0; ip < P.size(); ip++ ){
          if( !P[ip].HasE() || !P[ip].HasDE() ) continue;
          if( pairInTime[ip] && P[ip].sector < (int) hrdt2Dg.size() ) hrdt2Dg[P[ip].sector]->Fill(P[ip].E(), P[ip].DE());
          if( pairSink ) pairSink(P[ip], pairInTime[ip]);
        }
      }

      if( monSettings.onEvent ) monSettings.onEvent(*this);

      if( !batch && nEntry >= stopAt * frac ){
        printf(" %3.0f%% (%lld/%lld) %6.1f s\n", frac * 100, nEntry, stopAt, watch.RealTime());
        fflush(stdout);
        watch.Start(kFALSE);
        frac += 0.1;
      }
    }
    printf("=================== Monitor: %lld entries in %.1f s\n", nEntry, watch.RealTime());
    ReportBeam();
    return true;
  }

  //=========================================================== canvases
  void Plot(){
    for( auto & A : arrayHists ){
      TCanvas * c = Canvas("cMon_" + A.name, "Monitor " + A.name, 0, 0, 1200, 900);
      c->Divide(2, 2);
      c->cd(1); A.heCal_z->Draw("colz");
      c->cd(2); A.heCal_zGC->Draw("colz");
      c->cd(3); A.htDiff->Draw(); A.htDiffg->Draw("same");
      c->cd(4); DrawExQ(geoToHist[A.geo]);
    }
  }
  void Raw(bool isLog = false, int geo = -1){
    for( auto & A : arrayHists ){
      if( geo >= 0 && A.geo != geo ) continue;
      TCanvas * c = Canvas("cRawID_" + A.name, "Raw e, xf, xn vs ID " + A.name, 100, 100, 1200, 800);
      c->Divide(2, 2);
      c->cd(1); A.he_ID->Draw("colz");
      c->cd(2); A.hArrayMulti->Draw();
      c->cd(3); A.hxf_ID->Draw("colz");
      c->cd(4); A.hxn_ID->Draw("colz");
      Grid(A, "cRawE_",  "E raw ",  [&](int k){ A.he[k]->Draw(); }, isLog);
      Grid(A, "cRawXf_", "Xf raw ", [&](int k){ A.hxf[k]->Draw(); }, isLog);
      Grid(A, "cRawXn_", "Xn raw ", [&](int k){ A.hxn[k]->Draw(); }, isLog);
      Grid(A, "cxfxn_",  "XF vs. XN ", [&](int k){ A.hxf_xn[k]->Draw("col"); });
      Grid(A, "cxfxne_", "E - XF+XN ", [&](int k){ A.he_xs[k]->Draw("col"); Diagonal(); });
    }
  }
  void Cal(int geo = -1){
    for( auto & A : arrayHists ){
      if( geo >= 0 && A.geo != geo ) continue;
      Grid(A, "ceVx_",    "E vs. X raw ", [&](int k){ A.he_x[k]->Draw("col"); });
      Grid(A, "cxfxneC_", "Raw E - corrected XF+XN ", [&](int k){ A.he_xsCal[k]->Draw("col"); Diagonal(); });
      Grid(A, "cEC_",     "E corrected ", [&](int k){ A.heCal[k]->Draw(); });
      Grid(A, "cxfxnC_",  "XF vs XN corrected ", [&](int k){ A.hxfCal_xnCal[k]->Draw("col"); });
      TCanvas * c = Canvas("cEC2_" + A.name, "E corrected vs ID " + A.name, 400, 400, 800, 600);
      c->cd(); A.heCal_ID->Draw("colz");
    }
  }
  void EZ(int geo = -1){
    for( auto & A : arrayHists ){
      if( geo >= 0 && A.geo != geo ) continue;
      TCanvas * c = Canvas("cEZ_" + A.name, "E vs Z " + A.name, 200, 200, 1200, 600);
      c->Divide(2, 1);
      c->cd(1); A.heCal_z->Draw("colz");
      c->cd(2); A.heCal_zGC->Draw("colz");
    }
  }
  void RDT(bool isLog = false){
    if( hrdt.empty() ){ printf(" no recoil histograms\n"); return; }
    const int nSec = (int) hrdt2D.size();
    TCanvas * c = Canvas("cRDT", "Recoil dE vs E", 300, 0, 1200, 1200);
    c->Divide((nSec + 1) / 2, 2);
    for( int s = 0; s < nSec; s++ ){
      c->cd(s + 1); if( isLog ) gPad->SetLogz();
      hrdt2D[s]->Draw("col");
      DrawCuts(s);
    }
    TCanvas * cg = Canvas("cRDTg", "Recoil dE vs E, in time with an array hit", 350, 50, 1200, 1200);
    cg->Divide((nSec + 1) / 2, 2);
    for( int s = 0; s < nSec; s++ ){
      cg->cd(s + 1); if( isLog ) gPad->SetLogz();
      hrdt2Dg[s]->Draw("col");
      DrawCuts(s);
    }
    TCanvas * cid = Canvas("cRDTID", "Recoil vs ID", 400, 100, 600, 500);
    cid->cd(); if( isLog ) gPad->SetLogz(); hrdtID->Draw("colz");
    const int n = (int) hrdt.size();
    TCanvas * cs = Canvas("cRDTS", "Recoil single", 450, 150, 800, 900);
    cs->Divide(2, (n + 1) / 2);
    for( int i = 0; i < n; i++ ){ cs->cd(i + 1); if( isLog ) gPad->SetLogy(); hrdt[i]->Draw(); }
  }
  /// per array: every cut's Ex (or Q) overlaid, then the main cut's Ex vs thetaCM, per detector, vs X
  void Excite(int geo = -1){
    for( size_t ai = 0; ai < arrayHists.size(); ai++ ){
      ArrayHists & A = arrayHists[ai];
      if( (geo >= 0 && A.geo != geo) || A.ref < 0 ) continue;
      const std::string var = A.Var();
      TCanvas * c = Canvas("cEx_" + A.name, var + " " + A.name, 500, 100, 1000, 650);
      c->Divide(2, 1);
      c->cd(1); DrawExQ((int) ai);
      c->cd(2); A.hExQ_ThetaCM->Draw("colz");
      Grid(A, "cExi_", var + " per detector, main cut ", [&](int k){ A.hExQi[k]->Draw(); });
      Grid(A, "cExX_", var + " vs X, main cut ", [&](int k){ A.hExQ_x[k]->Draw("col"); });
    }
  }
  void DrawAll(){ Plot(); Raw(); Cal(); EZ(); if( !hrdt.empty() ) RDT(); Excite(); if( monSettings.onDraw ) monSettings.onDraw(*this); }

  /// refresh every open canvas in place (online: the same histogram objects are refilled)
  void UpdateCanvases(){
    TIter next(gROOT->GetListOfCanvases());
    while( TObject * o = next() ){
      TCanvas * c = dynamic_cast<TCanvas *>(o);
      if( !c ) continue;
      std::string t = c->GetTitle();
      size_t bar = t.find(" | Run:");
      if( bar != std::string::npos ) c->SetTitle((t.substr(0, bar) + " | " + title).c_str());
      TIter pads(c->GetListOfPrimitives());
      while( TObject * p = pads() ) if( TPad * pad = dynamic_cast<TPad *>(p) ) pad->Modified();
      c->Modified(); c->Update();
    }
  }

  //=========================================================== output
  std::string OutputName() const {
    std::string dir = outDir.empty() ? monSettings.rootDir + "/" : outDir;
    if( runIDs.empty() ) return dir + "mon_run.root";
    int lo = *std::min_element(runIDs.begin(), runIDs.end()), hi = *std::max_element(runIDs.begin(), runIDs.end());
    return dir + (lo == hi ? Form("mon_run%03d.root", lo) : Form("mon_run%03d-%03d.root", lo, hi));
  }
  void Save(){
    if( !save ) return;
    const std::string out = OutputName();
    TFile f(out.c_str(), "RECREATE");
    if( f.IsZombie() ){ printf("\033[31m Monitor: cannot write %s\033[m\n", out.c_str()); return; }
    for( TH1 * h : hists ) h->Write();
    TMacro m; m.SetName("monitor");
    m.AddLine(("runs = " + title).c_str());
    if( const char * spec = gSystem->Getenv("SOLARIS_RUNSPEC") ) if( *spec ) m.AddLine((std::string("runSpec = ") + spec).c_str());  /// as typed (@group, !N), set by `Solaris monitor`
    m.AddLine(("eFile = " + (arr ? arr->EFile() : std::string())).c_str());
    m.AddLine(Form("xfxnCorr = %d, xfxneCorr = %d, xScaleCorr = %d", monSettings.xfxnCorr, monSettings.xfxneCorr, monSettings.xScaleCorr));
    for( auto & k : recoilCuts ) m.AddLine(("cut = " + k.name + " | " + k.spec).c_str());
    for( auto & A : arrayHists ) m.AddLine(("array = " + A.name + " | " + ArrayReactionText(A)).c_str());
    m.Write("monitor");
    printf(" Monitor: histograms saved to %s\n", out.c_str());
  }
  /// batch: every canvas to PNG in <mon file without .root>/
  void SavePNG(){
    std::string dir = OutputName();
    dir = dir.substr(0, dir.size() - 5);
    gSystem->mkdir(dir.c_str(), kTRUE);
    TIter next(gROOT->GetListOfCanvases());
    int n = 0;
    while( TObject * o = next() ) if( TCanvas * c = dynamic_cast<TCanvas *>(o) ){ c->SaveAs((dir + "/" + c->GetName() + ".png").c_str()); n++; }
    printf(" Monitor: %d canvases saved to %s/\n", n, dir.c_str());
  }

  //=========================================================== online
  void StartOnline(){
    Snapshot(seen);
    if( !tick ) tick = new MonitorTick(this);
    if( !timer ) timer = new TTimer(tick, (Long_t) (monSettings.onlineEverySec * 1000), kTRUE);
    timer->TurnOn();
    printf(" Monitor online: checking %zu file(s) every %.0f s; StopOnline() to stop\n", files.size(), monSettings.onlineEverySec);
  }
  void StopOnline(){ if( timer ) timer->TurnOff(); }
  /// called by the timer: refill when the files changed and stayed unchanged for one period (not mid-write)
  bool CheckFiles(){
    std::vector<std::pair<Long64_t, Long_t>> now;
    Snapshot(now);
    if( now == seen ){ pending.clear(); return false; }
    if( now != pending ){ pending = now; return false; }
    printf(" Monitor online: file changed, refilling\n");
    seen = now; pending.clear();
    if( Process() ){ UpdateCanvases(); Save(); }
    return true;
  }

  //=========================================================== access (hooks, tests)
  TTreeReader & Reader(){ return *reader; }
  ClassArray & ArrayReader(){ return *arr; }
  ClassRecoil & RecoilReader(){ return *rdt; }
  const Config & Cfg() const { return *cfg; }
  const DetGeo & Geo() const { return *detGeo; }
  MonSettings & Settings(){ return monSettings; }

  /// the "monitor" section of analysis.jsonc into monSettings (missing keys keep their default). Unknown keys and
  /// wrong types are errors, as in armory/anaconf.py. "" = skip; a missing file = defaults, with a notice.
  bool LoadAnalysis(const std::string & file){
    if( file.empty() ){ printf(" Monitor: settings from the caller (no analysis.jsonc)\n"); return true; }
    if( gSystem->AccessPathName(file.c_str()) ){
      printf("\033[33m Monitor: %s not found: default settings\033[m\n", file.c_str());
      return true;
    }
    using jsonc::json;
    auto fail = [&](const std::string & what){ throw std::runtime_error(file + ": \"monitor" + what); };
    auto keys = [&](const json & o, const std::string & where, std::set<std::string> ok){
      if( !o.is_object() ) fail(where + "\" must be an object");
      for( auto it = o.begin(); it != o.end(); ++it )
        if( !ok.count(it.key()) ) fail(where + "\": unknown key " + it.key());
    };
    auto num = [&](const json & v, const std::string & where){
      if( !v.is_number() ) fail(where + "\" must be a number");
      return v.get<double>();
    };
    auto flag = [&](const json & v, const std::string & where){
      if( !v.is_boolean() ) fail(where + "\" must be true or false");
      return v.get<bool>();
    };
    auto str = [&](const json & v, const std::string & where){
      if( !v.is_string() ) fail(where + "\" must be a string");
      return v.get<std::string>();
    };
    auto pair = [&](const json & v, const std::string & where, bool ordered){
      if( !v.is_array() || v.size() != 2 || !v[0].is_number() || !v[1].is_number() ) fail(where + "\" must be [number, number]");
      std::array<double, 2> r = {v[0].get<double>(), v[1].get<double>()};
      if( ordered && !(r[0] < r[1]) ) fail(where + "\" needs low < high");
      return r;
    };
    /// [nBin, low, high]; ex: [bin keV, low, high]
    auto axis = [&](const json & v, const std::string & where, bool isEx){
      if( !v.is_array() || v.size() != 3 || !v[0].is_number() || !v[1].is_number() || !v[2].is_number() )
        fail(where + (isEx ? "\" must be [bin keV, min, max]" : "\" must be [nBin, min, max]"));
      std::array<double, 3> r = {v[0].get<double>(), v[1].get<double>(), v[2].get<double>()};
      if( isEx ? !(r[0] > 0) : !(r[0] >= 1 && r[0] == std::floor(r[0])) )
        fail(where + (isEx ? "\": the bin [keV] must be > 0" : "\": nBin must be a whole number >= 1"));
      if( !(r[1] < r[2]) ) fail(where + "\" needs min < max");
      return r;
    };
    try{
      const json root = jsonc::ParseFile(file);
      if( !root.is_object() ) throw std::runtime_error(file + ": not an object");
      if( !root.contains("monitor") ){ printf(" Monitor: settings: defaults (%s has no \"monitor\")\n", file.c_str()); return true; }
      const json & m = root["monitor"];
      keys(m, "", {"eTag", "xfxnCorr", "xfxneCorr", "xScaleCorr", "onlineEverySec", "ranges", "gates", "beamAtMidTarget", "recoilCuts"});
      if( m.contains("eTag") ) monSettings.eTag = str(m["eTag"], ".eTag");
      if( m.contains("xfxnCorr") ) monSettings.xfxnCorr = flag(m["xfxnCorr"], ".xfxnCorr");
      if( m.contains("xfxneCorr") ) monSettings.xfxneCorr = flag(m["xfxneCorr"], ".xfxneCorr");
      if( m.contains("xScaleCorr") ) monSettings.xScaleCorr = flag(m["xScaleCorr"], ".xScaleCorr");
      if( m.contains("onlineEverySec") ) monSettings.onlineEverySec = num(m["onlineEverySec"], ".onlineEverySec");
      if( m.contains("beamAtMidTarget") ) monSettings.beamAtMidTarget = flag(m["beamAtMidTarget"], ".beamAtMidTarget");
      if( m.contains("ranges") ){
        const json & r = m["ranges"];
        keys(r, ".ranges", {"rawE", "eCal", "rdtE", "rdtDE", "thetaCM", "coinTime", "ex", "q"});
        if( r.contains("rawE") ) monSettings.rawEnergyRange = axis(r["rawE"], ".ranges.rawE", false);
        if( r.contains("eCal") ) monSettings.energyRange = axis(r["eCal"], ".ranges.eCal", false);
        if( r.contains("rdtE") ) monSettings.rdtERange = axis(r["rdtE"], ".ranges.rdtE", false);
        if( r.contains("rdtDE") ) monSettings.rdtDERange = axis(r["rdtDE"], ".ranges.rdtDE", false);
        if( r.contains("thetaCM") ) monSettings.thetaCMRange = axis(r["thetaCM"], ".ranges.thetaCM", false);
        if( r.contains("coinTime") ) monSettings.coinTimeRange = axis(r["coinTime"], ".ranges.coinTime", false);
        if( r.contains("ex") ) monSettings.exRange = axis(r["ex"], ".ranges.ex", true);
        if( r.contains("q") ){
          if( r["q"].is_string() ){
            if( r["q"].get<std::string>() != "auto" ) fail(".ranges.q\" must be \"auto\" or [bin keV, min, max]");
            monSettings.qRange = {0, 0, 0};
          }else monSettings.qRange = axis(r["q"], ".ranges.q", true);
        }
      }
      if( m.contains("gates") ){
        const json & g = m["gates"];
        keys(g, ".gates", {"timeGateOn", "time", "eCal", "x", "thetaCM", "skipDetID", "simpleOnly"});
        if( g.contains("timeGateOn") ) monSettings.isTimeGateOn = flag(g["timeGateOn"], ".gates.timeGateOn");
        if( g.contains("time") ) monSettings.timeGate = pair(g["time"], ".gates.time", true);
        if( g.contains("eCal") ) monSettings.eCalCut = pair(g["eCal"], ".gates.eCal", true);
        if( g.contains("x") ) monSettings.xGate = num(g["x"], ".gates.x");
        if( g.contains("thetaCM") ) monSettings.thetaCMGate = num(g["thetaCM"], ".gates.thetaCM");
        if( g.contains("simpleOnly") ) monSettings.simpleOnly = flag(g["simpleOnly"], ".gates.simpleOnly");
        if( g.contains("skipDetID") ){
          const json & v = g["skipDetID"];
          if( !v.is_array() ) fail(".gates.skipDetID\" must be a list of integers");
          monSettings.skipDetID.clear();
          for( const json & d : v ){
            if( !d.is_number() || d.get<double>() != std::floor(d.get<double>()) ) fail(".gates.skipDetID\" must be a list of integers");
            monSettings.skipDetID.push_back((int) d.get<double>());
          }
        }
      }
      if( m.contains("recoilCuts") ){
        const json & c = m["recoilCuts"];
        if( !c.is_object() ) fail(".recoilCuts\" must be an object");
        monSettings.recoilCuts.clear();
        for( auto it = c.begin(); it != c.end(); ++it ){
          const std::string v = str(it.value(), ".recoilCuts." + it.key());
          if( v.find_first_not_of(" \t") == std::string::npos ) fail(".recoilCuts." + it.key() + "\" is empty");
          monSettings.recoilCuts.push_back({it.key(), v});
        }
      }
    }catch( const std::exception & e ){
      printf("\033[31m Monitor: %s\033[m\n", e.what());
      return false;
    }
    printf(" Monitor: settings from %s\n", file.c_str());
    return true;
  }
  /// one recoil cut (the recoilCut= option): added last, or replaces the one of that name in place; spec "" removes it
  void SetRecoilCut(const std::string & name, const std::string & spec){
    auto & v = monSettings.recoilCuts;
    for( auto it = v.begin(); it != v.end(); ++it ) if( it->first == name ){
      if( spec.empty() ) v.erase(it); else it->second = spec;
      return;
    }
    if( !spec.empty() ) v.push_back({name, spec});
  }
  const std::vector<MonHit> & Hits() const { return monHits; }
  std::vector<ReactChannel> & ReactChannels(){ return reactChannels; }
  std::vector<RecoilCut> & Cuts(){ return recoilCuts; }   /// the order of MonHit::inCut; [0] = the main cut
  std::vector<ArrayHists> & Arrays(){ return arrayHists; }
  const std::vector<std::string> & Files() const { return files; }
  const std::string & Title() const { return title; }
  /// the chain's files with their runs and timestamps; the time axis lays them end to end (each run's
  /// clock may restart), 0 = the first file's first timestamp
  const std::vector<MonSpan> & Spans() const { return spans; }
  double DurationSec() const { return minutes * 60; }
  /// a timestamp [ns] of the current entry on that axis [s]; NaN when its file has no timeStamp
  double TimeSec(ULong64_t t) const {
    const int k = reader && reader->GetTree() ? reader->GetTree()->GetTreeNumber() : -1;
    if( k < 0 || k >= (int) spans.size() || spans[k].runID < 0 ) return NAN;
    return spans[k].startSec + ((double) t - (double) spans[k].first) * 1e-9;
  }
  Long64_t Entry() const { return nEntry - 1; }
  int Fills() const { return nFill; }             /// how many times Process() ran
  int Ticks() const { return tick ? tick->ticks : 0; }   /// online timer calls
  bool Online() const { return online; }
  bool Batch() const { return batch; }
  /// every full E-dE pair of each entry, with "in time with a good array hit" (the hrdt2Dg test); for
  /// RecoilCutData.h (rdtcut's "with array"), set before Process()
  std::function<void(const RecoilPair &, bool)> pairSink;
  /// a hook's histogram: reset with the others before each fill, saved to mon_*.root
  template<typename H> H * Add(H * h){ h->SetDirectory(nullptr); hists.push_back(h); return h; }
  TH1 * Find(const std::string & name) const {
    for( TH1 * h : hists ) if( name == h->GetName() ) return h;
    return nullptr;
  }

private:
  MonSettings monSettings;
  bool online = false, batch = false, save = true;
  Long64_t maxEntries = -1, nEntry = 0;
  int nFill = 0;
  std::vector<std::string> files;
  std::string outDir;
  std::vector<int> runIDs;
  double minutes = 0;
  std::vector<MonSpan> spans;     /// per tree of chain
  std::string title;

  std::unique_ptr<Config> cfg;
  const DetGeo * detGeo = nullptr;
  std::unique_ptr<TChain> chain;
  std::unique_ptr<TTreeReader> reader;
  std::unique_ptr<ClassArray> arr;
  std::unique_ptr<ClassRecoil> rdt;
  std::unique_ptr<ClassBeamTracker> btr;   /// only when Mapping.h maps a BTracker

  std::vector<TH1 *> hists;
  std::vector<ArrayHists> arrayHists;
  std::vector<int> geoToHist;
  TH2F * hrdtID = nullptr;
  TH1I * hrdtMulti = nullptr;
  std::vector<TH1F *> hrdt;
  std::vector<TH2F *> hrdt2D, hrdt2Dg;
  std::vector<ReactChannel> reactChannels;
  std::vector<RecoilCut> recoilCuts;
  std::vector<MonHit> monHits;
  Long64_t nBeamTrack = 0, nBeamTrackOK = 0;

  TTimer * timer = nullptr;
  MonitorTick * tick = nullptr;
  std::vector<std::pair<Long64_t, Long_t>> seen, pending;

  //--- runs
  bool ParseRuns(const std::string & runs){
    files.clear(); outDir.clear();
    for( std::string t : monDetail::Split(runs) ){
      if( t.find(".root") != std::string::npos ){
        files.push_back(t);
        if( outDir.empty() ) outDir = monDetail::DirOf(t);
        if( outDir.empty() ) outDir = "./";
        continue;
      }
      if( t == "last" ){
        int r = LastRun();
        if( r < 0 ) return false;
        t = std::to_string(r);
      }
      char * end = nullptr, * end2 = nullptr;
      long a = strtol(t.c_str(), &end, 10), b = a;
      bool ok = end != t.c_str() && a >= 0;
      if( ok && *end == '-' ){
        b = strtol(end + 1, &end2, 10);
        ok = end2 != end + 1 && *end2 == 0 && b >= 0;
      }else ok = ok && *end == 0;
      if( !ok ){ printf("\033[31m Monitor: bad run \"%s\" (N, N-M, last, or a .root path)\033[m\n", t.c_str()); return false; }
      if( b < a ) std::swap(a, b);
      for( long r = a; r <= b; r++ ) files.push_back(monSettings.rootDir + Form("/gen_run%03ld.root", r));
    }
    if( files.empty() ){ printf("\033[31m Monitor: no runs given. Monitor(\"42\"), Monitor(\"42-60,64\"), Monitor(\"last\")\033[m\n"); return false; }
    return true;
  }
  int LastRun(){
    const char * ana = gSystem->Getenv("SOLARISANADIR");
    std::string p = std::string(ana ? ana : "..") + "/data_raw/expInfo.jsonc";
    try{
      jsonc::json j = jsonc::ParseFile(p);
      return j.at("runID").get<int>();
    }catch( const std::exception & e ){
      printf("\033[31m Monitor: \"last\" needs runID in %s: %s\033[m\n", p.c_str(), e.what());
      return -1;
    }
  }
  void Snapshot(std::vector<std::pair<Long64_t, Long_t>> & v){
    v.clear();
    for( auto & f : files ){
      Long_t id, flags, mt; Long64_t size;
      if( gSystem->GetPathInfo(f.c_str(), &id, &size, &flags, &mt) == 0 ) v.push_back({size, mt});
      else v.push_back({-1, 0});
    }
  }

  //--- histograms
  template<typename H, typename... A> H * New(A... a){ H * h = new H(a...); return Add(h); }

  void CreateHistograms(){
    TDirectory::TContext ctx(nullptr);
    const int nR = (int) monSettings.rawEnergyRange[0], nE = (int) monSettings.energyRange[0];
    const double * R = monSettings.rawEnergyRange.data() + 1;     /// low, high
    const double * E = monSettings.energyRange.data() + 1;
    geoToHist.assign(detGeo->array.size(), -1);
    for( size_t g = 0; g < detGeo->array.size(); g++ ){
      const Array & G = detGeo->array[g];
      if( !G.enable || G.firstDetID < 0 || G.numDet <= 0 ) continue;
      ArrayHists A;
      A.geo = g; 
      A.firstDetID = G.firstDetID; 
      A.numDet = G.numDet; 
      A.colDet = std::max(1, G.colDet);
      A.rowDet = std::max(1, G.numDet / A.colDet); 
      A.name = G.name.empty() ? Form("a%zu", g) : G.name;
      const std::string sfxs = Form("_%zu", g); const char * sfx = sfxs.c_str();
      const int lo = G.firstDetID, hi = G.firstDetID + G.numDet;
      A.he_ID  = New<TH2F>(Form("he_ID%s", sfx),  Form("Raw e vs ID (%s); ID; e (ch)", A.name.c_str()),  G.numDet, lo, hi, nR, R[0], R[1]);
      A.hxf_ID = New<TH2F>(Form("hxf_ID%s", sfx), Form("Raw xf vs ID (%s); ID; xf (ch)", A.name.c_str()), G.numDet, lo, hi, nR, R[0], R[1]);
      A.hxn_ID = New<TH2F>(Form("hxn_ID%s", sfx), Form("Raw xn vs ID (%s); ID; xn (ch)", A.name.c_str()), G.numDet, lo, hi, nR, R[0], R[1]);
      A.hArrayMulti = New<TH1I>(Form("hArrayMulti%s", sfx), Form("Array multiplicity, e and (xf or xn) (%s)", A.name.c_str()), G.numDet + 1, 0, G.numDet + 1);
      for( int k = 0; k < G.numDet; k++ ){
        const int id = lo + k;
        A.he.push_back(New<TH1F>(Form("he%d%s", id, sfx), Form("Raw e (ID=%d); e (ch); count", id), nR, R[0], R[1]));
        A.hxf.push_back(New<TH1F>(Form("hxf%d%s", id, sfx), Form("Raw xf (ID=%d); xf (ch); count", id), nR, R[0], R[1]));
        A.hxn.push_back(New<TH1F>(Form("hxn%d%s", id, sfx), Form("Raw xn (ID=%d); xn (ch); count", id), nR, R[0], R[1]));
        A.hxf_xn.push_back(New<TH2F>(Form("hxf_xn%d%s", id, sfx), Form("Raw xf vs xn (ID=%d); xf (ch); xn (ch)", id), nR, R[0], R[1], nR, R[0], R[1]));
        A.he_xs.push_back(New<TH2F>(Form("he_xs%d%s", id, sfx), Form("Raw e vs xf+xn (ID=%d); xf+xn (ch); e (ch)", id), nR, R[0], R[1], nR, R[0], R[1]));
        A.he_x.push_back(New<TH2F>(Form("he_x%d%s", id, sfx), Form("Raw e vs raw x (ID=%d); e (ch); x", id), nR, R[0], R[1], 300, -0.5, 1.5));
        A.hxfCal_xnCal.push_back(New<TH2F>(Form("hxfCal_xnCal%d%s", id, sfx), Form("Corrected xf vs xn (ID=%d); xf (ch); xn (ch)", id), nR, 0, R[1], nR, 0, R[1]));
        A.he_xsCal.push_back(New<TH2F>(Form("he_xsCal%d%s", id, sfx), Form("Raw e vs corrected xf+xn (ID=%d); xf+xn (ch); e (ch)", id), nR, R[0], R[1], nR, R[0], R[1]));
        A.heCal.push_back(New<TH1F>(Form("heCal%d%s", id, sfx), Form("Corrected e (ID=%d); e (MeV); count", id), nE, E[0], E[1]));
      }
      const double z0 = G.zMin - 50, z1 = G.zMax + 50;
      A.heCal_ID  = New<TH2F>(Form("heCal_ID%s", sfx),  Form("E vs ID (%s); ID; E (MeV)", A.name.c_str()), G.numDet, lo, hi, nE, E[0], E[1]);
      A.heCal_z   = New<TH2F>(Form("heCal_z%s", sfx),   Form("E vs Z (%s); Z (mm); E (MeV)", A.name.c_str()), 400, z0, z1, nE, E[0], E[1]);
      A.heCal_zGC = New<TH2F>(Form("heCal_zGC%s", sfx), Form("E vs Z, recoil gated (%s); Z (mm); E (MeV)", A.name.c_str()), 400, z0, z1, nE, E[0], E[1]);
      const int nT = (int) monSettings.coinTimeRange[0];
      A.htDiff  = New<TH1F>(Form("htDiff%s", sfx),  Form("t_{recoil} - t_{e} (%s); ns; count", A.name.c_str()), nT, monSettings.coinTimeRange[1], monSettings.coinTimeRange[2]);
      A.htDiffg = New<TH1F>(Form("htDiffg%s", sfx), Form("t_{recoil} - t_{e}, in a recoil cut (%s); ns; count", A.name.c_str()), nT, monSettings.coinTimeRange[1], monSettings.coinTimeRange[2]);
      A.htDiffg->SetLineColor(kRed);
      geoToHist[g] = (int) arrayHists.size();
      arrayHists.push_back(A);
    }
    if( arrayHists.empty() ) printf("\033[33m Monitor: no enabled array with firstDetID in %s\033[m\n", monSettings.configFile.c_str());
    CreateHistogramsRecoil(monDetail::MappingNDet("recoil"));   /// as many as Mapping.h maps
  }
  void CreateHistogramsRecoil(int nDet){
    TDirectory::TContext ctx(nullptr);
    if( nDet <= 0 ) return;                  /// no recoil in Mapping.h: no recoil histograms
    const int nRE = (int) monSettings.rdtERange[0], nRD = (int) monSettings.rdtDERange[0], nID = std::max(nRE, nRD);
    const double * RE = monSettings.rdtERange.data() + 1, * RD = monSettings.rdtDERange.data() + 1;   /// low, high
    const double lo = std::min(RE[0], RD[0]), hi = std::max(RE[1], RD[1]);
    hrdtID = New<TH2F>("hrdt_ID", "Recoil vs ID; ID; recoil", nDet, 0, nDet, nID, lo, hi);
    hrdtMulti = New<TH1I>("hrdtMulti", "Recoil multiplicity", nDet + 1, 0, nDet + 1);
    for( int i = 0; i < nDet; i++ ){
      if( i % 2 == 0 ) hrdt.push_back(New<TH1F>(Form("hrdt%d", i), Form("Recoil E (ID=%d); E; count", i), nRE, RE[0], RE[1]));
      else             hrdt.push_back(New<TH1F>(Form("hrdt%d", i), Form("Recoil dE (ID=%d); dE; count", i), nRD, RD[0], RD[1]));
    }
    for( int s = 0; s < (nDet + 1) / 2; s++ ){
      hrdt2D.push_back(New<TH2F>(Form("hrdt2D%d", s), Form("Recoil dE vs E (sector %d: E=ID %d, dE=ID %d); E; dE", s, 2 * s, 2 * s + 1), nRE, RE[0], RE[1], nRD, RD[0], RD[1]));
      hrdt2Dg.push_back(New<TH2F>(Form("hrdt2Dg%d", s), Form("Recoil dE vs E, in time with an array hit (sector %d); E; dE", s), nRE, RE[0], RE[1], nRD, RD[0], RD[1]));
    }
  }

  //--- channels: reactions x beams; per array the reaching ones, the Ex reference, Ex or Q
  void SetUpReactChannels(){
    TDirectory::TContext ctx(nullptr);
    const ReactionConfig & RC = cfg->reaction;
    const std::string cfgDir = monDetail::DirOf(monSettings.configFile);
    printf("=================== Monitor: reactions (config %s)\n", monSettings.configFile.c_str());
    reactChannels.resize(RC.recoil.size());
    for( size_t i = 0; i < RC.recoil.size(); i++ ){
      ReactChannel & c = reactChannels[i];
      const Recoil & r = RC.recoil[i];
      c.index = (int) i;
      c.name = r.name;
      if( !r.enabled ) continue;
      for( auto & A : arrayHists ){
        const Array & G = detGeo->array[A.geo];
        if( r.side == "both" || (r.side == "upstream" && G.firstPos < 0) || (r.side == "downstream" && G.firstPos > 0) ){
          A.reach.push_back((int) i);
          c.active = true;
        }
      }
      if( !c.active ){ printf("\033[33m   %-24s side \"%s\" has no enabled array\033[m\n", c.name.c_str(), r.side.c_str()); continue; }

      //--- reaction, Q0 and beam energy at the vertex
      c.reaction.SetReactionFromReactionConfigClass(RC, i);
      c.q0 = c.reaction.GetQValue();
      double eu = RC.beamEnergy;
      std::string where = "target entrance";
      if( monSettings.beamAtMidTarget ){
        const std::string tab = cfgDir + r.beamStoppingPowerFile;
        if( !r.beamStoppingPowerFile.empty() && !gSystem->AccessPathName(tab.c_str()) && c.beamTable.LoadTable(tab) ){
          c.hasTable = true;
          eu = MidTarget(c, RC.beamEnergy);
          where = Form("mid-target, %s", tab.c_str());
        }else where = Form("target entrance: no stopping table %s (Solaris stopping)", tab.c_str());
      }
      c.meanEMeVu = eu;
      SetBeam(c, eu);
      printf("   %-24s Q0 %8.4f MeV, beam %.4f MeV/u (%s)\n", c.name.c_str(), c.q0, eu, where.c_str());
    }

    //--- per array: Ex with the only reaction, or Q with the first of several
    const double exBin = monSettings.exRange[0];
    for( auto & A : arrayHists ){
      if( A.reach.empty() ){ printf("\033[33m   array %-10s no enabled reaction reaches it: no Ex\033[m\n", A.name.c_str()); continue; }
      A.ref = A.reach[0];
      A.useQ = A.reach.size() > 1;
      ReactChannel & ref = reactChannels[A.ref];
      ref.isRef = true;
      A.q0 = ref.q0;
      double lo = monSettings.exRange[1], hi = monSettings.exRange[2], bin = exBin;
      if( A.useQ ){
        std::vector<double> q;
        for( int ci : A.reach ){
          const auto & lv = RC.exList[ci].ExList;
          if( lv.empty() ) q.push_back(reactChannels[ci].q0);
          for( auto & l : lv ) q.push_back(reactChannels[ci].q0 - l.Ex);
        }
        A.qLines = q;
        if( monSettings.qRange[0] > 0 ){ bin = monSettings.qRange[0]; lo = monSettings.qRange[1]; hi = monSettings.qRange[2]; }
        else{
          lo = *std::min_element(q.begin(), q.end()); hi = *std::max_element(q.begin(), q.end());
          const double pad = hi - lo < 1 ? 1 : (hi - lo) * 0.15;   /// as solSim's pQCal
          lo -= pad; hi += pad;
        }
        //--- Q from one reference is wrong for a reaction with another light ejectile (e and z read as the wrong particle)
        for( int ci : A.reach ){
          const Recoil & a = RC.recoil[A.ref], & b = RC.recoil[ci];
          if( a.lightA != b.lightA || a.lightZ != b.lightZ )
            printf("\033[31m   array %-10s %s has another light ejectile than the reference %s: its Q is wrong\033[m\n", A.name.c_str(), b.name.c_str(), a.name.c_str());
        }
      }
      A.nBin = std::max(1, (int) std::lround((hi - lo) / bin * 1000));
      A.lo = lo; A.hi = hi;
      printf("   array %-10s %s\n", A.name.c_str(), ArrayReactionText(A).c_str());

      //--- the main cut's detailed plots
      const std::string sfxs = Form("_%d", A.geo); const char * sfx = sfxs.c_str();
      const char * v = A.Var();
      const std::array<double, 3> & T = monSettings.thetaCMRange;
      A.hExQ_ThetaCM = New<TH2F>(Form("h%s_ThetaCM%s", v, sfx), Form("%s vs #theta_{CM}, main cut (%s); #theta_{CM} (deg); %s (MeV)", v, A.name.c_str(), v), (int) T[0], T[1], T[2], A.nBin, lo, hi);
      for( int k = 0; k < A.numDet; k++ ){
        const int id = A.firstDetID + k;
        A.hExQi.push_back(New<TH1F>(Form("h%si%d%s", v, id, sfx), Form("%s (ID=%d), main cut; %s (MeV); count", v, id, v), A.nBin, lo, hi));
        A.hExQ_x.push_back(New<TH2F>(Form("h%s_xCal%d%s", v, id, sfx), Form("%s vs X (ID=%d), main cut; X; %s (MeV)", v, id, v), 300, -0.1, 1.1, A.nBin, lo, hi));
      }
    }
  }
  std::string ArrayReactionText(const ArrayHists & A) const {
    if( A.ref < 0 ) return "no reaction: no Ex";
    if( !A.useQ ) return "Ex with " + reactChannels[A.ref].name;
    std::string t = Form("Q = Q0 - Ex with %s (Q0 %.4f MeV); also", reactChannels[A.ref].name.c_str(), A.q0);
    for( size_t i = 1; i < A.reach.size(); i++ ) t += " " + reactChannels[A.reach[i]].name;
    return t;
  }

  //--- recoil cuts: named, in the analysis.jsonc order; one Ex (or Q) histogram per cut per array
  void SetUpCuts(){
    TDirectory::TContext ctx(nullptr);
    printf("=================== Monitor: recoil cuts (analysis.jsonc monitor.recoilCuts)\n");
    if( monSettings.recoilCuts.empty() ) printf("\033[33m   no recoil cut: no Ex (add one, or \"all\": \"none\")\033[m\n");
    for( auto & kv : monSettings.recoilCuts ){
      RecoilCut k;
      k.name = kv.first;
      k.spec = kv.second;
      std::string why;
      if( k.spec == "none" ) k.none = true;
      else if( !LoadCut(k, why) ){ printf("\033[31m   %-16s %s: %s: not used\033[m\n", k.name.c_str(), k.spec.c_str(), why.c_str()); continue; }
      const int ki = (int) recoilCuts.size();
      k.color = monDetail::CutColor(ki);
      for( TCutG * g : k.cuts ) if( g ){ g->SetLineColor(k.color); g->SetLineWidth(2); }
      for( auto & A : arrayHists ){
        TH1F * h = nullptr;
        if( A.ref >= 0 ){
          const char * v = A.Var();
          h = New<TH1F>(Form("h%s_k%d_%d", v, ki, A.geo), Form("%s, cut %s (%s); %s (MeV); count / %.0f keV", v, k.name.c_str(), A.name.c_str(), v, (A.hi - A.lo) / A.nBin * 1000), A.nBin, A.lo, A.hi);
          h->SetLineColor(k.color);
          h->SetStats(0);
        }
        k.hExQ.push_back(h);
      }
      printf("   %-16s %s%s\n", k.name.c_str(), k.spec.c_str(), ki == 0 ? "   (main: E-Z gated, detailed Ex plots)" : "");
      recoilCuts.push_back(k);
    }
    for( auto & A : arrayHists )
      A.heCal_zGC->SetTitle(Form("E vs Z, %s (%s); Z (mm); E (MeV)", recoilCuts.empty() ? "no recoil cut" : ("cut " + recoilCuts[0].name).c_str(), A.name.c_str()));
  }
  bool LoadCut(RecoilCut & k, std::string & why){
    std::string file = k.spec, obj = "cutList";
    size_t colon = file.rfind(':');
    if( colon != std::string::npos && file.find(".root") < colon ){ obj = file.substr(colon + 1); file = file.substr(0, colon); }
    std::unique_ptr<TFile> f(TFile::Open(file.c_str()));
    if( !f || f->IsZombie() ){ why = "cannot open " + file; return false; }
    TObject * o = f->Get(obj.c_str());
    if( !o ){ why = "no object \"" + obj + "\" in " + file; return false; }
    if( TCutG * g = dynamic_cast<TCutG *>(o) ){ k.cuts.push_back((TCutG *) g->Clone()); }
    else if( TObjArray * a = dynamic_cast<TObjArray *>(o) ){
      for( int i = 0; i < a->GetEntriesFast(); i++ ){
        TCutG * g = dynamic_cast<TCutG *>(a->At(i));
        k.cuts.push_back(g ? (TCutG *) g->Clone() : nullptr);
      }
      if( k.cuts.size() == 1 ) k.cuts.push_back(nullptr);   /// a 1-entry list is sector 0 only, not "every sector"
    }else{ why = "\"" + obj + "\" is a " + o->ClassName() + ", not a TCutG or TObjArray"; return false; }
    return true;
  }
  bool InCut(const RecoilCut & k, const RecoilPair & p) const {
    if( !p.HasE() || !p.HasDE() ) return false;
    TCutG * g = k.Sector(p.sector);
    return g && g->IsInside(p.E(), p.DE());
  }
  /// beam energy [MeV/u] at mid-target from the energy at the entrance; unchanged without a table
  double MidTarget(ReactChannel & c, double entranceMeVu){
    if( !c.hasTable ) return entranceMeVu;
    const ReactionConfig & RC = cfg->reaction;
    const double A = RC.recoil[c.index].beamA;
    const double halfMg = RC.targetMgcm2() / 2.;
    const double R = c.beamTable.Range(entranceMeVu * A) - halfMg;
    return R > 0 ? c.beamTable.EnergyFromRange(R) / A : 0;
  }
  void SetBeam(ReactChannel & c, double eu){
    c.reaction.SetIncidentEnergyAngle(eu, 0, 0);
    c.reaction.CalReactionConstant();
  }
  /// beam of this entry from the tracker: x, y and E (per channel's beam mass, then mid-target);
  /// config beam when the track is not ok
  void TrackBeam(double & bx, double & by){
    nBeamTrack++;
    const BeamTrack b = btr->Track();
    if( b.ok ){
      nBeamTrackOK++;
      bx = b.x;
      by = b.y;
      for( auto & c : reactChannels ){
        if( !c.isRef ) continue;
        const double eu = b.EMeVu(c.reaction.GetMass_A(), cfg->reaction.recoil[c.index].beamA);
        if( std::isnan(eu) ) continue;
        SetBeam(c, MidTarget(c, eu));
        c.atMean = false;
      }
    }else{
      bx = cfg->reaction.beamX;
      by = cfg->reaction.beamY;
      for( auto & c : reactChannels ) if( c.isRef && !c.atMean ){ SetBeam(c, c.meanEMeVu); c.atMean = true; }
    }
  }
  void ReportBeam(){
    if( !btr ){
      printf("   beam: config.jsonc for every entry (x %.2f mm, y %.2f mm, E %.4f MeV/u)\n",
             cfg->reaction.beamX, cfg->reaction.beamY, cfg->reaction.beamEnergy);
    }else{
      printf("   beam: tracker in %lld entries, config.jsonc for %lld\n", nBeamTrackOK, nBeamTrack - nBeamTrackOK);
    }
  }
  //--- drawing helpers
  TCanvas * Canvas(const std::string & name, const std::string & what, int x, int y, int w, int h){
    const std::string t = what + " | " + title;
    TCanvas * c = (TCanvas *) gROOT->GetListOfCanvases()->FindObject(name.c_str());
    if( c ){ c->Clear(); c->SetTitle(t.c_str()); }
    else c = new TCanvas(name.c_str(), t.c_str(), x, y, w, h);
    c->cd();
    return c;
  }
  void Grid(ArrayHists & A, const std::string & stem, const std::string & what, const std::function<void(int)> & draw, bool isLog = false){
    const int pad = 200;
    TCanvas * c = Canvas(stem + A.name, what + A.name, 150, 150, pad * A.colDet, pad * A.rowDet);
    c->Divide(A.colDet, A.rowDet);
    for( int k = 0; k < A.numDet; k++ ){
      c->cd(k + 1); gPad->SetGrid();
      if( isLog ) gPad->SetLogy();
      draw(k);
    }
  }
  void Diagonal(){
    TLine * l = new TLine(monSettings.rawEnergyRange[1], monSettings.rawEnergyRange[1], monSettings.rawEnergyRange[2], monSettings.rawEnergyRange[2]);
    l->SetLineColor(kRed); l->SetBit(TObject::kCanDelete); l->Draw("same");
  }
  /// every cut's Ex (or Q) of array ai overlaid, labelled in the cut colours; Q: dotted lines at the levels
  void DrawExQ(int ai){
    if( ai < 0 || ai >= (int) arrayHists.size() ) return;
    ArrayHists & A = arrayHists[ai];
    std::vector<TH1F *> hs;
    double top = 0;
    for( auto & k : recoilCuts ) if( k.hExQ[ai] ){ hs.push_back(k.hExQ[ai]); top = std::max(top, k.hExQ[ai]->GetMaximum()); }
    if( hs.empty() ){
      TLatex * t = new TLatex(0.2, 0.5, A.ref < 0 ? "no reaction reaches this array" : "no recoil cut");
      t->SetNDC(); t->SetBit(TObject::kCanDelete); t->Draw();
      return;
    }
    const double width = (A.hi - A.lo) / A.nBin * 1000;
    gPad->DrawFrame(A.lo, 0, A.hi, top * 1.25 + 1,
                    Form("%s, every recoil cut (%s); %s (MeV); count / %.0f keV", A.Var(), A.name.c_str(), A.Var(), width));
    for( TH1F * h : hs ) h->Draw("hist same");
    if( A.useQ ){
      for( double q : A.qLines ){
        if( q < A.lo || q > A.hi ) continue;
        TLine * l = new TLine(q, 0, q, top * 1.25 + 1);
        l->SetLineStyle(3); l->SetLineColor(kGray + 2); l->SetBit(TObject::kCanDelete); l->Draw();
      }
    }
    int line = 0;
    for( auto & k : recoilCuts ){
      if( !k.hExQ[ai] ) continue;
      TLatex * t = new TLatex(0.60, 0.85 - 0.055 * line++, Form("%s (%.0f)", k.name.c_str(), k.hExQ[ai]->GetEntries()));
      t->SetNDC(); t->SetTextSize(0.04); t->SetTextColor(k.color); t->SetBit(TObject::kCanDelete); t->Draw();
    }
  }
  /// every cut covering sector s, in its colour, labelled
  void DrawCuts(int s){
    int line = 0;
    for( auto & k : recoilCuts ){
      TCutG * g = k.none ? nullptr : k.Sector(s);
      if( !g ) continue;
      g->Draw("same");
      TLatex * t = new TLatex(0.15, 0.85 - 0.055 * line++, k.name.c_str());
      t->SetNDC(); t->SetTextSize(0.045); t->SetTextColor(k.color); t->SetBit(TObject::kCanDelete); t->Draw();
    }
  }
};

//============================================================= the session's monitor and prompt functions
inline ClassMonitor * gMonitor = nullptr;

inline Bool_t MonitorTick::HandleTimer(TTimer *){ ticks++; mon->CheckFiles(); return kTRUE; }

/// set up, fill, draw (or save PNGs in batch), save mon_*.root, and in online mode start watching
inline ClassMonitor * StartMonitor(const std::string & runs, const std::string & options, const MonSettings & s){
  printf("#####################################################################\n");
  printf("#######################       Monitor         #######################\n");
  printf("#####################################################################\n");
  delete gMonitor;
  gMonitor = new ClassMonitor(s);
  if( !gMonitor->Setup(runs, options) || !gMonitor->Process() ){ delete gMonitor; gMonitor = nullptr; return nullptr; }
  gStyle->SetOptStat("neiou");
  if( gMonitor->Batch() ){
    gMonitor->DrawAll();
    gMonitor->SavePNG();
  }else{
    gMonitor->Plot();
  }
  gMonitor->Save();
  if( gMonitor->Online() ) gMonitor->StartOnline();
  printf("\033[1;33m------------------- Monitor: plots -------------------\n");
  printf("   raw(isLog = false, array = -1)   raw e, xf, xn\n");
  printf("   cal(array = -1)                  calibrated\n");
  printf("   rdt(isLog = false)               recoil dE-E\n");
  printf("   ez(array = -1)                   E vs Z\n");
  printf("   excite(array = -1)               Ex (or Q), every cut overlaid\n");
  printf("   Plot()  Process()  StopOnline()\n");
  printf("   %s\n", gMonitor->Title().c_str());
  printf("------------------------------------------------------\033[0m\n");
  return gMonitor;
}

inline void raw(bool isLog = false, int array = -1){ if( gMonitor ) gMonitor->Raw(isLog, array); }
inline void cal(int array = -1){ if( gMonitor ) gMonitor->Cal(array); }
inline void rdt(bool isLog = false){ if( gMonitor ) gMonitor->RDT(isLog); }
inline void ez(int array = -1){ if( gMonitor ) gMonitor->EZ(array); }
inline void excite(int array = -1){ if( gMonitor ) gMonitor->Excite(array); }
inline void excited(int array = -1){ excite(array); }
inline void Plot(){ if( gMonitor ) gMonitor->Plot(); }
inline void Process(){ if( gMonitor && gMonitor->Process() ){ gMonitor->UpdateCanvases(); gMonitor->Save(); } }
inline void StopOnline(){ if( gMonitor ) gMonitor->StopOnline(); }

#endif
