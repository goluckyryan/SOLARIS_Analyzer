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
/// channel's recoil cut, repeatable; NAME= removes it), corrDir=D (default: here), config=F (default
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
///   Ex / thetaCM: each array hit under EACH enabled config.jsonc channel (reaction x beam) whose side
///     allows that array, when a telescope inside that channel's recoil cut is in the time gate
///     (t_recoil - t_e, the dE time when there is one). recoilCuts are keyed by channel name; a key without
///     the beam's [Ex] ("16N(d,p)17N") also covers "16N[0.16](d,p)17N". Cut value "file.root:name" (a TCutG
///     for every sector, or a TObjArray of TCutG, one per sector; x = E, y = dE, as hrdt2D), "file.root"
///     (object "cutList"), or "none" = no recoil requirement. A channel with no entry gets no Ex.
///   beam: BeamX / BeamY / BeamE hooks return a measurement or NaN (= the config mean); the energy is
///     taken at mid-target (beamAtMidTarget) from the beam's stopping table (`Solaris stopping`).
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
#include "TLegend.h"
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
  std::vector<std::pair<std::string, std::string>> recoilCuts;  /// {channel name, "cuts.root:name" | "none"}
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
  std::function<double(ClassMonitor &)> beamX, beamY, beamE;   /// mm, mm, MeV/u before the target; NaN = config mean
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

/// one reconstructed array hit of the current entry (m.Hits(), for onEvent)
struct MonHit {
  int id = -1, geo = -1;          /// detector ID, config.jsonc array index
  double e = NAN, eCal = NAN, x = NAN, z = NAN;
  ULong64_t tE = 0;
  bool good = false;              /// passed the eCal and X gates (z valid)
  std::vector<char> pass;         /// per channel: recoil cut + time gate passed
  std::vector<double> ex, thetaCM;/// per channel (NaN when not computed)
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
  inline std::string StripBeamEx(const std::string & name){   /// "16N[0.16](d,p)17N" -> "16N(d,p)17N"
    size_t a = name.find('['), b = name.find(']');
    if( a == std::string::npos || b == std::string::npos || b < a ) return name;
    return name.substr(0, a) + name.substr(b + 1);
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
  };
  /// a config.jsonc channel (reaction x beam) the Monitor reconstructs Ex with
  struct ReactChannel {
    int index = -1;                  /// in cfg.reaction.recoil
    std::string name, cutSpec;
    bool noCut = false;              /// "none": no recoil requirement
    bool active = false;             /// has a cut (or "none") and an array it may hit
    std::vector<TCutG *> cuts;       /// per sector (nullptr = that sector never passes); one entry = every sector
    std::vector<char> arrayOK;       /// per config array: side allows it
    TransferReaction reaction;
    double meanEMeVu = 0;            /// the config beam energy at the vertex used when BeamE is NaN
    bool atMean = true;
    TargetScattering beamTable;
    bool hasTable = false;
    TH1F * hEx = nullptr;
    TH2F * hEx_ThetaCM = nullptr;
    std::map<int, std::vector<TH1F *>> hExi;      /// per config array: per detector
    std::map<int, std::vector<TH2F *>> hEx_xCal;
  };

  explicit ClassMonitor(const MonSettings & s) : monSettings(s) {}
  ~ClassMonitor(){
    if( timer ){ timer->TurnOff(); delete timer; }
    delete tick;
    for( TH1 * h : hists ) delete h;
    for( auto & c : reactChannels ) for( TCutG * g : c.cuts ) delete g;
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
      else if( k == "recoilCut" ){      /// recoilCut=NAME=SPEC sets one channel's cut; NAME= (empty) removes it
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
    if( monSettings.onCreateHistograms ) monSettings.onCreateHistograms(*this);
    return true;
  }

  //=========================================================== processing
  /// (re)open the chain, reset every histogram and fill. Safe to call again (online, or by hand).
  bool Process(){
    nFill++;
    for( TH1 * h : hists ) h->Reset();
    monHits.clear();
    arr.reset();  //array class
    rdt.reset();  //rdt class

    reader.reset(); 
    chain.reset();
    chain.reset(new TChain("gen_tree"));
    runIDs.clear();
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

    reader.reset(new TTreeReader(chain.get()));
    try{  // reader needs to be alive while the ClassArray and ClassRecoil are alive
      arr.reset(new ClassArray(*reader, "array"));
      rdt.reset(new ClassRecoil(*reader, "recoil"));
    }catch( const std::exception & e ){
      printf("\033[31m Monitor: %s\033[m\n", e.what());
      arr.reset(); rdt.reset();
      return false;
    }
    if( !arr->Present() ) printf("\033[33m Monitor: no array branches in the tree\033[m\n");
    if( !rdt->Present() ) printf("\033[33m Monitor: no recoil branches: no recoil gate (only \"none\" channels get Ex)\033[m\n");
    arr->LoadCorrections(monSettings.corrDir, monSettings.eTag, false, monSettings.xfxnCorr, monSettings.xfxneCorr, monSettings.xScaleCorr);

    if( monSettings.onAttach ) monSettings.onAttach(*this);

    std::set<int> skip(monSettings.skipDetID.begin(), monSettings.skipDetID.end());
    const int nChan = (int) reactChannels.size();
    std::vector<char> sectorFilled;
    
    nBeam = {0, 0, 0}; 
    nBeamMeas = {0, 0, 0};
    nEntry = 0;

    //^=============================================== looping events
    TStopwatch watch; watch.Start();
    double frac = 0.1;
    const Long64_t stopAt = maxEntries > 0 ? std::min(maxEntries, nEntries) : nEntries;
    while( reader->Next() ){ // the arr and rdt readers are bound to the gen_tree, so they advance automatically
      if( nEntry >= stopAt ) break;
      nEntry++;
      monHits.clear();

      //--- beam for this entry
      double bx = monSettings.beamX ? monSettings.beamX(*this) : NAN;
      double by = monSettings.beamY ? monSettings.beamY(*this) : NAN;
      double bE = monSettings.beamE ? monSettings.beamE(*this) : NAN;
      nBeam[0]++; nBeam[1]++; nBeam[2]++;
      if( !std::isnan(bx) ) nBeamMeas[0]++; else bx = cfg->reaction.beamX;
      if( !std::isnan(by) ) nBeamMeas[1]++; else by = cfg->reaction.beamY;
      if( !std::isnan(bE) ) nBeamMeas[2]++;
      for( auto & c : reactChannels ){
        if( !c.active ) continue;
        if( !std::isnan(bE) ){ SetBeam(c, MidTarget(c, bE)); c.atMean = false; }
        else if( !c.atMean ){ SetBeam(c, c.meanEMeVu); c.atMean = true; }
      }

      //--- recoil
      std::vector<RecoilPair> pairs;
      if( rdt->Present() && hrdtID ){        /// hrdtID: Mapping.h maps a recoil
        const int n = rdt->N();
        for( int i = 0; i < n; i++ ){
          const int id = rdt->ID(i);
          const double v = rdt->E(i);
          hrdtID->Fill(id, v);
          if( id >= 0 && id < (int) hrdt.size() ) hrdt[id]->Fill(v);
        }
        hrdtMulti->Fill(n);
        pairs = rdt->Best();
        for( auto & p : pairs )
          if( p.HasE() && p.HasDE() && p.sector < (int) hrdt2D.size() ) hrdt2D[p.sector]->Fill(p.E(), p.DE());
      }
      sectorFilled.assign(hrdt2Dg.size(), 0);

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
          
          MonHit h;
          h.id = id; 
          h.geo = g; 
          h.e = c.E(); 
          h.tE = c.TE();
          h.pass.assign(nChan, 0); 
          h.ex.assign(nChan, NAN); 
          h.thetaCM.assign(nChan, NAN);
          h.eCal = c.ECal();

          if( h.eCal < monSettings.eCalCut[0] || monSettings.eCalCut[1] < h.eCal ){ monHits.push_back(h); continue; }
          A.heCal[k]->Fill(h.eCal);
          h.x = c.X();
          if( std::isnan(h.x) || std::fabs(h.x - 0.5) > monSettings.xGate / 2 ){ monHits.push_back(h); continue; }
          h.z = c.Z(*detGeo);
          if( std::isnan(h.z) ){ monHits.push_back(h); continue; }
          h.good = true;
          A.heCal_ID->Fill(id, h.eCal);
          A.heCal_z->Fill(h.z, h.eCal);

          //--- recoil coincidence, per channel
          bool anyPass = false;
          for( auto & p : pairs ){
            const ULong64_t tr = p.HasDE() ? p.TDE() : p.TE();
            const double dt = (double) tr - (double) h.tE;
            A.htDiff->Fill(dt);
            const bool inTime = !monSettings.isTimeGateOn || (monSettings.timeGate[0] <= dt && dt <= monSettings.timeGate[1]);
            if( !inTime ) continue;
            if( p.HasE() && p.HasDE() && p.sector < (int) sectorFilled.size() && !sectorFilled[p.sector] ){
              hrdt2Dg[p.sector]->Fill(p.E(), p.DE());
              sectorFilled[p.sector] = 1;
            }
            bool inAny = false;
            for( int ci = 0; ci < nChan; ci++ ){
              ReactChannel & ch = reactChannels[ci];
              if( !ch.active || ch.noCut || !ch.arrayOK[g] ) continue;
              if( InCut(ch, p) ){ h.pass[ci] = 1; inAny = true; }
            }
            if( inAny ) A.htDiffg->Fill(dt);
          }

          for( int ci = 0; ci < nChan; ci++ ){
            ReactChannel & ch = reactChannels[ci];
            if( ch.active && ch.noCut && ch.arrayOK[g] ) h.pass[ci] = 1;
            if( !h.pass[ci] ) continue;
            anyPass = true;
            const Array & G = detGeo->array[g];
            const int row = (id - G.firstDetID) / G.colDet;
            auto r = ch.reaction.CalExThetaCM(h.eCal, h.z, detGeo->Bfield, G.detPerpDist, row, G.rowDet, bx, by);
            h.ex[ci] = r.first; h.thetaCM[ci] = r.second;
            if( std::isnan(r.first) || !(r.second > monSettings.thetaCMGate) ) continue;
            ch.hEx->Fill(r.first);
            ch.hEx_ThetaCM->Fill(r.second, r.first);
            ch.hExi[g][k]->Fill(r.first);
            ch.hEx_xCal[g][k]->Fill(h.x, r.first);
          }
          
          if( anyPass ) A.heCal_zGC->Fill(h.z, h.eCal);
          monHits.push_back(h);
        }
      }
      for( size_t a = 0; a < arrayHists.size(); a++ ) arrayHists[a].hArrayMulti->Fill(multi[a]);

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
      c->cd(4); DrawExOverlay(A.geo);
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
    TCanvas * c = Canvas("cRDT", "Recoil dE vs E", 300, 0, 1200, 700);
    c->Divide((nSec + 1) / 2, 2);
    for( int s = 0; s < nSec; s++ ){
      c->cd(s + 1); if( isLog ) gPad->SetLogz();
      hrdt2D[s]->Draw("col");
      for( auto & ch : reactChannels ){
        if( !ch.active || ch.noCut ) continue;
        TCutG * g = ch.cuts.size() == 1 ? ch.cuts[0] : (s < (int) ch.cuts.size() ? ch.cuts[s] : nullptr);
        if( g ) g->Draw("same");
      }
    }
    TCanvas * cg = Canvas("cRDTg", "Recoil dE vs E, in time with an array hit", 350, 50, 1200, 700);
    cg->Divide((nSec + 1) / 2, 2);
    for( int s = 0; s < nSec; s++ ){ cg->cd(s + 1); if( isLog ) gPad->SetLogz(); hrdt2Dg[s]->Draw("col"); }
    TCanvas * cid = Canvas("cRDTID", "Recoil vs ID", 400, 100, 600, 500);
    cid->cd(); if( isLog ) gPad->SetLogz(); hrdtID->Draw("colz");
    const int n = (int) hrdt.size();
    TCanvas * cs = Canvas("cRDTS", "Recoil single", 450, 150, 800, 900);
    cs->Divide(2, (n + 1) / 2);
    for( int i = 0; i < n; i++ ){ cs->cd(i + 1); if( isLog ) gPad->SetLogy(); hrdt[i]->Draw(); }
  }
  void Excite(int channel = -1){
    for( auto & ch : reactChannels ){
      if( !ch.active || (channel >= 0 && ch.index != channel) ) continue;
      TCanvas * c = Canvas(Form("cEx_c%d", ch.index), "Ex " + ch.name, 500, 100, 1000, 650);
      c->Divide(2, 1);
      c->cd(1); ch.hEx->Draw();
      c->cd(2); ch.hEx_ThetaCM->Draw("colz");
      for( auto & kv : ch.hExi ){
        ArrayHists & A = arrayHists[geoToHist[kv.first]];
        auto & hi = kv.second;
        auto & hx = ch.hEx_xCal[kv.first];
        Grid(A, Form("cExi_c%d_", ch.index), "Ex per detector " + ch.name + " ", [&](int k){ hi[k]->Draw(); });
        Grid(A, Form("cExX_c%d_", ch.index), "Ex vs X " + ch.name + " ", [&](int k){ hx[k]->Draw("col"); });
      }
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
    for( auto & c : reactChannels ) m.AddLine(("channel = " + c.name + " | cut " + (c.cutSpec.empty() ? "-" : c.cutSpec) + (c.active ? "" : " | no Ex")).c_str());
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
        keys(r, ".ranges", {"rawE", "eCal", "rdtE", "rdtDE", "thetaCM", "coinTime", "ex"});
        if( r.contains("rawE") ) monSettings.rawEnergyRange = axis(r["rawE"], ".ranges.rawE", false);
        if( r.contains("eCal") ) monSettings.energyRange = axis(r["eCal"], ".ranges.eCal", false);
        if( r.contains("rdtE") ) monSettings.rdtERange = axis(r["rdtE"], ".ranges.rdtE", false);
        if( r.contains("rdtDE") ) monSettings.rdtDERange = axis(r["rdtDE"], ".ranges.rdtDE", false);
        if( r.contains("thetaCM") ) monSettings.thetaCMRange = axis(r["thetaCM"], ".ranges.thetaCM", false);
        if( r.contains("coinTime") ) monSettings.coinTimeRange = axis(r["coinTime"], ".ranges.coinTime", false);
        if( r.contains("ex") ) monSettings.exRange = axis(r["ex"], ".ranges.ex", true);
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
  /// one channel's recoil cut (the recoilCut= option); spec "" removes it
  void SetRecoilCut(const std::string & name, const std::string & spec){
    auto & v = monSettings.recoilCuts;
    v.erase(std::remove_if(v.begin(), v.end(), [&](const std::pair<std::string, std::string> & kv){ return kv.first == name; }), v.end());
    if( !spec.empty() ) v.push_back({name, spec});
  }
  const std::vector<MonHit> & Hits() const { return monHits; }
  std::vector<ReactChannel> & ReactChannels(){ return reactChannels; }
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

  std::vector<TH1 *> hists;
  std::vector<ArrayHists> arrayHists;
  std::vector<int> geoToHist;
  TH2F * hrdtID = nullptr;
  TH1I * hrdtMulti = nullptr;
  std::vector<TH1F *> hrdt;
  std::vector<TH2F *> hrdt2D, hrdt2Dg;
  std::vector<ReactChannel> reactChannels;
  std::vector<MonHit> monHits;
  std::array<Long64_t, 3> nBeam = {0, 0, 0}, nBeamMeas = {0, 0, 0};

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

  //--- channels: reactions x beams, cuts, beam energy
  void SetUpReactChannels(){
    TDirectory::TContext ctx(nullptr);
    const ReactionConfig & RC = cfg->reaction;
    const std::string cfgDir = monDetail::DirOf(monSettings.configFile);
    std::set<std::string> used;
    const int nEx = std::max(1, (int) std::lround((monSettings.exRange[2] - monSettings.exRange[1]) / monSettings.exRange[0] * 1000));
    printf("=================== Monitor: channels (config %s)\n", monSettings.configFile.c_str());
    reactChannels.resize(RC.recoil.size());
    for( size_t i = 0; i < RC.recoil.size(); i++ ){
      ReactChannel & c = reactChannels[i];
      const Recoil & r = RC.recoil[i];
      c.index = (int) i;
      c.name = r.name;
      if( !r.enabled ) continue;
      c.arrayOK.assign(detGeo->array.size(), 0);
      bool anyArray = false;
      for( size_t g = 0; g < detGeo->array.size(); g++ ){
        const Array & G = detGeo->array[g];
        const bool sideOK = r.side == "both" || (r.side == "upstream" && G.firstPos < 0) || (r.side == "downstream" && G.firstPos > 0);
        c.arrayOK[g] = sideOK && geoToHist[g] >= 0;
        anyArray |= (bool) c.arrayOK[g];
      }
      //--- the cut
      const std::string bare = monDetail::StripBeamEx(c.name);
      for( auto & kv : monSettings.recoilCuts ) if( kv.first == c.name ){ c.cutSpec = kv.second; used.insert(kv.first); }
      if( c.cutSpec.empty() ) for( auto & kv : monSettings.recoilCuts ) if( kv.first == bare ){ c.cutSpec = kv.second; used.insert(kv.first); }
      std::string why;
      if( c.cutSpec == "none" ) c.noCut = true;
      else if( !c.cutSpec.empty() && !LoadCut(c, why) ){ printf("\033[31m   %-24s cut %s: %s: no Ex\033[m\n", c.name.c_str(), c.cutSpec.c_str(), why.c_str()); continue; }
      if( c.cutSpec.empty() ){ printf("\033[33m   %-24s no recoil cut (analysis.jsonc monitor.recoilCuts): no Ex spectrum\033[m\n", c.name.c_str()); continue; }
      if( !anyArray ){ printf("\033[33m   %-24s side \"%s\" has no enabled array: no Ex\033[m\n", c.name.c_str(), r.side.c_str()); continue; }
      c.active = true;

      //--- reaction and beam energy at the vertex
      c.reaction.SetReactionFromReactionConfigClass(RC, i);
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
      printf("   %-24s cut %-22s beam %.4f MeV/u (%s)\n", c.name.c_str(), c.cutSpec.c_str(), eu, where.c_str());

      const std::string sfxs = Form("_c%zu", i); const char * sfx = sfxs.c_str();
      c.hEx = New<TH1F>(Form("hEx%s", sfx), Form("Ex %s; Ex (MeV); count / %.0f keV", c.name.c_str(), monSettings.exRange[0]), nEx, monSettings.exRange[1], monSettings.exRange[2]);
      c.hEx_ThetaCM = New<TH2F>(Form("hEx_ThetaCM%s", sfx), Form("Ex vs #theta_{CM} %s; #theta_{CM} (deg); Ex (MeV)", c.name.c_str()), (int) monSettings.thetaCMRange[0], monSettings.thetaCMRange[1], monSettings.thetaCMRange[2], nEx, monSettings.exRange[1], monSettings.exRange[2]);
      for( size_t g = 0; g < detGeo->array.size(); g++ ){
        if( !c.arrayOK[g] ) continue;
        const Array & G = detGeo->array[g];
        for( int k = 0; k < G.numDet; k++ ){
          const int id = G.firstDetID + k;
          c.hExi[g].push_back(New<TH1F>(Form("hExi%d%s", id, sfx), Form("Ex (ID=%d) %s; Ex (MeV); count", id, c.name.c_str()), nEx, monSettings.exRange[1], monSettings.exRange[2]));
          c.hEx_xCal[g].push_back(New<TH2F>(Form("hEx_xCal%d%s", id, sfx), Form("Ex vs X (ID=%d) %s; X; Ex (MeV)", id, c.name.c_str()), 300, -0.1, 1.1, nEx, monSettings.exRange[1], monSettings.exRange[2]));
        }
      }
    }
    for( auto & kv : monSettings.recoilCuts )
      if( !used.count(kv.first) ) printf("\033[33m   recoilCuts key \"%s\" matches no enabled channel\033[m\n", kv.first.c_str());
  }
  bool LoadCut(ReactChannel & c, std::string & why){
    std::string file = c.cutSpec, obj = "cutList";
    size_t colon = file.rfind(':');
    if( colon != std::string::npos && file.find(".root") < colon ){ obj = file.substr(colon + 1); file = file.substr(0, colon); }
    std::unique_ptr<TFile> f(TFile::Open(file.c_str()));
    if( !f || f->IsZombie() ){ why = "cannot open " + file; return false; }
    TObject * o = f->Get(obj.c_str());
    if( !o ){ why = "no object \"" + obj + "\" in " + file; return false; }
    if( TCutG * g = dynamic_cast<TCutG *>(o) ){ c.cuts.push_back((TCutG *) g->Clone()); }
    else if( TObjArray * a = dynamic_cast<TObjArray *>(o) ){
      for( int i = 0; i < a->GetEntriesFast(); i++ ){
        TCutG * g = dynamic_cast<TCutG *>(a->At(i));
        c.cuts.push_back(g ? (TCutG *) g->Clone() : nullptr);
      }
      if( c.cuts.size() == 1 ) c.cuts.push_back(nullptr);   /// a 1-entry list is sector 0 only, not "every sector"
    }else{ why = "\"" + obj + "\" is a " + o->ClassName() + ", not a TCutG or TObjArray"; return false; }
    for( TCutG * g : c.cuts ) if( g ) g->SetLineColor(kRed + (int) (&c - &reactChannels[0]) % 4);
    return true;
  }
  bool InCut(const ReactChannel & c, const RecoilPair & p) const {
    if( !p.HasE() || !p.HasDE() ) return false;
    TCutG * g = c.cuts.size() == 1 ? c.cuts[0] : (p.sector < (int) c.cuts.size() ? c.cuts[p.sector] : nullptr);
    return g && g->IsInside(p.E(), p.DE());
  }
  /// beam energy [MeV/u] at mid-target from the energy at the entrance; unchanged without a table
  double MidTarget(ReactChannel & c, double entranceMeVu){
    if( !c.hasTable ) return entranceMeVu;
    const ReactionConfig & RC = cfg->reaction;
    const double A = RC.recoil[c.index].beamA;
    const double halfMg = RC.targetDensity * RC.targetThickness * 1000. / 2.;
    const double R = c.beamTable.Range(entranceMeVu * A) - halfMg;
    return R > 0 ? c.beamTable.EnergyFromRange(R) / A : 0;
  }
  void SetBeam(ReactChannel & c, double eu){
    c.reaction.SetIncidentEnergyAngle(eu, 0, 0);
    c.reaction.CalReactionConstant();
  }
  void ReportBeam(){
    const char * nm[3] = {"x", "y", "E"};
    for( int i = 0; i < 3; i++ ){
      if( nBeamMeas[i] == 0 ) printf("   beam %s: config mean for every entry\n", nm[i]);
      else printf("   beam %s: measured in %lld entries, config mean for %lld\n", nm[i], nBeamMeas[i], nBeam[i] - nBeamMeas[i]);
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
  void DrawExOverlay(int geo){
    TLegend * leg = new TLegend(0.6, 0.75, 0.9, 0.9);
    leg->SetBit(TObject::kCanDelete);
    bool first = true;
    int col = 1;
    for( auto & ch : reactChannels ){
      if( !ch.active || !ch.arrayOK[geo] ) continue;
      ch.hEx->SetLineColor(col == 3 ? 6 : col);
      ch.hEx->Draw(first ? "" : "same");
      leg->AddEntry(ch.hEx, ch.name.c_str(), "l");
      first = false; col++;
    }
    if( first ){ delete leg; printf(" no Ex for array %d (no recoil cut?)\n", geo); }
    else leg->Draw();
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
  printf("   excite(channel = -1)             Ex, per channel\n");
  printf("   Plot()  Process()  StopOnline()\n");
  printf("   %s\n", gMonitor->Title().c_str());
  printf("------------------------------------------------------\033[0m\n");
  return gMonitor;
}

inline void raw(bool isLog = false, int array = -1){ if( gMonitor ) gMonitor->Raw(isLog, array); }
inline void cal(int array = -1){ if( gMonitor ) gMonitor->Cal(array); }
inline void rdt(bool isLog = false){ if( gMonitor ) gMonitor->RDT(isLog); }
inline void ez(int array = -1){ if( gMonitor ) gMonitor->EZ(array); }
inline void excite(int channel = -1){ if( gMonitor ) gMonitor->Excite(channel); }
inline void excited(int channel = -1){ excite(channel); }
inline void Plot(){ if( gMonitor ) gMonitor->Plot(); }
inline void Process(){ if( gMonitor && gMonitor->Process() ){ gMonitor->UpdateCanvases(); gMonitor->Save(); } }
inline void StopOnline(){ if( gMonitor ) gMonitor->StopOnline(); }

#endif
