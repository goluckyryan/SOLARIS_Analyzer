/// Monitor for this experiment: the user settings and hooks only. The engine (histograms, filling, canvases)
/// is armory/ClassMonitor.h, common to every experiment branch.
///
///   Solaris monitor 42 / 42-60,64 --e-tag 228Th / --online / --batch     (or the panel, Solaris analysis)
///
/// runs this file INTERPRETED with the engine precompiled (armory/libSolMonitor.so, `make -C armory monitor`):
/// an edit here needs no compilation, the event loop runs compiled. By hand, from working/:
///
///   root -l -e 'gSystem->Load("../armory/libSolMonitor.so")' 'Monitor.C("42")'     the same
///   root -l 'Monitor.C+("42-60,64", "eTag=228Th")'     ACLiC instead: compiles all (~30 s after each edit);
///                                                      for heavy per-event code in OnEvent
///   root -l -b -q 'Monitor.C+("42", "batch")'          canvases to PNG + histograms to mon_run042.root
///
/// Options: eTag= rdtTag= xfxnCorr= xfxneCorr= xScaleCorr= corrDir= config= dir= online every= batch nosave entries=  (see ClassMonitor.h)
/// At the prompt: raw(), cal(), rdt(), ez(), excite(), Plot(), Process().

#include "../armory/ClassMonitor.h"

//^############################################ User settings
void UserSettings(MonSettings & s){

  //--- histogram ranges
  s.rawEnergyRange = {     0,   3000};    /// e, xf, xn [ch]
  s.energyRange    = {     0,     10};    /// eCal [MeV], E-z
  s.rdtERange      = {     0,   8000};    /// recoil E  (calibrated with correction_rdt_*.dat, else raw)
  s.rdtDERange     = {     0,   8000};    /// recoil dE
  s.thetaCMRange   = {     0,     50};    /// deg
  s.exRange        = {   100,     -2, 10};/// bin [keV], low [MeV], high [MeV]
  s.coinTimeRange  = {  -200,    200};    /// t_recoil - t_e [ns]

  //--- which hits
  s.arrayWindowNs  = -1;                  /// e x xf x xn window [ns]; -1 = SolBuilder's event window
  s.recoilWindowNs = -1;                  /// recoil E x dE window [ns]
  s.simpleOnly     = false;               /// only detectors with exactly 1 e, 1 xf, 1 xn

  //--- gates
  s.isTimeGateOn = true;
  s.timeGate     = {-50, 50};             /// t_recoil - t_e [ns]
  s.eCalCut      = {0.5, 20};             /// MeV
  s.xGate        = 0.9;                   /// cut out the detector edges
  s.thetaCMGate  = 10;                    /// deg
  s.skipDetID    = {11};

  /// recoil cut per channel of config.jsonc, by name. "16N(d,p)17N" also covers "16N[0.16](d,p)17N"
  /// (every beam of that reaction) unless that one has its own entry.
  ///   "cuts.root:cut_dp"  a TCutG (every sector) or a TObjArray of TCutG (one per sector); x = E, y = dE
  ///   "cuts.root"         the object "cutList"
  ///   "none"              no recoil requirement
  /// A channel without an entry gets no Ex spectrum. Draw cuts on the rdt() canvases (View -> Toolbar, the
  /// scissors), then save them: TFile f("cuts.root", "UPDATE"); cutg->Write("cut_dp");
  s.recoilCuts = {
    // {"16N(d,p)17N", "cuts.root:cut_dp"},
  };

  s.beamAtMidTarget = true;               /// beam energy at mid-target (needs `Solaris stopping` tables)

  //--- defaults of the options (`Solaris monitor` and the panel pass these from analysis.jsonc)
  s.configFile = "config.jsonc";
  s.corrDir    = "";                      /// correction_*.dat here
  s.eTag       = "none";                  /// correction_e_<eTag>.dat; "none" = raw e
  s.rdtTag     = "none";                  /// correction_rdt_<rdtTag>.dat; "none" = raw
  s.xfxnCorr   = true;                    /// correction_xf_xn.dat
  s.xfxneCorr  = true;                    /// correction_xfxn_e.dat
  s.xScaleCorr = true;                    /// correction_scaleX.dat
}

//^############################################ Hooks (optional)
/// Beam per entry: a calibrated measurement, or NaN = the config mean (each falls back on its own).
/// m.Reader() / m.ArrayReader() / m.RecoilReader() give the entry; bind extra branches in OnAttach.
double BeamX(ClassMonitor & m){ return NAN; }   /// mm
double BeamY(ClassMonitor & m){ return NAN; }   /// mm
double BeamE(ClassMonitor & m){ return NAN; }   /// MeV/u before the target

/// extra histograms: book with m.Add(new TH1F(...)) (reset and saved with the others), fill in OnEvent.
void OnBook(ClassMonitor & m){}
void OnAttach(ClassMonitor & m){}
void OnEvent(ClassMonitor & m){
  // for( const MonHit & h : m.Hits() ) if( h.good ) ...   /// h.id, h.eCal, h.x, h.z, h.ex[channel]
}

//^############################################ end of user settings

void Monitor(TString runs = "", TString options = ""){
  MonSettings s;
  UserSettings(s);
  s.beamX = BeamX; s.beamY = BeamY; s.beamE = BeamE;
  s.onBook = OnBook; s.onAttach = OnAttach; s.onEvent = OnEvent;
  StartMonitor(runs.Data(), options.Data(), s);
}
