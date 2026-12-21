/// Monitor for this experiment: the hooks only (extra histograms, filling, beam per entry). The engine
/// (histograms, filling, canvases) is armory/ClassMonitor.h, common to every experiment branch. The
/// settings (ranges, gates, recoil cuts, correction tags) are in analysis.jsonc "monitor" (also set by the
/// panel; `Solaris rdtcut` writes the recoil cuts there).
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
/// Options (override analysis.jsonc): analysis= eTag= xfxnCorr= xfxneCorr= xScaleCorr= recoilCut=NAME=SPEC
///   corrDir= config= dir= online every= batch nosave entries=  (see ClassMonitor.h)
/// At the prompt: raw(), cal(), rdt(), ez(), excite(), Plot(), Process().

#include "../armory/ClassMonitor.h"

//^############################################ Hooks (optional)
/// Beam per entry: a calibrated measurement, or NaN = the config mean (each falls back on its own).
/// m.Reader() / m.ArrayReader() / m.RecoilReader() give the entry; bind extra branches in OnAttach.
double BeamX(ClassMonitor & m){ return NAN; }   /// mm
double BeamY(ClassMonitor & m){ return NAN; }   /// mm
double BeamE(ClassMonitor & m){ return NAN; }   /// MeV/u before the target

/// extra histograms: create with m.Add(new TH1F(...)) (reset and saved with the others), fill in OnEvent.

//--- recoil rate vs time, per recoil ID (rate [Hz] = counts per bin / bin width). rdtRate() at the prompt.
/// The time axis is the engine's: m.TimeSec(t), m.DurationSec() (chained runs laid end to end).
std::vector<TH1F *> hRdtRate;                    /// [recoil ID]
TH1F * hRdtRateAll = nullptr;                    /// every recoil hit
double rateBinSec = 1;

void OnCreateHistograms(ClassMonitor & m){
  hRdtRateAll = m.Add(new TH1F("hRdtRateAll", "recoil rate, all IDs; time [s]; rate [Hz]", 1, 0, 1));
  for( int id = 0; id < monDetail::MappingNDet("recoil"); id++ )       /// the recoil detectors of Mapping.h
    hRdtRate.push_back(m.Add(new TH1F(Form("hRdtRate%d", id), Form("recoil ID %d rate; time [s]; rate [Hz]", id), 1, 0, 1)));
}

void OnAttach(ClassMonitor & m){                 /// every (re)open: online the run grows, so the time axis too
  rateBinSec = std::max(1.0, std::ceil(m.DurationSec() / 1000));   /// <= ~1000 bins, at least 1 s
  const int nBin = (int) std::ceil(m.DurationSec() / rateBinSec) + 1;
  for( TH1F * h : hRdtRate ) h->SetBins(nBin, 0, nBin * rateBinSec);
  hRdtRateAll->SetBins(nBin, 0, nBin * rateBinSec);
  hRdtRateAll->SetTitle(Form("recoil rate, all IDs (%g s bins); time [s]; rate [Hz]", rateBinSec));
}

void OnEvent(ClassMonitor & m){
  // for( const MonHit & h : m.Hits() ) if( h.good ) ...   /// h.id, h.eCal, h.x, h.z, h.ex[channel]
  ClassRecoil & r = m.RecoilReader();
  if( !r.Present() ) return;
  for( int i = 0; i < r.N(); i++ ){
    const double x = m.TimeSec(r.T(i));
    hRdtRateAll->Fill(x, 1.0 / rateBinSec);
    if( r.ID(i) < (int) hRdtRate.size() ) hRdtRate[r.ID(i)]->Fill(x, 1.0 / rateBinSec);
  }
}

/// the recoil rates: all IDs on top, then one pad per telescope (E = ID 2s, dE = ID 2s+1)
void rdtRate(bool isLog = false){
  if( !hRdtRateAll ) return;
  const int nSec = ((int) hRdtRate.size() + 1) / 2;
  TCanvas * c = (TCanvas *) gROOT->GetListOfCanvases()->FindObject("cRdtRate");
  if( c ) c->Clear(); else c = new TCanvas("cRdtRate", "Recoil rate", 500, 50, 1200, 300 * (1 + (nSec + 1) / 2));
  c->Divide(1, 2, 0.001, 0.001);
  c->cd(1); gPad->SetLogy(isLog); gPad->SetGrid();
  hRdtRateAll->SetLineColor(kBlack);
  hRdtRateAll->SetStats(0);
  hRdtRateAll->Draw("hist");
  TVirtualPad * lower = c->cd(2);
  lower->Divide(2, (nSec + 1) / 2, 0.001, 0.001);
  for( int s = 0; s < nSec; s++ ){
    lower->cd(s + 1); gPad->SetLogy(isLog); gPad->SetGrid();
    gPad->SetLeftMargin(0.08); gPad->SetBottomMargin(0.14);
    double top = 0;
    for( int id : {2 * s, 2 * s + 1} ) if( id < (int) hRdtRate.size() ) top = std::max(top, hRdtRate[id]->GetMaximum());
    bool first = true;
    for( int id : {2 * s, 2 * s + 1} ){
      if( id >= (int) hRdtRate.size() ) continue;
      TH1F * h = hRdtRate[id];
      h->SetLineColor(id % 2 == 0 ? kBlue : kRed);
      h->SetStats(0);
      h->SetTitle(Form("sector %d; time [s]; rate [Hz]", s));
      h->SetMaximum(isLog ? top * 2 : top * 1.1);
      for( TAxis * ax : {h->GetXaxis(), h->GetYaxis()} ){ ax->SetLabelSize(0.06); ax->SetTitleSize(0.06); }
      h->GetYaxis()->SetTitleOffset(0.6);
      h->Draw(first ? "hist" : "hist same");
      first = false;
    }
    for( int id : {2 * s, 2 * s + 1} ){          /// the labels in the line colours (on top of the histograms)
      if( id >= (int) hRdtRate.size() ) continue;
      TLatex * t = new TLatex(id % 2 == 0 ? 0.70 : 0.84, 0.92, Form("ID %d %s", id, id % 2 == 0 ? "E" : "dE"));
      t->SetNDC(); t->SetTextSize(0.07); t->SetTextColor(hRdtRate[id]->GetLineColor());
      t->Draw();
    }
  }
  c->Modified(); c->Update();
}

void OnDraw(ClassMonitor & m){ rdtRate(); }     /// batch: into the PNGs

//^############################################ end of hooks

void Monitor(TString runs = "", TString options = ""){
  MonSettings s;          /// filled from analysis.jsonc by StartMonitor
  s.beamX = BeamX; 
  s.beamY = BeamY; 
  s.beamE = BeamE;
  s.onCreateHistograms = OnCreateHistograms; 
  s.onAttach = OnAttach; 
  s.onEvent = OnEvent; 
  s.onDraw = OnDraw;
  if( StartMonitor(runs.Data(), options.Data(), s) && !gROOT->IsBatch() )
    printf("\033[1;33m   rdtRate(isLog = false)           recoil rate vs time (Monitor.C)\033[0m\n");
}
