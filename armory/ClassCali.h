#ifndef ClassCali_H
#define ClassCali_H

/// Gain matching of N channels, plus the xf/xn steps of two-ended (position-sensitive) detectors
/// (greatPlan Phase 5.1). Ported from digios Cali_xf_xn.C, Cali_e_single.C and Cali_xf_xn_to_e.C, without
/// the scanf prompts: every choice is an argument. It knows nothing about the array: you fill numbers per
/// channel, from any detector (array e, recoil, elum, ...); CaliFillArray() does it for the array.
///
///   ClassCali cal(60, 400, 1000, 2600);           /// 60 channels; e histogram: 400 bins, 1000 - 2600 ch
///   CaliFillArray(reader, arr, cal);              /// or cal.Fill(ch, e) / cal.Fill(ch, e, xf, xn) yourself
///   cal.FindPeaks(0.2);                           /// TSpectrum, threshold 0.2 of the tallest peak
///   cal.Match(CaliRef::Source("228Th"));          /// or CaliRef::Channel(7), CaliRef::Custom({3.18, 5.80})
///   cal.MatchXnToXf(8.785);                       /// events within 5 % of the 8.785 MeV peak
///   cal.MatchXfXnToE();
///   cal.PrintSummary();  cal.DrawGain();  cal.DrawXfXn();  cal.DrawXfXnE();
///   cal.Save("e", "working/");                    /// correction_e_228Th.dat, correction_xf_xn.dat, correction_xfxn_e.dat
///
/// 1. Gain match: per channel the peaks of its histogram are matched to the reference levels and fitted
///    with a line, E = a1 ch + a0. The reference is
///      CaliRef::Channel(Y)       the peaks of channel Y (all channels in Y's raw units; Y itself = identity)
///      CaliRef::Source(name)     a source's alpha energies [MeV]: "228Th" (7 lines), "148Gd244Cm";
///                                CaliRef::AddSource(name, {...}) adds one
///      CaliRef::Custom({...})    your own levels
///    Matching, in order: from the most pairs down, the subsets of peaks and levels whose line fit has every
///    residual within tolFrac (0.3 %) of the top level, the smallest rms of those; so a spurious peak or an
///    unresolved doublet (228Th 5.340 / 5.423) is dropped. With 2 levels: the 2 tallest peaks. (digios's
///    FindMatchingPair takes the most correlated subset, and pairs in order when the counts are equal.)
///    File correction_<stem>_<tag>.dat, tag = the reference ("228Th", "ch7", "custom"), one line per
///    channel "1/a1  a0" (1/a1: a1 is usually < 0.01, the inverse keeps more significant figures).
/// 2. xf - xn gain match (Cali_xf_xn.C part 2): events with |eCal - peak| < gate x peak, line fit of xf
///    against xn (digios fits the profile; here the events, unbinned): xf + xnCorr xn = const,
///    xnCorr = -slope. eCal uses the gain of step 1, or SetGain / LoadGain; without any, e is raw and the
///    peak is in raw channels. File correction_xf_xn.dat, one xnCorr per line.
/// 3. xf + xn = e (Cali_xf_xn_to_e.C): line fit of e against xf + xnCorr xn, then again without the events
///    beyond nSigma; e = c0 + c1 (xf + xnCorr xn). File correction_xfxn_e.dat, "c0  c1" per line.
///    xnCorr from step 2, or SetXnCorr (1 when neither).
/// A channel that fails (too few peaks or events, bad fit) gets the identity and is listed by PrintSummary.
/// The files are the ones ClassArray::LoadCorrections reads.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TLine.h"
#include "TROOT.h"
#include "TSpectrum.h"
#include "TStyle.h"

#include "ClassArray.h"

//^============================================================================ the reference
struct CaliRef {
  enum Kind { kChannel = 0, kSource = 1, kCustom = 2 };
  Kind kind = kCustom;
  int ch = -1;                      /// kChannel: the reference channel
  std::vector<double> levels;       /// kSource / kCustom: the energies, ascending
  std::string tag;                  /// the file tag: "ch7", "228Th", "custom"

  static CaliRef Channel(int ch){
    CaliRef r; r.kind = kChannel; r.ch = ch; r.tag = "ch" + std::to_string(ch); return r;
  }
  static CaliRef Source(const std::string & name){
    auto it = Sources().find(name);
    if( it == Sources().end() ){
      std::string known;
      for( auto & s : Sources() ) known += " " + s.first;
      throw std::runtime_error("CaliRef: unknown source \"" + name + "\"; known:" + known + " (CaliRef::AddSource adds one)");
    }
    CaliRef r; r.kind = kSource; r.levels = it->second; r.tag = name; return r;
  }
  static CaliRef Custom(std::vector<double> levels, const std::string & tag = "custom"){
    CaliRef r; r.kind = kCustom; r.levels = levels; r.tag = tag;
    std::sort(r.levels.begin(), r.levels.end());
    return r;
  }
  static void AddSource(const std::string & name, std::vector<double> levels){
    std::sort(levels.begin(), levels.end());
    Sources()[name] = levels;
  }
  /// name -> alpha energies [MeV]
  static std::map<std::string, std::vector<double>> & Sources(){
    static std::map<std::string, std::vector<double>> s = {
      {"228Th",      {5.340, 5.423, 5.685, 6.050, 6.288, 6.778, 8.785}},   /// digios Cali_xf_xn.C
      {"148Gd244Cm", {3.1828, 5.8048}},
    };
    return s;
  }
};

//^============================================================================ ClassCali
class ClassCali {
public:
  enum PeakMethod { kTSpectrum = 0, kGaus = 1 };   /// kGaus: TSpectrum, then a Gaussian fit around each peak

  struct Gain {
    bool ok = false;
    double a0 = 0, a1 = 1;          /// E = a1 ch + a0; identity when not ok
    int nPeak = 0, nMatch = 0;
    double rms = NAN;               /// of the line fit, in reference units
    std::vector<double> x, y;       /// the matched (peak, level) pairs
    std::string note;
  };
  struct XnXf {
    bool ok = false;
    double xnCorr = 1, p0 = NAN;    /// xf = p0 - xnCorr xn
    int n = 0;
    std::string note;
  };
  struct XfXnE {
    bool ok = false;
    double c0 = 0, c1 = 1;          /// e = c0 + c1 (xf + xnCorr xn)
    double sigma = NAN;             /// residual rms of the final fit [e units]
    int n = 0, nUsed = 0;
    std::string note;
  };

  ClassCali(int nCh, int nBin, double eMin, double eMax, const std::string & name = "cali")
    : nCh_(nCh), nBin_(nBin), eMin_(eMin), eMax_(eMax), name_(name) {
    if( nCh <= 0 || nBin <= 0 || eMax <= eMin ) throw std::runtime_error("ClassCali: nCh, nBin > 0 and eMax > eMin");
    for( int i = 0; i < nCh; i++ ){
      TH1F * h = new TH1F(Form("%s_e%d", name.c_str(), i), Form("%s ch %d;raw e [ch];count", name.c_str(), i), nBin, eMin, eMax);
      h->SetDirectory(nullptr);
      hist_.push_back(h);
    }
    peaks_.resize(nCh); heights_.resize(nCh);
    gain_.resize(nCh); xnxf_.resize(nCh); xfxne_.resize(nCh);
    data_.resize(nCh);
    xnCorr_.assign(nCh, 1.0);
  }
  ~ClassCali(){ for( auto h : hist_ ) delete h; }
  ClassCali(const ClassCali &) = delete;
  ClassCali & operator=(const ClassCali &) = delete;

  int NCh() const { return nCh_; }
  TH1F * Hist(int ch){ return hist_.at(ch); }

  //--- filling
  /// gain match only
  void Fill(int ch, double e){
    if( ch < 0 || ch >= nCh_ || !std::isfinite(e) ) return;
    hist_[ch]->Fill(e);
  }
  /// gain match + the xf/xn steps (xf, xn may be NaN: then only e is used)
  void Fill(int ch, double e, double xf, double xn){
    if( ch < 0 || ch >= nCh_ || !std::isfinite(e) ) return;
    hist_[ch]->Fill(e);
    if( std::isfinite(xf) && std::isfinite(xn) ) data_[ch].push_back({(float) e, (float) xf, (float) xn});
  }
  /// events with xf and xn kept for channel ch
  size_t NData(int ch) const { return data_.at(ch).size(); }
  void Reset(){
    for( auto h : hist_ ) h->Reset();
    for( auto & d : data_ ) d.clear();
  }

  //--- 1. gain match
  /// Finds the peaks of every channel's histogram. sigma [bins] and threshold (fraction of the tallest
  /// peak) as TSpectrum::Search. Returns the number of channels with at least one peak.
  int FindPeaks(double threshold = 0.2, double sigma = 3, int method = kTSpectrum, int maxPeaks = 20){
    int nWith = 0;
    for( int i = 0; i < nCh_; i++ ){
      peaks_[i].clear(); heights_[i].clear();
      TH1F * h = hist_[i];
      if( h->GetEntries() < 10 ) continue;
      TSpectrum spec(maxPeaks);
      const int n = spec.Search(h, sigma, "goff nodraw", threshold);
      std::vector<std::pair<double, double>> p;
      for( int k = 0; k < n; k++ ) p.emplace_back(spec.GetPositionX()[k], spec.GetPositionY()[k]);
      std::sort(p.begin(), p.end());
      for( auto & xy : p ){
        double x = xy.first;
        if( method == kGaus ){
          const double w = 2.5 * sigma * h->GetBinWidth(1);
          TF1 g("caliGaus", "gaus", x - w, x + w);
          g.SetParameters(xy.second, x, sigma * h->GetBinWidth(1));
          if( h->Fit(&g, "Q0NR") == 0 && std::fabs(g.GetParameter(1) - x) < w ) x = g.GetParameter(1);
        }
        peaks_[i].push_back(x);
        heights_[i].push_back(xy.second);
      }
      if( !peaks_[i].empty() ) nWith++;
    }
    return nWith;
  }
  const std::vector<double> & Peaks(int ch) const { return peaks_.at(ch); }
  /// set the peaks of a channel by hand (positions [ch]; all the same height)
  void SetPeaks(int ch, std::vector<double> x){
    std::sort(x.begin(), x.end());
    peaks_.at(ch) = x;
    heights_.at(ch).assign(x.size(), 1.0);
  }

  /// Matches every channel's peaks to the reference (see MatchOne: the most pairs whose line fit has every
  /// residual within tolFrac x the top level). Returns the number of channels matched.
  int Match(const CaliRef & ref, int minMatch = 2, double tolFrac = 0.003){
    ref_ = ref;
    tag_ = ref.tag;
    hasGain_ = true;
    std::vector<double> levels = ref.levels;
    std::vector<double> levelH(levels.size(), 1.0);
    if( ref.kind == CaliRef::kChannel ){
      if( ref.ch < 0 || ref.ch >= nCh_ ) throw std::runtime_error("ClassCali::Match: reference channel " + std::to_string(ref.ch) + " out of range");
      levels = peaks_[ref.ch];
      levelH = heights_[ref.ch];
    }
    int nOk = 0;
    for( int i = 0; i < nCh_; i++ ){
      Gain & g = gain_[i];
      g = Gain();
      g.nPeak = (int) peaks_[i].size();
      if( ref.kind == CaliRef::kChannel && i == ref.ch ){
        g.ok = !levels.empty();
        g.note = g.ok ? "reference" : "reference channel has no peaks";
        g.nMatch = g.nPeak;
        if( g.ok ){ g.x = levels; g.y = levels; g.rms = 0; nOk++; }
        continue;
      }
      MatchOne(peaks_[i], heights_[i], levels, levelH, minMatch, tolFrac, g);
      if( g.ok ) nOk++;
    }
    return nOk;
  }
  /// use a gain without matching (E = a1 ch + a0)
  void SetGain(int ch, double a0, double a1){
    Gain & g = gain_.at(ch);
    g = Gain(); g.ok = true; g.a0 = a0; g.a1 = a1; g.note = "set";
    hasGain_ = true;
  }
  /// gain from a correction_<stem>_<tag>.dat ("1/a1  a0" per channel); false when unreadable
  bool LoadGain(const std::string & path){
    auto g = corrFile::ReadGain(path);
    if( g.empty() ) return false;
    for( int i = 0; i < nCh_ && i < (int) g.size(); i++ ){ SetGain(i, g[i].first, g[i].second); gain_[i].note = "file"; }
    return true;
  }
  /// calibrated e of channel ch (raw when there is no gain for it)
  double ECal(int ch, double e) const {
    const Gain & g = gain_.at(ch);
    return g.ok ? g.a1 * e + g.a0 : e;
  }
  const Gain & GainOf(int ch) const { return gain_.at(ch); }
  const std::string & Tag() const { return tag_; }

  //--- 2. xf - xn
  /// Events with |eCal - peakE| < gateFrac peakE and xf, xn > 0: xf = p0 - xnCorr xn. Returns channels done.
  int MatchXnToXf(double peakE, double gateFrac = 0.05, int minCount = 50){
    gatePeak_ = peakE; gateFrac_ = gateFrac;
    xnDone_ = true;
    if( !hasGain_ ) printf("\033[1;33mClassCali::MatchXnToXf: no gain (Match, SetGain or LoadGain): gating on raw e at %g ch\033[m\n", peakE);
    int nOk = 0;
    for( int i = 0; i < nCh_; i++ ){
      XnXf & r = xnxf_[i];
      r = XnXf();
      std::vector<double> x, y;
      for( auto & d : data_[i] ) if( InGate(i, d) ){ x.push_back(d.xn); y.push_back(d.xf); }
      r.n = (int) x.size();
      double a, b, s;
      if( r.n < minCount ){ r.note = "too few events in the gate (" + std::to_string(r.n) + ")"; }
      else if( !LineFit(x, y, a, b, s) ){ r.note = "fit failed"; }
      else if( !(b < 0) ){ r.note = "slope >= 0"; }
      else { r.ok = true; r.p0 = a; r.xnCorr = -b; nOk++; }
      xnCorr_[i] = r.ok ? r.xnCorr : 1.0;
    }
    return nOk;
  }
  void SetXnCorr(int ch, double k){ xnCorr_.at(ch) = k; }
  double XnCorr(int ch) const { return xnCorr_.at(ch); }
  const XnXf & XnXfOf(int ch) const { return xnxf_.at(ch); }

  //--- 3. xf + xn = e
  /// e = c0 + c1 (xf + xnCorr xn) over the events with e, xf, xn > 0; refit without |residual| > nSigma.
  int MatchXfXnToE(int minCount = 50, double nSigma = 3){
    xfeDone_ = true;
    int nOk = 0;
    for( int i = 0; i < nCh_; i++ ){
      XfXnE & r = xfxne_[i];
      r = XfXnE();
      std::vector<double> x, y;
      for( auto & d : data_[i] ) if( d.e > 0 && d.xf > 0 && d.xn > 0 ){ x.push_back(d.xf + xnCorr_[i] * d.xn); y.push_back(d.e); }
      r.n = (int) x.size();
      double a, b, s;
      if( r.n < minCount || !LineFit(x, y, a, b, s) ){ r.note = r.n < minCount ? "too few events (" + std::to_string(r.n) + ")" : "fit failed"; continue; }
      std::vector<double> x2, y2;
      for( size_t k = 0; k < x.size(); k++ ) if( std::fabs(y[k] - a - b * x[k]) <= nSigma * s ){ x2.push_back(x[k]); y2.push_back(y[k]); }
      r.nUsed = (int) x2.size();
      if( r.nUsed < minCount || !LineFit(x2, y2, a, b, s) ){ r.note = "too few events within " + std::to_string(nSigma) + " sigma"; continue; }
      if( !(b > 0) ){ r.note = "slope <= 0"; continue; }
      r.ok = true; r.c0 = a; r.c1 = b; r.sigma = s;
      nOk++;
    }
    return nOk;
  }
  const XfXnE & XfXnEOf(int ch) const { return xfxne_.at(ch); }

  //--- output
  /// Writes the results of the steps run: correction_<stem>_<tag>.dat (Match), correction_xf_xn.dat
  /// (MatchXnToXf), correction_xfxn_e.dat (MatchXfXnToE), into dir. Failed channels: the identity.
  /// Returns the files written.
  std::vector<std::string> Save(const std::string & stem, const std::string & dir = "") const {
    std::vector<std::string> out;
    auto open = [&](const std::string & name) -> FILE * {
      const std::string p = corrFile::Path(dir, name);
      FILE * f = fopen(p.c_str(), "w");
      if( f == nullptr ){ printf("\033[1;31mClassCali::Save: cannot write %s\033[m\n", p.c_str()); return nullptr; }
      out.push_back(p);
      return f;
    };
    if( !tag_.empty() ){
      if( FILE * f = open("correction_" + stem + "_" + tag_ + ".dat") ){
        for( auto & g : gain_ ) fprintf(f, "%14.8f\t%9.6f\n", g.ok && g.a1 != 0 ? 1.0 / g.a1 : 1.0, g.ok ? g.a0 : 0.0);
        fclose(f);
      }
    }
    if( xnDone_ ){
      if( FILE * f = open("correction_xf_xn.dat") ){
        for( auto & r : xnxf_ ) fprintf(f, "%9.6f\n", r.ok ? r.xnCorr : 1.0);
        fclose(f);
      }
    }
    if( xfeDone_ ){
      if( FILE * f = open("correction_xfxn_e.dat") ){
        for( auto & r : xfxne_ ) fprintf(f, "%9.6f  %9.6f\n", r.ok ? r.c0 : 0.0, r.ok ? r.c1 : 1.0);
        fclose(f);
      }
    }
    for( auto & p : out ) printf("ClassCali: wrote %s\n", p.c_str());
    return out;
  }

  void PrintSummary() const {
    printf("============ ClassCali %s: %d channels", name_.c_str(), nCh_);
    if( !tag_.empty() ) printf(", gain match to %s", tag_.c_str());
    printf("\n  ch | peaks match       a1           a0      rms |");
    if( xnDone_ ) printf("   xnCorr     n |");
    if( xfeDone_ ) printf("        c0        c1    sigma     n |");
    printf(" notes\n");
    int bad = 0;
    for( int i = 0; i < nCh_; i++ ){
      const Gain & g = gain_[i];
      std::string notes;
      printf(" %3d | %5d %5d %12.8f %12.6f %8.4f |", i, g.nPeak, g.nMatch, g.ok ? g.a1 : NAN, g.ok ? g.a0 : NAN, g.rms);
      if( hasGain_ && !g.ok ) notes += " gain: " + g.note;
      else if( g.note == "reference" ) notes += " reference";
      if( xnDone_ ){
        const XnXf & r = xnxf_[i];
        printf(" %8.5f %5d |", r.ok ? r.xnCorr : NAN, r.n);
        if( !r.ok ) notes += " xf-xn: " + r.note;
      }
      if( xfeDone_ ){
        const XfXnE & r = xfxne_[i];
        printf(" %9.4f %9.6f %8.3f %5d |", r.ok ? r.c0 : NAN, r.ok ? r.c1 : NAN, r.sigma, r.nUsed);
        if( !r.ok ) notes += " xf+xn=e: " + r.note;
      }
      if( !notes.empty() && notes != " reference" ) bad++;
      printf("%s%s%s\n", notes.empty() || notes == " reference" ? "" : "\033[1;33m", notes.c_str(), notes.empty() || notes == " reference" ? "" : "\033[m");
    }
    printf("============ %d channel(s) with a failed step: identity written for that step\n", bad);
  }

  //--- drawing (one pad per channel); the canvases own what is drawn
  /// raw e of every channel, the peaks found marked
  TCanvas * DrawPeaks(){
    TCanvas * c = NewCanvas("peaks");
    for( int i = 0; i < nCh_; i++ ){
      c->cd(i + 1);
      TH1F * h = (TH1F *) hist_[i]->Clone(Form("%s_peaks%d", name_.c_str(), i));
      h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete);
      h->Draw();
      for( double x : peaks_[i] ) Line(x, 0, x, h->GetMaximum(), 2);
    }
    c->Update();
    return c;
  }
  /// calibrated e vs channel (needs a gain), with the reference levels
  TCanvas * DrawGain(){
    TCanvas * c = NewCanvas("gain", 1, 1);
    double lo = 1e300, hi = -1e300;
    for( int i = 0; i < nCh_; i++ ){ lo = std::min(lo, ECal(i, eMin_)); hi = std::max(hi, ECal(i, eMax_)); }
    TH2F * h = new TH2F(Form("%s_gain", name_.c_str()), Form("%s calibrated (%s);channel;E", name_.c_str(), tag_.c_str()),
                        nCh_, 0, nCh_, nBin_, lo, hi);
    h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete);
    for( int i = 0; i < nCh_; i++ )
      for( int b = 1; b <= nBin_; b++ ) h->Fill(i + 0.5, ECal(i, hist_[i]->GetBinCenter(b)), hist_[i]->GetBinContent(b));
    h->SetStats(0);
    h->Draw("colz");
    std::vector<double> lv = ref_.kind == CaliRef::kChannel && ref_.ch >= 0 && ref_.ch < nCh_ ? peaks_[ref_.ch] : ref_.levels;
    for( double y : lv ) Line(0, y, nCh_, y, 2, 2);
    c->Update();
    return c;
  }
  /// xf vs xn of the events in the e gate, with the fit
  TCanvas * DrawXfXn(){
    TCanvas * c = NewCanvas("xfxn");
    for( int i = 0; i < nCh_; i++ ){
      c->cd(i + 1);
      TH2F * h = new TH2F(Form("%s_xfxn%d", name_.c_str(), i), Form("ch %d, xnCorr %.4f;xn;xf", i, xnCorr_[i]), 200, 0, eMax_, 200, 0, eMax_);
      h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete); h->SetStats(0);
      for( auto & d : data_[i] ) if( xnDone_ && InGate(i, d) ) h->Fill(d.xn, d.xf);
      h->Draw("colz");
      const XnXf & r = xnxf_[i];
      if( r.ok ) Line(0, r.p0, r.p0 / r.xnCorr, 0, 2);
    }
    c->Update();
    return c;
  }
  /// e vs xf + xnCorr xn, with the fit
  TCanvas * DrawXfXnE(){
    TCanvas * c = NewCanvas("xfxne");
    for( int i = 0; i < nCh_; i++ ){
      c->cd(i + 1);
      TH2F * h = new TH2F(Form("%s_xfxne%d", name_.c_str(), i), Form("ch %d;xf + %.4f xn;e", i, xnCorr_[i]), 200, 0, eMax_, 200, 0, eMax_);
      h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete); h->SetStats(0);
      for( auto & d : data_[i] ) if( d.e > 0 && d.xf > 0 && d.xn > 0 ) h->Fill(d.xf + xnCorr_[i] * d.xn, d.e);
      h->Draw("colz");
      const XfXnE & r = xfxne_[i];
      if( r.ok ) Line(0, r.c0, eMax_, r.c0 + r.c1 * eMax_, 2);
    }
    c->Update();
    return c;
  }

private:
  struct Triple { float e, xf, xn; };

  bool InGate(int ch, const Triple & d) const {
    return d.xf > 0 && d.xn > 0 && std::fabs(ECal(ch, d.e) - gatePeak_) < gateFrac_ * std::fabs(gatePeak_);
  }

  /// least squares y = a + b x; s = residual rms. false when degenerate.
  static bool LineFit(const std::vector<double> & x, const std::vector<double> & y, double & a, double & b, double & s){
    const size_t n = x.size();
    if( n < 2 ) return false;
    double mx = 0, my = 0;
    for( size_t i = 0; i < n; i++ ){ mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    double sxx = 0, sxy = 0;
    for( size_t i = 0; i < n; i++ ){ sxx += (x[i] - mx) * (x[i] - mx); sxy += (x[i] - mx) * (y[i] - my); }
    if( !(sxx > 0) ) return false;
    b = sxy / sxx;
    a = my - b * mx;
    double ss = 0;
    for( size_t i = 0; i < n; i++ ){ const double r = y[i] - a - b * x[i]; ss += r * r; }
    s = std::sqrt(ss / n);
    return std::isfinite(a) && std::isfinite(b);
  }

  /// indices of the m largest values of h, in ascending index order
  static std::vector<int> Tallest(const std::vector<double> & h, int m){
    std::vector<int> idx(h.size());
    for( size_t i = 0; i < idx.size(); i++ ) idx[i] = (int) i;
    std::stable_sort(idx.begin(), idx.end(), [&](int a, int b){ return h[a] > h[b]; });
    idx.resize(m);
    std::sort(idx.begin(), idx.end());
    return idx;
  }

  /// calls fn(idx) for every k-subset of 0..n-1, indices ascending
  template <class F>
  static void ForEachSubset(int n, int k, F fn){
    if( k > n || k <= 0 ) return;
    std::vector<int> pick(k);
    for( int j = 0; j < k; j++ ) pick[j] = j;
    while( true ){
      fn(pick);
      int j = k - 1;
      while( j >= 0 && pick[j] == n - k + j ) j--;
      if( j < 0 ) break;
      pick[j]++;
      for( int i = j + 1; i < k; i++ ) pick[i] = pick[i - 1] + 1;
    }
  }

  /// keeps the m tallest (positions stay ascending)
  static void KeepTallest(std::vector<double> & x, std::vector<double> & h, int m){
    if( (int) x.size() <= m ) return;
    std::vector<double> x2, h2;
    for( int k : Tallest(h, m) ){ x2.push_back(x[k]); h2.push_back(h[k]); }
    x = x2; h = h2;
  }

  /// Matching peaks (x) to levels (y), in order. From the most pairs down: among the k-subsets of both
  /// sides whose line fit has every residual <= tolFrac x the top level, the one with the smallest rms;
  /// the first k that has one wins. Each side
  /// is cut to its 12 tallest first. With 2 on one side: the 2 tallest of the other.
  static void MatchOne(std::vector<double> peaks, std::vector<double> heights,
                       std::vector<double> levels, std::vector<double> levelH, int minMatch, double tolFrac, Gain & g){
    KeepTallest(peaks, heights, 12);
    KeepTallest(levels, levelH, 12);
    const int nP = (int) peaks.size(), nL = (int) levels.size();
    const int m = std::min(nP, nL);
    if( m < std::max(2, minMatch) ){ g.note = std::to_string(nP) + " peaks for " + std::to_string(nL) + " levels"; return; }
    std::vector<double> x, y;
    double a, b, s;
    if( m == 2 ){
      if( nP > 2 ){ for( int k : Tallest(heights, 2) ) x.push_back(peaks[k]); } else x = peaks;
      if( nL > 2 ){ for( int k : Tallest(levelH, 2) ) y.push_back(levels[k]); } else y = levels;
    }else{
      const double tol = tolFrac * std::fabs(*std::max_element(levels.begin(), levels.end()));
      for( int k = m; k >= std::max(3, minMatch); k-- ){
        double kRms = INFINITY;
        std::vector<double> kx, ky, sx(k), sy(k);
        ForEachSubset(nP, k, [&](const std::vector<int> & ip){
          for( int j = 0; j < k; j++ ) sx[j] = peaks[ip[j]];
          ForEachSubset(nL, k, [&](const std::vector<int> & il){
            for( int j = 0; j < k; j++ ) sy[j] = levels[il[j]];
            double a1, b1, s1;
            if( !LineFit(sx, sy, a1, b1, s1) || !(b1 > 0) || s1 >= kRms ) return;
            double worst = 0;
            for( int j = 0; j < k; j++ ) worst = std::max(worst, std::fabs(sy[j] - a1 - b1 * sx[j]));
            if( worst > tol ) return;
            kRms = s1; kx = sx; ky = sy;
          });
        });
        if( std::isfinite(kRms) ){ x = kx; y = ky; break; }
      }
      if( x.empty() ){
        char buf[160];
        snprintf(buf, sizeof buf, "no %d or more pairs with every residual within %.4g", std::max(3, minMatch), tol);
        g.note = buf;
        return;
      }
    }
    if( !LineFit(x, y, a, b, s) ){ g.note = "fit failed"; return; }
    if( !(b > 0) ){ g.note = "gain <= 0"; return; }
    g.ok = true; g.a0 = a; g.a1 = b; g.rms = s; g.nMatch = (int) x.size(); g.x = x; g.y = y;
  }

  TCanvas * NewCanvas(const std::string & what, int nx = 0, int ny = 0){
    const std::string n = name_ + "_" + what;
    if( TObject * old = gROOT->GetListOfCanvases()->FindObject(n.c_str()) ) delete old;
    if( nx == 0 ){ nx = (int) std::ceil(std::sqrt((double) nCh_)); ny = (nCh_ + nx - 1) / nx; }
    TCanvas * c = new TCanvas(n.c_str(), n.c_str(), std::min(1600, 250 * nx), std::min(1000, 220 * ny));
    if( nx * ny > 1 ) c->Divide(nx, ny);
    return c;
  }
  static void Line(double x1, double y1, double x2, double y2, int color, int style = 1){
    TLine * l = new TLine(x1, y1, x2, y2);
    l->SetLineColor(color); l->SetLineStyle(style); l->SetBit(TObject::kCanDelete);
    l->Draw();
  }

  int nCh_, nBin_;
  double eMin_, eMax_;
  std::string name_;
  std::vector<TH1F *> hist_;
  std::vector<std::vector<double>> peaks_, heights_;
  std::vector<std::vector<Triple>> data_;
  std::vector<Gain> gain_;
  std::vector<XnXf> xnxf_;
  std::vector<XfXnE> xfxne_;
  std::vector<double> xnCorr_;
  CaliRef ref_;
  std::string tag_;
  bool hasGain_ = false, xnDone_ = false, xfeDone_ = false;
  double gatePeak_ = 0, gateFrac_ = 0;
};

//^============================================================================ the array
/// One pass over the tree: every Simple() array detector (exactly 1 e, 1 xf, 1 xn) fills channel = ID with
/// its raw e, xf, xn. maxEntries < 0 = all. The reader is restarted at the end. Returns the hits filled.
inline long long CaliFillArray(TTreeReader & reader, ClassArray & arr, ClassCali & cal, long long maxEntries = -1){
  long long n = 0, entries = 0;
  reader.Restart();
  while( reader.Next() ){
    if( maxEntries >= 0 && entries >= maxEntries ) break;
    entries++;
    for( auto & d : arr.Detectors() ){
      if( !d.Simple() || d.ID() >= cal.NCh() ) continue;
      ArrayHit c = d.Best();
      cal.Fill(d.ID(), c.E(), c.Xf(), c.Xn());
      n++;
    }
  }
  reader.Restart();
  printf("CaliFillArray: %lld Simple() hits from %lld entries\n", n, entries);
  return n;
}

#endif
