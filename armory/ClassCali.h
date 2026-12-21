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
///   cal.MatchXnToXf(8.785);                       /// events within 5 % of the 8.785 MeV peak (alpha), or
///   cal.MatchXnToXfRatio(1.0);                    /// any runs: every event with eCal > 1 (xf/e against xn/e)
///   cal.MatchXfXnToE();
///   cal.ScaleX();                                 /// x-scale (Cali_scale_x.C)
///   cal.PrintSummary();  cal.DrawECal();  cal.DrawXfXn();  cal.DrawXfXnE();  cal.DrawScaleX();
///   cal.SetPanels({{"upstream", 0, 4, 6}});      /// optional: one canvas per array, rows x cols (else one, square)
///   cal.Save("e", "working/");                    /// correction_e_228Th.dat, correction_xf_xn.dat, correction_xfxn_e.dat,
///                                                 /// correction_scaleX.dat (the files replaced kept as .prev)
///   cal.Save("e", "working/", true, ClassCali::kStepX);   /// one step's file only: correction_scaleX.dat
///
/// Redo one channel (review, then fix): FindPeaksCh / SetPeaks, MatchCh, MatchXnToXfCh, MatchXfXnToECh,
/// ScaleXCh / ScaleXAt, each with its own settings; Redo(ch, fromStep) recomputes the later steps of that
/// channel from the stored events; Skip(ch) = the identity in every step.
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
///    peak is in raw channels. Any runs (no line to gate on): MatchXnToXfRatio(minE), every event with
///    eCal > minE, line fit of xf/e against xn/e (xf/gf + xn/gn = g e at any energy, so xf/e = A - xnCorr xn/e),
///    refit without the events beyond nSigma. File correction_xf_xn.dat, one xnCorr per line.
/// 3. xf + xn = e (Cali_xf_xn_to_e.C): line fit of e against xf + xnCorr xn, then again without the events
///    beyond nSigma; e = c0 + c1 (xf + xnCorr xn). File correction_xfxn_e.dat, "c0  c1" per line.
///    xnCorr from step 2, or SetXnCorr (1 when neither).
/// 4. x-scale: digios Cali_scale_x.C as it is. Per channel the histogram of u in (-1.2, 1.2), 240 bins, with
///    the corrections of steps 2 - 3 (xfC = c1 xf + c0, xnC = c1 xnCorr xn + c0), events with eCal > minE
///    (1.5): u = (xfC - xnC) / (xfC + xnC) when xf, xn > 0; 2 xfC / e - 1 with xf only; 1 - 2 xnC / e with xn
///    only. TSpectrum::Search(h, 2, "", 0.5), its first peak, a Gaussian within +-0.05 of it: xScale = |mean|,
///    so the reader's X = (x - 0.5)/xScale + 0.5 puts that peak at the detector's end. File
///    correction_scaleX.dat, one xScale per line. Not kept: digios's fixed "detector 11 = 1". Added: a channel
///    with no events, no peak or a failed fit gets the identity (1).
/// A channel that fails (too few peaks or events, bad fit) gets the identity and is listed by PrintSummary.
/// The files are the ones ClassArray::LoadCorrections reads.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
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
    double xnCorr = 1, p0 = NAN;    /// xf = p0 - xnCorr xn (ratio: xf/e = p0 - xnCorr xn/e)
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
  struct XScale {
    bool ok = false;
    double scale = 1;               /// xScale = |the peak's mean| in u; 1 when not ok
    double peak = NAN, err = NAN;   /// the fitted mean (signed) and its error
    int n = 0;
    std::string note;
  };
  enum Step { kStepE = 0, kStepXfXn = 1, kStepXfXnE = 2, kStepX = 3 };

  ClassCali(int numCh, int numBin, double eLow, double eHigh, const std::string & caliName = "cali")
    : nCh(numCh), nBin(numBin), eMin(eLow), eMax(eHigh), name(caliName) {
    if( nCh <= 0 || nBin <= 0 || eMax <= eMin ) throw std::runtime_error("ClassCali: nCh, nBin > 0 and eMax > eMin");
    for( int i = 0; i < nCh; i++ ){
      TH1F * h = new TH1F(Form("%s_e%d", name.c_str(), i), Form("%s ch %d;raw e [ch];count", name.c_str(), i), nBin, eMin, eMax);
      h->SetDirectory(nullptr);
      hist.push_back(h);
    }
    chPeaks.resize(nCh); chHeights.resize(nCh);
    gain.resize(nCh); xnxf.resize(nCh); xfxne.resize(nCh); xs.resize(nCh);
    skipped.assign(nCh, false);
    data.resize(nCh);
    xnCorr.assign(nCh, 1.0);
  }
  ~ClassCali(){ for( auto h : hist ) delete h; for( auto & kv : xh ) delete kv.second; }
  ClassCali(const ClassCali &) = delete;
  ClassCali & operator=(const ClassCali &) = delete;

  int NCh() const { return nCh; }
  TH1F * Hist(int ch){ return hist.at(ch); }

  //--- filling
  /// gain match only
  void Fill(int ch, double e){
    if( ch < 0 || ch >= nCh || !std::isfinite(e) ) return;
    hist[ch]->Fill(e);
  }
  /// gain match + the xf/xn steps (xf, xn may be NaN: then only e is used)
  void Fill(int ch, double e, double xf, double xn){
    if( ch < 0 || ch >= nCh || !std::isfinite(e) ) return;
    hist[ch]->Fill(e);
    if( std::isfinite(xf) && std::isfinite(xn) ) data[ch].push_back({(float) e, (float) xf, (float) xn});
  }
  /// events with xf and xn kept for channel ch
  size_t NData(int ch) const { return data.at(ch).size(); }
  void Reset(){
    for( auto h : hist ) h->Reset();
    for( auto & d : data ) d.clear();
  }

  //--- 1. gain match
  /// Finds the peaks of every channel's histogram. sigma [bins] and threshold (fraction of the tallest
  /// peak) as TSpectrum::Search. Returns the number of channels with at least one peak. The settings are
  /// kept as the defaults of FindPeaksCh (a redo of one channel).
  int FindPeaks(double threshold = 0.2, double sigma = 3, int method = kTSpectrum, int maxPeaks = 20){
    last.thr = threshold; last.sig = sigma; last.method = method; last.maxPeaks = maxPeaks;
    int nWith = 0;
    for( int i = 0; i < nCh; i++ ) nWith += FindPeaksCh(i, threshold, sigma, method, maxPeaks);
    return nWith;
  }
  /// the peaks of one channel (NAN / -1 = the settings of the last FindPeaks); true when it has any
  bool FindPeaksCh(int ch, double threshold = NAN, double sigma = NAN, int method = -1, int maxPeaks = -1){
    if( std::isnan(threshold) ) threshold = last.thr;
    if( std::isnan(sigma) ) sigma = last.sig;
    if( method < 0 ) method = last.method;
    if( maxPeaks < 0 ) maxPeaks = last.maxPeaks;
    chPeaks.at(ch).clear(); chHeights[ch].clear();
    TH1F * h = hist[ch];
    if( h->GetEntries() < 10 ) return false;
    TSpectrum spec(maxPeaks);
    const int n = spec.Search(h, sigma, "goff nodraw", threshold);
    std::vector<std::pair<double, double>> p;
    for( int k = 0; k < n; k++ ) p.emplace_back(spec.GetPositionX()[k], spec.GetPositionY()[k]);
    std::sort(p.begin(), p.end());
    const double bw = h->GetBinWidth(1);
    if( method == kGaus ){
      /// refit: peaks closer than two windows (+-2.5 sigma) are fitted together, a sum of Gaussians (one
      /// alone would pull towards its neighbour, e.g. the 228Th 5.340 / 5.423 doublet); a failed fit, or a
      /// mean that walks more than sigma bins away, keeps TSpectrum's x
      const double w = 2.5 * sigma * bw;
      for( size_t i0 = 0; i0 < p.size(); ){
        size_t i1 = i0 + 1;
        while( i1 < p.size() && p[i1].first - p[i1 - 1].first < 2 * w ) i1++;
        const int m = (int) (i1 - i0);
        std::string f;
        for( int j = 0; j < m; j++ ) f += (j ? "+" : "") + std::string(Form("gaus(%d)", 3 * j));
        TF1 g("caliGaus", f.c_str(), p[i0].first - w, p[i1 - 1].first + w);
        for( int j = 0; j < m; j++ ){
          const auto & xy = p[i0 + j];
          g.SetParameter(3 * j, xy.second);
          g.SetParameter(3 * j + 1, xy.first);
          g.SetParameter(3 * j + 2, sigma * bw);
          g.SetParLimits(3 * j + 2, 0.2 * sigma * bw, 5 * sigma * bw);
        }
        if( h->Fit(&g, "Q0NRB") == 0 )
          for( int j = 0; j < m; j++ ){
            const double mu = g.GetParameter(3 * j + 1);
            if( std::fabs(mu - p[i0 + j].first) < sigma * bw ) p[i0 + j].first = mu;
          }
        i0 = i1;
      }
      std::sort(p.begin(), p.end());
    }
    /// two peaks within sigma bins are one (TSpectrum splitting a wide peak, or two refits landing on the
    /// same line): keep the taller
    std::vector<std::pair<double, double>> q;
    for( auto & xy : p ){
      if( !q.empty() && xy.first - q.back().first < sigma * bw ){
        if( xy.second > q.back().second ) q.back() = xy;
        continue;
      }
      q.push_back(xy);
    }
    for( auto & xy : q ){ chPeaks[ch].push_back(xy.first); chHeights[ch].push_back(xy.second); }
    return !chPeaks[ch].empty();
  }
  const std::vector<double> & Peaks(int ch) const { return chPeaks.at(ch); }
  /// set the peaks of a channel by hand (positions [ch]; all the same height)
  void SetPeaks(int ch, std::vector<double> x){
    std::sort(x.begin(), x.end());
    chPeaks.at(ch) = x;
    chHeights.at(ch).assign(x.size(), 1.0);
  }

  /// Matches every channel's peaks to the reference (see MatchOne: the most pairs whose line fit has every
  /// residual within tolFrac x the top level). Returns the number of channels matched.
  int Match(const CaliRef & ref, int minMatch = 2, double tolFrac = 0.003){
    matchRef = ref;
    tag = ref.tag;
    hasGain = true;
    last.minMatch = minMatch; last.tolFrac = tolFrac;
    if( ref.kind == CaliRef::kChannel && (ref.ch < 0 || ref.ch >= nCh) )
      throw std::runtime_error("ClassCali::Match: reference channel " + std::to_string(ref.ch) + " out of range");
    int nOk = 0;
    for( int i = 0; i < nCh; i++ ) nOk += MatchCh(i);
    return nOk;
  }
  /// matches one channel to the reference of the last Match (tolFrac NAN = that Match's); true when ok
  bool MatchCh(int ch, double tolFrac = NAN){
    if( std::isnan(tolFrac) ) tolFrac = last.tolFrac;
    Gain & g = gain.at(ch);
    g = Gain();
    g.nPeak = (int) chPeaks[ch].size();
    if( skipped[ch] ){ g.note = "skipped"; return false; }
    std::vector<double> levels = matchRef.levels;
    std::vector<double> levelH(levels.size(), 1.0);
    if( matchRef.kind == CaliRef::kChannel ){
      levels = chPeaks[matchRef.ch];
      levelH = chHeights[matchRef.ch];
      if( ch == matchRef.ch ){
        g.ok = !levels.empty();
        g.note = g.ok ? "reference" : "reference channel has no peaks";
        g.nMatch = g.nPeak;
        if( g.ok ){ g.x = levels; g.y = levels; g.rms = 0; }
        return g.ok;
      }
    }
    MatchOne(chPeaks[ch], chHeights[ch], levels, levelH, last.minMatch, tolFrac, g);
    return g.ok;
  }
  /// use a gain without matching (E = a1 ch + a0)
  void SetGain(int ch, double a0, double a1){
    Gain & g = gain.at(ch);
    g = Gain(); g.ok = true; g.a0 = a0; g.a1 = a1; g.note = "set";
    hasGain = true;
  }
  /// gain from a correction_<stem>_<tag>.dat ("1/a1  a0" per channel); false when unreadable
  bool LoadGain(const std::string & path){
    auto g = corrFile::ReadGain(path);
    if( g.empty() ) return false;
    for( int i = 0; i < nCh && i < (int) g.size(); i++ ){ SetGain(i, g[i].first, g[i].second); gain[i].note = "file"; }
    return true;
  }
  /// calibrated e of channel ch (raw when there is no gain for it)
  double ECal(int ch, double e) const {
    const Gain & g = gain.at(ch);
    return g.ok ? g.a1 * e + g.a0 : e;
  }
  const Gain & GainOf(int ch) const { return gain.at(ch); }
  const std::string & Tag() const { return tag; }
  const CaliRef & Ref() const { return matchRef; }

  //--- 2. xf - xn
  /// Events with |eCal - peakE| < gateFrac peakE and xf, xn > 0: xf = p0 - xnCorr xn. Returns channels done.
  int MatchXnToXf(double peakE, double gateFrac = 0.05, int minCount = 50){
    last.gatePeak = peakE; last.gateFrac = gateFrac; last.xnMin = minCount;
    xnDone = true; xnRatio = false;
    if( !hasGain ) printf("\033[1;33mClassCali::MatchXnToXf: no gain (Match, SetGain or LoadGain): gating on raw e at %g ch\033[m\n", peakE);
    int nOk = 0;
    for( int i = 0; i < nCh; i++ ) nOk += MatchXnToXfCh(i);
    return nOk;
  }
  /// any runs: events with eCal > minE (raw e without a gain), xf, xn > 0: xf/e = p0 - xnCorr xn/e, refit
  /// without |residual| > nSigma. Returns channels done.
  int MatchXnToXfRatio(double minE = 0, double nSigma = 3, int minCount = 50){
    last.xnMinE = minE; last.xnSigma = nSigma; last.xnMin = minCount;
    xnDone = true; xnRatio = true;
    int nOk = 0;
    for( int i = 0; i < nCh; i++ ) nOk += MatchXnToXfRatioCh(i);
    return nOk;
  }
  /// one channel of the ratio fit; NAN = the last MatchXnToXfRatio's settings
  bool MatchXnToXfRatioCh(int ch, double minE = NAN, double nSigma = NAN){
    if( std::isnan(minE) ) minE = last.xnMinE;
    if( std::isnan(nSigma) ) nSigma = last.xnSigma;
    XnXf & r = xnxf.at(ch);
    r = XnXf();
    std::vector<double> x, y;
    for( auto & d : data[ch] ) if( InRatio(ch, d, minE) ){ x.push_back(d.xn / d.e); y.push_back(d.xf / d.e); }
    r.n = (int) x.size();
    double a, b, s;
    if( skipped[ch] ) r.note = "skipped";
    else if( r.n < last.xnMin ) r.note = "too few events (" + std::to_string(r.n) + ")";
    else if( !LineFit(x, y, a, b, s) ) r.note = "fit failed";
    else {
      std::vector<double> x2, y2;
      for( size_t k = 0; k < x.size(); k++ ) if( std::fabs(y[k] - a - b * x[k]) <= nSigma * s ){ x2.push_back(x[k]); y2.push_back(y[k]); }
      if( (int) x2.size() < last.xnMin || !LineFit(x2, y2, a, b, s) ) r.note = Form("too few events within %g sigma", nSigma);
      else if( !(b < 0) ) r.note = "slope >= 0";
      else { r.ok = true; r.p0 = a; r.xnCorr = -b; }
    }
    xnCorr[ch] = r.ok ? r.xnCorr : 1.0;
    return r.ok;
  }
  bool XnRatio() const { return xnRatio; }
  /// one channel, the way the last MatchXnToXf / MatchXnToXfRatio ran; gateFrac NAN = the last one's
  /// (the peak stays that one's; ignored by the ratio fit)
  bool MatchXnToXfCh(int ch, double gateFrac = NAN){
    if( xnRatio ) return MatchXnToXfRatioCh(ch);
    const double keep = last.gateFrac;
    if( !std::isnan(gateFrac) ) last.gateFrac = gateFrac;
    XnXf & r = xnxf.at(ch);
    r = XnXf();
    std::vector<double> x, y;
    for( auto & d : data[ch] ) if( InGate(ch, d) ){ x.push_back(d.xn); y.push_back(d.xf); }
    last.gateFrac = keep;
    r.n = (int) x.size();
    double a, b, s;
    if( skipped[ch] ){ r.note = "skipped"; }
    else if( r.n < last.xnMin ){ r.note = "too few events in the gate (" + std::to_string(r.n) + ")"; }
    else if( !LineFit(x, y, a, b, s) ){ r.note = "fit failed"; }
    else if( !(b < 0) ){ r.note = "slope >= 0"; }
    else { r.ok = true; r.p0 = a; r.xnCorr = -b; }
    xnCorr[ch] = r.ok ? r.xnCorr : 1.0;
    return r.ok;
  }
  void SetXnCorr(int ch, double k){ xnCorr.at(ch) = k; }
  double XnCorr(int ch) const { return xnCorr.at(ch); }
  const XnXf & XnXfOf(int ch) const { return xnxf.at(ch); }

  //--- 3. xf + xn = e
  /// e = c0 + c1 (xf + xnCorr xn) over the events with e, xf, xn > 0; refit without |residual| > nSigma.
  int MatchXfXnToE(int minCount = 50, double nSigma = 3){
    xfeDone = true;
    last.xfeMin = minCount; last.nSigma = nSigma;
    int nOk = 0;
    for( int i = 0; i < nCh; i++ ) nOk += MatchXfXnToECh(i);
    return nOk;
  }
  /// one channel; nSigma NAN = the last MatchXfXnToE's
  bool MatchXfXnToECh(int ch, double nSigma = NAN){
    if( std::isnan(nSigma) ) nSigma = last.nSigma;
    XfXnE & r = xfxne.at(ch);
    r = XfXnE();
    if( skipped[ch] ){ r.note = "skipped"; return false; }
    std::vector<double> x, y;
    for( auto & d : data[ch] ) if( d.e > 0 && d.xf > 0 && d.xn > 0 ){ x.push_back(d.xf + xnCorr[ch] * d.xn); y.push_back(d.e); }
    r.n = (int) x.size();
    double a, b, s;
    if( r.n < last.xfeMin || !LineFit(x, y, a, b, s) ){ r.note = r.n < last.xfeMin ? "too few events (" + std::to_string(r.n) + ")" : "fit failed"; return false; }
    std::vector<double> x2, y2;
    for( size_t k = 0; k < x.size(); k++ ) if( std::fabs(y[k] - a - b * x[k]) <= nSigma * s ){ x2.push_back(x[k]); y2.push_back(y[k]); }
    r.nUsed = (int) x2.size();
    if( r.nUsed < last.xfeMin || !LineFit(x2, y2, a, b, s) ){ r.note = Form("too few events within %g sigma", nSigma); return false; }
    if( !(b > 0) ){ r.note = "slope <= 0"; return false; }
    r.ok = true; r.c0 = a; r.c1 = b; r.sigma = s;
    return true;
  }
  const XfXnE & XfXnEOf(int ch) const { return xfxne.at(ch); }

  //--- 4. x-scale
  /// u of channel ch's events with eCal > minE, as Cali_scale_x.C: (xfC - xnC) / (xfC + xnC), or from one
  /// side 2 xfC / e - 1, 1 - 2 xnC / e (xfC = c1 xf + c0, xnC = c1 xnCorr xn + c0)
  TH1F * XHist(int ch){
    TH1F *& h = xh[ch];
    if( h == nullptr ){
      h = new TH1F(Form("%s_x%d", name.c_str(), ch), Form("%s ch %d;x (-1, 1);count / 0.01", name.c_str(), ch), 240, -1.2, 1.2);
      h->SetDirectory(nullptr);
    }
    h->Reset();
    const XfXnE & q = xfxne[ch];
    const double c0 = q.ok ? q.c0 : 0, c1 = q.ok ? q.c1 : 1;
    for( auto & d : data[ch] ){
      if( !(d.e > 0) || ECal(ch, d.e) < last.xMinE ) continue;
      const bool hasF = d.xf > 0, hasN = d.xn > 0;
      const double xf = c1 * d.xf + c0, xn = c1 * xnCorr[ch] * d.xn + c0;
      if( hasF && hasN ) h->Fill((xf - xn) / (xf + xn));
      else if( hasF ) h->Fill(2 * xf / d.e - 1);
      else if( hasN ) h->Fill(1 - 2 * xn / d.e);
    }
    return h;
  }
  /// Cali_scale_x.C on every channel. minE: eCal cut [the gain's units]; TSpectrum sigma [bins] and
  /// threshold; the Gaussian fit within +-halfWidth of its first peak. Returns the channels done.
  int ScaleX(double minE = 1.5, double sigma = 2, double threshold = 0.5, double halfWidth = 0.05, int minCount = 100){
    xDone = true;
    last.xMinE = minE; last.xSig = sigma; last.xThr = threshold; last.xHalf = halfWidth; last.xMin = minCount;
    int nOk = 0;
    for( int i = 0; i < nCh; i++ ) nOk += ScaleXCh(i);
    return nOk;
  }
  /// one channel; NAN = the settings of the last ScaleX
  bool ScaleXCh(int ch, double threshold = NAN, double halfWidth = NAN, double sigma = NAN){
    if( std::isnan(threshold) ) threshold = last.xThr;
    if( std::isnan(sigma) ) sigma = last.xSig;
    TH1F * h = XHist(ch);
    XScale & r = xs.at(ch);
    r = XScale();
    r.n = (int) h->GetEntries();
    if( skipped[ch] ){ r.note = "skipped"; return false; }
    if( r.n < last.xMin ){ r.note = "too few events (" + std::to_string(r.n) + ")"; return false; }
    TSpectrum spec(50);
    if( spec.Search(h, sigma, "goff nodraw", threshold) < 1 ){ r.note = "no peak"; return false; }
    return FitScale(ch, spec.GetPositionX()[0], halfWidth);
  }
  /// one channel, the peak given by hand (u, signed); the Gaussian within +-halfWidth of it
  bool ScaleXAt(int ch, double peak, double halfWidth = NAN){
    XHist(ch);
    xs.at(ch) = XScale();
    xs[ch].n = (int) xh[ch]->GetEntries();
    if( skipped[ch] ){ xs[ch].note = "skipped"; return false; }
    return FitScale(ch, peak, halfWidth);
  }
  const XScale & XScaleOf(int ch) const { return xs.at(ch); }

  //--- redo / skip one channel
  /// recompute channel ch from step `from` on (the steps run so far): kStepE = match again (its peaks as
  /// they are: FindPeaksCh / SetPeaks first), then xf-xn, xf+xn=e, x-scale with their last settings.
  void Redo(int ch, int from = kStepE){
    if( from <= kStepE && hasGain && !matchRef.tag.empty() ) MatchCh(ch);
    if( from <= kStepXfXn && xnDone ) MatchXnToXfCh(ch);
    if( from <= kStepXfXnE && xfeDone ) MatchXfXnToECh(ch);
    if( from <= kStepX && xDone ) ScaleXCh(ch);
  }
  /// channel ch: the identity in every step (not calibrated), or back (skip = false: recomputed)
  void Skip(int ch, bool skip = true){
    skipped.at(ch) = skip;
    if( skip ){
      gain[ch] = Gain(); gain[ch].nPeak = (int) chPeaks[ch].size(); gain[ch].note = "skipped";
      xnxf[ch] = XnXf(); xnxf[ch].note = "skipped"; xnCorr[ch] = 1.0;
      xfxne[ch] = XfXnE(); xfxne[ch].note = "skipped";
      xs[ch] = XScale(); xs[ch].note = "skipped";
    }else{
      Redo(ch, kStepE);
    }
  }
  bool Skipped(int ch) const { return skipped.at(ch); }
  /// the channel's summary line (as PrintSummary)
  void PrintCh(int ch) const { PrintHeader(); PrintLine(ch); }

  //--- output
  /// Writes the results of the steps run: correction_<stem>_<tag>.dat (Match), correction_xf_xn.dat
  /// (MatchXnToXf), correction_xfxn_e.dat (MatchXfXnToE), correction_scaleX.dat (ScaleX), into dir.
  /// Failed or skipped channels: the identity. keepPrev: a file replaced is first renamed to <name>.prev;
  /// false: it is overwritten, and an old <name>.prev of each file written is deleted.
  /// step: one step's file only (kStepE, kStepXfXn, kStepXfXnE, kStepX; each step saved on its own); -1 = all.
  /// Returns the files written.
  std::vector<std::string> Save(const std::string & stem, const std::string & dir = "", bool keepPrev = true, int step = -1) const {
    auto want = [step](int s){ return step < 0 || step == s; };
    std::vector<std::string> out;
    auto open = [&](const std::string & fileName) -> FILE * {
      const std::string p = corrFile::Path(dir, fileName);
      if( keepPrev ){
        if( FILE * old = fopen(p.c_str(), "r") ){
          fclose(old);
          if( std::rename(p.c_str(), (p + ".prev").c_str()) == 0 ) printf("ClassCali: %s -> %s.prev\n", p.c_str(), p.c_str());
        }
      }else if( std::remove((p + ".prev").c_str()) == 0 ){
        printf("ClassCali: %s.prev deleted\n", p.c_str());
      }
      FILE * f = fopen(p.c_str(), "w");
      if( f == nullptr ){ printf("\033[1;31mClassCali::Save: cannot write %s\033[m\n", p.c_str()); return nullptr; }
      out.push_back(p);
      return f;
    };
    if( want(kStepE) && !tag.empty() ){
      if( FILE * f = open("correction_" + stem + "_" + tag + ".dat") ){
        for( auto & g : gain ) fprintf(f, "%14.8f\t%9.6f\n", g.ok && g.a1 != 0 ? 1.0 / g.a1 : 1.0, g.ok ? g.a0 : 0.0);
        fclose(f);
      }
    }
    if( want(kStepXfXn) && xnDone ){
      if( FILE * f = open("correction_xf_xn.dat") ){
        for( auto & r : xnxf ) fprintf(f, "%9.6f\n", r.ok ? r.xnCorr : 1.0);
        fclose(f);
      }
    }
    if( want(kStepXfXnE) && xfeDone ){
      if( FILE * f = open("correction_xfxn_e.dat") ){
        for( auto & r : xfxne ) fprintf(f, "%9.6f  %9.6f\n", r.ok ? r.c0 : 0.0, r.ok ? r.c1 : 1.0);
        fclose(f);
      }
    }
    if( want(kStepX) && xDone ){
      if( FILE * f = open("correction_scaleX.dat") ){
        for( auto & r : xs ) fprintf(f, "%9.6f\n", r.ok ? r.scale : 1.0);
        fclose(f);
      }
    }
    for( auto & p : out ) printf("ClassCali: wrote %s\n", p.c_str());
    return out;
  }

  /// channels with a failed (not skipped) step; step >= 0: that step only
  std::vector<int> Failed(int step = -1) const {
    std::vector<int> out;
    for( int i = 0; i < nCh; i++ ) if( !skipped[i] && !Notes(i, step).empty() ) out.push_back(i);
    return out;
  }
  /// the step has results to save (Match / MatchXnToXf / MatchXfXnToE / ScaleX run)
  bool StepDone(int step) const {
    return step == kStepE ? !tag.empty() : step == kStepXfXn ? xnDone : step == kStepXfXnE ? xfeDone : step == kStepX ? xDone : false;
  }

  void PrintSummary() const {
    printf("============ ClassCali %s: %d channels", name.c_str(), nCh);
    if( !tag.empty() ) printf(", gain match to %s", tag.c_str());
    printf("\n");
    PrintHeader();
    int nSkip = 0;
    for( int i = 0; i < nCh; i++ ){ PrintLine(i); nSkip += skipped[i]; }
    const auto bad = Failed();
    printf("============ %zu channel(s) with a failed step, %d skipped: the identity written for those\n", bad.size(), nSkip);
  }

  //--- drawing (one pad per channel); the canvases own what is drawn. A failed channel's title is red.
  /// The per-channel canvases: one per panel (SetPanels), else one with a near-square grid.
  /// A panel = a detector array: channels first .. first + rows * cols - 1, filled row by row (a row = a side
  /// of the array, a column = a position along the axis: detID - first = row * cols + col). Channels in
  /// no panel go to one more canvas, "<what>_other". Each canvas is named <name>_<what>[_<panel>].
  struct Panel { std::string name; int first = 0, rows = 1, cols = 1; };
  void SetPanels(const std::vector<Panel> & p){ panels = p; }
  const std::vector<Panel> & Panels() const { return panels; }

  /// raw e of every channel, the peaks found marked
  std::vector<TCanvas *> DrawPeaks(){ return DrawPads("peaks", [this](int i){ DrawPeaksPad(i); }); }
  /// review of step 1: every channel's calibrated e, the reference levels drawn (green: matched)
  std::vector<TCanvas *> DrawECal(){ return DrawPads("ecal", [this](int i){ DrawECalPad(i); }); }
  /// calibrated e vs channel (needs a gain), with the reference levels. 1000 x 800; y = the reference's levels
  /// with 15 % of their span added on each side (one level: +-10 % of it), else the calibrated raw range
  TCanvas * DrawGain(){
    TCanvas * c = NewCanvas("gain", 1, 1, 1000 + 4, 800 + 28);   /// TCanvas sizes include the window frame (4 x 28)
    double lo = 1e300, hi = -1e300;
    const std::vector<double> lv = Levels();
    for( double y : lv ) if( std::isfinite(y) ){ lo = std::min(lo, y); hi = std::max(hi, y); }
    if( lo <= hi ){
      const double m = hi > lo ? 0.15 * (hi - lo) : (lo != 0 ? 0.1 * std::fabs(lo) : 1.0);
      lo -= m; hi += m;
    }else{
      for( int i = 0; i < nCh; i++ ){ lo = std::min(lo, ECal(i, eMin)); hi = std::max(hi, ECal(i, eMax)); }
    }
    /// y bins no finer than one raw bin once calibrated (median over the channels), else empty rows (a comb)
    std::vector<double> dE;
    for( int i = 0; i < nCh; i++ ){
      const double d = std::fabs(ECal(i, eMax) - ECal(i, eMin)) / nBin;
      if( std::isfinite(d) && d > 0 ) dE.push_back(d);
    }
    int nY = nBin;
    if( !dE.empty() ){
      std::nth_element(dE.begin(), dE.begin() + dE.size() / 2, dE.end());
      nY = std::max(10, std::min(nBin, (int) std::ceil((hi - lo) / dE[dE.size() / 2])));
    }
    TH2F * h = new TH2F(Form("%s_gain", name.c_str()), Form("%s calibrated (%s);channel;E", name.c_str(), tag.c_str()),
                        nCh, 0, nCh, nY, lo, hi);
    h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete);
    for( int i = 0; i < nCh; i++ )
      for( int b = 1; b <= nBin; b++ ) h->Fill(i + 0.5, ECal(i, hist[i]->GetBinCenter(b)), hist[i]->GetBinContent(b));
    h->SetStats(0);
    h->Draw("colz");
    for( double y : Levels() ) Line(0, y, nCh, y, 2, 2);
    c->Update();
    return c;
  }
  /// review of step 2: xf vs xnCorr xn of the events in the e gate (corrected: a line of slope -1), the fit
  std::vector<TCanvas *> DrawXfXn(){ return DrawPads("xfxn", [this](int i){ DrawXfXnPad(i); }); }
  /// review of step 3: e vs xf + xnCorr xn, with the fit
  std::vector<TCanvas *> DrawXfXnE(){ return DrawPads("xfxne", [this](int i){ DrawXfXnEPad(i); }); }
  /// review of step 4: u of every channel, the fitted peak and +-xScale marked
  std::vector<TCanvas *> DrawScaleX(){ return DrawPads("scalex", [this](int i){ DrawScaleXPad(i); }); }
  /// one channel, one step, large (after a redo): kStepE draws the raw peaks and the calibrated e
  TCanvas * DrawCh(int ch, int step){
    const std::string what = Form("ch%d", ch);
    TCanvas * c = NewCanvas(what, step == kStepE ? 2 : 1, 1, 900, 450);
    if( step == kStepE ){ c->cd(1); DrawPeaksPad(ch); c->cd(2); DrawECalPad(ch); }
    else if( step == kStepXfXn ) DrawXfXnPad(ch);
    else if( step == kStepXfXnE ) DrawXfXnEPad(ch);
    else DrawScaleXPad(ch);
    c->Update();
    return c;
  }

private:
  struct Triple { float e, xf, xn; };

  std::string Notes(int i, int step = -1) const {
    std::string notes;
    if( skipped[i] ) return "";
    auto want = [step](int s){ return step < 0 || step == s; };
    const Gain & g = gain[i];
    if( want(kStepE) && hasGain && !g.ok ) notes += " gain: " + g.note;
    if( want(kStepXfXn) && xnDone && !xnxf[i].ok ) notes += " xf-xn: " + xnxf[i].note;
    if( want(kStepXfXnE) && xfeDone && !xfxne[i].ok ) notes += " xf+xn=e: " + xfxne[i].note;
    if( want(kStepX) && xDone && !xs[i].ok ) notes += " x-scale: " + xs[i].note;
    return notes;
  }
  void PrintHeader() const {
    printf("  ch | peaks match       a1           a0      rms |");
    if( xnDone ) printf("   xnCorr     n |");
    if( xfeDone ) printf("        c0        c1    sigma     n |");
    if( xDone ) printf("  xScale     n |");
    printf(" notes\n");
  }
  void PrintLine(int i) const {
    const Gain & g = gain[i];
    printf(" %3d | %5d %5d %12.8f %12.6f %8.4f |", i, g.nPeak, g.nMatch, g.ok ? g.a1 : NAN, g.ok ? g.a0 : NAN, g.rms);
    if( xnDone ) printf(" %8.5f %5d |", xnxf[i].ok ? xnxf[i].xnCorr : NAN, xnxf[i].n);
    if( xfeDone ) printf(" %9.4f %9.6f %8.3f %5d |", xfxne[i].ok ? xfxne[i].c0 : NAN, xfxne[i].ok ? xfxne[i].c1 : NAN, xfxne[i].sigma, xfxne[i].nUsed);
    if( xDone ) printf(" %7.4f %5d |", xs[i].ok ? xs[i].scale : NAN, xs[i].n);
    const std::string notes = Notes(i);
    if( skipped[i] ) printf(" skipped (identity)\n");
    else if( g.note == "reference" && notes.empty() ) printf(" reference\n");
    else printf("%s%s%s\n", notes.empty() ? "" : "\033[1;33m", notes.c_str(), notes.empty() ? "" : "\033[m");
  }
  std::vector<double> Levels() const {
    return matchRef.kind == CaliRef::kChannel && matchRef.ch >= 0 && matchRef.ch < nCh ? chPeaks[matchRef.ch] : matchRef.levels;
  }
  void Title(TH1 * h, int ch, const std::string & what) const {
    const bool bad = !skipped[ch] && !Notes(ch).empty();
    h->SetTitle(Form("%sch %d%s%s", bad ? "#color[2]{" : "", ch, skipped[ch] ? " (skipped)" : what.c_str(), bad ? "}" : ""));
  }
  void DrawPeaksPad(int i){
    TH1F * h = (TH1F *) hist[i]->Clone(Form("%s_peaks%d", name.c_str(), i));
    h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete);
    Title(h, i, Form(", %zu peaks", chPeaks[i].size()));
    h->Draw();
    for( double x : chPeaks[i] ) Line(x, 0, x, h->GetMaximum(), 2);
  }
  void DrawECalPad(int i){
    const std::vector<double> lv = Levels();
    double lo = lv.empty() ? ECal(i, eMin) : lv.front() - 1.0, hi = lv.empty() ? ECal(i, eMax) : lv.back() + 0.6;
    TH1F * h = new TH1F(Form("%s_ecal%d", name.c_str(), i), ";E (calibrated);count", 600, lo, hi);
    h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete);
    for( int b = 1; b <= nBin; b++ ) h->Fill(ECal(i, hist[i]->GetBinCenter(b)), hist[i]->GetBinContent(b));
    const Gain & g = gain[i];
    Title(h, i, g.ok ? Form(", %d matched, rms %.1f keV", g.nMatch, g.rms * 1000) : (", " + g.note).c_str());
    h->SetStats(0);
    h->Draw("hist");
    gPad->Update();
    for( double y : lv ){
      const bool used = std::find_if(g.y.begin(), g.y.end(), [&](double v){ return std::fabs(v - y) < 1e-9; }) != g.y.end();
      Line(y, 0, y, h->GetMaximum() * 1.05, used ? 3 : 2, used ? 1 : 2);
    }
  }
  void DrawXfXnPad(int i){
    const double top = xnRatio ? 1.3 : eMax;
    TH2F * h = new TH2F(Form("%s_xfxn%d", name.c_str(), i), xnRatio ? ";xnCorr xn / e;xf / e" : ";xnCorr xn;xf",
                        200, 0, top, 200, 0, top);
    h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete); h->SetStats(0);
    if( xnDone && xnRatio ){ for( auto & d : data[i] ) if( InRatio(i, d, last.xnMinE) ) h->Fill(xnCorr[i] * d.xn / d.e, d.xf / d.e); }
    else for( auto & d : data[i] ) if( xnDone && InGate(i, d) ) h->Fill(xnCorr[i] * d.xn, d.xf);
    const XnXf & r = xnxf[i];
    Title(h, i, r.ok ? Form(", xnCorr %.4f", r.xnCorr) : (", " + r.note).c_str());
    h->Draw("colz");
    if( r.ok ) Line(0, r.p0, r.p0, 0, 2);
  }
  void DrawXfXnEPad(int i){
    TH2F * h = new TH2F(Form("%s_xfxne%d", name.c_str(), i), Form(";xf + %.4f xn;e", xnCorr[i]), 200, 0, eMax, 200, 0, eMax);
    h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete); h->SetStats(0);
    for( auto & d : data[i] ) if( d.e > 0 && d.xf > 0 && d.xn > 0 ) h->Fill(d.xf + xnCorr[i] * d.xn, d.e);
    const XfXnE & r = xfxne[i];
    Title(h, i, r.ok ? Form(", e = %.3g + %.4f (xf+xn)", r.c0, r.c1) : (", " + r.note).c_str());
    h->Draw("colz");
    if( r.ok ) Line(0, r.c0, eMax, r.c0 + r.c1 * eMax, 2);
  }
  void DrawScaleXPad(int i){
    TH1F * h = (TH1F *) XHist(i)->Clone(Form("%s_xs%d", name.c_str(), i));
    h->SetDirectory(nullptr); h->SetBit(TObject::kCanDelete); h->SetStats(0);
    const XScale & r = xs[i];
    Title(h, i, r.ok ? Form(", xScale %.4f", r.scale) : (", " + r.note).c_str());
    h->Draw("hist");
    gPad->Update();
    if( r.ok ){
      Line(r.peak, 0, r.peak, h->GetMaximum(), 2);
      Line(-r.peak, 0, -r.peak, h->GetMaximum(), 2, 2);
    }
  }
  bool FitScale(int ch, double peak, double halfWidth){
    if( std::isnan(halfWidth) ) halfWidth = last.xHalf;
    TH1F * h = xh[ch];
    XScale & r = xs[ch];
    TF1 g("caliScaleX", "gaus", peak - halfWidth, peak + halfWidth);
    if( h->Fit(&g, "Q0NR") != 0 || !(std::fabs(g.GetParameter(1)) > 0) ){ r.note = "Gaussian fit failed"; return false; }
    r.ok = true; r.peak = g.GetParameter(1); r.err = g.GetParError(1); r.scale = std::fabs(r.peak);
    return true;
  }

  bool InRatio(int ch, const Triple & d, double minE) const {
    return d.e > 0 && d.xf > 0 && d.xn > 0 && ECal(ch, d.e) > minE;
  }
  bool InGate(int ch, const Triple & d) const {
    return d.xf > 0 && d.xn > 0 && std::fabs(ECal(ch, d.e) - last.gatePeak) < last.gateFrac * std::fabs(last.gatePeak);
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
  /// sides whose line fit has every residual <= tolFrac x the top level, the one that leaves the least
  /// peak height unexplained (a peak whose calibrated value is more than 3 tol from every level), then
  /// the smallest rms; the first k that has one wins. A wrong gain that happens to fit k lines leaves
  /// tall peaks between the lines; the right one explains them. Each side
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
      auto unexplained = [&](double a1, double b1){
        double u = 0;
        for( int j = 0; j < nP; j++ ){
          const double e = a1 + b1 * peaks[j];
          double d = INFINITY;
          for( double l : levels ) d = std::min(d, std::fabs(e - l));
          if( d > 3 * tol ) u += heights[j];
        }
        return u;
      };
      for( int k = m; k >= std::max(3, minMatch); k-- ){
        double kRms = INFINITY, kU = INFINITY;
        std::vector<double> kx, ky, sx(k), sy(k);
        ForEachSubset(nP, k, [&](const std::vector<int> & ip){
          for( int j = 0; j < k; j++ ) sx[j] = peaks[ip[j]];
          ForEachSubset(nL, k, [&](const std::vector<int> & il){
            for( int j = 0; j < k; j++ ) sy[j] = levels[il[j]];
            double a1, b1, s1;
            if( !LineFit(sx, sy, a1, b1, s1) || !(b1 > 0) ) return;
            double worst = 0;
            for( int j = 0; j < k; j++ ) worst = std::max(worst, std::fabs(sy[j] - a1 - b1 * sx[j]));
            if( worst > tol ) return;
            const double u = unexplained(a1, b1);
            if( u > kU || (u == kU && s1 >= kRms) ) return;
            kU = u; kRms = s1; kx = sx; ky = sy;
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

  std::vector<TCanvas *> DrawPads(const std::string & what, const std::function<void(int)> & pad){
    std::vector<TCanvas *> out;
    if( panels.empty() ){
      TCanvas * c = NewCanvas(what);
      for( int i = 0; i < nCh; i++ ){ c->cd(i + 1); pad(i); }
      c->Update();
      out.push_back(c);
      return out;
    }
    std::vector<char> shown(nCh, 0);
    for( const Panel & p : panels ){
      TCanvas * c = NewCanvas(what + "_" + p.name, p.cols, p.rows);
      for( int k = 0; k < p.rows * p.cols; k++ ){
        const int ch = p.first + k;
        if( ch < 0 || ch >= nCh ) continue;
        c->cd(k + 1); pad(ch); shown[ch] = 1;
      }
      c->Update();
      out.push_back(c);
    }
    std::vector<int> rest;
    for( int i = 0; i < nCh; i++ ) if( !shown[i] ) rest.push_back(i);
    if( !rest.empty() ){
      const int n = (int) rest.size();
      const int nx = (int) std::ceil(std::sqrt((double) n));
      TCanvas * c = NewCanvas(what + "_other", nx, (n + nx - 1) / nx);
      for( int k = 0; k < n; k++ ){ c->cd(k + 1); pad(rest[k]); }
      c->Update();
      out.push_back(c);
    }
    return out;
  }

  TCanvas * NewCanvas(const std::string & what, int nx = 0, int ny = 0, int w = 0, int hgt = 0){
    const std::string n = name + "_" + what;
    if( TObject * old = gROOT->GetListOfCanvases()->FindObject(n.c_str()) ) delete old;
    if( nx == 0 ){ nx = (int) std::ceil(std::sqrt((double) nCh)); ny = (nCh + nx - 1) / nx; }
    TCanvas * c = new TCanvas(n.c_str(), n.c_str(), w > 0 ? w : std::min(1600, 250 * nx), hgt > 0 ? hgt : std::min(1000, 220 * ny));
    if( nx * ny > 1 ) c->Divide(nx, ny);
    return c;
  }
  static void Line(double x1, double y1, double x2, double y2, int color, int style = 1){
    TLine * l = new TLine(x1, y1, x2, y2);
    l->SetLineColor(color); l->SetLineStyle(style); l->SetBit(TObject::kCanDelete);
    l->Draw();
  }

  int nCh, nBin;
  std::vector<Panel> panels;      /// SetPanels(); empty = one canvas, near-square grid
  double eMin, eMax;
  std::string name;
  std::vector<TH1F *> hist;
  std::vector<std::vector<double>> chPeaks, chHeights;
  std::vector<std::vector<Triple>> data;
  std::vector<Gain> gain;
  std::vector<XnXf> xnxf;
  std::vector<XfXnE> xfxne;
  std::vector<double> xnCorr;
  CaliRef matchRef;
  std::string tag;
  std::vector<XScale> xs;
  std::map<int, TH1F *> xh;          /// the u histograms (step 4)
  std::vector<bool> skipped;
  bool hasGain = false, xnDone = false, xfeDone = false, xDone = false;
  bool xnRatio = false;                          /// step 2 ran as MatchXnToXfRatio (any runs)
  //--- the settings of the last whole-array step (the defaults of a one-channel redo)
  struct LastSettings {
    double thr = 0.2, sig = 3;                   /// FindPeaks
    int method = kTSpectrum, maxPeaks = 20;
    int minMatch = 2; double tolFrac = 0.003;    /// Match
    double gatePeak = 0, gateFrac = 0;           /// MatchXnToXf
    double xnMinE = 0, xnSigma = 3;              /// MatchXnToXfRatio
    int xnMin = 50, xfeMin = 50, xMin = 100;     /// minimum counts: xf-xn, xf+xn = e, x-scale
    double nSigma = 3, xMinE = 1.5, xSig = 2, xThr = 0.5, xHalf = 0.05;
  } last;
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
