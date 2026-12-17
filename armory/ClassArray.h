#ifndef ClassArray_H
#define ClassArray_H

/// Reader for the array group of a SolBuilder gen_tree: e, xf, xn hits per detector, combined at read
/// time (greatPlan Phase 3.6, step 3). Nothing is paired on disk; which e x xf x xn combination to use is
/// chosen here, per event, and can change without rebuilding the tree.
///
///   TTreeReader reader(&chain);
///   ClassArray arr(reader);                       /// branches array*; kinds e, xf, xn by name from info
///   arr.LoadCorrections();                        /// correction_*.dat of the current directory (working/)
///   while( reader.Next() ){
///     for( auto & d : arr.Detectors() ){          /// detectors with hits, in ID order
///       if( d.Simple() ){ ... }                   /// exactly 1 e, 1 xf, 1 xn: the common case
///       ArrayHit c = d.Best(100);                 /// the combination closest in time (100 ns window)
///       for( auto & c : d.Combinations(100) ){ ... }   /// every e x xf x xn in the window
///       if( !c.Valid() ) continue;                /// no e
///       double eCal = c.ECal(), x = c.X(), z = c.Z(geo);   /// with the loaded corrections
///     }
///   }
///
/// Combinations(window): for each e hit, the xf hits within window [ns] of it, times the xn hits within
/// the window. A kind with no hit in the window is "missing" (index -1, value NaN): single-sided hits
/// still give a combination. A detector without e gives none. window < 0 (default) = no time cut.
///
/// Best(window): of Combinations(window), the one with the most partners (xf and xn present beats one
/// missing), then the smallest |t_xf - t_e| + |t_xn - t_e|, then the largest e.
///
/// Calibration (CorrParas, the correction_*.dat files; same formulas as Monitor.C):
///   eCal  = e / eCorr[0] + eCorr[1]
///   xfCal = xf * xfxneCorr[1] + xfxneCorr[0]
///   xnCal = xn * xnCorr * xfxneCorr[1] + xfxneCorr[0]
///   x     = 0.5 + 0.5 (xfCal - xnCal) / e    (both);  xfCal / e (xf only);  1 - xnCal / e (xn only)
///   X     = (x - 0.5) / xScale + 0.5                   in (0, 1) across the detector
///   Z     = detLength (1 - X) + detPos[col]  downstream (firstPos > 0),  detLength (X - 1) + detPos[col] upstream
/// with col = (ID - firstDetID) % colDet of the config.jsonc array holding ID.
///
/// Which corrections: ECal() / XfCal() / XnCal() / X() / Z(geo) use the array's own CorrParas, filled by
/// LoadCorrections(dir) (or SetCorrections); before any load it is empty, i.e. the identity. Passing a
/// CorrParas (c.X(corr), c.Z(geo, corr)) uses that one instead; nullptr = the identity. A missing file, or
/// an ID past the end of a table, is the identity for that correction.
///
/// ID is the array detector index (detID - first e detID; Mapping.h has e first, so ID = e detID), the
/// numbering config.jsonc's firstDetID uses.

#include <fstream>
#include <vector>

#include "ClassGroup.h"
#include "ClassCorrParas.h"
#include "../cleopatra/ClassDetGeo.h"

class ClassArray;

//^============================================================================ one e/xf/xn combination
struct ArrayHit {
  ClassArray * a = nullptr;
  short id = -1;
  int iE = -1, iXf = -1, iXn = -1;   /// indices into the array hit list; -1 = missing

  bool Valid() const { return iE >= 0; }
  bool HasXf() const { return iXf >= 0; }
  bool HasXn() const { return iXn >= 0; }

  inline float E() const;
  inline float Xf() const;
  inline float Xn() const;
  inline ULong64_t TE() const;
  inline ULong64_t TXf() const;               /// 0 when missing
  inline ULong64_t TXn() const;
  inline double DtXf() const;                 /// t_xf - t_e [ns]; NaN when missing
  inline double DtXn() const;

  /// with the array's loaded corrections (ClassArray::LoadCorrections)
  inline double ECal() const;
  inline double XfCal() const;
  inline double XnCal() const;
  /// position across the detector, (0, 1), corrected (xScale applied); NaN when xf and xn are both missing
  inline double X() const;
  /// z [mm] from X and the config.jsonc array geometry; NaN when ID is in no enabled array or X is NaN
  inline double Z(const DetGeo & geo) const;

  /// with the given corrections; nullptr = none (identity)
  inline double ECal(const CorrParas * c) const;
  inline double XfCal(const CorrParas * c) const;
  inline double XnCal(const CorrParas * c) const;
  inline double X(const CorrParas * c) const;
  inline double Z(const DetGeo & geo, const CorrParas * c) const;
  /// index of the config.jsonc array holding this detector, or -1
  short ArrayIndex(const DetGeo & geo) const { return geo.GetArrayIDByDetID(id); }

  double ECal(const CorrParas & c) const { return ECal(&c); }
  double XfCal(const CorrParas & c) const { return XfCal(&c); }
  double XnCal(const CorrParas & c) const { return XnCal(&c); }
  double X(const CorrParas & c) const { return X(&c); }
  double Z(const DetGeo & geo, const CorrParas & c) const { return Z(geo, &c); }
};

//^============================================================================ one detector of the array
struct ArrayDetector {
  ClassArray * a = nullptr;
  const ClassGroup::Detector * d = nullptr;

  short ID() const { return d->id; }
  inline int NE() const;
  inline int NXf() const;
  inline int NXn() const;
  /// indices into the array hit list of each kind, in time order
  inline const std::vector<int> & EHits() const;
  inline const std::vector<int> & XfHits() const;
  inline const std::vector<int> & XnHits() const;

  /// exactly one e, one xf and one xn (one of each kind the group has); then Best() is that set
  inline bool Simple() const;
  inline std::vector<ArrayHit> Combinations(double windowNs = -1) const;
  inline ArrayHit Best(double windowNs = -1) const;
};

//^============================================================================ ClassArray
class ClassArray : public ClassGroup {
public:
  explicit ClassArray(TTreeReader & reader, const std::string & prefix = "array") : ClassGroup(reader, prefix) {
    if( !Present() ) return;
    kE = KindOf("e");
    kXf = KindOf("xf");
    kXn = KindOf("xn");
    if( kE < 0 ) throw std::runtime_error("ClassArray: " + prefix + "Kinds has no \"e\"");
  }

  int kE = -1, kXf = -1, kXn = -1;   /// kind index of e / xf / xn; -1 when the group has no such type

  /// the array detectors with hits in the current entry, in ID order
  const std::vector<ArrayDetector> & Detectors(){
    Update();
    return dets_;
  }

  const std::vector<int> & None() const { return none_; }

  //--- corrections
  /// Loads the array corrections from dir ("" = the current directory, normally working/):
  ///   correction_xf_xn.dat (xnCorr), correction_xfxn_e.dat (xfxneCorr), correction_scaleX.dat (xScale),
  ///   and the e gain match correction_e_<eTag>.dat (eCorr; ClassCali::Save writes it, "1/a1  a0" per ID).
  /// No eTag: correction_e_kinematic.dat when present, else the only correction_e_*.dat; when there are
  /// several, a warning and no e correction. eTag "none": no e gain match. xn / xfxne / xScale false: that
  /// file is not read (the identity). A missing file leaves that correction the identity.
  /// Replaces anything loaded before. Returns the number of files loaded (0 - 4); warns when a table has
  /// fewer rows than NDet(). EFile() is the e file used ("" = none).
  int LoadCorrections(const std::string & dir = "", const std::string & eTag = "", bool verbose = false,
                      bool xn = true, bool xfxne = true, bool xScale = true){
    auto path = [&](const char * f){ return corrFile::Path(dir, f); };
    auto off = [](const char * f){ printf(" %s: off\n", f); };
    corr_ = CorrParas();
    printf("------------ %s corrections from %s\n", Prefix().c_str(), dir.empty() ? "./" : dir.c_str());
    if( xn ) corr_.LoadXNCorr(verbose, path("correction_xf_xn.dat").c_str()); else off("correction_xf_xn.dat");
    if( xfxne ) corr_.LoadXFXN2ECorr(verbose, path("correction_xfxn_e.dat").c_str()); else off("correction_xfxn_e.dat");
    std::string why;
    eFile_ = corrFile::Find(dir, "e", eTag, "kinematic", why);
    if( !eFile_.empty() ){
      printf(" e gain match: %s\n", eFile_.c_str());
      corr_.LoadECorr(verbose, eFile_.c_str());
    }else if( why == "none" ){
      printf(" e gain match: none: e is raw\n");
    }else{
      printf("\033[1;33m e gain match: none (%s): e is raw\033[m\n", why.c_str());
    }
    if( xScale ) corr_.LoadXScaleCorr(verbose, path("correction_scaleX.dat").c_str()); else off("correction_scaleX.dat");
    const size_t n = NDet();
    auto shortTable = [&](bool ok, size_t size, const char * name){
      if( ok && size < n ) printf("\033[1;33m    %s has %zu rows < %zu detectors: the identity for ID %zu and above\033[m\n", name, size, n, size);
    };
    shortTable(corr_.is_xn_OK,     corr_.xnCorr.size(),    "correction_xf_xn.dat");
    shortTable(corr_.is_xfxne_OK,  corr_.xfxneCorr.size(), "correction_xfxn_e.dat");
    shortTable(corr_.is_e_OK,      corr_.eCorr.size(),     eFile_.c_str());
    shortTable(corr_.is_xScale_OK, corr_.xScale.size(),    "correction_scaleX.dat");
    return corr_.is_xn_OK + corr_.is_xfxne_OK + corr_.is_e_OK + corr_.is_xScale_OK;
  }
  /// use these corrections (e.g. made in memory by a calibration step)
  void SetCorrections(const CorrParas & c){ corr_ = c; }
  /// back to no corrections (identity)
  void ClearCorrections(){ corr_ = CorrParas(); eFile_.clear(); }
  const std::string & EFile() const { return eFile_; }
  const CorrParas & Corrections() const { return corr_; }
  CorrParas & Corrections(){ return corr_; }

protected:
  void OnNewEntry() override {
    dets_.clear();
    for( auto & d : ClassGroup::Detectors() ) dets_.push_back(ArrayDetector{this, &d});
  }

private:
  std::vector<ArrayDetector> dets_;
  const std::vector<int> none_;
  CorrParas corr_;                    /// empty = identity until LoadCorrections / SetCorrections
  std::string eFile_;

  friend struct ArrayHit;
  friend struct ArrayDetector;
};

//^============================================================================ ArrayHit methods
namespace arrayDetail {
  inline bool Has(const std::vector<float> & v, int i){ return i >= 0 && i < (int) v.size(); }
  inline bool Has(const std::vector<std::vector<float>> & v, int i, size_t n){ return i >= 0 && i < (int) v.size() && v[i].size() >= n; }
}

inline float ArrayHit::E()  const { return iE  >= 0 ? a->e[iE]  : NAN; }
inline float ArrayHit::Xf() const { return iXf >= 0 ? a->e[iXf] : NAN; }
inline float ArrayHit::Xn() const { return iXn >= 0 ? a->e[iXn] : NAN; }
inline ULong64_t ArrayHit::TE()  const { return iE  >= 0 ? a->t[iE]  : 0; }
inline ULong64_t ArrayHit::TXf() const { return iXf >= 0 ? a->t[iXf] : 0; }
inline ULong64_t ArrayHit::TXn() const { return iXn >= 0 ? a->t[iXn] : 0; }
inline double ArrayHit::DtXf() const { return (iXf >= 0 && iE >= 0) ? (double) a->t[iXf] - (double) a->t[iE] : NAN; }
inline double ArrayHit::DtXn() const { return (iXn >= 0 && iE >= 0) ? (double) a->t[iXn] - (double) a->t[iE] : NAN; }

inline double ArrayHit::ECal(const CorrParas * c) const {
  if( c && arrayDetail::Has(c->eCorr, id, 2) ) return E() / c->eCorr[id][0] + c->eCorr[id][1];
  return E();
}
inline double ArrayHit::XfCal(const CorrParas * c) const {
  if( c && arrayDetail::Has(c->xfxneCorr, id, 2) ) return Xf() * c->xfxneCorr[id][1] + c->xfxneCorr[id][0];
  return Xf();
}
inline double ArrayHit::XnCal(const CorrParas * c) const {
  double xn = Xn();
  if( c && arrayDetail::Has(c->xnCorr, id) ) xn *= c->xnCorr[id];
  if( c && arrayDetail::Has(c->xfxneCorr, id, 2) ) xn = xn * c->xfxneCorr[id][1] + c->xfxneCorr[id][0];
  return xn;
}
inline double ArrayHit::X(const CorrParas * c) const {
  if( !Valid() ) return NAN;
  const double e = E();
  double x;
  if( HasXf() && HasXn() ) x = 0.5 + 0.5 * (XfCal(c) - XnCal(c)) / e;
  else if( HasXf() )       x = XfCal(c) / e;
  else if( HasXn() )       x = 1.0 - XnCal(c) / e;
  else return NAN;
  if( c && arrayDetail::Has(c->xScale, id) ) x = (x - 0.5) / c->xScale[id] + 0.5;
  return x;
}
inline double ArrayHit::Z(const DetGeo & geo, const CorrParas * c) const {
  const short ai = geo.GetArrayIDByDetID(id);
  if( ai < 0 ) return NAN;
  const Array & A = geo.array[ai];
  if( !A.enable || A.colDet <= 0 ) return NAN;
  const double x = X(c);
  if( std::isnan(x) ) return NAN;
  const int col = (id - A.firstDetID) % A.colDet;
  return A.firstPos > 0 ? A.detLength * (1.0 - x) + A.detPos[col]
                        : A.detLength * (x - 1.0) + A.detPos[col];
}

inline double ArrayHit::ECal()  const { return ECal(&a->corr_); }
inline double ArrayHit::XfCal() const { return XfCal(&a->corr_); }
inline double ArrayHit::XnCal() const { return XnCal(&a->corr_); }
inline double ArrayHit::X()     const { return X(&a->corr_); }
inline double ArrayHit::Z(const DetGeo & geo) const { return Z(geo, &a->corr_); }

//^============================================================================ ArrayDetector methods
inline int ArrayDetector::NE()  const { return d->N(a->kE); }
inline int ArrayDetector::NXf() const { return d->N(a->kXf); }
inline int ArrayDetector::NXn() const { return d->N(a->kXn); }
inline const std::vector<int> & ArrayDetector::EHits()  const { return a->kE  >= 0 ? d->hit[a->kE]  : a->None(); }
inline const std::vector<int> & ArrayDetector::XfHits() const { return a->kXf >= 0 ? d->hit[a->kXf] : a->None(); }
inline const std::vector<int> & ArrayDetector::XnHits() const { return a->kXn >= 0 ? d->hit[a->kXn] : a->None(); }

inline bool ArrayDetector::Simple() const {
  if( NE() != 1 ) return false;
  if( a->kXf >= 0 && NXf() != 1 ) return false;
  if( a->kXn >= 0 && NXn() != 1 ) return false;
  return true;
}

inline std::vector<ArrayHit> ArrayDetector::Combinations(double windowNs) const {
  std::vector<ArrayHit> out;
  std::vector<int> xfs, xns;
  for( int ie : EHits() ){
    const double te = (double) a->t[ie];
    xfs.clear(); xns.clear();
    for( int i : XfHits() ) if( windowNs < 0 || std::fabs((double) a->t[i] - te) <= windowNs ) xfs.push_back(i);
    for( int i : XnHits() ) if( windowNs < 0 || std::fabs((double) a->t[i] - te) <= windowNs ) xns.push_back(i);
    if( xfs.empty() ) xfs.push_back(-1);
    if( xns.empty() ) xns.push_back(-1);
    for( int f : xfs ) for( int n : xns ) out.push_back(ArrayHit{a, d->id, ie, f, n});
  }
  return out;
}

inline ArrayHit ArrayDetector::Best(double windowNs) const {
  ArrayHit best{a, d->id};
  int bestPartners = -1;
  double bestDt = 0, bestE = 0;
  for( const ArrayHit & c : Combinations(windowNs) ){
    const int partners = (c.HasXf() ? 1 : 0) + (c.HasXn() ? 1 : 0);
    const double dt = (c.HasXf() ? std::fabs(c.DtXf()) : 0) + (c.HasXn() ? std::fabs(c.DtXn()) : 0);
    const double e = c.E();
    bool better = partners > bestPartners
               || (partners == bestPartners && (dt < bestDt || (dt == bestDt && e > bestE)));
    if( better ){ best = c; bestPartners = partners; bestDt = dt; bestE = e; }
  }
  return best;
}

#endif
