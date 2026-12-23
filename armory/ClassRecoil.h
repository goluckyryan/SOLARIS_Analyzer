#ifndef ClassRecoil_H
#define ClassRecoil_H

/// Reader for the recoil group of a SolBuilder gen_tree (greatPlan Phase 3.6, step 3): the rdt hits per
/// detector (ClassGroup), plus the dE-E telescopes.
///
/// Telescope wiring, as Monitor.C and solGen.py have it: sector s is rdt ID 2s (E) and 2s+1 (dE).
///
///   TTreeReader reader(&chain);
///   ClassRecoil rdt(reader);
///   while( reader.Next() ){
///     for( int i = 0; i < rdt.N(); i++ ) ... rdt.ID(i), rdt.E(i), rdt.T(i)     /// every hit
///     for( auto & p : rdt.Telescopes(100) ) ... p.sector, p.E(), p.DE()        /// every E x dE pair in 100 ns
///     for( auto & p : rdt.Best(100) ) ...                                      /// one pair per sector
///     for( auto & p : rdt.Pairs() ) ...                                        /// Best(), kept for the entry
///   }
///
/// Telescopes(window): per sector, every E hit x every dE hit within window [ns] of it. A side with no hit
/// in the window is missing (index -1, value NaN), so a lone E or a lone dE still gives a pair; a lone
/// dE (no E at all) gives one pair per dE hit. window < 0 (default) = no time cut.
/// Best(window): per sector, the pair with both sides if any, then the smallest |t_dE - t_E|, then the
/// largest E.
/// Pairs(): Best() with no time cut, made once per entry on the first call and kept until the next entry,
/// so every user of the entry (the Monitor, OnEvent hooks) shares it at no extra cost.
///
/// The recoil values are raw (no gain match).

#include <map>
#include <vector>

#include "ClassGroup.h"

class ClassRecoil;

struct RecoilPair {
  ClassRecoil * r = nullptr;
  int sector = -1;
  int iE = -1, iDE = -1;   /// indices into the recoil hit list; -1 = missing

  bool HasE() const { return iE >= 0; }
  bool HasDE() const { return iDE >= 0; }
  inline float E() const;
  inline float DE() const;
  inline ULong64_t TE() const;            /// 0 when missing
  inline ULong64_t TDE() const;
  /// the pair's time: E's, else dE's
  ULong64_t T() const { return HasE() ? TE() : TDE(); }
  inline double Dt() const;               /// t_dE - t_E [ns]; NaN when a side is missing
  /// E + dE (raw); NaN when a side is missing
  double Total() const { return E() + DE(); }
};

class ClassRecoil : public ClassGroup {
public:
  explicit ClassRecoil(TTreeReader & reader, const std::string & prefix = "recoil") : ClassGroup(reader, prefix) {}

  /// number of telescopes: NDet / 2, rounded up
  int NSector() const { return (NDet() + 1) / 2; }

  std::vector<RecoilPair> Telescopes(double windowNs = -1){
    Update();
    std::vector<RecoilPair> out;
    std::map<int, std::pair<const Detector *, const Detector *>> sec;   /// sector -> (E detector, dE detector)
    for( auto & d : ClassGroup::Detectors() ){
      auto & s = sec[d.id / 2];
      (d.id % 2 == 0 ? s.first : s.second) = &d;
    }
    std::vector<int> des;
    for( auto & kv : sec ){
      const Detector * dE = kv.second.first, * dDE = kv.second.second;
      if( dE == nullptr ){
        for( int j = dDE->first; j < dDE->last; j++ ) out.push_back(RecoilPair{this, kv.first, -1, j});
        continue;
      }
      for( int i = dE->first; i < dE->last; i++ ){
        des.clear();
        if( dDE ) for( int j = dDE->first; j < dDE->last; j++ )
          if( windowNs < 0 || std::fabs((double) t[j] - (double) t[i]) <= windowNs ) des.push_back(j);
        if( des.empty() ) des.push_back(-1);
        for( int j : des ) out.push_back(RecoilPair{this, kv.first, i, j});
      }
    }
    return out;
  }

  std::vector<RecoilPair> Best(double windowNs = -1){
    std::vector<RecoilPair> all = Telescopes(windowNs), out;
    for( size_t a = 0; a < all.size(); ){
      size_t b = a;
      RecoilPair best = all[a];
      while( b < all.size() && all[b].sector == all[a].sector ){
        const RecoilPair & c = all[b];
        const int nc = c.HasE() + c.HasDE(), nb = best.HasE() + best.HasDE();
        const double dc = c.HasE() && c.HasDE() ? std::fabs(c.Dt()) : 0, db = best.HasE() && best.HasDE() ? std::fabs(best.Dt()) : 0;
        const double ec = c.HasE() ? c.E() : 0, eb = best.HasE() ? best.E() : 0;
        if( nc > nb || (nc == nb && (dc < db || (dc == db && ec > eb))) ) best = c;
        b++;
      }
      out.push_back(best);
      a = b;
    }
    return out;
  }

  /// Best() of the current entry (no time cut), made on the first call of the entry
  const std::vector<RecoilPair> & Pairs(){
    Update();
    if( !pairsReady ){ bestPairs = Best(); pairsReady = true; }
    return bestPairs;
  }

protected:
  void OnNewEntry() override { pairsReady = false; }

private:
  std::vector<RecoilPair> bestPairs;   /// Pairs() of the current entry
  bool pairsReady = false;
  friend struct RecoilPair;
};

inline float RecoilPair::E()  const { return iE  >= 0 ? r->e[iE]  : NAN; }
inline float RecoilPair::DE() const { return iDE >= 0 ? r->e[iDE] : NAN; }
inline ULong64_t RecoilPair::TE()  const { return iE  >= 0 ? r->t[iE]  : 0; }
inline ULong64_t RecoilPair::TDE() const { return iDE >= 0 ? r->t[iDE] : 0; }
inline double RecoilPair::Dt() const { return (iE >= 0 && iDE >= 0) ? (double) r->t[iDE] - (double) r->t[iE] : NAN; }

#endif
