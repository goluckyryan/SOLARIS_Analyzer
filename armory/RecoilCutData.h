#ifndef RecoilCutData_H
#define RecoilCutData_H

/// The recoil dE-E pairs of gen_runXXX.root files exactly as the Monitor tests its recoil cuts: per entry
/// ClassRecoil::Best() (in the event window, as the Monitor), only the pairs with both sides, raw values. For
/// armory/rdtcut.py (the cut drawing window), which calls it through PyROOT; compiled into libSolMonitor.so
/// (SolMonitor.cpp), so the loop runs at compiled speed.
///
///   RecoilCutData d = RecoilPairsForCut("a.root,b.root", -1, true);
///   d.sector[i], d.e[i], d.de[i]          /// one per pair; d.nSector = the recoil sectors
///   d.withArray[i]                        /// the pair is in time with a good array hit (arrayOk)
///
/// withArray: the Monitor itself runs (batch, nothing drawn or saved) with analysis.jsonc and config.jsonc of
/// the current directory (working/), and hands every pair over with its hrdt2Dg test: an array hit of the same
/// entry that passes simpleOnly, skipDetID, the eCal and x gates and has a z, with t_recoil - t_e in the time
/// gate (when timeGateOn). So "with array" is the Monitor's "Recoil dE vs E, in time with an array hit".
/// When the Monitor cannot run (no config, ...), the pairs come from a plain loop: arrayOk false, arrayWhy.

#include <algorithm>
#include <string>
#include <vector>

#include "TChain.h"
#include "TTreeReader.h"

#include "ClassRecoil.h"
#include "ClassMonitor.h"

struct RecoilCutData {
  std::vector<int> sector;
  std::vector<double> e, de;
  std::vector<int> withArray;      /// per pair, 0 / 1 (int: numpy reads it through PyROOT); all 0 when !arrayOk
  bool arrayOk = false;            /// withArray is known (the Monitor ran)
  std::string arrayWhy;            /// !arrayOk: why not
  int nSector = 0;
  long long entries = 0;
  std::string error;               /// not empty: nothing read
};

/// the pairs only (no array test): files comma separated, maxEntries < 0 = all
inline RecoilCutData RecoilPairsPlain(const std::string & files, long long maxEntries){
  RecoilCutData d;
  TChain chain("gen_tree");
  std::string cur;
  for( char c : files + "," ){
    if( c != ',' ){ cur += c; continue; }
    if( !cur.empty() ) chain.Add(cur.c_str());
    cur.clear();
  }
  if( chain.GetEntries() <= 0 ){ d.error = "no gen_tree entries"; return d; }
  TTreeReader reader(&chain);
  ClassRecoil rdt(reader);
  if( !rdt.Present() || rdt.NDet() <= 0 ){ d.error = "no recoil branches in the tree"; return d; }
  d.nSector = rdt.NSector();
  while( reader.Next() ){
    if( maxEntries >= 0 && d.entries >= maxEntries ) break;
    d.entries++;
    for( auto & p : rdt.Best() ){
      if( !p.HasE() || !p.HasDE() ) continue;
      d.sector.push_back(p.sector);
      d.e.push_back(p.E());
      d.de.push_back(p.DE());
      d.withArray.push_back(0);
    }
  }
  return d;
}

/// files: comma separated. maxEntries < 0 = all. withArray: also the "in time with a good array hit" flag
/// (the Monitor runs); else, or when it cannot run, the plain loop.
inline RecoilCutData RecoilPairsForCut(const std::string & files, long long maxEntries, bool withArray = true){
  std::string why = "not asked";
  if( withArray ){
    RecoilCutData d;
    MonSettings s;
    ClassMonitor m(s);
    std::string opt = "batch nosave";
    if( maxEntries > 0 ) opt += " entries=" + std::to_string(maxEntries);
    if( m.Setup(files, opt) ){
      int maxSector = -1;
      m.pairSink = [&](const RecoilPair & p, bool inTime){
        d.sector.push_back(p.sector);
        d.e.push_back(p.E());
        d.de.push_back(p.DE());
        d.withArray.push_back(inTime ? 1 : 0);
        maxSector = std::max(maxSector, p.sector);
      };
      if( m.Process() && m.Entry() >= 0 ){
        d.entries = m.Entry() + 1;
        d.nSector = std::max(monDetail::MappingNDet("recoil") / 2, maxSector + 1);
        d.arrayOk = true;
        if( d.sector.empty() ) d.error = "no recoil E-dE pairs";
        return d;
      }
      why = "the Monitor did not run on these files (see the messages above)";
    }else why = "the Monitor set-up failed (analysis.jsonc / config.jsonc; see the messages above)";
  }
  RecoilCutData d = RecoilPairsPlain(files, maxEntries);
  d.arrayWhy = why;
  return d;
}

#endif
