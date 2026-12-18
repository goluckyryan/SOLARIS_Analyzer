#ifndef RecoilCutData_H
#define RecoilCutData_H

/// The recoil dE-E pairs of gen_runXXX.root files exactly as the Monitor tests its recoil cuts: per entry
/// ClassRecoil::Best() (in the event window, as the Monitor), only the pairs with both sides, values with the
/// gain match correction_rdt_<tag>.dat (ECal / DECal). For armory/rdtcut.py (the cut drawing window), which
/// calls it through PyROOT; compiled into libSolMonitor.so (SolMonitor.cpp), so the loop runs at compiled speed.
///
///   RecoilCutData d = RecoilPairsForCut("a.root,b.root", "", "none", -1);
///   d.sector[i], d.e[i], d.de[i]          /// one per pair; d.nSector = the recoil NDet / 2

#include <string>
#include <vector>

#include "TChain.h"
#include "TTreeReader.h"

#include "ClassRecoil.h"

struct RecoilCutData {
  std::vector<int> sector;
  std::vector<double> e, de;
  int nSector = 0;
  long long entries = 0;
  std::string gainFile;            /// the correction_rdt file used; "" = raw values
  std::string error;               /// not empty: nothing read
};

/// files: comma separated. corrDir: where correction_rdt_*.dat are ("" = here). rdtTag: as the Monitor's
/// rdtTag (analysis.jsonc; "none" = raw). maxEntries < 0 = all.
inline RecoilCutData RecoilPairsForCut(const std::string & files, const std::string & corrDir, const std::string & rdtTag,
                                       long long maxEntries){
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
  if( rdt.LoadCorrections(corrDir, rdtTag) ) d.gainFile = rdt.File();
  d.nSector = rdt.NSector();
  while( reader.Next() ){
    if( maxEntries >= 0 && d.entries >= maxEntries ) break;
    d.entries++;
    for( auto & p : rdt.Best() ){
      if( !p.HasE() || !p.HasDE() ) continue;
      d.sector.push_back(p.sector);
      d.e.push_back(p.ECal());
      d.de.push_back(p.DECal());
    }
  }
  return d;
}

#endif
