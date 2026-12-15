#ifndef MAPPED_EVENT_H
#define MAPPED_EVENT_H

/// One built event, and the gen_tree row it is written as (greatPlan Phase 3.6).
///
/// Event      : what the merge loop collects, hit by hit, already mapped: one hit list per Mapping.h
///              group. Owns its traces, so a batch of events can be fitted in parallel and written
///              afterwards in order.
/// MappedEvent: the output buffers bound to the tree. Groups, kinds and names come from Mapping.h
///              (compiled in, makefile MAPPING=...). Raw and lossless: every hit is kept (repeats,
///              pile-up, single-sided detectors); pairing e / xf / xn is the reader classes' job.
///
///   evID/l                        event number
///   per group <g> = groupName lowercased (array, recoil, elum); a group with no mapped channel has no branches:
///   <g>N/I                        hits of the group in this event
///   <g>ID[<g>N]/S                 detector index = detID - first detID of its type (e, xf, xn of detector 7: all 7)
///   <g>Kd[<g>N]/b                 kind = order of the type in the group (Array: 0 e, 1 xf, 2 xn)
///   <g>E[<g>N]/F                  raw energy x detParity
///   <g>T[<g>N]/l                  timestamp [ns]
///   <g>FineT[<g>N]/s              fine timestamp (raw units); 0 when the data format has none
///   <g>Flag[<g>N]/i               flagsHigh << 16 | flagsLow; 0 when the data format has none
///   --trace save|fit:
///   <g>TraceLen[<g>N]/s           samples; 0 = no trace
///   <g>Trace[<g>N][MAX_TRACE_LEN]/I   analog probe 0; samples past TraceLen are 0
///   --trace fit:
///   <g>TraceE, <g>TraceT, <g>TraceRise, <g>TraceChi2 [<g>N]/F
///                                 fit: amplitude, start [sample], rise time [sample], chi2/ndf; NaN = not fitted
///
/// Hits are sorted by ID, then T (stable: equal ones keep their merge order).

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "TTree.h"

#include MAPPING_FILE

#include "Hit.h"          /// MaxTraceLenght

/// The trace row length on disk: the reader's buffer size, so no trace is ever cut.
static const int MAX_TRACE_LEN = MaxTraceLenght;

struct GroupHit {
  int16_t id = 0;
  uint8_t kd = 0;
  float e = 0;
  uint64_t t = 0;
  uint16_t fineT = 0;
  uint32_t flag = 0;
  std::vector<int32_t> trace;      /// empty = no trace
  float fitE = NAN, fitT = NAN, fitRise = NAN, fitChi2 = NAN;
  bool fitted = false, converged = false;
};

struct Event {
  uint64_t evID = 0;
  std::vector<std::vector<GroupHit>> group;   /// [group index] -> hits

  void Reset(uint64_t id, int nGroup){
    evID = id;
    group.resize(nGroup);
    for( auto & g : group ) g.clear();
  }
};

/// Mapping.h, checked once and turned into lookups. Problems that make the output wrong are errors.
struct MappingInfo {
  int nType = 0, nGroup = 0;
  std::vector<int> base;            /// first detID of each type's block
  std::vector<int> groupOf;         /// type -> group
  std::vector<int> kindOf;          /// type -> kind (order of the type in its group)
  std::vector<std::string> prefix;  /// group -> branch prefix (groupName lowercased)
  std::vector<std::vector<int>> kinds;   /// group -> its types, in kind order
  std::vector<bool> active;         /// group has at least one mapped channel
  std::vector<int> nDet;            /// group -> largest ID + 1 over its mapped channels
  std::vector<std::string> warnings;

  /// "" when Mapping.h is usable, else what is wrong.
  std::string Check(){
    using namespace mapping;
    nType = (int) detTypeName.size();
    if( (int) detMaxID.size() != nType ) return "detTypeName and detMaxID have different lengths";
    if( (int) detParity.size() != nType ) return "detTypeName and detParity have different lengths";
    if( (int) detGroupID.size() != nType ) return "detTypeName and detGroupID have different lengths";
    nGroup = (int) groupName.size();
    base.assign(nType, 0);
    groupOf.assign(nType, -1);
    kindOf.assign(nType, -1);
    kinds.assign(nGroup, {});
    for( int k = 0; k < nType; k++ ){
      base[k] = k == 0 ? 0 : detMaxID[k-1];
      if( detMaxID[k] <= base[k] ) return "detMaxID must increase (type " + detTypeName[k] + ")";
      const int g = detGroupID[k];
      if( g < 0 || g >= nGroup ) return "detGroupID of type " + detTypeName[k] + " is " + std::to_string(g) + ", but groupName has " + std::to_string(nGroup) + " names";
      groupOf[k] = g;
      kindOf[k] = (int) kinds[g].size();
      kinds[g].push_back(k);
    }
    for( int g = 0; g < nGroup; g++ ){
      std::string p = groupName[g];
      for( auto & c : p ) c = (char) std::tolower((unsigned char) c);
      if( p.empty() || !std::isalpha((unsigned char) p[0]) ) return "groupName \"" + groupName[g] + "\" cannot be a branch name";
      for( char c : p ) if( !std::isalnum((unsigned char) c) ) return "groupName \"" + groupName[g] + "\" cannot be a branch name (letters and digits only)";
      for( int h = 0; h < g; h++ ) if( prefix[h] == p ) return "groupName \"" + groupName[g] + "\" given twice";
      prefix.push_back(p);
    }
    active.assign(nGroup, false);
    nDet.assign(nGroup, 0);
    std::vector<int> seen;
    for( int b = 0; b < (int) map.size(); b++ ){
      for( int c = 0; c < (int) map[b].size(); c++ ){
        const int id = map[b][c];
        if( id < 0 ) continue;
        for( int s : seen ) if( s == id ) return "detID " + std::to_string(id) + " is mapped to two channels (board " + std::to_string(b) + " channel " + std::to_string(c) + " is the second)";
        seen.push_back(id);
        const int type = FindDetTypeIndex(id);
        if( type < 0 ){
          warnings.push_back("detID " + std::to_string(id) + " (board " + std::to_string(b) + " ch " + std::to_string(c) + ") is above the last detMaxID: its hits are dropped as unmapped");
          continue;
        }
        const int g = groupOf[type];
        active[g] = true;
        nDet[g] = std::max(nDet[g], id - base[type] + 1);
      }
    }
    return "";
  }

  /// detID of board/channel, or -1 (unmapped, or outside the map).
  static int DetID(int bd, int ch){
    if( bd < 0 || bd >= (int) mapping::map.size() ) return -1;
    if( ch < 0 || ch >= (int) mapping::map[bd].size() ) return -1;
    return mapping::map[bd][ch];
  }

  /// Kind names of a group, space separated ("e xf xn").
  std::string KindNames(int g) const {
    std::string s;
    for( int k : kinds[g] ) s += (s.empty() ? "" : " ") + mapping::detTypeName[k];
    return s;
  }
};

class MappedEvent {
public:
  enum TraceMode { kNoTrace = 0, kSave = 1, kFit = 2 };

  void Book(TTree * tree, const MappingInfo & mi, int traceMode){
    tree_ = tree;
    mode_ = traceMode;
    tree->Branch("evID", &evID_, "evID/l");
    buf_.resize(mi.nGroup);
    for( int g = 0; g < mi.nGroup; g++ ){
      Buffers & b = buf_[g];
      b.active = mi.active[g];
      if( !b.active ) continue;
      b.p = mi.prefix[g];
      b.Grow(16, mode_);
      const std::string & p = b.p;
      const std::string n = "[" + p + "N]";
      tree->Branch((p + "N").c_str(), &b.n, (p + "N/I").c_str());
      tree->Branch((p + "ID").c_str(),    b.id.data(),    (p + "ID" + n + "/S").c_str());
      tree->Branch((p + "Kd").c_str(),    b.kd.data(),    (p + "Kd" + n + "/b").c_str());
      tree->Branch((p + "E").c_str(),     b.e.data(),     (p + "E" + n + "/F").c_str());
      tree->Branch((p + "T").c_str(),     b.t.data(),     (p + "T" + n + "/l").c_str());
      tree->Branch((p + "FineT").c_str(), b.fineT.data(), (p + "FineT" + n + "/s").c_str());
      tree->Branch((p + "Flag").c_str(),  b.flag.data(),  (p + "Flag" + n + "/i").c_str());
      if( mode_ >= kSave ){
        tree->Branch((p + "TraceLen").c_str(), b.traceLen.data(), (p + "TraceLen" + n + "/s").c_str());
        tree->Branch((p + "Trace").c_str(),    b.trace.data(),    (p + "Trace" + n + "[" + std::to_string(MAX_TRACE_LEN) + "]/I").c_str());
      }
      if( mode_ == kFit ){
        tree->Branch((p + "TraceE").c_str(),    b.fitE.data(),    (p + "TraceE" + n + "/F").c_str());
        tree->Branch((p + "TraceT").c_str(),    b.fitT.data(),    (p + "TraceT" + n + "/F").c_str());
        tree->Branch((p + "TraceRise").c_str(), b.fitRise.data(), (p + "TraceRise" + n + "/F").c_str());
        tree->Branch((p + "TraceChi2").c_str(), b.fitChi2.data(), (p + "TraceChi2" + n + "/F").c_str());
      }
    }
  }

  /// Sorts each group's hits (ID, then T) and fills one tree entry.
  void Fill(Event & ev){
    evID_ = ev.evID;
    for( size_t g = 0; g < buf_.size(); g++ ){
      Buffers & b = buf_[g];
      if( !b.active ) continue;
      std::vector<GroupHit> & hits = ev.group[g];
      std::stable_sort(hits.begin(), hits.end(), [](const GroupHit & x, const GroupHit & y){
        return x.id != y.id ? x.id < y.id : x.t < y.t; });
      b.n = (Int_t) hits.size();
      if( hits.size() > b.cap ){
        b.Grow(std::max(hits.size(), 2 * b.cap), mode_);
        b.Rebind(tree_, mode_);
      }
      for( size_t i = 0; i < hits.size(); i++ ){
        const GroupHit & h = hits[i];
        b.id[i] = h.id;
        b.kd[i] = h.kd;
        b.e[i] = h.e;
        b.t[i] = h.t;
        b.fineT[i] = h.fineT;
        b.flag[i] = h.flag;
        if( mode_ >= kSave ){
          const int len = (int) std::min<size_t>(h.trace.size(), MAX_TRACE_LEN);
          b.traceLen[i] = (UShort_t) len;
          Int_t * row = b.trace.data() + i * MAX_TRACE_LEN;
          if( len > 0 ) std::memcpy(row, h.trace.data(), len * sizeof(Int_t));
          std::memset(row + len, 0, (MAX_TRACE_LEN - len) * sizeof(Int_t));
        }
        if( mode_ == kFit ){
          b.fitE[i] = h.fitE;
          b.fitT[i] = h.fitT;
          b.fitRise[i] = h.fitRise;
          b.fitChi2[i] = h.fitChi2;
        }
      }
    }
    tree_->Fill();
  }

private:
  struct Buffers {
    bool active = false;
    std::string p;
    size_t cap = 0;
    Int_t n = 0;
    std::vector<Short_t> id;
    std::vector<UChar_t> kd;
    std::vector<Float_t> e;
    std::vector<ULong64_t> t;
    std::vector<UShort_t> fineT;
    std::vector<UInt_t> flag;
    std::vector<UShort_t> traceLen;
    std::vector<Int_t> trace;
    std::vector<Float_t> fitE, fitT, fitRise, fitChi2;

    void Grow(size_t c, int mode){
      cap = c;
      id.resize(c); kd.resize(c); e.resize(c); t.resize(c); fineT.resize(c); flag.resize(c);
      if( mode >= kSave ){ traceLen.resize(c); trace.assign(c * MAX_TRACE_LEN, 0); }
      if( mode == kFit ){ fitE.resize(c); fitT.resize(c); fitRise.resize(c); fitChi2.resize(c); }
    }
    void Rebind(TTree * tree, int mode){
      tree->SetBranchAddress((p + "ID").c_str(), id.data());
      tree->SetBranchAddress((p + "Kd").c_str(), kd.data());
      tree->SetBranchAddress((p + "E").c_str(), e.data());
      tree->SetBranchAddress((p + "T").c_str(), t.data());
      tree->SetBranchAddress((p + "FineT").c_str(), fineT.data());
      tree->SetBranchAddress((p + "Flag").c_str(), flag.data());
      if( mode >= kSave ){
        tree->SetBranchAddress((p + "TraceLen").c_str(), traceLen.data());
        tree->SetBranchAddress((p + "Trace").c_str(), trace.data());
      }
      if( mode == kFit ){
        tree->SetBranchAddress((p + "TraceE").c_str(), fitE.data());
        tree->SetBranchAddress((p + "TraceT").c_str(), fitT.data());
        tree->SetBranchAddress((p + "TraceRise").c_str(), fitRise.data());
        tree->SetBranchAddress((p + "TraceChi2").c_str(), fitChi2.data());
      }
    }
  };

  TTree * tree_ = nullptr;
  int mode_ = kNoTrace;
  ULong64_t evID_ = 0;
  std::vector<Buffers> buf_;   /// per group; `n` is bound by address, so buf_ is never resized after Book
};

#endif
