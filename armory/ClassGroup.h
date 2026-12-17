#ifndef ClassGroup_H
#define ClassGroup_H

/// Reader for one Mapping.h group of a SolBuilder gen_tree (greatPlan Phase 3.6, step 3).
///
/// The tree stores raw, lossless hit lists per group (<g>N, <g>ID[<g>N], <g>Kd, <g>E, <g>T, <g>FineT,
/// <g>Flag, and with --trace save|fit <g>TraceLen / <g>Trace, with --trace fit <g>TraceE/T/Rise/Chi2).
/// ClassGroup binds them through a TTreeReader (works on a TChain; a branch is read only when used, so
/// the traces cost nothing unless asked for) and groups the hits of the current entry per detector.
/// ClassArray, ClassRecoil and ClassElum build on it.
///
/// Everything about the layout comes from the files themselves, not from the compiled-in Mapping.h:
/// the TMacro "info" of each file gives the group's kinds (arrayKinds = e xf xn) and NDet (largest ID + 1).
///
///   TChain chain("gen_tree"); chain.Add("root_data/gen_run042.root");
///   TTreeReader reader(&chain);
///   ClassGroup elum(reader, "elum");
///   while( reader.Next() ){
///     for( int i = 0; i < elum.N(); i++ ) printf("%d %f\n", elum.ID(i), elum.E(i));
///     for( auto & d : elum.Detectors() ) ... d.id, d.Hits(kind)
///   }
///
/// A group with no branches in the file (no mapped channels) is not an error: Present() is false and
/// every event has N() == 0.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "TChain.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TLeaf.h"
#include "TList.h"
#include "TMacro.h"
#include "TObjString.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"

//^============================================================================ the info TMacro
/// The "key = value" lines of one file's TMacro "info". Keys may repeat (group, input, unmapped).
struct GenInfo {
  std::string file;
  std::vector<std::pair<std::string, std::string>> lines;

  /// first value of key, or def
  std::string Get(const std::string & key, const std::string & def = "") const {
    for( auto & kv : lines ) if( kv.first == key ) return kv.second;
    return def;
  }
  std::vector<std::string> GetAll(const std::string & key) const {
    std::vector<std::string> v;
    for( auto & kv : lines ) if( kv.first == key ) v.push_back(kv.second);
    return v;
  }
  bool Has(const std::string & key) const {
    for( auto & kv : lines ) if( kv.first == key ) return true;
    return false;
  }
  /// --trace of the build: 0 none, 1 save, 2 fit
  int TraceMode() const {
    const std::string t = Get("trace", "none");
    return t == "fit" ? 2 : t == "save" ? 1 : 0;
  }

  static GenInfo FromMacro(TMacro * m, const std::string & file){
    GenInfo g;
    g.file = file;
    TIter next(m->GetListOfLines());
    while( TObject * o = next() ){
      std::string s = static_cast<TObjString *>(o)->GetString().Data();
      size_t eq = s.find(" = ");
      if( eq == std::string::npos ) continue;
      g.lines.emplace_back(s.substr(0, eq), s.substr(eq + 3));
    }
    return g;
  }

  /// One GenInfo per file of the tree (every file of a TChain). Throws when a file has no "info"
  /// (not a SolBuilder file).
  static std::vector<GenInfo> Load(TTree * tree){
    std::vector<GenInfo> out;
    if( tree == nullptr ) throw std::runtime_error("ClassGroup: no tree");
    if( TChain * ch = dynamic_cast<TChain *>(tree) ){
      TIter next(ch->GetListOfFiles());
      while( TObject * el = next() ){
        const char * path = el->GetTitle();
        std::unique_ptr<TFile> f(TFile::Open(path, "READ"));
        if( !f || f->IsZombie() ) throw std::runtime_error(std::string("ClassGroup: cannot open ") + path);
        TMacro * m = f->Get<TMacro>("info");
        if( m == nullptr ) throw std::runtime_error(std::string("ClassGroup: ") + path + " has no TMacro \"info\" (not a SolBuilder gen_tree)");
        out.push_back(FromMacro(m, path));
        delete m;
      }
    }else{
      TDirectory * d = tree->GetDirectory();
      TMacro * m = d ? d->Get<TMacro>("info") : nullptr;
      const std::string path = d && d->GetFile() ? d->GetFile()->GetName() : "(memory)";
      if( m == nullptr ) throw std::runtime_error("ClassGroup: " + path + " has no TMacro \"info\" (not a SolBuilder gen_tree)");
      out.push_back(FromMacro(m, path));
      delete m;
    }
    if( out.empty() ) throw std::runtime_error("ClassGroup: the chain has no files");
    return out;
  }
};

//^============================================================================ correction files
/// Gain-match files (ClassCali::Save): correction_<stem>_<tag>.dat, one line per channel "1/a1  a0", so
/// that cal = raw / c0 + c1 = a1 raw + a0. 1/a1 is stored because a1 is usually < 0.01: the inverse keeps
/// more significant figures for the same number of digits.
namespace corrFile {

  /// dir + "/" + name ("" = the current directory)
  inline std::string Path(const std::string & dir, const std::string & name){
    return dir.empty() ? name : (dir.back() == '/' ? dir + name : dir + "/" + name);
  }

  /// the tags of every correction_<stem>_<tag>.dat in dir, sorted
  inline std::vector<std::string> Tags(const std::string & dir, const std::string & stem){
    std::vector<std::string> tags;
    const std::string pre = "correction_" + stem + "_", post = ".dat";
    void * d = gSystem->OpenDirectory(dir.empty() ? "." : dir.c_str());
    if( d == nullptr ) return tags;
    while( const char * e = gSystem->GetDirEntry(d) ){
      std::string n = e;
      if( n.size() > pre.size() + post.size() && n.compare(0, pre.size(), pre) == 0 && n.compare(n.size() - post.size(), post.size(), post) == 0 )
        tags.push_back(n.substr(pre.size(), n.size() - pre.size() - post.size()));
    }
    gSystem->FreeDirectory(d);
    std::sort(tags.begin(), tags.end());
    return tags;
  }

  /// Picks correction_<stem>_<tag>.dat. tag "none": no file (why = "none"). tag given: that file ("" when
  /// missing). No tag: <prefer> when present ("kinematic" for e), else the only file of the stem; several =
  /// "" and why says which.
  inline std::string Find(const std::string & dir, const std::string & stem, const std::string & tag,
                          const std::string & prefer, std::string & why){
    why.clear();
    if( tag == "none" ){ why = "none"; return ""; }
    const std::vector<std::string> tags = Tags(dir, stem);
    auto has = [&](const std::string & t){ return std::find(tags.begin(), tags.end(), t) != tags.end(); };
    auto name = [&](const std::string & t){ return Path(dir, "correction_" + stem + "_" + t + ".dat"); };
    if( !tag.empty() ){
      if( has(tag) ) return name(tag);
      why = name(tag) + " not found";
      return "";
    }
    if( !prefer.empty() && has(prefer) ) return name(prefer);
    if( tags.size() == 1 ) return name(tags[0]);
    if( tags.empty() ){ why = "no correction_" + stem + "_*.dat in " + (dir.empty() ? "./" : dir); return ""; }
    why = "several correction_" + stem + "_*.dat, give the tag:";
    for( auto & t : tags ) why += " " + t;
    return "";
  }

  /// Reads "1/a1  a0" lines -> (a0, a1) per channel. Empty when the file cannot be read.
  inline std::vector<std::pair<double, double>> ReadGain(const std::string & path){
    std::vector<std::pair<double, double>> g;
    FILE * f = fopen(path.c_str(), "r");
    if( f == nullptr ) return g;
    double inv, a0;
    while( fscanf(f, "%lf %lf", &inv, &a0) == 2 ) g.emplace_back(a0, inv != 0 ? 1.0 / inv : 1.0);
    fclose(f);
    return g;
  }
}

//^============================================================================ ClassGroup
class ClassGroup {
public:
  static const int kMaxKind = 8;

  /// The hits of one detector (one ID) in the current entry. hit[k] = indices into the group's hit
  /// list of kind k, in time order.
  struct Detector {
    short id = -1;
    int first = 0, last = 0;               /// hit indices [first, last): all of this detector's hits
    std::vector<int> hit[kMaxKind];
    int N(int kind) const { return (kind < 0 || kind >= kMaxKind) ? 0 : (int) hit[kind].size(); }
    const std::vector<int> & Hits(int kind) const { return hit[kind]; }
    int NHit() const { return last - first; }
  };

  /// begin/end over the detectors of the current entry (storage is reused from entry to entry)
  template <class T>
  struct Range {
    T * b = nullptr; T * e = nullptr;
    T * begin() const { return b; }
    T * end() const { return e; }
    size_t size() const { return e - b; }
    bool empty() const { return b == e; }
    T & operator[](size_t i) const { return b[i]; }
  };

  ClassGroup(TTreeReader & reader, const std::string & prefix) : reader_(reader), p_(prefix) {
    TTree * tree = reader.GetTree();
    info_ = GenInfo::Load(tree);

    //--- kinds and NDet, the same group in every file
    int nPresent = 0;
    traceMode_ = 2;
    for( auto & gi : info_ ){
      bool has = false;
      for( auto & g : gi.GetAll("group") ) if( g == p_ ) has = true;
      if( !has ){ traceMode_ = 0; continue; }
      nPresent++;
      std::vector<std::string> k = Split(gi.Get(p_ + "Kinds"));
      if( nPresent == 1 ) kinds_ = k;
      else if( k != kinds_ ) throw std::runtime_error("ClassGroup: " + p_ + "Kinds is \"" + Join(kinds_) + "\" in " + info_[0].file + " but \"" + Join(k) + "\" in " + gi.file);
      nDet_ = std::max(nDet_, atoi(gi.Get(p_ + "NDet", "0").c_str()));
      traceMode_ = std::min(traceMode_, gi.TraceMode());
    }
    if( nPresent == 0 ){ traceMode_ = 0; return; }
    if( nPresent != (int) info_.size() )
      throw std::runtime_error("ClassGroup: group \"" + p_ + "\" is in some files of the chain but not all (different Mapping.h?)");
    if( (int) kinds_.size() > kMaxKind ) throw std::runtime_error("ClassGroup: " + p_ + " has more than 8 kinds");
    if( tree->GetBranch((p_ + "N").c_str()) == nullptr )
      throw std::runtime_error("ClassGroup: info lists group \"" + p_ + "\" but the tree has no " + p_ + "N branch");
    present_ = true;

    n_     .reset(new TTreeReaderValue<Int_t>     (reader, (p_ + "N").c_str()));
    id_    .reset(new TTreeReaderArray<Short_t>   (reader, (p_ + "ID").c_str()));
    kd_    .reset(new TTreeReaderArray<UChar_t>   (reader, (p_ + "Kd").c_str()));
    e_     .reset(new TTreeReaderArray<Float_t>   (reader, (p_ + "E").c_str()));
    t_     .reset(new TTreeReaderArray<ULong64_t> (reader, (p_ + "T").c_str()));
    fineT_ .reset(new TTreeReaderArray<UShort_t>  (reader, (p_ + "FineT").c_str()));
    flag_  .reset(new TTreeReaderArray<UInt_t>    (reader, (p_ + "Flag").c_str()));
    if( traceMode_ >= 1 ){
      traceLen_.reset(new TTreeReaderArray<UShort_t>(reader, (p_ + "TraceLen").c_str()));
      trace_   .reset(new TTreeReaderArray<Int_t>   (reader, (p_ + "Trace").c_str()));
      TBranch * b = tree->GetBranch((p_ + "Trace").c_str());
      TLeaf * leaf = b ? (TLeaf *) b->GetListOfLeaves()->At(0) : nullptr;
      traceRow_ = leaf ? leaf->GetLenStatic() : 0;
      if( traceRow_ <= 0 ) throw std::runtime_error("ClassGroup: cannot read the row length of " + p_ + "Trace");
    }
    if( traceMode_ == 2 ){
      fitE_   .reset(new TTreeReaderArray<Float_t>(reader, (p_ + "TraceE").c_str()));
      fitT_   .reset(new TTreeReaderArray<Float_t>(reader, (p_ + "TraceT").c_str()));
      fitRise_.reset(new TTreeReaderArray<Float_t>(reader, (p_ + "TraceRise").c_str()));
      fitChi2_.reset(new TTreeReaderArray<Float_t>(reader, (p_ + "TraceChi2").c_str()));
    }
  }
  virtual ~ClassGroup(){}

  //--- layout
  bool Present() const { return present_; }
  const std::string & Prefix() const { return p_; }
  int NKind() const { return (int) kinds_.size(); }
  const std::string & KindName(int k) const { return kinds_.at(k); }
  /// kind index of a type name ("xf" -> 1), or -1
  int KindOf(const std::string & name) const {
    for( size_t k = 0; k < kinds_.size(); k++ ) if( kinds_[k] == name ) return (int) k;
    return -1;
  }
  int NDet() const { return nDet_; }                  /// largest ID + 1 over the chain: size per-detector arrays with it
  bool HasTrace() const { return traceMode_ >= 1; }   /// every file built with --trace save|fit
  bool HasFit() const { return traceMode_ == 2; }     /// every file built with --trace fit
  int TraceRowLength() const { return traceRow_; }
  const std::vector<GenInfo> & Info() const { return info_; }

  //--- the hits of the current entry, sorted by ID, then T
  int N(){ Update(); return (int) id.size(); }
  short     ID(int i)  { Update(); return id[i]; }
  int       Kd(int i)  { Update(); return kd[i]; }
  float     E(int i)   { Update(); return e[i]; }
  ULong64_t T(int i)   { Update(); return t[i]; }
  UShort_t  FineT(int i){ return present_ ? (*fineT_)[i] : 0; }
  UInt_t    Flag(int i) { return present_ ? (*flag_)[i] : 0; }

  /// samples of hit i's trace (0 = none, or the file has no traces)
  int TraceLen(int i){ return traceLen_ ? (*traceLen_)[i] : 0; }
  /// sample s of hit i's trace, s < TraceLen(i)
  int Trace(int i, int s){ return (*trace_)[(size_t) i * traceRow_ + s]; }
  /// --trace fit results of hit i; NaN when not fitted or the file has no fits
  float TraceE(int i)   { return fitE_    ? (*fitE_)[i]    : NAN; }
  float TraceT(int i)   { return fitT_    ? (*fitT_)[i]    : NAN; }
  float TraceRise(int i){ return fitRise_ ? (*fitRise_)[i] : NAN; }
  float TraceChi2(int i){ return fitChi2_ ? (*fitChi2_)[i] : NAN; }

  /// the detectors with at least one hit in the current entry, in ID order
  Range<const Detector> Detectors(){
    Update();
    return Range<const Detector>{ pool_.data(), pool_.data() + nUsed_ };
  }

protected:
  /// called once per entry, before anything reads the hit lists; derived classes extend it
  virtual void OnNewEntry(){}

  /// Copies ID / Kd / E / T of the current entry and groups the hits per detector, once per entry.
  void Update(){
    const Long64_t entry = reader_.GetCurrentEntry();
    if( entry == entry_ && reader_.GetTree() == tree_ ) return;
    entry_ = entry;
    tree_ = reader_.GetTree();
    nUsed_ = 0;
    const int n = present_ ? **n_ : 0;
    id.resize(n); kd.resize(n); e.resize(n); t.resize(n);
    for( int i = 0; i < n; i++ ){
      id[i] = (*id_)[i];
      kd[i] = (*kd_)[i];
      e[i]  = (*e_)[i];
      t[i]  = (*t_)[i];
    }
    for( int i = 0; i < n; ){
      int j = i;
      while( j < n && id[j] == id[i] ) j++;
      if( nUsed_ == pool_.size() ) pool_.emplace_back();
      Detector & d = pool_[nUsed_++];
      d.id = id[i];
      d.first = i;
      d.last = j;
      for( auto & h : d.hit ) h.clear();
      for( int h = i; h < j; h++ ) if( kd[h] < kMaxKind ) d.hit[kd[h]].push_back(h);
      i = j;
    }
    OnNewEntry();
  }

  /// the current entry's hits, copied (valid after Update())
  std::vector<short> id;
  std::vector<int> kd;
  std::vector<float> e;
  std::vector<ULong64_t> t;

private:
  static std::vector<std::string> Split(const std::string & s){
    std::vector<std::string> v;
    size_t a = 0;
    while( a < s.size() ){
      while( a < s.size() && s[a] == ' ' ) a++;
      size_t b = a;
      while( b < s.size() && s[b] != ' ' ) b++;
      if( b > a ) v.push_back(s.substr(a, b - a));
      a = b;
    }
    return v;
  }
  static std::string Join(const std::vector<std::string> & v){
    std::string s;
    for( auto & x : v ) s += (s.empty() ? "" : " ") + x;
    return s;
  }

  TTreeReader & reader_;
  std::string p_;
  std::vector<GenInfo> info_;
  std::vector<std::string> kinds_;
  int nDet_ = 0;
  int traceMode_ = 0;
  int traceRow_ = 0;
  bool present_ = false;

  std::unique_ptr<TTreeReaderValue<Int_t>> n_;
  std::unique_ptr<TTreeReaderArray<Short_t>> id_;
  std::unique_ptr<TTreeReaderArray<UChar_t>> kd_;
  std::unique_ptr<TTreeReaderArray<Float_t>> e_;
  std::unique_ptr<TTreeReaderArray<ULong64_t>> t_;
  std::unique_ptr<TTreeReaderArray<UShort_t>> fineT_;
  std::unique_ptr<TTreeReaderArray<UInt_t>> flag_;
  std::unique_ptr<TTreeReaderArray<UShort_t>> traceLen_;
  std::unique_ptr<TTreeReaderArray<Int_t>> trace_;
  std::unique_ptr<TTreeReaderArray<Float_t>> fitE_, fitT_, fitRise_, fitChi2_;

  Long64_t entry_ = -1;
  TTree * tree_ = nullptr;
  std::vector<Detector> pool_;
  size_t nUsed_ = 0;
};

#endif
