#ifndef ClassConfig_H
#define ClassConfig_H

/// working/config.jsonc: one experiment = magnet, beam, target, the fixed detector setup, and the
/// reactions measured with it (greatPlan.md §1.3). working/config.jsonc has every key explained.
///
///   Config cfg = Config::LoadFile("config.jsonc");   // throws jsonc::Error with file and key path
///   cfg.detGeo    -> DetGeo         (field, detectors)
///   cfg.reaction  -> ReactionConfig (beams, target, simulation; recoil[] = the channels, one per
///                    reaction x beam, each with its config reaction index and beam index)
///   cfg.text      -> the file as written, to store in output files
///
/// Validation is strict, because the file is edited by hand: an unknown key is an error (with a
/// "did you mean" for typos), every value is type-checked, isotopes must exist in the mass table,
/// and the cross-checks of §1.3 (unique names, detector-ID ranges, side, weight) are enforced.

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>

#include "Jsonc.h"
#include "ClassDetGeo.h"
#include "ClassReactionConfig.h"

namespace configcheck {

using jsonc::json;

/// edit distance, for "did you mean" on unknown keys
inline size_t EditDistance(const std::string & a, const std::string & b){
  std::vector<size_t> prev(b.size() + 1), cur(b.size() + 1);
  for( size_t j = 0; j <= b.size(); j++ ) prev[j] = j;
  for( size_t i = 1; i <= a.size(); i++ ){
    cur[0] = i;
    for( size_t j = 1; j <= b.size(); j++ ){
      size_t sub = prev[j-1] + (tolower(a[i-1]) == tolower(b[j-1]) ? 0 : 1);
      cur[j] = std::min({ prev[j] + 1, cur[j-1] + 1, sub });
    }
    std::swap(prev, cur);
  }
  return prev[b.size()];
}

/// One JSON object being read: typed getters record which keys were used, Done() rejects the rest.
/// Every error names the source file and the key path, e.g. "detectors.arrays[1] (downstream).rowDet".
class Obj {
public:
  Obj(const json & j, const std::string & path, const std::string & source) : j_(j), path_(path), src_(source) {
    if( !j_.is_object() ) Fail(path_.empty() ? "the file must contain one { } object" : "must be an object { }");
  }

  [[noreturn]] void Fail(const std::string & msg) const { throw jsonc::Error(src_, 0, 0, (path_.empty() ? "" : path_ + ": ") + msg); }
  [[noreturn]] void FailKey(const std::string & key, const std::string & msg) const {
    throw jsonc::Error(src_, 0, 0, Key(key) + ": " + msg);
  }
  std::string Key(const std::string & key) const { return path_.empty() ? key : path_ + "." + key; }

  bool Has(const std::string & key) const { return j_.contains(key); }
  void Known(const std::string & key){ used_.insert(key); }   /// an optional key that is absent is fine

  const json & Raw(const std::string & key){
    used_.insert(key);
    if( !j_.contains(key) ) FailKey(key, "missing (required)");
    return j_.at(key);
  }

  double Num(const std::string & key){
    const json & v = Raw(key);
    if( !v.is_number() ) FailKey(key, "must be a number");
    return v.get<double>();
  }
  double Num(const std::string & key, double def){ return Has(key) ? Num(key) : (used_.insert(key), def); }

  long long Int(const std::string & key){
    const json & v = Raw(key);
    if( !v.is_number_integer() ) FailKey(key, "must be a whole number");
    return v.get<long long>();
  }
  long long Int(const std::string & key, long long def){ return Has(key) ? Int(key) : (used_.insert(key), def); }

  bool Bool(const std::string & key){
    const json & v = Raw(key);
    if( !v.is_boolean() ) FailKey(key, "must be true or false");
    return v.get<bool>();
  }
  bool Bool(const std::string & key, bool def){ return Has(key) ? Bool(key) : (used_.insert(key), def); }

  std::string Str(const std::string & key){
    const json & v = Raw(key);
    if( !v.is_string() ) FailKey(key, "must be a string \"...\"");
    return v.get<std::string>();
  }
  std::string Str(const std::string & key, const std::string & def){ return Has(key) ? Str(key) : (used_.insert(key), def); }

  std::string OneOf(const std::string & key, const std::vector<std::string> & allowed, const std::string & def = ""){
    std::string v = def.empty() ? Str(key) : Str(key, def);
    for( const auto & a : allowed ) if( v == a ) return v;
    std::string list; for( const auto & a : allowed ) list += (list.empty() ? "\"" : ", \"") + a + "\"";
    FailKey(key, "is \"" + v + "\", must be one of " + list);
  }

  Obj Sub(const std::string & key){ return Obj(Raw(key), Key(key), src_); }

  const json & Array(const std::string & key){
    const json & v = Raw(key);
    if( !v.is_array() ) FailKey(key, "must be a list [ ]");
    return v;
  }

  std::vector<double> NumList(const std::string & key){
    const json & v = Array(key);
    std::vector<double> out;
    for( size_t i = 0; i < v.size(); i++ ){
      if( !v[i].is_number() ) FailKey(key, "entry " + std::to_string(i) + " must be a number");
      out.push_back(v[i].get<double>());
    }
    return out;
  }

  /// every key present must have been read; otherwise it is a typo or a key that does not exist
  void Done() const {
    for( auto it = j_.begin(); it != j_.end(); ++it ){
      if( used_.count(it.key()) ) continue;
      std::string best; size_t bestD = 1000;
      for( const auto & u : used_ ){ size_t d = EditDistance(it.key(), u); if( d < bestD ){ bestD = d; best = u; } }
      std::string hint = (bestD <= 3 && !best.empty()) ? " (did you mean \"" + best + "\"?)" : "";
      FailKey(it.key(), "unknown key" + hint);
    }
  }

  const std::string & Path() const { return path_; }
  const std::string & Source() const { return src_; }

private:
  const json & j_;
  std::string path_, src_;
  std::set<std::string> used_;
};

/// The mass table that Isotope reads. Isotope's default is "../cleopatra/mass20.txt" relative to the
/// CURRENT folder, and a failed open is only printed, after which the lookup returns garbage. So find
/// it explicitly ($SOLARISANADIR first) and point Isotope at it, or stop.
inline std::string FindMassTable(const std::string & source){
  std::vector<std::string> candidates;
  const char * ana = getenv("SOLARISANADIR");
  if( ana && *ana ) candidates.push_back(std::string(ana) + "/cleopatra/mass20.txt");
  candidates.push_back("../cleopatra/mass20.txt");
  for( const auto & c : candidates ){
    std::ifstream f(c);
    if( f.good() ) return c;
  }
  std::string tried; for( const auto & c : candidates ) tried += "\n    " + c;
  throw jsonc::Error(source, 0, 0, "cannot find the mass table mass20.txt; tried:" + tried + "\n  (source SOLARIS.sh to set SOLARISANADIR)");
}

/// look an isotope up; a name the mass table does not know is an error, not garbage
inline Isotope LookUp(const std::string & name, Obj & where, const std::string & key){
  Isotope iso;
  iso.A = 0; iso.Z = -1; iso.Mass = -404; iso.BEA = -404; iso.Name = "";
  iso.SetIsoByName(name);
  if( !(iso.Mass > 0) || iso.A <= 0 || iso.Z < 0 || iso.Z > iso.A ) where.FailKey(key, "\"" + name + "\" is not in the mass table");
  /// re-resolve by (A, Z): that path gives the canonical name ("d", not "2H"), the same one
  /// TransferReaction uses, so reaction names match e.g. the DWBA file's "32Si(d,p)33Si"
  Isotope canon;
  canon.Mass = -404; canon.Name = "";
  canon.SetIso(iso.A, iso.Z);
  if( !(canon.Mass > 0) ) where.FailKey(key, "\"" + name + "\" is not in the mass table");
  return canon;
}

inline Isotope LookUpAZ(int A, int Z, Obj & where, const std::string & what){
  Isotope iso;
  iso.Mass = -404; iso.BEA = -404; iso.Name = "";
  if( A > 0 && Z >= 0 && Z <= A ) iso.SetIso(A, Z);
  if( !(iso.Mass > 0) ) where.Fail(what + " (A = " + std::to_string(A) + ", Z = " + std::to_string(Z) + ") is not in the mass table");
  return iso;
}

inline void Require(bool ok, Obj & o, const std::string & key, const std::string & msg){ if( !ok ) o.FailKey(key, msg); }

/// "%g", as Python's f"{x:g}" (used in file names both languages must agree on)
inline std::string Fmt_g(double x){ char b[64]; snprintf(b, sizeof(b), "%g", x); return b; }

} // namespace configcheck


class Config {
public:
  std::string source;      /// file name (or a label), used in messages
  std::string text;        /// the file as written
  DetGeo detGeo;
  ReactionConfig reaction;

  static Config LoadFile(const std::string & path){
    std::ifstream in(path, std::ios::binary);
    if( !in ) throw jsonc::Error(path, 0, 0, "cannot open file");
    std::stringstream buffer; buffer << in.rdbuf();
    return LoadText(buffer.str(), path);
  }

  static Config LoadText(const std::string & text, const std::string & source){
    Config c;
    c.source = source;
    c.text = text;
    c.Fill(jsonc::Parse(text, source));
    return c;
  }

  /// from the "config" TMacro that SimTransfer stores in transfer.root
  static Config LoadMacro(TMacro * macro, const std::string & source){
    if( macro == nullptr ) throw jsonc::Error(source, 0, 0, "no \"config\" object (file made by an old SimTransfer?)");
    std::string text;
    TList * lines = macro->GetListOfLines();
    for( int i = 0; i < lines->GetSize(); i++ ){ text += lines->At(i)->GetName(); text += "\n"; }
    return LoadText(text, source);
  }

  /// the target material from "target.compound" (default: the pure target isotope)
  struct Component { std::string name; int A, Z; double count; };
  std::vector<Component> material;
  std::string materialName;     /// e.g. "12C_d2", part of the stopping-table file names
  std::string stoppingSource;   /// "pycatima" (derived names) or "tables" (explicit paths in the config)

  /// stopping table of an ion in the target material, relative to the config's folder
  /// (written by `Solaris stopping`): "stopping/<ion>_in_<material>.txt"
  std::string StoppingTable(const std::string & ion) const { return "stopping/" + ion + "_in_" + materialName + ".txt"; }

  /// the channels' names, e.g. "32Si(d,p)33Si", indexed like reaction.recoil (one per reaction x beam)
  std::vector<std::string> ReactionNames() const {
    std::vector<std::string> n; for( const auto & r : reaction.recoil ) n.push_back(r.name); return n;
  }

  void Print() const;

private:
  void Fill(const jsonc::json & root);
};

inline void Config::Fill(const jsonc::json & root){
  using namespace configcheck;
  massData = FindMassTable(source);     /// Isotope's global default path

  Obj top(root, "", source);
  if( top.Str("type") != "config" ) top.FailKey("type", "is \"" + top.Str("type") + "\", this program needs a \"config\" file");

  //================================================ field
  {
    Obj f = top.Sub("field");
    detGeo.Bfield = f.Num("B_T");
    Require(detGeo.Bfield != 0, f, "B_T", "must not be 0");
    detGeo.BfieldSign = detGeo.Bfield > 0 ? 1 : -1;
    detGeo.bore = f.Num("bore_mm");
    Require(detGeo.bore > 0, f, "bore_mm", "must be > 0");
    f.Done();
  }

  //================================================ beam
  /// "isotopes" (a list), with "Ex_MeV" and "fractions" lists of the same length; the rest is shared
  ReactionConfig & R = reaction;
  {
    Obj b = top.Sub("beam");
    const jsonc::json & isos = b.Array("isotopes");
    if( isos.empty() ) b.FailKey("isotopes", "needs at least one isotope");
    const size_t nb = isos.size();
    std::vector<double> exs(nb, 0), fracs(nb, 1);
    if( b.Has("Ex_MeV") ){
      exs = b.NumList("Ex_MeV");
      Require(exs.size() == nb, b, "Ex_MeV", "needs one value per isotope (" + std::to_string(nb) + ")");
    }else{
      b.Known("Ex_MeV");
    }
    if( b.Has("fractions") ){
      fracs = b.NumList("fractions");
      Require(fracs.size() == nb, b, "fractions", "needs one value per isotope (" + std::to_string(nb) + ")");
    }else{
      b.Known("fractions");
    }
    R.beams.clear();
    for( size_t i = 0; i < nb; i++ ){
      const std::string where = "isotopes[" + std::to_string(i) + "]";
      if( !isos[i].is_string() ) b.FailKey(where, "must be a string \"...\"");
      BeamSpec bs;
      bs.iso = LookUp(isos[i].get<std::string>(), b, where);
      bs.A = bs.iso.A; bs.Z = bs.iso.Z;
      bs.Ex = exs[i];
      bs.fraction = fracs[i];
      Require(bs.Ex >= 0, b, "Ex_MeV", "entry " + std::to_string(i) + " must be >= 0");
      Require(bs.fraction > 0, b, "fractions", "entry " + std::to_string(i) + " must be > 0");
      for( const auto & o : R.beams ){
        if( o.A == bs.A && o.Z == bs.Z && o.Ex == bs.Ex ) b.FailKey(where, "\"" + bs.iso.Name + "\" with Ex_MeV " + Fmt_g(bs.Ex) + " is listed twice");
      }
      R.beams.push_back(bs);
    }
    /// a repeated isotope (an isomeric beam) carries its Ex in the channel names: "26Al[0.228](d,p)27Al"
    for( auto & bs : R.beams ){
      int n = 0;
      for( const auto & o : R.beams ) n += (o.A == bs.A && o.Z == bs.Z);
      bs.label = bs.iso.Name + (n > 1 && bs.Ex > 0 ? "[" + Fmt_g(bs.Ex) + "]" : "");
    }
    R.beamEnergy      = b.Num("E_MeVu");
    R.beamEnergySigma = b.Num("E_sigma_MeVu", 0);
    R.beamTheta       = b.Num("theta_mrad", 0);
    R.beamThetaSigma  = b.Num("theta_sigma_mrad", 0);
    R.beamPhi         = b.Num("phi_mrad", 0);
    R.beamX           = b.Num("x_mm", 0);
    R.beamXSigma      = b.Num("x_sigma_mm", 0);
    R.beamY           = b.Num("y_mm", 0);
    R.beamYSigma      = b.Num("y_sigma_mm", 0);
    Require(R.beamEnergy > 0, b, "E_MeVu", "must be > 0");
    for( const char * k : {"E_sigma_MeVu", "theta_sigma_mrad", "x_sigma_mm", "y_sigma_mm"} ){
      Require(b.Num(k, 0) >= 0, b, k, "must be >= 0");
    }
    b.Done();
  }

  //================================================ target
  {
    Obj t = top.Sub("target");
    R.target = LookUp(t.Str("isotope"), t, "isotope");
    R.targetA = R.target.A; R.targetZ = R.target.Z;
    R.targetDensity      = t.Num("density_gcm3");
    R.targetThickness    = t.Num("thickness_cm");
    R.isTargetScattering = t.Bool("scattering", false);
    Require(R.targetDensity > 0, t, "density_gcm3", "must be > 0");
    Require(R.targetThickness >= 0, t, "thickness_cm", "must be >= 0");

    /// the target material: [[name, count], ...] with mass-table names (so D and H are distinct),
    /// e.g. CD2 = [["12C", 1], ["d", 2]]. Default: the pure target isotope. It names the stopping tables.
    material.clear();
    if( t.Has("compound") ){
      const jsonc::json & cj = t.Array("compound");
      if( cj.empty() ) t.FailKey("compound", "needs at least one [name, count]");
      bool hasTarget = false;
      for( size_t i = 0; i < cj.size(); i++ ){
        const std::string where = "compound[" + std::to_string(i) + "]";
        if( !cj[i].is_array() || cj[i].size() != 2 || !cj[i][0].is_string() || !cj[i][1].is_number() )
          t.FailKey(where, "must be [\"name\", count], e.g. [\"d\", 2]");
        Isotope iso = LookUp(cj[i][0].get<std::string>(), t, where);
        double n = cj[i][1].get<double>();
        Require(n > 0, t, where, "count must be > 0");
        if( iso.A == R.targetA && iso.Z == R.targetZ ) hasTarget = true;
        material.push_back({iso.Name, iso.A, iso.Z, n});
      }
      Require(hasTarget, t, "compound", "does not contain the target isotope \"" + R.target.Name + "\"");
    }else{
      t.Known("compound");
      material.push_back({R.target.Name, R.targetA, R.targetZ, 1.0});
    }
    materialName = "";
    for( const auto & m : material ) materialName += (materialName.empty() ? "" : "_") + m.name + (m.count == 1 ? "" : Fmt_g(m.count));

    /// where the stopping tables come from: "pycatima" (default; `Solaris stopping` writes them under
    /// derived names) or "tables" (your own files, SRIM output or the solaris format, by explicit path)
    stoppingSource = t.OneOf("stopping", {"pycatima", "tables"}, "pycatima");
    if( stoppingSource == "tables" ){
      /// one table per beam isotope: {"32Si": "path", ...}
      Obj bt = t.Sub("beamTables");
      for( auto & bs : R.beams ){
        bs.stoppingPowerFile = bt.Str(bs.iso.Name);
        Require(!bs.stoppingPowerFile.empty(), bt, bs.iso.Name, "must not be empty");
      }
      bt.Done();
    }else{
      if( t.Has("beamTables") ) t.FailKey("beamTables", "is only used with \"stopping\": \"tables\"");
      t.Known("beamTables");
      for( auto & bs : R.beams ) bs.stoppingPowerFile = StoppingTable(bs.iso.Name);
    }
    t.Done();
  }

  //================================================ detectors
  {
    Obj d = top.Sub("detectors");

    /// the one recoil detector and the extra planes, shared by all arrays
    Auxillary shared;
    {
      Obj r = d.Sub("recoil");
      shared.detPos      = r.Num("pos_mm");
      shared.innerRadius = r.Num("innerR_mm");
      shared.outerRadius = r.Num("outerR_mm");
      shared.isCoincident = r.Bool("requireCoincidence", false);
      Require(shared.innerRadius >= 0, r, "innerR_mm", "must be >= 0");
      Require(shared.outerRadius > shared.innerRadius, r, "outerR_mm", "must be larger than innerR_mm");
      /// Si dE-E telescope: SolSim's Recoil tab only (greatPlan.md S9); checked here so a typo is an error
      double dE = r.Num("dE_um", 70), eT = r.Num("E_um", 1000);
      Require(dE > 0, r, "dE_um", "must be > 0");
      Require(eT > 0, r, "E_um", "must be > 0");
      r.Done();
    }
    /// extra recoil planes (tree branches only): { "enabled": bool, "pos_mm": [up to 2 z positions] }.
    /// The positions are checked even when disabled, so switching it on later cannot hit a stale typo.
    if( d.Has("extraRecoil") ){
      Obj x = d.Sub("extraRecoil");
      bool on = x.Bool("enabled");
      std::vector<double> z = x.NumList("pos_mm");
      Require(z.size() <= 2, x, "pos_mm", "at most 2 planes are supported");
      for( double v : z ) Require(v != 0, x, "pos_mm", "a plane at 0 mm is not allowed");
      if( on ){
        Require(!z.empty(), x, "pos_mm", "is empty, but \"enabled\" is true");
        if( z.size() > 0 ) shared.detPos1 = z[0];
        if( z.size() > 1 ) shared.detPos2 = z[1];
      }
      x.Done();
    }else{
      d.Known("extraRecoil");
    }

    /// elum (luminosity detector, greatPlan.md S8): one per experiment, downstream. The per-type
    /// defaults are the real detectors; keys of another type are refused. Checked even when disabled.
    if( d.Has("elum") ){
      Obj e = d.Sub("elum");
      ElumGeo & g = detGeo.elum;
      g.enable   = e.Bool("enabled");
      g.typeName = e.OneOf("type", {"disk", "S1", "stub"});
      g.type     = g.typeName == "disk" ? ElumGeo::Disk : (g.typeName == "S1" ? ElumGeo::S1 : ElumGeo::Stub);
      static const std::vector<std::vector<std::string>> typeKeys = {
        {"radius_mm", "blockerR_mm", "blockerGap_mm"},
        {"innerR_mm", "outerR_mm", "rings", "sectors", "blockerInnerR_mm", "blockerOuterR_mm", "blockerGap_mm"},
        {"perpDist_mm", "phi_deg", "length_mm", "width_mm"}};
      for( int t = 0; t < 3; t++ ){
        if( t == g.type ) continue;
        for( const auto & k : typeKeys[t] ){
          bool own = false;
          for( const auto & m : typeKeys[g.type] ) own |= (m == k);
          if( !own && e.Has(k) ) e.FailKey(k, "is not used by type \"" + g.typeName + "\"");
          if( !own ) e.Known(k);
        }
      }
      if( g.type == ElumGeo::Stub ){
        g.pos = e.Num("pos_mm", 10);                                  /// stub: z of its upstream end
        Require(g.pos > 0, e, "pos_mm", "must be > 0 (the elum is downstream of the target)");
      }else if( g.enable || e.Has("pos_mm") ){
        g.pos = e.Num("pos_mm");
        Require(g.pos > 0, e, "pos_mm", "must be > 0 (the elum is downstream of the target)");
      }else{
        e.Known("pos_mm");
      }
      static const double defThick[3] = {500, 530, 80};
      g.thickness = e.Num("thickness_um", defThick[g.type]);
      Require(g.thickness > 0, e, "thickness_um", "must be > 0");
      if( g.type == ElumGeo::Disk ){
        g.radius        = e.Num("radius_mm", std::sqrt(400. / M_PI));   /// 400 mm2
        g.blockerInnerR = 0;
        g.blockerOuterR = e.Num("blockerR_mm", 15);
        g.blockerGap    = e.Num("blockerGap_mm", 10);
        Require(g.radius > 0, e, "radius_mm", "must be > 0");
        Require(g.blockerOuterR >= 0, e, "blockerR_mm", "must be >= 0");
      }else if( g.type == ElumGeo::S1 ){
        g.innerR        = e.Num("innerR_mm", 24);
        g.outerR        = e.Num("outerR_mm", 48);
        long long nr    = e.Int("rings", 16), ns = e.Int("sectors", 16);
        g.blockerInnerR = e.Num("blockerInnerR_mm", 15);
        g.blockerOuterR = e.Num("blockerOuterR_mm", 60);
        g.blockerGap    = e.Num("blockerGap_mm", 10);
        Require(g.innerR >= 0, e, "innerR_mm", "must be >= 0");
        Require(g.outerR > g.innerR, e, "outerR_mm", "must be larger than innerR_mm");
        Require(nr >= 1 && nr <= 1000, e, "rings", "must be between 1 and 1000");
        Require(ns >= 1 && ns <= 1000, e, "sectors", "must be between 1 and 1000");
        g.rings = (int) nr; g.sectors = (int) ns;
        Require(g.blockerInnerR >= 0, e, "blockerInnerR_mm", "must be >= 0");
        Require(g.blockerOuterR > g.blockerInnerR, e, "blockerOuterR_mm", "must be larger than blockerInnerR_mm");
      }else{
        g.perpDist = e.Num("perpDist_mm", 100);
        g.phi      = e.Num("phi_deg", 0);
        g.length   = e.Num("length_mm", 50);
        g.width    = e.Num("width_mm", 10);
        Require(g.perpDist > 0, e, "perpDist_mm", "must be > 0");
        Require(g.perpDist < detGeo.bore, e, "perpDist_mm", "must be inside the bore (< bore_mm)");
        Require(g.length > 0, e, "length_mm", "must be > 0");
        Require(g.width > 0, e, "width_mm", "must be > 0");
      }
      if( g.type != ElumGeo::Stub ){
        Require(g.blockerGap >= 0, e, "blockerGap_mm", "must be >= 0");
        if( g.pos > 0 ) Require(g.blockerGap < g.pos, e, "blockerGap_mm", "must be smaller than pos_mm (the blocker is between the target and the detector)");
      }
      long long ml = e.Int("maxLoops", 3);
      Require(ml >= 1 && ml <= 1000, e, "maxLoops", "must be between 1 and 1000");
      g.maxLoops = (int) ml;
      e.Done();
    }else{
      d.Known("elum");
    }

    const jsonc::json & arr = d.Array("arrays");
    if( arr.empty() ) d.FailKey("arrays", "needs at least one array");

    std::set<std::string> names;
    for( size_t i = 0; i < arr.size(); i++ ){
      std::string label = "arrays[" + std::to_string(i) + "]";
      if( arr[i].is_object() && arr[i].contains("name") && arr[i]["name"].is_string() ) label += " (" + arr[i]["name"].get<std::string>() + ")";
      Obj a(arr[i], d.Key(label), source);

      Array A;
      A.name = a.Str("name");
      Require(!A.name.empty(), a, "name", "must not be empty");
      Require(names.insert(A.name).second, a, "name", "\"" + A.name + "\" is used by another array");
      A.enable      = a.Bool("enabled", true);
      long long fid = a.Int("firstDetID");
      Require(fid >= 0, a, "firstDetID", "must be >= 0");
      A.firstDetID  = (int) fid;
      A.firstPos    = a.Num("firstPos_mm");
      Require(A.firstPos != 0, a, "firstPos_mm", "must not be 0 (its sign says upstream < 0 or downstream > 0)");
      A.pos         = a.NumList("relPos_mm");
      Require(!A.pos.empty(), a, "relPos_mm", "needs at least one position");
      for( size_t k = 1; k < A.pos.size(); k++ ) Require(A.pos[k] > A.pos[k-1], a, "relPos_mm", "must be increasing");
      long long row = a.Int("rowDet");
      Require(row >= 1, a, "rowDet", "must be >= 1");
      A.rowDet      = (int) row;
      A.detPerpDist = a.Num("distanceFromAxis_mm");
      A.detWidth    = a.Num("width_mm");
      A.detLength   = a.Num("length_mm");
      A.blocker     = a.Num("blockerLength_mm", 0);
      A.detFaceOut  = a.OneOf("facing", {"out", "in"}) == "out";
      A.eSigma      = a.Num("eSigma_MeV", 0);
      A.zSigma      = a.Num("zSigma_mm", 0);
      Require(A.detPerpDist > 0, a, "distanceFromAxis_mm", "must be > 0");
      Require(A.detWidth > 0,    a, "width_mm", "must be > 0");
      Require(A.detLength > 0,   a, "length_mm", "must be > 0");
      Require(A.blocker >= 0,    a, "blockerLength_mm", "must be >= 0");
      Require(A.eSigma >= 0,     a, "eSigma_MeV", "must be >= 0");
      Require(A.zSigma >= 0,     a, "zSigma_mm", "must be >= 0");
      a.Done();

      detGeo.array.push_back(A);
      detGeo.aux.push_back(shared);   /// HELIOS still reads one aux per array; all are the same detector
    }
    d.Done();
    detGeo.Finalize();

    /// detector-ID ranges are hardware: they must not overlap, enabled or not
    for( size_t i = 0; i < detGeo.array.size(); i++ ){
      for( size_t k = i + 1; k < detGeo.array.size(); k++ ){
        const Array & a = detGeo.array[i]; const Array & b = detGeo.array[k];
        int a0 = a.firstDetID, a1 = a.firstDetID + a.numDet, b0 = b.firstDetID, b1 = b.firstDetID + b.numDet;
        if( a0 < b1 && b0 < a1 ){
          d.Fail("detector IDs of \"" + a.name + "\" [" + std::to_string(a0) + ".." + std::to_string(a1 - 1) + "] and \"" + b.name +
                 "\" [" + std::to_string(b0) + ".." + std::to_string(b1 - 1) + "] overlap (check firstDetID, rowDet, relPos_mm)");
        }
      }
    }
  }

  //================================================ reactions
  /// Every reaction runs with every beam: one channel (Recoil) per (reaction, beam), reaction-major,
  /// so with one beam reaction.recoil[i] is config "reactions"[i]. The heavy recoil is per channel.
  {
    const jsonc::json & list = top.Array("reactions");
    if( list.empty() ) top.FailKey("reactions", "needs at least one reaction");

    std::set<std::string> seenNames;
    const size_t nb = R.beams.size();

    for( size_t i = 0; i < list.size(); i++ ){
      Obj r(list[i], "reactions[" + std::to_string(i) + "]", source);
      ExcitedEnergies ex;

      Isotope light = LookUp(r.Str("light"), r, "light");
      std::vector<Isotope> heavy(nb);
      std::vector<std::string> names(nb);
      for( size_t k = 0; k < nb; k++ ){
        const BeamSpec & bs = R.beams[k];
        heavy[k] = LookUpAZ(bs.A + R.targetA - light.A, bs.Z + R.targetZ - light.Z, r,
                            "the heavy recoil of beam " + bs.label + ", beam + target - light,");
        names[k] = bs.label + "(" + R.target.Name + "," + light.Name + ")" + heavy[k].Name;
      }
      /// the distinct heavy recoils, in beam order (a "tables" entry per heavy)
      std::vector<std::string> heavyNames;
      for( const auto & h : heavy ) if( std::find(heavyNames.begin(), heavyNames.end(), h.Name) == heavyNames.end() ) heavyNames.push_back(h.Name);

      const bool enabled    = r.Bool("enabled", true);
      const std::string side = r.OneOf("side", {"both", "upstream", "downstream"}, "both");

      /// relative yield between reactions, used only without DWBA (with DWBA: the cross-sections)
      if( r.Has("weight") && r.Raw("weight").is_string() ){
        r.FailKey("weight", "must be a number (\"DWBA\" was removed: with a DWBA file the reactions' yields follow their DWBA cross-sections)");
      }
      const double weight = r.Num("weight", 1.0);
      Require(weight > 0, r, "weight", "must be > 0 (use \"enabled\": false to switch a reaction off)");

      std::string lightFile;
      std::vector<std::string> heavyFile(nb);
      if( stoppingSource == "tables" && (r.Has("tables") || enabled) ){
        Obj tb = r.Sub("tables");          /// required for enabled reactions with "stopping": "tables"
        lightFile = tb.Str("light");
        Require(!lightFile.empty(), tb, "light", "must not be empty");
        /// "heavy": a path, or {"<heavy>": path, ...} with one table per heavy recoil (several beams)
        if( tb.Has("heavy") && tb.Raw("heavy").is_object() ){
          Obj th = tb.Sub("heavy");
          for( size_t k = 0; k < nb; k++ ){
            heavyFile[k] = th.Str(heavy[k].Name);
            Require(!heavyFile[k].empty(), th, heavy[k].Name, "must not be empty");
          }
          th.Done();
        }else{
          std::string h = tb.Str("heavy");
          Require(!h.empty(), tb, "heavy", "must not be empty");
          if( heavyNames.size() > 1 ){
            std::string list; for( const auto & n : heavyNames ) list += (list.empty() ? "" : ", ") + ("\"" + n + "\": path");
            tb.FailKey("heavy", "must be {" + list + "}: one table per heavy recoil (one per beam)");
          }
          for( auto & f : heavyFile ) f = h;
        }
        tb.Done();
      }else{
        if( r.Has("tables") ) r.FailKey("tables", "is only used with \"stopping\": \"tables\" in target");
        r.Known("tables");
        lightFile = StoppingTable(light.Name);
        for( size_t k = 0; k < nb; k++ ) heavyFile[k] = StoppingTable(heavy[k].Name);
      }

      /// decay of the heavy recoil: "light" names the light daughter; the heavy daughter = heavy - light
      bool isDecay = false;
      Isotope decayLight;
      decayLight.A = 0; decayLight.Z = 0;
      if( r.Has("decay") ){
        Obj dc = r.Sub("decay");
        isDecay = dc.Bool("enabled", false);
        decayLight = LookUp(dc.Str("light"), dc, "light");
        if( isDecay ){
          for( size_t k = 0; k < nb; k++ ){
            LookUpAZ(heavy[k].A - decayLight.A, heavy[k].Z - decayLight.Z, dc, "the heavy daughter of " + names[k] + ", heavy - decay light,");
          }
        }
        dc.Done();
      }else{
        r.Known("decay");
      }

      /// levels: rows [Ex, xsec, SF, sigma], the same rows for every beam (Ex of each channel's heavy)
      static const jsonc::json noLevels = jsonc::json::array();
      const jsonc::json * lvp = &noLevels;
      if( r.Has("levels") ) lvp = &r.Array("levels"); else r.Known("levels");
      const jsonc::json & lv = *lvp;
      for( size_t k = 0; k < lv.size(); k++ ){
        const std::string where = "levels[" + std::to_string(k) + "]";
        if( !lv[k].is_array() || lv[k].size() != 4 ) r.FailKey(where, "must be a row [Ex, xsec, SF, sigma]");
        double v[4];
        for( int m = 0; m < 4; m++ ){
          if( !lv[k][m].is_number() ) r.FailKey(where, "all four entries [Ex, xsec, SF, sigma] must be numbers");
          v[m] = lv[k][m].get<double>();
          if( v[m] < 0 ) r.FailKey(where, "entries must be >= 0");
        }
        ex.Add(v[0], v[1], v[2], v[3]);
      }

      if( r.Has("iaea") ){
        r.FailKey("iaea", "was removed: pick IAEA levels in SolSim's Kinematics tab (`Solaris solsim`) or list them with `Solaris levels <nuclide>`; delete this block");
      }

      if( enabled && ex.ExList.empty() ){
        r.Fail(names[0] + " has no levels (add rows to \"levels\", e.g. from IAEA in SolSim's Kinematics tab)");
      }
      r.Done();

      if( enabled ){
        /// the reaction's side must have an enabled array
        bool found = false;
        for( const auto & A : detGeo.array ){
          if( !A.enable ) continue;
          if( side == "both" || (side == "upstream" && A.firstPos < 0) || (side == "downstream" && A.firstPos > 0) ) found = true;
        }
        if( !found ) r.FailKey("side", "\"" + side + "\": no enabled array on that side for " + names[0]);
      }

      for( size_t k = 0; k < nb; k++ ){
        const BeamSpec & bs = R.beams[k];
        Recoil rec;
        rec.name = names[k];
        rec.enabled = enabled;
        rec.side = side;
        rec.weight = weight;
        rec.reactionIndex = (int) i;
        rec.beamIndex = (int) k;
        rec.beam = bs.iso;
        rec.beamA = bs.A; rec.beamZ = bs.Z;
        rec.beamEx = bs.Ex;
        rec.beamFraction = bs.fraction;
        rec.beamStoppingPowerFile = bs.stoppingPowerFile;
        rec.light  = light;
        rec.lightA = light.A; rec.lightZ = light.Z;
        rec.heavyA = heavy[k].A; rec.heavyZ = heavy[k].Z;
        rec.lightStoppingPowerFile = lightFile;
        rec.heavyStoppingPowerFile = heavyFile[k];
        rec.isDecay = isDecay;
        rec.decayLightA = decayLight.A; rec.decayLightZ = decayLight.Z;
        rec.decayA = isDecay ? rec.heavyA - decayLight.A : 0;
        rec.decayZ = isDecay ? rec.heavyZ - decayLight.Z : 0;

        if( enabled ){
          /// the same physics listed twice would double its yield silently
          std::string key = rec.name + (rec.isDecay ? " decay " + std::to_string(rec.decayA) + "," + std::to_string(rec.decayZ) : "");
          if( !seenNames.insert(key).second ) r.Fail(rec.name + " is listed twice (switch one off with \"enabled\": false)");
        }

        R.recoil.push_back(rec);
        R.exList.push_back(ex);
      }
    }

  }

  //================================================ simulation
  {
    Obj s = top.Sub("simulation");
    long long n = s.Int("events");
    Require(n > 0 && n <= 2000000000LL, s, "events", "must be between 1 and 2e9");
    R.numEvents = (int) n;
    R.isRedo    = s.Bool("redoUntilHit", false);
    R.seed      = s.Int("seed", 0);
    Require(R.seed >= 0, s, "seed", "must be >= 0 (0 = a new seed every run)");
    s.Done();
  }

  top.Done();
}

inline void Config::Print() const {
  printf("===================================== %s\n", source.c_str());
  printf(" field   : B = %.3f T, bore = %.1f mm\n", detGeo.Bfield, detGeo.bore);
  for( const auto & b : reaction.beams ) printf(" beam    : %s, Ex = %.3f MeV, fraction %g\n", b.label.c_str(), b.Ex, b.fraction);
  printf(" beam    : %.3f +- %.3f MeV/u, theta %.2f, phi %.2f +- %.2f mrad, spot (%.2f +- %.2f, %.2f +- %.2f) mm\n",
         reaction.beamEnergy, reaction.beamEnergySigma,
         reaction.beamTheta, reaction.beamPhi, reaction.beamThetaSigma, reaction.beamX, reaction.beamXSigma, reaction.beamY, reaction.beamYSigma);
  printf(" target  : %s in %s, %.4g g/cm3 x %.4g cm, scattering %s (stopping: %s)\n", reaction.target.Name.c_str(), materialName.c_str(),
         reaction.targetDensity, reaction.targetThickness, reaction.isTargetScattering ? "on" : "off", stoppingSource.c_str());
  for( const auto & A : detGeo.array ){
    printf(" array   : %-12s %-8s %s, detID %3d-%3d, %d x %d, z %8.2f .. %8.2f mm\n", A.name.c_str(), A.enable ? "enabled" : "off",
           A.firstPos < 0 ? "upstream  " : "downstream", A.firstDetID, A.firstDetID + A.numDet - 1, A.rowDet, A.colDet, A.zMin, A.zMax);
  }
  if( !detGeo.aux.empty() ){
    const Auxillary & x = detGeo.aux[0];
    printf(" recoil  : z = %.1f mm, r = %.1f - %.1f mm%s\n", x.detPos, x.innerRadius, x.outerRadius, x.isCoincident ? ", coincidence required" : "");
  }
  detGeo.elum.Print();
  for( size_t i = 0; i < reaction.recoil.size(); i++ ){
    const Recoil & r = reaction.recoil[i];
    std::string weight = std::to_string(r.weight);
    std::string decay  = r.isDecay ? ", decay -> A=" + std::to_string(r.decayA) + " Z=" + std::to_string(r.decayZ) : "";
    if( reaction.beams.size() > 1 ) weight += " x fraction " + configcheck::Fmt_g(r.beamFraction);
    printf(" reaction: %-18s %-8s side %-10s weight %s, %zu level(s)%s\n", r.name.c_str(), r.enabled ? "enabled" : "off", r.side.c_str(),
           weight.c_str(), reaction.exList[i].ExList.size(), decay.c_str());
  }
  printf(" simulate: %d events, redo until hit %s, seed %lld\n", reaction.numEvents, reaction.isRedo ? "yes" : "no", reaction.seed);
}

#endif
