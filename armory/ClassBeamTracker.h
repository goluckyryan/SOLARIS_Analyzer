#ifndef ClassBeamTracker_H
#define ClassBeamTracker_H

/// Beam tracker reader: PLACEHOLDER. The geometry and kinematics are done; decoding the MCP signals is
/// not (DecodeMcp() returns false, so Track() is never ok and the Monitor uses the config.jsonc beam).
///
/// The tracker is two MCPs upstream of the target, 1 m apart, on the beam axis:
///
///        MCP1 (x1, y1, t1)          MCP2 (x2, y2, t2)              target
///   ---------|--------------------------|------------------------------|-------> z
///           z1      L = z2 - z1 = 1 m  z2                             z = 0
///
///   velocity : beta = L / (c dT),  dT = t2 - t1 + dtOffset
///   energy   : E/u = (gamma - 1) M / A,  gamma = 1 / sqrt(1 - beta^2)   (M = beam mass, per beam: EMeVu())
///   position : the line through (x1, y1, z1) and (x2, y2, z2) taken to z = 0
///              x = x1 + (x2 - x1) (0 - z1) / L,  same for y
///   angle    : theta = atan(|d(x,y)| / L), phi = atan2(dy, dx)
///
/// Mapping.h: group "BTracker" (tree prefix "btracker"), IDs 700 - 799; detector 0 = MCP1, 1 = MCP2.
/// The Monitor creates this reader only when Mapping.h maps a BTracker channel.
///
///   ClassBeamTracker btr(reader, "btracker");
///   while( reader.Next() ){
///     BeamTrack b = btr.Track();
///     if( b.ok ) ... b.x, b.y, b.EMeVu(massMeV, A)
///   }
///
/// TODO when the hardware exists:
///   - DecodeMcp(): MCP hit -> x, y [mm], t [ns] (anode corners or delay line, the kinds in Mapping.h)
///   - the geometry (z1, z2) and dtOffset into config.jsonc

#include <cmath>
#include <string>

#include "ClassGroup.h"

/// one MCP of the current entry
struct McpHit {
  bool ok = false;
  double x = NAN, y = NAN;   /// mm, in the MCP plane
  double t = NAN;            /// ns
};

/// the beam of the current entry, at the target (z = 0)
struct BeamTrack {
  bool ok = false;
  double x = NAN, y = NAN;          /// mm
  double theta = NAN, phi = NAN;    /// rad, relative to the z axis
  double beta = NAN;                /// v / c from the time of flight

  /// kinetic energy per nucleon [MeV/u] for a beam of mass massMeV [MeV/c^2] and mass number A
  double EMeVu(double massMeV, int A) const {
    if( !ok || !(beta > 0 && beta < 1) || A <= 0 ) return NAN;
    return (1. / std::sqrt(1. - beta * beta) - 1.) * massMeV / A;
  }
};

class ClassBeamTracker : public ClassGroup {
public:
  static constexpr double kC = 299.792458;   /// mm / ns

  //--- geometry: placeholders until config.jsonc has them
  double z1 = -2000.;       /// mm, MCP1 (upstream) relative to the target
  double z2 = -1000.;       /// mm, MCP2;  z2 - z1 = 1 m
  double dtOffset = 0.;     /// ns, added to t2 - t1 (cables, CFD walk)

  ClassBeamTracker(TTreeReader & reader, const std::string & prefix = "btracker") : ClassGroup(reader, prefix) {}

  /// the beam of the current entry; ok = false when an MCP has no usable hit
  BeamTrack Track(){
    BeamTrack b;
    McpHit m1, m2;
    if( !Present() || !DecodeMcp(0, m1) || !DecodeMcp(1, m2) ) return b;
    const double L = z2 - z1;
    const double dT = m2.t - m1.t + dtOffset;
    if( L <= 0 || dT <= 0 ) return b;
    b.beta = L / (kC * dT);
    if( b.beta >= 1 ) return b;
    const double dx = m2.x - m1.x, dy = m2.y - m1.y;
    b.x = m1.x + dx * (0. - z1) / L;
    b.y = m1.y + dy * (0. - z1) / L;
    b.theta = std::atan(std::hypot(dx, dy) / L);
    b.phi = std::atan2(dy, dx);
    b.ok = true;
    return b;
  }

protected:
  /// MCP mcp (0 = upstream, 1 = downstream) of the current entry -> x, y, t. Not written yet.
  virtual bool DecodeMcp(int mcp, McpHit & h){
    (void) mcp;
    h = McpHit();
    return false;
  }
};

#endif
