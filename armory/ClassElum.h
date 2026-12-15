#ifndef ClassElum_H
#define ClassElum_H

/// Reader for the elum group of a SolBuilder gen_tree (greatPlan Phase 3.6, step 3): the luminosity
/// detector's hits per channel. Nothing to combine yet, so it is ClassGroup with the prefix "elum";
/// geometry-dependent methods (disk / S1 rings x sectors / stub, config.jsonc detectors.elum) go here.
///
///   ClassElum elum(reader);
///   while( reader.Next() ) for( auto & d : elum.Detectors() ) for( int i : d.Hits(0) ) ... elum.E(i)

#include "ClassGroup.h"

class ClassElum : public ClassGroup {
public:
  explicit ClassElum(TTreeReader & reader, const std::string & prefix = "elum") : ClassGroup(reader, prefix) {}
};

#endif
