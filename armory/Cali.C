/// Calibration of the array (greatPlan 5.2): `Solaris cali e|xf RUNS`, or the panel's Calibration group.
/// Runs interpreted, with the engine (CaliSession.h, ClassCali.h) from libSolMonitor.so. From working/:
///
///   root -l -e 'gSystem->Load("../armory/libSolMonitor.so")' '../armory/Cali.C("../root_data/gen_run012.root", "mode=e,source=228Th")'
///   root -l -e 'gSystem->Load("../armory/libSolMonitor.so")' '../armory/Cali.C("../root_data/gen_run030.root", "mode=xf,eTag=228Th")'
///
/// then at the prompt: show(step), redo(det, step, "opts"), skip(det), unskip(det), summary(), save().
/// Modes, options and commands: CaliSession.h.
#include "CaliSession.h"

void Cali(TString files = "", TString options = ""){
  StartCali(files.Data(), options.Data());
}
