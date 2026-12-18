/// libSolMonitor.so: the Monitor engine and the calibration session (ClassMonitor.h, CaliSession.h and what
/// they include: the readers, ClassCali, ClassConfig, TransferReaction, TargetScattering) compiled once with
/// -O3 (`make -C armory monitor`). `Solaris monitor` and `Solaris cali` load it, then run working/Monitor.C
/// (or armory/Cali.C) interpreted: cling parses the header but takes every function from this library
/// (built with -fkeep-inline-functions, so each inline one is in it), so the event loop runs at compiled speed
/// and an edit of Monitor.C needs no compilation (ACLiC: ~30 s each time).
/// A change of any header here rebuilds the library (make tracks them, -MMD).
#include "ClassMonitor.h"
#include "CaliSession.h"      /// the calibration sessions (ClassCali), Cali.C
#include "RecoilCutData.h"    /// the recoil dE-E pairs for rdtcut.py (the cut drawing window)
