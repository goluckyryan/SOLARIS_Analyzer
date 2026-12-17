# Todo — low priority, far future

Ideas and small features with no date. The active plan is `greatPlan.md`.

## Simulation (SolSim)

- **Elastic tab: grazing-angle mark.** Draw the grazing angle on the elastic-scattering plot.
- **Elastic tab: Ptolemy σ/σ_Ruth** instead of pure Rutherford.
- **Recoil ΔE–E: decay products.** The ΔE–E plot of the recoil telescope does not draw the decay products of the heavy recoil.
- **Recoil ΔE–E: beam spread.** The plot does not include the beam's energy / angle spread.

## SolBuilder

- **PSD support.** SolBuilder reads PHA firmware only (B9) and refuses PSD blocks (`0xAA13`). 4 of the 5 `testing` runs (`000`–`003`, board 51554) are PSD; only `004` (`0xAA03`) is PHA. If PSD boards are used in experiments, add them (`e2` = energy_short).

## Calibration

- **Coincidence-time correction.** Port digios `Cali_coinTime_alpha.C` and `GetCoinTimeCorrectionCutG.C` (`correction_coinTime.dat`, in `~/digios_master/analysis/Armory/`) onto the reader classes.

## External codes

- **PtolemyCpp.** Idea: once it is fixed, add it as another git submodule (e.g. `cleopatra/PtolemyCpp`), keeping the current binary as a fallback until macOS is checked. To be decided later; handoff notes in `~/Ptolemy_code/`.
