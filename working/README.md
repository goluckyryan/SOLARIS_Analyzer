# SOLARIS analysis: how the pieces fit, and how to change the Monitor

## 1. The pipeline

Rounded boxes are the steps (commands), square boxes are files. Solid arrows carry the data; dotted arrows are the settings each step reads.

```mermaid
flowchart TD
    DAQ["DAQ machine: *.sol"] --> S1(["① Solaris download"])
    S1 --> RAW["data_raw/*.sol"]
    RAW --> S2(["② Solaris run — SolBuilder"])
    S2 --> GEN["root_data/gen_runXXX.root"]
    GEN --> S3(["③ Solaris cali e / cali xf — Cali.C"])
    S3 --> CORR["working/correction_*.dat"]
    GEN --> S4(["④ Solaris monitor — Monitor.C"])
    CORR --> S4
    S4 --> OUT["canvases, mon_runXXX.root, PNGs"]

    MAP["Mapping.h"] -.-> S2
    AB["analysis.jsonc · build<br/>windowNs, trace, threads"] -.-> S2
    AC["analysis.jsonc · cali<br/>source, threshold"] -.-> S3
    AM["analysis.jsonc · monitor<br/>eTag, *Corr"] -.-> S4
    CFG["config.jsonc, cuts.root"] -.-> S4
```

- `eTag` selects which e-gain file ④ loads: `correction_e_<eTag>.dat`. Step ③ (`cali e`) names that file after the source (e.g. `correction_e_228Th.dat`); `"none"` = raw e.
- `runGroups` and `panel` in analysis.jsonc only choose *which runs* a command gets (`Solaris monitor @name`, the panel), so they feed no step.
- `Solaris analysis` (the panel) is buttons for ①–④. `Solaris monitor` also does ② by itself for runs that are missing or out of date.

| Step | Command | Code | Input → output |
|---|---|---|---|
| copy runs from the DAQ | `Solaris download 42` (also done by `run`) | `armory/pipeline.py` | DAQ → `data_raw/*.sol` |
| build events | `Solaris run 42-60` | `armory/SolBuilder.cpp`, `armory/MappedEvent.h`, `working/Mapping.h` | `.sol` → `root_data/gen_runXXX.root` |
| calibrate e (alpha runs) | `Solaris cali e 12-14` | `armory/Cali.C`, `CaliSession.h`, `ClassCali.h` | gen files → `correction_e_228Th.dat` |
| calibrate xf, xn, x (any runs) | `Solaris cali xf @prod` | the same | gen files → `correction_xf_xn.dat`, `correction_xfxn_e.dat`, `correction_scaleX.dat` |
| look at the data | `Solaris monitor 42-60 --e-tag 228Th` | `working/Monitor.C` + `armory/ClassMonitor.h` | gen files + corrections + config → canvases, `mon_runXXX.root` |
| all of the above with buttons | `Solaris analysis` | `armory/anapanel.py` | — |

`Solaris monitor` builds any run that is missing or out of date first, so `run` is only needed on its own to build without looking.

## 2. Who does what

| File | Role | Do you edit it? |
|---|---|---|
| `working/Monitor.C` | **Your code, per experiment** (tracked on the experiment branch). **Your own histograms, filling and canvases**. No settings. | Yes, for code. |
| `armory/ClassMonitor.h` | **The engine, shared by every experiment.** Creates the standard histograms, loops over the entries, applies the corrections, reconstructs E, x, z, Ex, θCM, draws the standard canvases, saves `mon_*.root`, runs the online refill. | Only to change the standard canvases for everybody. |
| `armory/ClassArray.h`, `ClassRecoil.h`, `ClassGroup.h` | Readers of gen_tree: an array detector's e / xf / xn hits, `Best()` combination, calibrated `ECal()`, `X()`, `Z()`; recoil telescope pairs (E, dE, sector). | Rarely. |
| `armory/SolMonitor.cpp` → `libSolMonitor.so` | ClassMonitor.h (and the calibration code) compiled once with -O3. `Solaris monitor` loads it, so **Monitor.C runs interpreted: an edit needs no compilation**, and the event loop still runs at compiled speed. | No. `make -C armory monitor` rebuilds it, and `Solaris monitor` runs that for you when a header changed. |
| `working/config.jsonc` | Detector geometry (array positions, firstDetID), reactions and beams: the "channels"; per array, Ex with the one reaching it, or Q = Q0 − Ex when several do. | Yes (SolSim edits it too). |
| `working/analysis.jsonc` | **Every setting**: build window, corrections, the Monitor's ranges, gates, skipped detectors and recoil cuts (`"monitor"`), calibration, run groups. | Yes, or through the panel. |


## 3. What happens for each entry

This is `ClassMonitor::Process()`. Your hooks are the shaded boxes.

```mermaid
flowchart TD
    A["Setup(): analysis.jsonc, options, config.jsonc,<br/>create standard histograms,<br/>per array Ex or Q, the named recoil cuts"] --> B["OnCreateHistograms(m)<br/>create your histograms"]
    B --> C["Process(): open the TChain,<br/>load correction_*.dat"]
    C --> D["OnAttach(m)<br/>bind extra branches"]
    D --> E{"next entry"}
    E --> F["beam: BTracker in Mapping.h → x, y, E per entry<br/>(else config.jsonc beam, set once)"]
    F --> G["recoil: every hit → hrdt*, hrdt_ID<br/>telescope pairs Best() → hrdt2D (dE vs E)"]
    G --> H["array, per detector: raw e/xf/xn → he*, hxf*, hxn*<br/>Best() combination → eCal, X, Z<br/>gates: skipDetID, eCalCut, xGate"]
    H --> I["per good hit × recoil pair: dt → htDiff<br/>time gate, then every recoil cut → inCut<br/>Ex (or Q) once → that cut's hEx/hQ; main cut → heCal_zGC…"]
    I --> J["OnEvent(m)<br/>m.Hits(): this entry's array hits"]
    J --> E
    E -->|"done"| K["draw: Plot() (batch: every canvas → PNG)<br/>save mon_runXXX.root"]

    style B fill:#ffe9a8
    style D fill:#ffe9a8
    style J fill:#ffe9a8
```

Online (`--online`), `Process()` runs again whenever the gen file changes. Every histogram is reset and refilled in place, and every open canvas (yours too) is redrawn. `OnCreateHistograms` runs only once.

## 4. How to…

### 4.1 Change a range, a gate, the skipped detectors, the recoil cuts

Edit the `"monitor"` section of `working/analysis.jsonc`: `ranges` (rawE, eCal, rdtE, rdtDE, thetaCM, coinTime, ex, q), `gates` (time, eCal, x, thetaCM, skipDetID, simpleOnly), `beamAtMidTarget` and `recoilCuts`. Each line is commented there; a wrong key or type is an error, said at the start. The panel sets the corrections and the recoil cuts. For one run only, the options win over the file, e.g. `Solaris monitor 42 --recoil-cut all=none` (adds a cut "all", or replaces it in place).

**Recoil cuts** are named and not tied to a reaction: `"recoilCuts": { "17N": "rdtCuts.root:cut_17N", "17N_tight": "rdtCuts.root:tight", "all": "none" }`. Try as many as you like. Every cut is drawn on each sector of `rdt()`, and gets its own Ex (or Q) histogram; `Plot()` and `excite()` overlay them in the cut colours. The **first** cut is the main one: E-z gated and the detailed Ex plots (vs θCM, per detector, vs x) use it.

**Ex or Q** is decided per array from config.jsonc: one enabled reaction reaches the array (its `side`) → Ex with it; several → Q = Q0 − Ex with the first of them (the reference), like SolSim's pQCal, with each reaction's levels marked at Q0 − Ex. Q is exact when the reactions differ only by the beam Ex (16N and 16N[0.16]), approximate for other beam or target masses, and wrong for another light ejectile (the start says so).

### 4.2 Add a histogram

There are two steps, both in `working/Monitor.C`:

1. **Create** it in `OnCreateHistograms` with `m.Add(...)`. That way the engine resets it before each fill (online) and saves it in `mon_runXXX.root`.
2. **Fill** it in `OnEvent`, which runs once per entry after the engine has done its own work. `m.Hits()` is this entry's reconstructed array hits.

```cpp
TH1F * hGoodPerDet = nullptr;          // file scope, so your canvas function can use it
TH2F * hExZ = nullptr;

void OnCreateHistograms(ClassMonitor & m){
  hGoodPerDet = m.Add(new TH1F("hGoodPerDet", "good hits per detector; detID; count", 60, 0, 60));
  hExZ        = m.Add(new TH2F("hExZ", "Ex vs z, main cut; z (mm); Ex (MeV)", 400, -600, 0, 300, -2, 10));
}
void OnEvent(ClassMonitor & m){
  for( const MonHit & h : m.Hits() ){
    hGoodPerDet->Fill(h.id);
    if( !h.inCut.empty() && h.inCut[0] && !std::isnan(h.ex) ) hExZ->Fill(h.z, h.ex);
  }
}
```

`m.Hits()` holds only the good hits of the entry: they passed simpleOnly, skipDetID, eCalCut and xGate, and z is valid. A hit that failed a gate is not there; read it from `m.ArrayReader()`. What a `MonHit` holds:

| member | meaning |
|---|---|
| `id`, `geo` | detector ID; index of its array in config.jsonc |
| `e`, `eCal` | raw e [ch]; calibrated e [MeV] (correction_e_&lt;tag&gt;.dat) |
| `x`, `z` | corrected x (0–1), z [mm] |
| `tE` | e timestamp [ns] |
| `ex`, `thetaCM` | Ex [MeV] and θCM [deg] with the array's reference reaction (NaN: no reaction reaches it) |
| `q` | Q0 − ex [MeV], when the array is shown in Q (several reactions reach it), else NaN |
| `inCut[k]` | a recoil pair in cut k is in the time gate ("none" cut: always) |

The cut index `k` is the order of `recoilCuts` (`m.Cuts()[k].name`); `[0]` is the main cut. The engine prints the cuts, and Ex or Q per array, at the start.

To get more than `m.Hits()`, use these from inside `OnEvent`:
- `m.ArrayReader()`: every raw array hit, `Detectors()`, `Best()` (`ClassArray.h`);
- `m.RecoilReader().Pairs()`: the recoil telescope pairs of the entry, one per sector, the same ones the engine used (made once per entry), each with `E()`, `DE()` (raw), `sector`, `T()`; `Best(window)` makes them again with an E-dE time cut (`ClassRecoil.h`);
- `m.Cuts()[k]`: the recoil cuts (`name`, `spec`, `color`, `Sector(s)` the TCutG of sector s);
- `m.Arrays()[a]`: per array, `ref` / `reach` (indices into `m.ReactChannels()`), `useQ`, `q0`;
- `m.Cfg()`: config.jsonc.

### 4.3 Use a branch the engine does not read

Bind it in `OnAttach`. It runs after every (re)open of the chain, because the reader is new each time.

```cpp
std::unique_ptr<TTreeReaderValue<ULong64_t>> evID;
void OnAttach(ClassMonitor & m){ evID.reset(new TTreeReaderValue<ULong64_t>(m.Reader(), "evID")); }
void OnEvent(ClassMonitor & m){ ULong64_t id = **evID; /* ... */ }
```

### 4.4 Make your own canvas

Write a function in `working/Monitor.C`. ROOT loads every function in the file, so **you can call it at the ROOT prompt** like `raw()` or `ez()`:

```cpp
void mine(){
  TCanvas * c = new TCanvas("cMine", "my plots", 900, 400);
  c->Divide(3, 1);
  c->cd(1); hGoodPerDet->Draw();
  c->cd(2); hExZ->Draw("colz");
  c->cd(3); gMonitor->Find("heCal_z_0")->Draw("colz");     // a standard histogram, by name
}
```

then type `root [1] mine()`. Online refills redraw it on their own (same histogram objects).

Two optional extras:
- **include it in batch PNGs:** call it from the `OnDraw` hook (`void OnDraw(ClassMonitor & m){ mine(); }`, set as `s.onDraw` in `Monitor()`); the engine calls it with the standard canvases, before the PNGs are written.
- **open it at start:** in `Monitor()`, after `StartMonitor(...)`, add `if( gMonitor && !gMonitor->Batch() ) mine();`

A worked example is in Monitor.C: the recoil rate vs time per recoil ID (`hRdtRate<ID>`, `hRdtRateAll`, in Hz), created in `OnCreateHistograms` (one per recoil detector of Mapping.h: `monDetail::MappingNDet("recoil")`), binned in `OnAttach`, filled in `OnEvent`, drawn by `rdtRate()`. Its time axis is the engine's: `m.TimeSec(t)` (a timestamp of the current entry → seconds, the chained runs laid end to end), `m.DurationSec()`, and `m.Spans()` (per file: run, first / last timestamp, start on the axis).

### 4.5 Standard histograms, by name

For `gMonitor->Find("name")` (or `m.Find` in a hook):
- `_N` is the array's index in config.jsonc (`_0`, `_1`);
- `ID` is the detector ID;
- `kK` is recoil cut K;
- `Ex` or `Q`: whichever the array shows.

| name | what |
|---|---|
| `he_ID_N`, `hxf_ID_N`, `hxn_ID_N` | raw e / xf / xn vs ID |
| `heID_N`, `hxfID_N`, `hxnID_N` | raw e / xf / xn of one detector (e.g. `he7_0`) |
| `hxf_xnID_N`, `he_xsID_N` | raw xf vs xn; e vs xf+xn |
| `hxfCal_xnCalID_N`, `he_xsCalID_N` | the same, corrected |
| `he_xID_N`, `heCalID_N` | e vs raw x; calibrated e |
| `heCal_ID_N`, `heCal_z_N`, `heCal_zGC_N` | E vs ID; E vs z; E vs z in the main cut |
| `htDiff_N`, `htDiffg_N` | t_recoil − t_e, all / in a recoil cut |
| `hArrayMulti_N` | array multiplicity |
| `hrdtI`, `hrdt_ID`, `hrdtMulti` | recoil single ID I; recoil vs ID; multiplicity |
| `hrdt2DS`, `hrdt2DgS` | recoil dE vs E of sector S; the same in time with an array hit |
| `hEx_kK_N` (or `hQ_kK_N`) | Ex (or Q) in recoil cut K |
| `hEx_ThetaCM_N`, `hExiID_N`, `hEx_xCalID_N` | main cut: Ex vs θCM; Ex of one detector; Ex vs x (`hQ…` in Q) |

`TBrowser b` on `root_data/mon_runXXX.root` lists them all, yours included.

### 4.6 Change a standard canvas (`Plot()`, `raw()`, `ez()`, …)

These live in `armory/ClassMonitor.h` (functions `Plot`, `Raw`, `Cal`, `EZ`, `RDT`, `Excite`). Changing them changes them **for every experiment branch**, and the library is recompiled (about 30 s, done for you by the next `Solaris monitor`).

For something only this experiment needs, prefer your own canvas in Monitor.C (4.4).

### 4.7 Heavy code in a hook

Hooks run interpreted (cling JIT, unoptimised). That is fine for a few fills per hit. If a hook does real work per event (fits, loops over traces), run with ACLiC so Monitor.C is compiled too. Each edit then costs about 30 s of compiling:

```
cd working && root -l 'Monitor.C+("42-60", "eTag=228Th")'
```

## 5. At the ROOT prompt

| command | what |
|---|---|
| `Plot()` | the overview: E-z, E-z gated, t_recoil − t_e, Ex (per array) |
| `raw(isLog, array)` | raw e, xf, xn vs ID and per detector; xf vs xn; e vs xf+xn |
| `cal(array)` | e vs x; corrected xf+xn; calibrated e per detector; E vs ID |
| `ez(array)` | E vs z, all and recoil-gated |
| `rdt(isLog)` | recoil dE vs E per sector (with the cuts drawn), gated, vs ID, singles |
| `excite(array)` | Ex (or Q) of every cut overlaid; main cut: vs θCM, per detector, vs x |
| `Process()` | refill (e.g. after the gen file grew) |
| `StopOnline()` | stop the online refill |
| your functions | anything you defined in Monitor.C, e.g. `mine()` |

Recoil cuts: `Solaris rdtcut 21 --cut 17N` (or the panel's "Recoil cuts" button) draws one cut per
telescope, saves them to `working/rdtCuts.root` and sets `monitor.recoilCuts["17N"]` in analysis.jsonc. By hand: draw one
on an `rdt()` pad (View → Toolbar, the scissors), `TFile f("cuts.root", "UPDATE"); cutg->Write("tight");`, and add
`"17N_tight": "cuts.root:tight"` to `recoilCuts` in analysis.jsonc (or in the panel).
