# Solaris / SolSim code audit

Date: 2026-12-07

Reviewed revision: `1a5e558`

Scope: [Solaris CLI](armory/Solaris), the GUI and orchestration paths in [solsim.py](cleopatra/solsim.py), and [simrun.py](cleopatra/simrun.py). Relevant coverage was inspected in [GUI tests](tests/solsim/run_tests.py). This is not an audit of the C++ Monte Carlo implementation or a verification of the physics formulas.

## Summary

The largest opportunities are **reliable cancellation and state handling**, **keeping expensive computation off the GUI thread**, and **bounded-memory result plotting**. Small syntax/style changes should come later.

Good existing decisions worth preserving:

- Physics, configuration validation and orchestration are already separated into shared modules rather than reimplemented in GUI callbacks.
- External calculations use `QProcess`, with live output and a bounded log document.
- Several tabs debounce updates and defer plotting while hidden.
- Result branches load lazily; stopping/range tables are cached.
- Setup saves use replacement rather than truncating the destination directly.
- Existing headless GUI tests exercise substantial functionality.

The initial audit changed no application code. **Follow-up: A1, A2, the narrowed A3, A4 and A5 are fixed**, with focused headless regression coverage described below. Other findings remain recommendations; no speedup percentages are claimed.

## Priority overview

| ID | Priority | Finding | Evidence |
|---|---|---|---|
| A1 | High — fixed | Stop now cancels the owned calculation group without blocking Qt | Seven headless regression tests passed on Linux |
| A2 | High — fixed | Stale IAEA callbacks are rejected using design generation and reaction identity | Seven no-network callback regression tests passed |
| A3 | Low — fixed | Clear unavailable results, handle plotting edge cases and close files on reload | Six focused result tests passed |
| A4 | Medium — fixed | Clear invalid Setup state; validate and run the selected saved/in-memory configuration | Nine focused headless regression tests passed |
| A5 | Medium — fixed | App-owned workers, GUI-thread result delivery and asynchronous shutdown | Nine focused lifecycle tests passed |
| P1 | Medium | Result arrays and histogram temporaries scale with total event count | Static memory analysis |
| P2 | Medium | Display-only changes trigger physics recomputation | Instrumented; limited timing |
| P3 | Medium — fixed with A4 | Explicit validation now stops its pending debounce callback | Focused Setup regression passed |
| A6 | Medium | Simulation temporary configuration has collision and cleanup problems | Cleanup failure reproduced |
| M1 | Low | Global numerical settings, large GUI module and duplicated policies complicate maintenance | Static / runtime settings check |

“High” denotes correctness, process-control or invalid-state risk, not a measured performance severity.

## Detailed findings

### A1 — Stop should cancel the actual calculation, not only its wrapper

**Locations:** [solsim.py](cleopatra/solsim.py), `ProcessLog.stop`, lines 479–483; `solaris_cmd`, line 511; `MainWindow.closeEvent`, lines 5831–5844. [simrun.py](cleopatra/simrun.py), `_run` and `run_dwba`.

The GUI starts a Python CLI process. That wrapper launches `make`, `SimTransfer` or `ptolemy` through `subprocess.run`. `ProcessLog.stop()` sends terminate/kill only to its `QProcess`; the inspected orchestration contains no explicit descendant cancellation or forwarding. On Linux, terminating a parent does not by itself guarantee termination of its children. A calculation can therefore outlive the apparent stop and continue consuming CPU or writing output.

The same method calls `waitForFinished(2000)` on the GUI thread, potentially freezing the interface for two seconds per process during cancellation.

**Recommendation:** introduce an explicitly owned run lifecycle. Either forward cancellation through the wrapper and wait for its child, or launch each run in an isolated process group/session and cancel only that owned group. Use asynchronous grace-period timers and reap children before reporting completion. Provide an appropriate platform-specific implementation rather than assuming Unix process groups everywhere.

**Fix verified on 2026-12-09:** [runprocess.py](cleopatra/runprocess.py) supervises each GUI command in its own POSIX session/process group. Stop closes the supervisor's control pipe; it sends TERM to that owned group, allows a two-second grace period, then sends KILL to survivors. All polling/waiting occurs outside Qt. On Linux the supervisor is a child subreaper, so orphaned descendants are adopted and reaped before completion. It also cleans up descendants if the CLI wrapper exits prematurely. Normal output, working directory, environment and exit codes remain forwarded; a cancelled run cannot trigger the DWBA-to-simulation success chain.

[ProcessLog and MainWindow](cleopatra/solsim.py) handle Stop during process startup, repeated Stop, restart, and deferred window closure. Closing waits asynchronously for both active runs after save prompts succeed; cancelling a save leaves the runs alone. No GUI-thread `waitForFinished` remains in Stop.

**Regression coverage:** [test_process.py](tests/solsim/test_process.py) passed seven headless tests on Linux: wrapper/child/grandchild termination and reaping (children ignore TERM), no further output writes, Qt heartbeat responsiveness, isolation from a concurrent run, premature wrapper exit, startup cancellation/restart, normal and missing-command completion, cancellation despite a zero exit, supervisor launch failure, and window closure with two runs/save cancellation.

```bash
.venv/bin/python -m unittest discover -s tests/solsim -p test_process.py -v
```

**Platform scope:** POSIX process groups support the project's Linux/macOS targets without raising its PyQt6 minimum. Linux orphan adoption is explicit; macOS relies on the OS to reap reparented descendants and has not been runtime-tested here. Unsupported non-POSIX platforms fail before launching a calculation rather than falling back to wrapper-only cancellation. Descendants that deliberately detach into another session are outside this process-group contract; the inspected calculation chain does not do so. The full ROOT integration suite was not run.

### A2 — Associate asynchronous IAEA results with stable reaction identity

**Locations:** [solsim.py](cleopatra/solsim.py), `_load_iaea`, lines 2058–2076; `_iaea_done`, lines 2078–2097; `set_config`, line 2100.

The request captures a reaction index `i`, but completion accesses the current `self.dcfg.reactions[i]`. The user can change the design or load a configuration while the request is pending. A deleted reaction can make the index invalid; a replaced/reordered reaction can receive levels belonging to another nucleus.

**Observed:** calling the completion path with an index no longer present in the current configuration raises `IndexError: list index out of range`. This directly exercises the stale callback case without network access; it is not a timing-based network reproduction.

**Recommendation:** capture a design generation and stable reaction/nucleus identity when submitting the request. Discard stale responses or explicitly ask whether to apply them to the original matching reaction. Index bounds alone do not protect against writing into a different reaction.

**Fix verified:** each request captures the design generation, original reaction object, index and heavy-nucleus A/Z. Completion rejects stale results before indexing or merging levels, restores the loading button and asks the user to load again. Invalid edits also advance the generation even when plots retain the last valid configuration. Following a replacement Setup configuration or resetting the design invalidates pending results; merely selecting another reaction does not. Overlapping requests and duplicate callbacks are ignored.

**Regression coverage:** [test_iaea.py](tests/solsim/test_iaea.py) passed seven headless tests using delayed fake workers, without network access: reaction deletion/reordering, same-nucleus replacement, in-place nucleus mutation, configuration replacement/reset, invalid edits and recovery, original-target merging after selection changes, error handling, overlapping requests and obsolete callbacks. All 14 focused A1/A2 tests passed together; editor diagnostics and whitespace checks were clean.

```bash
.venv/bin/python -m unittest discover -s tests/solsim -p 'test_*.py' -v
```

Live IAEA networking and full ROOT integration were not exercised. Background-worker shutdown/lifetime concerns are addressed separately under A5.

### A3 — Basic result-display error handling (low priority, fixed)

**Locations:** [solsim.py](cleopatra/solsim.py), `SimResultTab.load`, `get`, `redraw`, `_context`, `_clear_result`, and `MainWindow.closeEvent`.

**Scope clarified:** Sim Result displays simulation-generated `transfer.root`; after simulation code changes, regenerate the output. This is not a general-purpose ROOT viewer. Strict schema/array-length validation and transactional preservation of an old result are unnecessary for this workflow, particularly when Simulation overwrites the same file. The original high-priority transactional recommendation is superseded by this smaller robustness fix.

**Fix:** loading clears the previous display and closes its file first. Open/initial-read failures clear partial state and show an inline error with regeneration/reload guidance. The attempted path remains available for Reload. Lazy branch-read failures during gate evaluation, context calculation or pad drawing also clear the unavailable result and close the file. Ordinary gate syntax errors remain correctable without reloading, and ordinary pad-specific plotting errors remain isolated to that pad.

Automatic angle ranges now exclude nonfinite values and retain the existing fallback for empty selections; energy-curve range calculations exclude nonfinite energies. Normal finite-data plotting and lazy loading remain unchanged. The file owner is explicitly retained for lazy reads and closed on reload, failure or accepted application shutdown.

**Regression coverage:** [test_result.py](tests/solsim/test_result.py) passed six headless tests using small temporary ROOT TTrees written/read with uproot plus injected read failures: normal display/reload/recovery, failed initial reads, gate/context/pad lazy-read failures, empty/nonfinite selections, correctable gate/pad errors, and idle-window shutdown. The existing [process tests](tests/solsim/test_process.py) also verify cleanup after deferred shutdown and no cleanup when saving is cancelled. All 20 focused A1–A3 tests passed; editor diagnostics and whitespace checks were clean.

```bash
.venv/bin/python -m unittest discover -s tests/solsim -p 'test_*.py' -v
```

No ROOT executable or full Simulation integration run was used. This does not add snapshotting or concurrent-overwrite protection for an output file while Simulation is still writing it.

### A4 — Clear invalid Setup state and validate the current editor before actions

**Locations:** [solsim.py](cleopatra/solsim.py), `SetupTab.validate`, lines 640–660; `SimulateTab.run`, lines 2825–2833.

After a previously valid configuration, a rule error emits `config_changed(None, raw)` but leaves `self.cfg` pointing at the old valid object. For a syntactically valid but semantically invalid edit, `self.raw` also remains non-null. Consequently the simulation action's `cfg is None or raw is None` check does not reliably represent the editor's validity.

The CLI validates the saved file again, so this is **not evidence that an invalid configuration reaches SimTransfer**. It can nevertheless permit stale GUI matching/preflight work and give inconsistent feedback. Actions triggered before the 400 ms debounce fires also need a deliberate validation boundary.

**Observed:** replacing `"B_T"` with `"B_TT"` produces an error label while `setup.cfg is original_cfg` remains true.

**Recommendation:** clear current-valid state before validation, and store any last-good configuration separately for tabs that intentionally retain it. Before Run/Write, validate the exact editor revision that the action will use. Make saved-file versus unsaved-editor semantics explicit, especially after choosing Discard.

**Fix verified:** validation clears current `cfg`/`raw` before parsing, clears the tree on syntax errors, and stops the pending debounce callback. Rule failures retain only the parsed raw data, not an old valid configuration. Run validates synchronously; configuration-writing actions also check current Setup validity.

When Setup has unsaved changes, Run offers **Save and run**, **Run from memory**, **Run saved file**, and **Cancel**. Save validates and saves first; memory runs the editor without saving; saved-file mode validates the file on disk while leaving the editor untouched. DWBA matching and configuration decisions use that selected configuration, not stale Setup state. Memory-mode DWBA adjustments stay run-only; saved-file mode refuses decisions requiring configuration changes.

The selected text is held through any DWBA calculation and launched through a unique temporary snapshot beside the original config, preserving relative paths. Completion/failure removes that snapshot and its CLI event-override file; cleanup errors are logged. Plain Setup Save remains available even for invalid text.

**Regression coverage:** [test_setup.py](tests/solsim/test_setup.py) passed nine headless tests covering syntax/rule errors and recovery, immediate Run, all three source choices, invalid disk versus invalid editor, Cancel/save/snapshot failures, selection surviving Setup changes during DWBA, selected-config matching and run-only edits, write guards, popup choices, and temporary-file cleanup. All **29 focused A1–A4 tests passed** together. Editor diagnostics and whitespace checks were clean. Calculations were mocked for these A4 tests; no full ROOT/Simulation integration run was performed.

### A5 — Background-job ownership and Qt thread affinity (fixed)

**Locations:** [solsim.py](cleopatra/solsim.py), `Worker`, `OptimizeTab.run`/`_poll`, IAEA loading callbacks, `IaeaChannelsDialog.done`, and `MainWindow.closeEvent`.

**Original finding:** optimization read a spinbox in its Python background thread. IAEA QThreads belonged to transient widgets, and window shutdown coordinated subprocesses but not threads.

**Fix:** optimization captures its problem, ranges and position step on the GUI thread before launching. Configuration changes cooperatively cancel an active search and discard its obsolete result. Accepted shutdown also cancels the search and suppresses selection/refinement of its result.

IAEA workers now belong to the application, with an active registry and explicit owner/window association. Results are delivered from a GUI-thread slot only after the worker thread exits; completion releases references and schedules deletion. Destroying an owner or closing the channel dialog suppresses late results without destroying a running QThread. Duplicate dialog loads are rejected. Sequential level loads retain the newly started worker while disposing of the previous one.

After confirmation and successful save prompts, window closure disables controls, cancels owned work and polls asynchronously until threads and subprocesses finish. Cancelled save prompts leave jobs running. Shutdown prevents further level-load chains; it does not block Qt with thread waits or forcibly terminate threads. The existing IAEA 10-second socket timeout remains in use. An already-blocked request is allowed to return; shutdown can also include provider-lock/rate-limit delays, so this is not a strict ten-second total shutdown deadline. A cancelled channel lookup skips its second nucleus request when possible.

**Regression coverage:** [test_workers.py](tests/solsim/test_workers.py) passed nine headless tests with real threads and delayed fake work: GUI-thread delivery after exit, repeated success/error disposal, owner destruction, responsive deferred window closure and cancelled save, dialog dismissal/duplicate requests, sequential Levels loading and shutdown suppression, optimization input capture, cooperative shutdown, and stale optimization-result rejection. All **38 focused A1–A5 tests passed** together; editor diagnostics and whitespace checks were clean. No live IAEA networking or full ROOT/Simulation integration was exercised.

### P1 — Bound result memory and reuse histogram work

**Locations:** [solsim.py](cleopatra/solsim.py), `SimResultTab.get`, lines 4190–4196; `_h2`, lines 4290–4302; resolution budget around line 4440; hit statistics around lines 4236 and 4452; `fit_levels`, line 4059.

Each requested branch is loaded for the complete tree and retained in `self.data`. Each 2D pad creates finite masks and selected-array copies. Resolution-budget subtraction happens before selection. Reaction changes repeat full-array scanning and histogram construction.

For scale, 20 resident float64 branches at 10 million events require roughly **1.6 GB just for branch values**. Boolean masks, selected copies, decompression caches and plotting objects add overhead. This is an illustrative allocation calculation, not measured SolSim peak memory.

**Recommendation, in increasing complexity:**

1. Collect the union of branches needed by the gate, context and visible pads; read missing branches together.
2. Compute selected arithmetic on selected values, and reuse hit-code counts and histogram counts/edges.
3. Use explicit cache keys/invalidation for file identity, reaction, gate, binning and ranges. Avoid an unbounded cache across gate combinations.
4. For large files, aggregate exact histograms over bounded `uproot.iterate` chunks off the GUI thread; render precomputed counts on the GUI thread.

Automatic ranges may need a preliminary reduction pass. Preserve pad-specific behavior: hit-code plots use all events of a reaction rather than the gated subset. Do not silently sample events or alter fit weighting/bin edges to improve speed.

**Validation:** histogram/count and fit equivalence against current output, including empty gates, multiple reactions and optional branches; compare peak RSS and load/redraw latency on representative event sizes.

### P2 — Separate computation from rendering, then cache by physical inputs

**Locations:** [solsim.py](cleopatra/solsim.py), `KinematicsTab.redraw`, line 2192; `OptimizeTab.find_elum`, lines 1372–1427; `ElasticTab.redraw`, line 5280; `RecoilTab` axis wiring at lines 5538–5541 and `redraw`, line 5670.

Recoil axis selection calls the same redraw path as thickness/physics changes, and redraw unconditionally recomputes all bands. Kinematics rebuilds its figure, curves and tables on each redraw. Elastic redraw computes the scan synchronously. The ELUM position search manually pumps events between synchronous computations, which still leaves each computation blocking and complicates reentrancy.

**Observed:** instrumenting `RecoilTab.compute` recorded a call for each of the two x-axis display modes, confirming that a display-only change triggers computation.

**Limited timing:** with the first reaction of [the simulation fixture](tests/sim/config.jsonc), three warm Kinematics redraw calls took **47.4, 48.4 and 50.6 ms** on this host (median 48.4 ms). Deferred canvas drawing was excluded. This is not a production benchmark or proof that physics calculation dominates rendering.

**Recommendation:** maintain separate computation-dirty and presentation-dirty state. Cache recoil bands and elastic/kinematics results by all relevant physical inputs. Move demonstrably expensive pure computation into owned workers, returning arrays/data rather than Matplotlib objects. Keep Qt and Matplotlib updates on the GUI thread. Reuse artists where profiling shows figure reconstruction is material.

**Regression checks:** changing axis/labels must not call the physics solver; changing thickness, energy, reaction, target, field or geometry must invalidate the appropriate cache. Compare numerical arrays before and after caching.

### P3 — Avoid duplicate validation and downstream fan-out

**Locations:** [solsim.py](cleopatra/solsim.py), Setup timer at lines 569–571, `load` at line 576, `validate` at line 640 and `MainWindow._config_changed` at line 5804.

Setting editor text schedules validation, and several paths then validate synchronously. The explicit call does not stop the pending timer, so the same content can later be parsed, its tree rebuilt and all tabs notified again.

**Observed:** after `setPlainText(...)` followed by `validate()`, `timer.isActive()` is still true.

**Recommendation:** stop the debounce timer at explicit validation, and optionally track validated document revisions to avoid duplicate work. For larger configurations, separate validation from tree rebuilding and emit only meaningful state changes. Do not suppress path changes or invalidate intentional last-good behavior accidentally.

**Follow-up with A4:** explicit validation now stops the pending timer; the focused Setup test verifies it is inactive. Revision-based deduplication and broader tree/recompute optimization remain optional recommendations.

### A6 — Give each simulation a unique temporary configuration and complete cleanup

**Location:** [simrun.py](cleopatra/simrun.py), event override creation and scattering preflight in `run_sim`, approximately lines 134–171.

Every event override uses the same `.<stem>.solaris-sim.jsonc` path in the configuration directory. Simultaneous runs can overwrite or remove each other's input, even if their output filenames differ.

The scattering-table check occurs after creating this file but before entering the cleanup `try/finally`. A failed preflight therefore leaves the temporary file behind.

**Observed:** a temporary-directory probe with mocked missing stopping-table status raised the expected `RunError` and left `.config.solaris-sim.jsonc` present. No simulation or build was launched; the probe directory was automatically removed.

**Recommendation:** complete preflight first where possible, create a unique temporary file in the same directory to preserve relative-path semantics, and cover its entire lifetime with cleanup. Treat output-file collisions separately; unique input files do not make a shared output path safe.

**Regression checks:** preflight, build and child-process failures; two overlapping runs with distinct event counts and output paths.

**A4 scope note:** GUI runs now use unique input snapshots and remove their derived event-override files on completion. The direct CLI path described here remains unchanged and still needs the A6 fix.

### M1 — Improve maintainability after fixing behavior

**Locations:** [solsim.py](cleopatra/solsim.py), module initialization at lines 52–81 and the 5,869-line module overall; [Solaris](armory/Solaris), eager shared-module imports at lines 34–39 and dependency error reporting in `cmd_solsim`.

- Replace module-wide `np.seterr(all="ignore")` with narrow `np.errstate` scopes for expected singularities. Importing SolSim currently changes all four NumPy error categories to `ignore` in the importing thread; this was checked at runtime. Unexpected invalid operations should remain diagnosable.
- Incrementally extract shared widgets/process handling, result data/histogram logic and individual tabs. Preserve public entry points while moving code; avoid a large rewrite that changes behavior and layout simultaneously.
- Centralize save policy. Setup uses a fixed `.tmp` name, and several tab write actions ignore the return value of `setup.save()` before updating their state. Keep failed writes visibly unsaved; use unique atomic-save staging where concurrent instances are possible.
- Defer CLI-only dependencies until their command handler when practical. `help` and completion currently import shared modules they do not all need. Measure startup before prioritizing this; startup cost was not benchmarked.
- Make missing-dependency messages name the actual missing module. `cmd_solsim` currently labels any import failure as a PyQt6/matplotlib installation problem, even when the missing dependency differs or the import failure is internal.

Pylance reported **no error/warning diagnostics** for the inspected GUI file under the current workspace configuration; it reported 17 unused-symbol hints. These hints are low priority and this result is not a strict-type-check or correctness guarantee.

## Suggested implementation order

1. Fix cancellation ownership, stale callback handling, result-load transactions and current-valid config state.
2. Fix temporary-file lifetime and worker shutdown; add focused regression cases alongside the existing GUI/orchestration tests.
3. Remove duplicate validation and display-only recomputation; verify cache invalidation and unchanged scientific output.
4. Benchmark representative result files before implementing chunked histogram processing or extensive artist reuse.
5. Extract modules and clean up diagnostics in small behavior-preserving changes.

For performance comparisons, record event count, reactions/levels, requested pads, gate selectivity, cold versus warm caches, dependency versions, peak RSS and GUI heartbeat delay. Report computation and rendering time separately.

## Verification and limitations

Executed with the repository virtual environment, Python 3.14.4, using headless Qt (`QT_QPA_PLATFORM=offscreen`):

- Current-config retention after a semantic error: reproduced.
- Stale IAEA reaction-index completion: `IndexError` reproduced with a constructed callback.
- Duplicate validation timer remaining active: reproduced.
- Recoil display-mode recomputation: instrumented with a replacement computation function.
- Three warm Kinematics redraw timings: recorded above.
- Temporary configuration left after missing-table preflight: reproduced with mocked status in a temporary directory.
- Import-time NumPy error settings: inspected.
- Pylance diagnostics for the GUI: inspected.

The existing full GUI/ROOT integration suite was **not run**. No production ROOT-file memory benchmark, live network request, shutdown stress test, or full numerical equivalence study was performed. Process-tree cancellation and controlled window shutdown were subsequently tested for the A1 fix described above. Other static findings and proposed tests must not be read as completed runtime verification.

The initial audit added only this document. The A1 follow-up changes managed GUI process cancellation and shutdown; physics and simulation orchestration remain unchanged.
