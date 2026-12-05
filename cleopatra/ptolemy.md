# cleopatra/ptolemy: the DWBA engine

`cleopatra/ptolemy` is the Fortran DWBA code **Ptolemy** (Stephen C. Pieper and collaborators, Argonne National Laboratory) as a prebuilt binary. `Solaris dwba` runs it as `ptolemy < DWBA.in > DWBA.out`, between `InFileCreator` and `ExtractXSec`.

| | |
|---|---|
| file | `cleopatra/ptolemy`, 3,134,828 bytes, md5 `a91d21dad064e4788f8a073b8af71cd4` |
| type | ELF 32-bit i386, statically linked |
| version | banner "April 2007 version", "Computer: Intel Pentium, Redhat Linux" |
| compiler | Intel Fortran (runtime message catalog "V11.0-103 23-Dec-2008") |
| source | the Fortran source is in `~/Ptolemy_code/fortran` on the SOLARIS test station (build notes: `build/README.INTEL`); not in this repository |
| history | in digios since 2019-04-22 (`analysis/Cleopatra/ptolemy`, digios commit `1c7d542`); copied into SOLARIS_Analysis 2023-04-03 (commit `eb2d06e`). The same file is `~/Ptolemy_code/ptolemy`. |

## Running it

- **Linux:** runs directly. The kernel needs 32-bit (i386) support; `./initialSetup --check` reports if it cannot run.
- **macOS:** `cleopatra/ptolemy_mac` runs the same program in Docker (`docker run --platform linux/amd64 ... tehatanlgov/ptolemy`). `Solaris dwba` picks it on macOS.

## Tested by

`tests/dwba/run_tests.py` runs the whole chain on `tests/dwba/DWBA`: 32Si(d,p) × 4 levels and 32Si(d,3He) × 3 levels. It requires every `0TOTAL` to equal the stored values. The binary is deterministic (identical output on repeated runs), so the comparison is exact.

## Replacement under study: PtolemyCpp

PtolemyCpp (`https://github.com/goluckyryan/PtolemyCpp.git`) is a C++17 port: native on macOS and Linux, ~4× faster, source on record. The plan is to add it as a git submodule at `cleopatra/PtolemyCpp`.

On 2026-12-03 (PtolemyCpp `e0b3726`) it reproduced the (d,p) cases exactly, but:
- it differs for every reaction that uses the phiffer projectile wave function, i.e. (d,t), (d,3He), (·,α) and two-nucleon transfer: −33 % and −38 % in the tests;
- it computes only the last calculation of a multi-calculation `DWBA.in`;
- it does not echo the input lines that `ExtractXSec` reads.

Details and test decks: `~/Ptolemy_code/PtolemyCpp_SOLARIS_handoff.md`, `~/Ptolemy_code/solaris_cases/`. Until those are fixed, the binary stays.
