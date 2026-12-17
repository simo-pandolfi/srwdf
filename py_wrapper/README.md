# py_wrapper

Python bindings (PyO3 + maturin) of the srwdf circuits, and the scripts that
compare them with pywdf. The results go into `VALIDATION.md` at the root of
the repository.

The bindings wrap the production circuits of `srwdf::circuits` (feature
`circuits`). The scripts use only the reference pywdf and srwdf through these
bindings: there are no Python ports or replicas of the DSP.

This folder is a standalone crate (`srwdf_py`): it is not in a workspace with
srwdf, it is excluded from the srwdf package and it is not built by the srwdf
CI.

| Python class (`srwdf_py`) | Wraps (`srwdf::circuits`) | Reference |
|---|---|---|
| `RcLowpass` | `RcLowpass` | pywdf `examples/rclowpass.py` (`RCLowPass`) |
| `VoltageDivider` | `VoltageDivider` | pywdf `examples/voltagedivider.py` (`VoltageDivider`) |
| `PassiveApf` | `PassiveApf` | pywdf `examples/passive_apf.py` (`PassiveAPF`, corrected: E12, E13) |
| `RcLadder` | `RcLadder` | assembled on the pywdf library |
| `RlcFilter` | `RlcFilter` | assembled on the pywdf library |
| `ToneStack` | `ToneStack` | assembled on the pywdf library |
| `DiodeClipper` | `DiodeClipper` | assembled on the pywdf library |
| `GatedResonator` | `GatedResonator` | assembled on the pywdf library |

"Assembled on the pywdf library": the comparison script builds the same
circuit from the elements and adaptors of `pywdf/core`, which do all the wave
processing.

Method names follow the pywdf `Circuit` class: `process_signal` and
`get_impulse_response` reset the circuit first, `process_sample` does not;
`process_block` processes an array without resetting. `get_impulse_response`
takes a number of samples (pywdf takes a duration in seconds). The classes of
the pywdf examples keep the setter names of pywdf (`set_cutoff`, `set_R1`, …).

The module also exposes `bass_taper(x)`, the taper of the bass control of
`ToneStack`, and `omega4(x)`, the Wright omega approximation of the
srwdf diode roots, applied to a `float64` array; `tools/omega4_accuracy.py`
uses it to measure its accuracy against `scipy.special.wrightomega`.

## Setup

Requirements: Rust toolchain, Python >= 3.11, a pywdf checkout
(`simo-pandolfi/pywdf-ref`, branch `fixes`).

From the `py_wrapper` folder:

```powershell
python -m venv .venv
.venv\Scripts\activate            # Linux / macOS: source .venv/bin/activate
pip install maturin numpy scipy matplotlib
maturin develop --release
```

`scipy` and `matplotlib` are imported by pywdf; `scipy` is also the
reference of `tools/omega4_accuracy.py`. Rebuild with
`maturin develop --release` after any change to srwdf or to `src/`.

## Running a comparison

Every script is a module of the `tools` package, run from the `py_wrapper`
folder:

```powershell
python -m tools.compare_rc_lowpass                      # pywdf from $PYWDF_REF or ..\..\pywdf-ref
python -m tools.compare_rc_lowpass --pywdf C:\path\to\pywdf-ref
python -m tools.compare_rc_lowpass --help
```

The pywdf checkout is chosen with `--pywdf`; the default is the `PYWDF_REF`
environment variable, then `pywdf-ref` next to the srwdf repository. The
scripts put `<checkout>/pywdf` at the front of `sys.path`, because the pywdf
examples import `core.wdf` directly.

To measure the original pywdf (`3a1dac9`), use a second checkout:

```powershell
git -C ..\..\pywdf-ref worktree add ..\pywdf-orig orig-3a1dac9
python -m tools.compare_rc_lowpass --pywdf ..\..\pywdf-orig --out results\rc_lowpass_orig
```

## Results

Each script prints its report and writes it to
`results/<example>/report.txt` (`--out` overrides the folder). The header
records the date, the command and the commits of pywdf and srwdf (with
`(local changes)` if a checkout differs from its commit, line endings
excluded). The last line is the row for `VALIDATION.md`. The exit status is 0
if every comparison is within its tolerance, 1 otherwise.

`results/` is not versioned: the outcome is recorded in `VALIDATION.md`.

## Generated scattering matrix

`python -m tools.gen_scatter [EXAMPLE ...]` regenerates
`src/circuits/scatter/passive_apf.rs` from the pywdf example (same `--pywdf`
option as the comparison scripts); `--check` only reports whether it is up to
date (exit status 1 if not). The source function and the SHA-256 of its text
are written in the header of the generated file. Rebuild the bindings after a
change.

## Measurements

`python -m tools.omega4_accuracy` is a measurement, not a comparison with a
tolerance: it writes `results/omega4/report.txt` (accuracy of `omega4` and its
effect on the diode clipper) and always exits with 0.

`python -m tools.bench_pywdf` times the pywdf circuits and the `srwdf_py`
classes on the same white noise (minimum of five runs) and writes
`results/bench_pywdf/report.txt` (table "pywdf" in `BENCHMARKS.md`). Times
depend on the machine.

## Layout

```
Cargo.toml                    standalone crate srwdf_py (cdylib)
src/
  lib.rs                      Python module srwdf_py
  circuits/
    mod.rs                    shared helpers (process_block)
    py_<circuit>.rs           one class per circuit
tools/
  bench_pywdf.py              time per sample of pywdf and srwdf_py
  compare_engine.py           pywdf loading, signals, metrics, report
  compare_<circuit>.py        one comparison per circuit
  gen_scatter.py              scattering matrix of passive_apf from the pywdf example
  omega4_accuracy.py          accuracy of omega4 and effect on the diode clipper
```
