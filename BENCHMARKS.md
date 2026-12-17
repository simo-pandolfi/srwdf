# Benchmarks

Cost of one sample of the circuits of `srwdf::circuits`, of a parameter
change, and comparison with pywdf. Times depend on the machine: compare only
figures measured on the same one. Correctness is in `VALIDATION.md`.

## Method

**srwdf** (`benches/tick.rs`, criterion): for each circuit a block of 4096
samples of white noise (fixed seed, amplitude 1) goes through
`process_sample` into a preallocated buffer, at 44.1 kHz, in four cases:

| Case | What it measures |
|---|---|
| `tick` | one sample, no parameter change |
| `same_value` | a setter called before every sample with the value it already has: the change is detected, nothing is refreshed |
| `refresh_64` | the parameter alternates between two values every 64 samples: one refresh of the tree every 64 samples |
| `refresh_1` | the parameter alternates at every sample: one refresh per sample (a knob smoothed per sample) |
| `refresh_all_1` | all the parameters alternate together at every sample (circuits with more than one: `voltage_divider` R1 and R2, `rlc_filter` and `gated_resonator` frequency and Q, `tone_stack` bass, mid and treble) |

Parameters: `rc_lowpass`, `rc_ladder`, `passive_apf`: cutoff 1000 ↔ 1100;
`rlc_filter`, `gated_resonator` (gate on): frequency 1000 ↔ 1100 Hz;
`voltage_divider`: R1 100 kΩ ↔ 110 kΩ; `tone_stack`: bass 0.5 ↔ 0.6;
`diode_clipper` (input gain 20 dB): `VT` 45.3 ↔ 50 mV, which changes the
coefficients of the root, not the tree. Figures are the criterion median of
the block time divided by 4096, in ns per sample.

**pywdf** (`py_wrapper/tools/bench_pywdf.py`): the pywdf circuit (the example,
or the same circuit assembled on the pywdf library) and the `srwdf_py` class
process the same 1 s of white noise with `process_signal` (pywdf: a Python
loop over `process_sample`; `srwdf_py`: one call, the loop in Rust); minimum
of five runs (`time.perf_counter`).

**Single samples** (`benches/latency.rs`, no criterion): criterion reports
block medians, so the peak of the sample where a change is applied is
measured apart. For each circuit 200 000 samples are timed one by one with
`std::time::Instant`; every 64 samples all the parameters that change the
tree take a new value before the sample. Samples with and without a refresh
are reported separately (median, 99th percentile, maximum). The figures
include the cost of reading the clock (printed on the first line) and are
multiples of its resolution (smallest non-zero interval, second line; a
warning follows when it is above 50 ns). On Windows the resolution of
`Instant` is 100 ns, so only the 99th percentile and the maximum are
meaningful there. The maximum includes interrupts and scheduling of the
operating system.

No allocation: `tests/no_alloc.rs` checks that the sample loop of every
circuit, with and without parameter changes, does not allocate.

## How to measure

```bash
# srwdf, default profile
cargo bench --features circuits --bench tick
# srwdf, one codegen unit and fat LTO (profile of the benchmark only)
CARGO_PROFILE_BENCH_CODEGEN_UNITS=1 CARGO_PROFILE_BENCH_LTO=fat cargo bench --features circuits --bench tick
# single samples, with a change of all parameters every 64 samples
cargo bench --features circuits --bench latency
# pywdf and srwdf_py (from py_wrapper/, after maturin develop --release)
python -m tools.bench_pywdf --pywdf PATH
```

On Windows (PowerShell) set the variables with
`$env:CARGO_PROFILE_BENCH_CODEGEN_UNITS="1"; $env:CARGO_PROFILE_BENCH_LTO="fat"`
and remove them afterwards (`Remove-Item Env:CARGO_PROFILE_BENCH_*`).
criterion writes its reports to `target/criterion/`.

## Profile of the final binary

A tree is generic and is compiled in the crate that builds it, so the
release profile of the final binary (plugin, application) is what counts;
profiles in the `Cargo.toml` of srwdf apply only to its own tests and
benchmarks. The per-sample methods of adaptors, roots and circuits are
`#[inline]`: without the attribute, under the default profile (16 codegen
units) an instance of a generic function is emitted in one unit and called
from the others, and the per-sample path of a tree is not inlined.
`codegen-units = 1` or `lto = "fat"` in the final binary are optional.

## Results

### Reference machine

Intel Core i5-7200U (2 cores), Windows 10; Rust 1.100.1; Python 3.14.3,
NumPy 2.5.5; pywdf-ref `33ec360`; 2026-12-17.

srwdf, default profile (ns per sample):

| Circuit | `tick` | `same_value` | `refresh_64` | `refresh_1` | `refresh_all_1` |
|---|---|---|---|---|---|
| `rc_lowpass` | 11.9 | 12.2 | 12.0 | 13.6 | — |
| `voltage_divider` | 4.8 | 5.1 | 5.1 | 8.9 | 8.9 |
| `rc_ladder` | 23.6 | 24.2 | 24.7 | 51.9 | — |
| `rlc_filter` | 17.7 | 17.6 | 18.5 | 42.2 | 58.7 |
| `tone_stack` | 37.7 | 37.4 | 40.0 | 173.1 | 178.4 |
| `diode_clipper` | 67.2 | 66.5 | 68.8 | 72.2 | — |
| `gated_resonator` | 20.3 | 20.3 | 21.3 | 63.8 | 64.1 |
| `passive_apf` | 16.8 | 16.3 | 17.0 | 69.9 | — |

Single samples, default profile, all parameters changed every 64 samples
(ns; the resolution of the clock is 100 ns, so the medians are not
meaningful):

| Circuit | median | p99 | max | median (refresh) | p99 (refresh) | max (refresh) |
|---|---|---|---|---|---|---|
| `rc_lowpass` | 0 | 100 | 15400 | 100 | 100 | 400 |
| `voltage_divider` | 0 | 100 | 32300 | 100 | 100 | 100 |
| `rc_ladder` | 100 | 100 | 27700 | 100 | 200 | 400 |
| `rlc_filter` | 100 | 100 | 32000 | 100 | 200 | 400 |
| `tone_stack` | 100 | 100 | 38800 | 200 | 300 | 900 |
| `diode_clipper` | 100 | 200 | 32600 | 100 | 200 | 300 |
| `gated_resonator` | 100 | 100 | 31800 | 100 | 200 | 600 |
| `passive_apf` | 100 | 100 | 3500 | 100 | 200 | 25800 |

pywdf and srwdf from Python (`process_signal`, per sample):

| Circuit | pywdf (µs) | `srwdf_py` (ns) | ratio |
|---|---|---|---|
| `rc_lowpass` | 2.63 | 11.6 | 228 |
| `voltage_divider` | 2.66 | 4.5 | 594 |
| `rc_ladder` | 5.58 | 23.9 | 234 |
| `rlc_filter` | 4.97 | 18.1 | 275 |
| `tone_stack` | 51.64 | 37.2 | 1386 |
| `diode_clipper` | 6.64 | 61.3 | 108 |
| `gated_resonator` | 5.42 | 20.3 | 267 |
| `passive_apf` | 33.89 | 15.6 | 2174 |

Notes:

- At 48 kHz a sample lasts 20.8 µs: the slowest case, `tone_stack` with its
  three controls changed at every sample, takes less than 1 % of it.
- `refresh_1 − tick` is the cost of one change: a few ns for the smallest
  trees, about 55 ns for `passive_apf` (5 × 5 matrix), about 135 ns for
  `tone_stack` (6 × 6 matrix).
- Changing all the controls of `tone_stack` in the same sample costs about as
  much as changing one: the tree is refreshed once per sample, whatever the
  number of changed leaves.
- A setter called with the value it already has returns at once
  (`same_value`), so a control can be passed to the circuit at every sample.
- The gate of `gated_resonator` changes no impedance: toggling it
  triggers no refresh.
- The maxima of tens of µs appear also in the samples without a refresh: they
  are interrupts and scheduling of the operating system, not the code.

### Linux VM (indicative)

Intel Xeon @ 2.10 GHz, 2 virtual cores, shared machine, Linux; Rust 1.97.0;
Python 3.13.18, NumPy 2.5.3; pywdf-ref `33ec360`; 2026-12-17. Repeated runs
may differ by 10–30 %: the figures show orders of magnitude, not small
differences.

srwdf, default profile (ns per sample):

| Circuit | `tick` | `same_value` | `refresh_64` | `refresh_1` | `refresh_all_1` |
|---|---|---|---|---|---|
| `rc_lowpass` | 7.4 | 7.1 | 7.0 | 7.7 | — |
| `voltage_divider` | 2.3 | 3.1 | 2.5 | 5.3 | 5.8 |
| `rc_ladder` | 13.7 | 14.6 | 15.4 | 33.5 | — |
| `rlc_filter` | 10.6 | 10.2 | 11.1 | 28.0 | 41.8 |
| `tone_stack` | 22.9 | 24.4 | 24.8 | 102.7 | 104.5 |
| `diode_clipper` | 44.6 | 45.6 | 46.0 | 44.5 | — |
| `gated_resonator` | 11.9 | 12.4 | 13.6 | 36.1 | 42.8 |
| `passive_apf` | 11.1 | 10.7 | 11.6 | 46.9 | — |

Single samples, default profile, all parameters changed every 64 samples
(ns, clock reading included: 20 ns):

| Circuit | median | p99 | max | median (refresh) | p99 (refresh) | max (refresh) |
|---|---|---|---|---|---|---|
| `rc_lowpass` | 26 | 27 | 92180 | 44 | 55 | 5548 |
| `voltage_divider` | 24 | 25 | 29290 | 35 | 48 | 138 |
| `rc_ladder` | 30 | 35 | 80912 | 85 | 109 | 612 |
| `rlc_filter` | 28 | 37 | 116341 | 98 | 153 | 506032 |
| `tone_stack` | 52 | 72 | 42029 | 171 | 364 | 19352 |
| `diode_clipper` | 75 | 95 | 215897 | 104 | 179 | 11621 |
| `gated_resonator` | 37 | 47 | 39790 | 122 | 271 | 5759 |
| `passive_apf` | 38 | 53 | 47249 | 106 | 161 | 73339 |

pywdf and srwdf from Python (`process_signal`, per sample):

| Circuit | pywdf (µs) | `srwdf_py` (ns) | ratio |
|---|---|---|---|
| `rc_lowpass` | 0.83 | 7.4 | 112 |
| `voltage_divider` | 0.64 | 2.5 | 254 |
| `rc_ladder` | 1.48 | 16.4 | 90 |
| `rlc_filter` | 1.20 | 11.7 | 102 |
| `tone_stack` | 13.98 | 19.3 | 724 |
| `diode_clipper` | 1.67 | 39.0 | 43 |
| `gated_resonator` | 1.39 | 12.5 | 111 |
| `passive_apf` | 7.97 | 12.3 | 651 |
