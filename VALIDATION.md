# Validation

This document records how srwdf is validated, the intentional differences
from pywdf, and the outcome of every comparison.

## References

| Reference | Version | Use |
|---|---|---|
| pywdf (corrected) | [pywdf-ref](https://github.com/simo-pandolfi/pywdf-ref), branch `fixes`, `33ec360`: library corrections E2 `7911766`, E1 `412bb44`, E3 `7cdf940`; `passive_apf` example E12 and E13 `e4f5d25` | Numerical reference for srwdf |
| pywdf (original) | commit `3a1dac9` (2025-11-10), tag `orig-3a1dac9` in pywdf-ref | Measuring the effect of the corrections |
| Independent models | nodal analysis, transfer functions, Newton solution | Rust tests of every circuit |

pywdf-ref also corrects other pywdf examples (E4–E11), which are not part of
srwdf; the numbers of the corrections are the same as there.

## Method

Every circuit is compared in two ways.

1. **Against pywdf**, with the scripts in `py_wrapper/tools`, which use only
   the reference pywdf and srwdf through `py_wrapper`. For `rc_lowpass`,
   `voltage_divider` and `passive_apf` the reference is the pywdf example.
   The other circuits have no pywdf example: the script assembles the same
   tree from the elements and adaptors of the pywdf library, which do all the
   wave processing. Signals: impulse, white noise, sine, a sweep of every
   parameter and changes in the middle of a signal.
2. **Against a model independent of pywdf**, in the Rust tests.

The errors reported are the maximum absolute error and the RMS error.
Tolerance on the maximum: 1e-9 for the linear circuits, 1e-12 for
`diode_clipper`, where `exp` and `log` of NumPy and of the C library used by
Rust may differ in the last bit.

If a comparison fails: bisect from a minimal working case, adding one element
at a time. A confirmed bug becomes a regression test.

The scattering matrix of `passive_apf` (`src/circuits/scatter/`) is generated
by `tools/gen_scatter.py` from the impedance function of the pywdf example,
with the operations in the same order. That of `tone_stack` is written by
hand; its comparison script computes the reference matrix with another
method, from the incidence matrix of the network.

## Differences from pywdf

These are intentional, or corrections of errors in pywdf; they are not bugs.
The pywdf column describes the original `3a1dac9`.

| # | Topic | pywdf (`3a1dac9`) | srwdf |
|---|---|---|---|
| D1 | Impedance propagation | Every setter walks up the parent pointers and recomputes each ancestor immediately | Leaf flag + root mark; the root refreshes the tree in its `cycle()`. Same final matrices, recomputed once per refresh |
| D2 | Diode coefficients | Recomputed through the parent-pointer propagation | Recomputed automatically by the root's refresh |
| D3 | `OpenCircuit` / `ShortCircuit` | `OpenCircuit` `Rp = 0`, `G = 1e16` (bug, corrected as E3); `ShortCircuit` `Rp = 0`, `G = 1e16` (unchanged in `fixes`) | `OpenCircuit` `Rp = 1e15`; `ShortCircuit` `Rp = 1e-15` |
| D4 | `Switch` | Root element | Two types: `Switch`, adapted leaf (`b = 0`) switched between `1e-15` Ω and `1e15` Ω, like a resistor (`tests/switch_leaf.rs`); `RootSwitch`, root with the same reflection as pywdf |
| D5 | Arithmetic | NumPy (f64) | f64 throughout |
| D6 | R-type structure | Port list; the impedance function receives the adaptor and calls `set_S_matrix` | Port tuple, constant `N`; the `Scatter` provider receives the port resistances |
| D7 | N-port parallel adaptor | Not present (built as R-type) | O(N) scattering; rounding differs from `S·a` (~1e-15 relative) |
| D8 | `prepare(fs)` of `Capacitor`/`Inductor` | Changes the impedance and calls `reset()` | Impedance change only; `Circuit::set_sample_rate` resets the whole tree |
| D9 | Negative resistance | `Resistor` accepts any value | `Resistor` accepts only positive values, `NegativeResistor` only negative ones (checked in debug builds), so that a sign error is still caught; used by `circuits::PassiveApf` |
| E1 | `RootRTypeAdaptor` order (correction) | `compute()` scatters with the previous sample's waves: one-sample delay on source inputs, reactive ports read as `(a[n]+b[n+1])/2` | Standard order: collect, scatter, distribute. The order of pywdf comes from chowdsp_wdf, where it was corrected in `00cea86` (PR #30) |
| E2 | `RTypeAdaptor` up-port (correction) | Returns to the parent the up-port wave of the previous sample's scattering | Up-port row of `S·a` computed from the current waves (requires `S[UP][UP] = 0`). chowdsp_wdf had the same behaviour before `43bcd29` |
| E3 | `OpenCircuit` (correction) | `Rp = 0`, `G = 1e16`: the leaf reflects `b = a` of the previous sample, so with `Rp = 0` it dominates a parallel junction and behaves as a short | `Rp = 1e15` (see D3); pywdf-ref `7cdf940` uses `Rp = 1e15`, `G = 1/Rp`, the same value |
| E12 | `passive_apf` example, `set_cutoff` (correction) | Prints the capacitance at every call | No output |
| E13 | `passive_apf` example, constructor (correction) | Ignores `cutoff` and uses a fixed, rounded C1 = 9.259e-8 F | `circuits::PassiveApf`: C1 = 1/(−R1·cutoff) also in the constructor; with the default cutoff the impulse response changes by 1.1e-6 |

### Effect of E1 and E2

RC low-pass, R = 1 kΩ, C = 1 µF, fs = 48 kHz, 2000-sample impulse response,
against the analytic bilinear response (pywdf-ref `tools/e1e2.py`):

| Structure | `3a1dac9` | `fixes` |
|---|---|---|
| `SeriesAdaptor` (binary) | 6.9e-17 | 6.9e-17 |
| `RTypeAdaptor`, series junction, up-port 0 (E2) | 2.1e-4 | 7.5e-17 |
| `RootRTypeAdaptor`, resistive source ∥ C (E1) | 1.0e-2 (also when shifted by one sample) | 9.0e-17 |

With the library of `3a1dac9` the comparison of `tone_stack` fails, with a
maximum error of 2.6e-2 (E2).

`OpenCircuit` (E3), pywdf-ref `tools/open_circuit_check.py`: in parallel with
C in an RC low-pass 4.6e-1 (original) and 4.9e-15 (`fixes`).

## Known approximations

- **`omega4`** (Wright omega, used by `Diode` and `DiodePair`): the ω4
  approximation of D'Angelo, Gabrielli, Turchet (DAFx-19, eq. 12), as in
  pywdf, evaluated with the standard library `exp` and `ln` (pywdf: NumPy).
  Measured with `py_wrapper/tools/omega4_accuracy.py` against
  `scipy.special.wrightomega` (Lawrence, Corless, Jeffrey, Algorithm 917),
  600 001 points over `[−10, 50]` (2026-12-17, NumPy 2.5.3, SciPy 1.18.1):

  | Range | Max relative error | Max residual `ω + ln ω − x` |
  |---|---|---|
  | all | 3.75e-2 at x ≈ −3.18 | 5.35e-2 at x ≈ 6.87 |
  | `x < x1 ≈ −3.34` | 3.48e-2 | 3.54e-2 |
  | `x1 ≤ x < 8` (cubic) | 3.75e-2 | 5.35e-2 |
  | `x ≥ 8` (`x − ln x`) | 6.82e-3 | 4.90e-2 |

  The function is continuous at the branch limits (jumps ~1e-15 relative);
  `omega4(0) = 0.570369` against `0.567143`. srwdf and pywdf `omega4` agree
  to 4.4e-16 relative (last-bit differences of `exp`/`log`).

  Effect on the output of the diode clipper, pywdf library with `omega4`
  against the same circuit with the reference function (same script, 44.1 kHz,
  1 s):

  | Input | Peak (V) | Max difference (V) |
  |---|---|---|
  | 1 kHz, 0.1 V | 0.099 | 1.8e-8 |
  | 1 kHz, 1 V | 0.515 | 1.6e-3 |
  | 1 kHz, 10 V | 0.652 | 2.1e-3 |
  | 110 Hz, 4.5 V | 0.610 | 2.3e-3 |

  The approximation is kept as in pywdf; guarded by
  `tests/numeric_parity.rs`.
- **Diode model**: the Shockley law without series resistance, junction
  capacitance or recovery time.

## Results

### Library regression tests (`cargo test -- --nocapture`)

Against the analytic bilinear RC response (R = 1 kΩ, C = 1 µF, fs = 48 kHz,
2000 samples) or against an equivalent structure (4000 samples).

| Test | Signal | Max abs error | RMS error |
|---|---|---|---|
| Binary series RC | impulse / test signal | 7.3e-17 / 1.4e-15 | 6.0e-18 / 4.6e-16 |
| `RTypeAdaptor` series, UP = 0 and UP = 2 (E2) | impulse / test signal | 1.7e-17 / 2.0e-15 | 3.0e-18 / 7.0e-16 |
| `RootRTypeAdaptor` parallel (E1) | impulse / test signal | 3.4e-17 / 2.9e-15 | 6.6e-18 / 1.3e-15 |
| `ParallelNAdaptor<2>` vs `ParallelAdaptor` | test signal | 1.2e-15 | 3.8e-16 |
| `ParallelNAdaptor<4>` vs nested `ParallelAdaptor`, refresh mid-run | test signal | 7.5e-16 | 1.3e-16 |
| `RootParallelNAdaptor<4>` vs `RootRTypeAdaptor`, two refreshes mid-run | test signal | 3.7e-16 | 7.1e-17 |
| `RootSwitch` closed vs `IdealVoltageSource` at 0 V, R-C-L loop, refresh mid-run | test signal | 0 (equal values) | 0 |
| `RootSwitch` closed, RC vs bilinear | test signal | 1.6e-15 | 4.9e-16 |
| `RootSwitch`, 7 toggles, vs series resistor switched between 1e-12 Ω and 1e18 Ω (error set by the leakage, scales as 1/R_off) | test signal | 1.8e-13 | 2.0e-14 |
| Leaf `Switch` vs `Resistor` switched between 1e-15 Ω and 1e15 Ω, R-C-L loop, 7 toggles | test signal | 0 (equal values) | 0 |
| Leaf `Switch`, 7 toggles, vs series resistor switched between 1e-12 Ω and 1e18 Ω (error set by the 1e15 Ω leakage of the open switch) | test signal | 1.8e-10 | 2.0e-11 |

### Circuits against pywdf

`python -m tools.compare_<circuit>` from `py_wrapper`, pywdf-ref `33ec360`,
2026-12-17 (Linux, Rust 1.97, Python 3.13, NumPy 2.5.3).

| Circuit | Reference | Comparisons | Max abs error | RMS error |
|---|---|---|---|---|
| `rc_lowpass` | pywdf example | 12 | 0 | 0 |
| `voltage_divider` | pywdf example | 11 | 0 | 0 |
| `passive_apf` (E12, E13) | pywdf example | 13 | 0 | 0 |
| `rc_ladder` | pywdf library | 10 | 0 | 0 |
| `rlc_filter` | pywdf library | 19 | 0 | 0 |
| `tone_stack` | pywdf library, matrix from the incidence matrix | 20 | 2.5e-15 | 7.2e-16 |
| `diode_clipper` | pywdf library | 11 | 1.8e-14 | 1.4e-16 |
| `gated_resonator` (`RootSwitch` vs pywdf `Switch`) | pywdf library | 16 | 0 | 0 |

`rc_lowpass`, `rc_ladder`, `rlc_filter`, `diode_clipper` and `gated_resonator`
give the same result against the original `3a1dac9`. On Windows (Rust 1.100,
Python 3.14, NumPy 2.5.5) `tone_stack` gives the same errors and
`diode_clipper` 0.

### Circuits against independent models

Discretised with the bilinear transform or the trapezoidal rule (the
discretisation of the WDF reactive elements, so the linear circuits must agree
to rounding). Errors are absolute, on responses of order 1 unless stated.
Measured 2026-12-17 (Linux, Rust 1.97, release build).

| Circuit | Model | Points | Max error |
|---|---|---|---|
| `rc_lowpass` | bilinear RC recursion | test signal, 1 s, 3 (fs, cutoff) | 2.4e-15 |
| `voltage_divider` | `−x·R1/(R1 + R2)` sample by sample | test signal, 1 s, 6 (R1, R2) pairs from 1 mΩ to 10 GΩ | 0 |
| `passive_apf` | bilinear image of `(1 − sτ)/(1 + sτ)`, sample by sample | 3 cutoffs, 1 s | < 1e-12 |
| `rc_ladder` | transfer function; nodal analysis | 2 sample rates × 3 cutoffs × 5 frequencies | 1.9e-14; 1.9e-14 |
| `rc_ladder` | gain `1/√2` at the cutoff | 3 (fs, cutoff) | < 1e-11 |
| `rlc_filter` | transfer functions of the three outputs | 2 sample rates × 4 (frequency, Q) × 7 frequencies | 2.6e-11, at a gain of 20 |
| `rlc_filter` | sum of the three outputs = input | 4000 samples | 7.8e-16 |
| `gated_resonator` | nodal equation with the trapezoidal rule, gate toggling every 701 samples | 5 (fs, frequency, Q), 20 000 samples | 2.5e-14 |
| `gated_resonator` | same circuit with the leaf `Switch` (open: 1e15 Ω) | same as above | 7.4e-11 |
| `gated_resonator` | nodal analysis, gate on | 5 (fs, frequency, Q) × 5 frequencies | 9.0e-15 |
| `gated_resonator` | ringing with the gate off: recursion of the bilinear image of the poles | 4 (fs, frequency, Q), 2000 samples | 8.9e-16 (residual) |
| `tone_stack` | transfer function of Yeh & Smith, equation (2), sample by sample | 29 settings, 1 s | 1.8e-11, mostly rounding of the direct-form reference |
| `tone_stack` | nodal analysis | 3 settings × 6 frequencies | 3.0e-14 |
| `diode_clipper` | trapezoidal rule with Newton's method | 2 sample rates × 2 signals × 2 diodes | 3.3e-3 V (`omega4`, see above) |
| `diode_clipper` | static limit, `(Vi − Vo)/R = 2·Is·sinh(Vo/VT)` | 0.1 V to 20 V | 1.4e-3 V |
| `diode_clipper` | small signal, RC with the conductance `2·Is/VT` | 5 frequencies | 1.9e-8 |
