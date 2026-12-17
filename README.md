# srwdf

**Simple Rusted WDF: a Wave Digital Filter (WDF) framework for Rust**

[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg)](#license)

`srwdf` is a Rust port of [pywdf](https://github.com/gusanthon/pywdf), a Python
framework for modelling and simulating Wave Digital Filter circuits, designed
for real-time virtual-analog simulation: the circuit topology is known at
compile time and the per-sample path has no heap allocation, no locks and no
dynamic dispatch.

---

## Features

- **Linear elements**: `Resistor`, `NegativeResistor` (active circuits, no pseudo-passivity), `Capacitor`, `Inductor`
- **Sources**: `ResistiveVoltageSource`, `IdealVoltageSource` (root)
- **Terminations**: `ShortCircuit`, `OpenCircuit`, `Switch`, `RootSwitch` (root)
- **Nonlinear roots**: `Diode`, `DiodePair` (Wright-omega closed form)
- **Binary adaptors**: `SeriesAdaptor<P1, P2>`, `ParallelAdaptor<P1, P2>`,
  `PolarityInverter<N>`
- **N-port adaptors**: `ParallelNAdaptor` / `RootParallelNAdaptor` (O(N)
  scattering, no matrix) and `RTypeAdaptor` / `RootRTypeAdaptor` (general
  scattering matrix), with ports held as tuples of concrete types
- **Deferred impedance updates**: component changes are applied once, by the
  root, at the start of its next sample
- **`Circuit` trait** with `process_signal`, `get_impulse_response` and
  sample-rate changes
- **No allocation in the sample loop** (tested), see [Performance](#performance)
- Optional `wav-io`, `analysis` and `circuits` features

All computation in `f64`.

---

## Quick start

srwdf is not on crates.io yet; depend on the repository:

```toml
[dependencies]
srwdf = { git = "https://github.com/simo-pandolfi/srwdf", tag = "v0.1.0" }
```

### RC low-pass filter

As in pywdf's `rclowpass.py`, a polarity inverter between the source and the
series adaptor makes the capacitor voltage the non-inverted output.

```rust
use srwdf::adaptors::{PolarityInverter, SeriesAdaptor};
use srwdf::circuit::Circuit;
use srwdf::elements::{Capacitor, IdealVoltageSource, Resistor};
use srwdf::node::{WdfNode, WdfRoot};

struct RcLowpass {
    root: IdealVoltageSource<PolarityInverter<SeriesAdaptor<Resistor, Capacitor>>>,
}

impl RcLowpass {
    fn new(r: f64, c: f64, fs: f64) -> Self {
        Self {
            root: IdealVoltageSource::new(PolarityInverter::new(
                SeriesAdaptor::new(Resistor::new(r), Capacitor::new(c, fs)),
            )),
        }
    }

    /// Component change: mark the root if the value actually changed.
    fn set_resistance(&mut self, r: f64) {
        if self.root.next.inner.p1.set_resistance(r) {
            self.root.request_refresh();
        }
    }
}

impl Circuit for RcLowpass {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        self.root.next.inner.p2.wave_to_voltage() // capacitor voltage
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        let changed = self.root.next.inner.p2.prepare(fs);
        if changed {
            self.root.request_refresh();
        }
        changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}

let mut lp = RcLowpass::new(1_000.0, 10e-6, 48_000.0);
let ir = lp.get_impulse_response(512, 1.0);
lp.set_resistance(2_200.0);
lp.set_sample_rate(96_000.0);
```

Crates using srwdf should enable `#![deny(unused_must_use)]`: impedance
setters return whether the value changed, and ignoring that result means
forgetting to mark the root.

---

## Architecture

### Trees, nodes and roots

A WDF circuit is a tree. Leaves (elements) and adaptors implement
[`WdfNode`](src/node.rs); the root implements [`WdfRoot`](src/node.rs) and
drives the sample cycle: collect the reflected waves up the tree, scatter at
the root, distribute the incident waves down. Children are owned by value, so
the whole tree is a single concrete type, fully monomorphised.

### Impedance updates

pywdf propagates every impedance change immediately through parent pointers.
srwdf has no parent pointers; changes are deferred:

1. an impedance setter (`set_resistance`, `set_capacitance`,
   `set_inductance`, `set_closed`, `prepare`) updates the leaf, raises the
   leaf's flag if the value changed, and returns `true` (`#[must_use]`);
2. the circuit marks the owning root with `request_refresh()`;
3. in its next `cycle()`, the root refreshes the tree, recomputing only the
   paths that changed (each scattering matrix once), then runs the sample.

Input setters such as `set_voltage` change no impedance and mark nothing. In
debug builds, a root asserts that no leaf has a pending change unless the
root was marked.

### N-port adaptors

N-port adaptors hold their ports as a tuple, e.g.
`(Resistor, Capacitor, ResistiveVoltageSource)`, with `N` a const generic and
all waves and matrices on the stack. A tuple of the wrong length is a
compile-time error. Tuples of 2 to 16 ports are supported.

`RTypeAdaptor` and `RootRTypeAdaptor` take a circuit-specific
[`Scatter`](src/adaptors/rtype.rs) provider that fills the scattering matrix
from the port resistances. It may be a small user type holding the circuit's
constants, or a plain function:

```rust
use srwdf::adaptors::rtype::RootRTypeAdaptor;
use srwdf::elements::{Capacitor, ResistiveVoltageSource};
use srwdf::node::{WdfNode, WdfRoot};

/// Parallel junction: S[i][j] = 2·G[j]/Gt − δ(i,j).
fn parallel2(rp: &[f64; 2], s: &mut [[f64; 2]; 2]) -> f64 {
    let g = [1.0 / rp[0], 1.0 / rp[1]];
    let gt = g[0] + g[1];
    for i in 0..2 {
        for j in 0..2 {
            s[i][j] = 2.0 * g[j] / gt - if i == j { 1.0 } else { 0.0 };
        }
    }
    0.0 // up-port resistance: ignored by roots
}

type Parallel2 = fn(&[f64; 2], &mut [[f64; 2]; 2]) -> f64;

let mut root: RootRTypeAdaptor<_, Parallel2, 2> = RootRTypeAdaptor::new(
    (ResistiveVoltageSource::new(1_000.0), Capacitor::new(1e-6, 48_000.0)),
    parallel2,
);
root.ports.0.set_voltage(1.0);
root.cycle();
let v_c = root.ports.1.wave_to_voltage();
```

For a pure parallel junction, `RootParallelNAdaptor` does the same without a
matrix.

---

## Optional features

```toml
[dependencies]
srwdf = { git = "https://github.com/simo-pandolfi/srwdf", tag = "v0.1.0", features = ["wav-io", "analysis"] }
```

| Feature | Adds | Dependencies |
|---|---|---|
| `wav-io` | `circuit::wav_io::process_wav` | `hound` |
| `analysis` | `circuit::analysis::compute_spectrum`; plots written as SVG files: `Circuit::plot_impulse_response`, `plot_freqz`, `plot_freqz_list`, `ac_transient_analysis` | `rustfft`, `plotters` (SVG backend only: no system libraries) |
| `circuits` | `circuits`: ready-made circuits (`RcLowpass`, `VoltageDivider`, `RcLadder`, `RlcFilter`, `ToneStack`, `DiodeClipper`, `GatedResonator`, `PassiveApf`) | — |

The circuits are examples of use and test cases for the validation:

| Circuit | Shows | Origin |
|---|---|---|
| `RcLowpass`, `VoltageDivider` | the simplest trees | pywdf examples |
| `RcLadder` | nested series and parallel adaptors | textbook |
| `RlcFilter` | resonant filter with three outputs, exact tuning | textbook |
| `ToneStack` | R-type adaptor, hand-derived scattering matrix, three controls | Yeh & Smith, DAFx-06 |
| `DiodeClipper` | non-linear root | Yeh, Ph.D. dissertation, 2009 |
| `GatedResonator` | switch at the root, free ringing of a resonant circuit | textbook |
| `PassiveApf` | R-type adaptor with a negative resistor; cutoff in rad/s | pywdf example |

---

## Examples

```bash
cargo run --example rc_lowpass --features analysis,circuits   # writes SVG plots
cargo run --example voltage_divider --features circuits
cargo run --example rc_ladder --features circuits
cargo run --example rlc_filter --features circuits
cargo run --example tone_stack --features circuits
cargo run --example diode_clipper --features circuits
cargo run --example gated_resonator --features circuits
cargo run --example passive_apf --features circuits
```

With `analysis` added to the features, every example except `diode_clipper` and
`gated_resonator` also writes its frequency responses as SVG files.

---

## Testing

```bash
cargo test                  # library, integration tests, doctests
cargo test --all-features   # also builds every example
```

With the `circuits` feature, every circuit of `srwdf::circuits` is checked
against a model independent of pywdf: nodal analysis or a transfer function
with the bilinear transform, and a Newton solution of the circuit equation for
the diode clipper.

Run with `-- --nocapture` to print the error metrics of the numerical
comparisons.

---

## Performance

The per-sample path does no heap allocation, takes no lock and uses no
dynamic dispatch; `tests/no_alloc.rs` checks the allocations for every
circuit of `srwdf::circuits`, with and without parameter changes. The cost
of one sample, of a parameter change and the comparison with pywdf are in
[BENCHMARKS.md](BENCHMARKS.md):

```bash
cargo bench --features circuits --bench tick      # per sample, criterion
cargo bench --features circuits --bench latency   # single samples, peak of a parameter change
```

The per-sample methods are `#[inline]`, so the default release profile is
enough; `codegen-units = 1` or `lto = "fat"` in the profile of the final
binary change the timings by a few percent at most.

---

## Differences from pywdf

srwdf follows pywdf closely but not blindly. Intentional differences include
deferred impedance updates, an `OpenCircuit` with a large instead of zero
port resistance, `Switch` as an adapted leaf (with `RootSwitch` for a switch
at the root) and statically typed N-port adaptors. Corrections concern the
R-type evaluation order of pywdf (two), its `OpenCircuit` (one) and the ported
all-pass example (two). The full list, the references and
every validation result are in [VALIDATION.md](VALIDATION.md); the changes
between versions are in [CHANGELOG.md](CHANGELOG.md).

---

## Credits & Attribution

srwdf is a Rust port of **pywdf** by Gustav Anthon (MIT License).

Please cite the original pywdf paper if you use srwdf in academic work:

```bibtex
@inproceedings{anthon2023pywdf,
  author    = {Gustav Anthon and Xavier Lizarraga-Seijas and Frederic Font},
  title     = {{pywdf}: An Open Source Library for Prototyping and Simulating
               Wave Digital Filter Circuits in Python},
  booktitle = {Proc. 26th Int. Conf. Digital Audio Effects (DAFx-23)},
  address   = {Copenhagen, Denmark},
  pages     = {335--341},
  year      = {2023},
  url       = {https://repositori.upf.edu/handle/10230/57903}
}
```

pywdf is based on [chowdsp_wdf](https://github.com/Chowdhury-DSP/chowdsp_wdf) by
Jatin Chowdhury (BSD 3-Clause License), and the Wright omega approximation
comes from code by Stefano D'Angelo (MIT License).

See [ATTRIBUTION.md](ATTRIBUTION.md) for full details and for the notices of
these works, which must accompany copies of srwdf, in source or binary form.


---

## AI assistance

This project was developed with the help of Claude (Anthropic), an AI
assistant. The author directed the design choices and reviewed part of the
code; correctness relies on the tests and on the numerical validation
described above.

---

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT License ([LICENSE-MIT](LICENSE-MIT))

at your option. Parts of srwdf derive from works under the MIT and BSD 3-Clause
licenses, whose notices are in [ATTRIBUTION.md](ATTRIBUTION.md).
