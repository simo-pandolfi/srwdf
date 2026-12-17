// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Passive first-order all-pass filter with a negative resistor, port of
//! pywdf `examples/passive_apf.py` with the corrections of pywdf-ref E12 and
//! E13 (see `VALIDATION.md`). Circuit from Herencsar et al., "Voltage-mode
//! all-pass filter passive scheme based on floating negative resistor and
//! grounded capacitor", ECCTD 2015 (as cited by pywdf).
//!
//! ```text
//! Vin ─ in ─┬─ R2 3.6k ───────────────┬─ u ─ C1 ─ GND
//!           └─ R1 −10.8k ─ w ─ R3 5.4k ┘
//!                      (output = V(w))
//! ```
//!
//! With `R1 = −2·R3` and `R2 = 2·R3/3` the response is
//! `(1 − sτ)/(1 + sτ)` with `τ = |R1|·C1`: unit magnitude and phase
//! `−2·atan(ωτ)`. `cutoff` is an angular frequency in rad/s, as in pywdf:
//! `C1 = 1 / (|R1|·cutoff)`, so the phase is −90° at `cutoff / 2π` Hz.
//!
//! WDF tree, as in pywdf: ideal source → `PolarityInverter` →
//! `RTypeAdaptor` with up-port 0 and the ports R1 ([`NegativeResistor`]),
//! R2, R3, C1. The output is the sum of the R3 and C1 port voltages. The
//! scattering matrix is generated from the pywdf code by
//! `py_wrapper/tools/gen_scatter.py`.
//!
//! A negative port resistance removes the pseudo-passivity of the wave
//! digital filter: stability rests on the analogue circuit (stable here,
//! with a positive up-port resistance for every sample rate and cutoff).
//!
//! Corrections from the original pywdf example: `set_cutoff` printed the
//! capacitance (E12); the constructor ignored `cutoff` and used a fixed,
//! rounded C1 = 9.259e-8 F (E13: C1 now comes from `cutoff`, also for the
//! default, which changes the impulse response by about 1e-6).

use crate::adaptors::PolarityInverter;
use crate::adaptors::rtype::{RTypeAdaptor, Scatter};
use crate::circuit::Circuit;
use crate::elements::{Capacitor, IdealVoltageSource, NegativeResistor, Resistor};
use crate::node::{WdfNode, WdfRoot};

use super::scatter::passive_apf::scatter;

/// Negative resistor R1 (Ω).
pub const R1: f64 = -10.8e3;
/// Resistor R2 (Ω).
pub const R2: f64 = 3.6e3;
/// Resistor R3 (Ω).
pub const R3: f64 = 5.4e3;
/// Default cutoff (rad/s) of pywdf `PassiveAPF`.
pub const DEFAULT_CUTOFF: f64 = 1000.0;

/// Scattering matrix of the all-pass filter (generated from pywdf).
#[derive(Debug, Clone, Copy, Default)]
pub struct PassiveApfScatter;

impl Scatter<5> for PassiveApfScatter {
    #[inline]
    fn scatter(&mut self, rp: &[f64; 5], s: &mut [[f64; 5]; 5]) -> f64 {
        scatter(rp, s)
    }
}

/// WDF tree of [`PassiveApf`].
pub type PassiveApfTree = IdealVoltageSource<
    PolarityInverter<
        RTypeAdaptor<(NegativeResistor, Resistor, Resistor, Capacitor), PassiveApfScatter, 5, 0>,
    >,
>;

/// Capacitance (F) for `cutoff` (rad/s): `1 / (−R1·cutoff)`, same expression
/// and evaluation order as pywdf.
#[inline]
fn capacitance_for(r1: f64, cutoff: f64) -> f64 {
    1.0 / (-r1 * cutoff)
}

/// Passive all-pass filter with variable cutoff.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::PassiveApf;
///
/// let mut apf = PassiveApf::new(48_000.0, 1_000.0);
/// // All-pass: the energy of the impulse response equals that of the input.
/// let ir = apf.get_impulse_response(48_000, 1.0);
/// let energy: f64 = ir.iter().map(|v| v * v).sum();
/// assert!((energy - 1.0).abs() < 1e-9);
/// ```
pub struct PassiveApf {
    /// WDF tree: `root.next.inner.ports` are R1, R2, R3, C1.
    pub root: PassiveApfTree,
    fs: f64,
    cutoff: f64,
}

impl PassiveApf {
    /// Create the filter at sample rate `fs` (Hz) with `cutoff` in rad/s
    /// (pywdf default [`DEFAULT_CUTOFF`]).
    pub fn new(fs: f64, cutoff: f64) -> Self {
        let ports = (
            NegativeResistor::new(R1),
            Resistor::new(R2),
            Resistor::new(R3),
            Capacitor::new(capacitance_for(R1, cutoff), fs),
        );
        Self {
            root: IdealVoltageSource::new(PolarityInverter::new(RTypeAdaptor::new(
                ports,
                PassiveApfScatter,
            ))),
            fs,
            cutoff,
        }
    }

    /// Change the cutoff (rad/s); applied at the next sample.
    pub fn set_cutoff(&mut self, cutoff: f64) {
        if self.cutoff != cutoff {
            self.cutoff = cutoff;
            let ports = &mut self.root.next.inner.ports;
            let c = capacitance_for(ports.0.resistance(), cutoff);
            if ports.3.set_capacitance(c) {
                self.root.request_refresh();
            }
        }
    }

    /// Current cutoff (rad/s).
    #[inline]
    pub fn cutoff(&self) -> f64 {
        self.cutoff
    }

    /// Current capacitance of C1 (F).
    #[inline]
    pub fn capacitance(&self) -> f64 {
        self.root.next.inner.ports.3.capacitance()
    }

    /// Current sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
}

impl Circuit for PassiveApf {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        let p = &self.root.next.inner.ports;
        p.2.wave_to_voltage() + p.3.wave_to_voltage()
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
        let changed = self.root.next.inner.ports.3.prepare(fs);
        if changed {
            self.root.request_refresh();
        }
        changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn set_cutoff_updates_capacitance() {
        let mut apf = PassiveApf::new(48_000.0, DEFAULT_CUTOFF);
        assert_eq!(apf.capacitance(), 1.0 / (10.8e3 * 1000.0));
        apf.set_cutoff(2_000.0);
        assert_eq!(apf.capacitance(), 1.0 / (10.8e3 * 2000.0));
        assert_eq!(apf.cutoff(), 2_000.0);
    }
}
