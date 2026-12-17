// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Resistive voltage divider, port of pywdf `examples/voltagedivider.py`.
//!
//! ```text
//!   Vs ─── R1 ─── R2 ───┐
//!   (root)    series    ╧ (output: voltage of the R1 port)
//! ```
//!
//! WDF tree, as in pywdf: `IdealVoltageSource` → `SeriesAdaptor(R1, R2)`.
//! The output is the port voltage of R1, `-Vs·R1/(R1 + R2)`: without a
//! polarity inverter, the series adaptor gives it the opposite sign of the
//! source, as in pywdf.

use crate::adaptors::SeriesAdaptor;
use crate::circuit::Circuit;
use crate::elements::{IdealVoltageSource, Resistor};
use crate::node::{WdfNode, WdfRoot};

/// WDF tree of [`VoltageDivider`].
pub type VoltageDividerTree = IdealVoltageSource<SeriesAdaptor<Resistor, Resistor>>;

/// Voltage divider with two variable resistors.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::VoltageDivider;
///
/// let mut vd = VoltageDivider::new(44_100.0, 1e3, 3e3);
/// let y = vd.process_signal(&[1.0, 2.0]);
/// assert!((y[0] + 0.25).abs() < 1e-12); // -R1 / (R1 + R2)
/// assert!((y[1] + 0.5).abs() < 1e-12);
///
/// // Impedance change: applied by the root's next cycle.
/// vd.set_r2(1e3);
/// assert!((vd.process_sample(1.0) + 0.5).abs() < 1e-12);
/// ```
pub struct VoltageDivider {
    /// WDF tree: `root.next.p1` is R1, `root.next.p2` is R2.
    pub root: VoltageDividerTree,
    fs: f64,
}

impl VoltageDivider {
    /// Create the divider at sample rate `fs` (Hz) with resistances `r1`
    /// and `r2` (Ω). The sample rate is stored only, as in pywdf: the
    /// circuit has no reactive elements.
    pub fn new(fs: f64, r1: f64, r2: f64) -> Self {
        let s1 = SeriesAdaptor::new(Resistor::new(r1), Resistor::new(r2));
        Self {
            root: IdealVoltageSource::new(s1),
            fs,
        }
    }

    /// Change R1 (Ω). Nothing happens if the value is unchanged; otherwise
    /// the change is applied at the start of the next sample.
    pub fn set_r1(&mut self, r1: f64) {
        if self.root.next.p1.set_resistance(r1) {
            self.root.request_refresh();
        }
    }

    /// Change R2 (Ω). Nothing happens if the value is unchanged; otherwise
    /// the change is applied at the start of the next sample.
    pub fn set_r2(&mut self, r2: f64) {
        if self.root.next.p2.set_resistance(r2) {
            self.root.request_refresh();
        }
    }

    /// Current R1 (Ω).
    #[inline]
    pub fn r1(&self) -> f64 {
        self.root.next.p1.resistance()
    }

    /// Current R2 (Ω).
    #[inline]
    pub fn r2(&self) -> f64 {
        self.root.next.p2.resistance()
    }

    /// Current sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
}

impl Circuit for VoltageDivider {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        // Output: R1 port voltage.
        self.root.next.p1.wave_to_voltage()
    }

    /// No reactive elements: the new rate is stored and nothing changes.
    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
        false
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}
