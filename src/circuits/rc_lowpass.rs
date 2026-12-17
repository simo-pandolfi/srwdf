// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! First-order RC low-pass filter, port of pywdf `examples/rclowpass.py`.
//!
//! ```text
//!   Vs ─── R ─── C ───┐
//!   (root)   series   ╧ (output: capacitor voltage)
//! ```
//!
//! WDF tree, as in pywdf: `IdealVoltageSource` → `PolarityInverter` →
//! `SeriesAdaptor(R, C)`. The polarity inverter makes the capacitor voltage
//! the non-inverted output.
//!
//! As in pywdf, the capacitance is fixed at [`CAPACITANCE`] and the
//! resistance is derived from the cutoff frequency:
//! `R = 1 / (2·π·C·fc)`.

use std::f64::consts::PI;

use crate::adaptors::{PolarityInverter, SeriesAdaptor};
use crate::circuit::Circuit;
use crate::elements::{Capacitor, IdealVoltageSource, Resistor};
use crate::node::{WdfNode, WdfRoot};

/// Capacitance of the filter (F), as `self.C` in pywdf.
pub const CAPACITANCE: f64 = 1e-6;

/// WDF tree of [`RcLowpass`].
pub type RcLowpassTree = IdealVoltageSource<PolarityInverter<SeriesAdaptor<Resistor, Capacitor>>>;

/// RC low-pass filter with a variable cutoff frequency.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::RcLowpass;
///
/// let mut lpf = RcLowpass::new(44_100.0, 1_000.0);
/// let ir = lpf.get_impulse_response(44_100, 1.0);
/// assert!(ir[0] > 0.0);
///
/// // Impedance change: applied by the root's next cycle.
/// lpf.set_cutoff(2_000.0);
/// let y = lpf.process_signal(&[1.0, 0.0, 0.0]);
/// assert!(y[0] > ir[0]);
/// ```
pub struct RcLowpass {
    /// WDF tree: `root.next.inner.p1` is R, `root.next.inner.p2` is C.
    pub root: RcLowpassTree,
    fs: f64,
    cutoff: f64,
}

impl RcLowpass {
    /// Create the filter at sample rate `fs` (Hz) with cutoff `cutoff` (Hz).
    pub fn new(fs: f64, cutoff: f64) -> Self {
        let r1 = Resistor::new(Self::resistance_for(cutoff));
        let c1 = Capacitor::new(CAPACITANCE, fs);
        let s1 = SeriesAdaptor::new(r1, c1);
        let i1 = PolarityInverter::new(s1);
        let vs = IdealVoltageSource::new(i1);
        Self {
            root: vs,
            fs,
            cutoff,
        }
    }

    /// Resistance for cutoff `fc` (Hz): `R = 1 / (2·π·C·fc)`, same
    /// expression and evaluation order as pywdf.
    #[inline]
    fn resistance_for(fc: f64) -> f64 {
        1.0 / (2.0 * PI * CAPACITANCE * fc)
    }

    /// Change the cutoff frequency (Hz).
    ///
    /// As in pywdf, nothing happens if the value is unchanged. Otherwise the
    /// resistance is updated and the root is marked: the change is applied
    /// at the start of the next sample.
    pub fn set_cutoff(&mut self, new_cutoff: f64) {
        if self.cutoff != new_cutoff {
            self.cutoff = new_cutoff;
            if self
                .root
                .next
                .inner
                .p1
                .set_resistance(Self::resistance_for(new_cutoff))
            {
                self.root.request_refresh();
            }
        }
    }

    /// Current cutoff frequency (Hz).
    #[inline]
    pub fn cutoff(&self) -> f64 {
        self.cutoff
    }

    /// Current sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }

    /// Current resistance (Ω).
    #[inline]
    pub fn resistance(&self) -> f64 {
        self.root.next.inner.p1.resistance()
    }
}

impl Circuit for RcLowpass {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        // Output: capacitor voltage.
        self.root.next.inner.p2.wave_to_voltage()
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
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
