// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Linear capacitor — first-order WDF one-port with bilinear transform.
//!
//! The port impedance is `Rp = 1 / (2 · C · fs)` (bilinear-transform mapping).
//! State is stored in the unit-delay register `z`, which holds the previous
//! incident wave: `b[n] = z[n] = a[n-1]`.

use crate::node::WdfNode;

/// A linear capacitor.
///
/// # Bilinear-transform mapping
///
/// The continuous-time capacitor impedance `Z_C(s) = 1/(sC)` is mapped to
/// discrete time via the bilinear transform `s = 2·fs·(z⁻¹ - 1)/(z⁻¹ + 1)`,
/// yielding the port resistance `Rp = 1/(2·C·fs)`.
///
/// # Impedance changes
///
/// [`set_capacitance`](Self::set_capacitance) and [`prepare`](Self::prepare)
/// return `true` if `Rp` changed (comparison on the resulting `Rp`, so a new
/// value that maps to a bit-identical `Rp` returns `false`). On `true` the
/// circuit must mark the root that owns this leaf.
///
/// # Example
/// ```
/// use srwdf::elements::Capacitor;
/// use srwdf::node::WdfNode;
///
/// let fs = 48_000.0_f64;
/// let mut c = Capacitor::new(10e-6, fs); // 10 µF
/// let expected_rp = 1.0 / (2.0 * 10e-6 * fs);
/// let tol = 1e-10;
/// assert!((c.port_resistance() - expected_rp).abs() < tol);
///
/// assert!(c.set_capacitance(22e-6));  // changed
/// assert!(!c.set_capacitance(22e-6)); // unchanged
/// ```
#[derive(Debug, Clone)]
pub struct Capacitor {
    /// Capacitance (F).
    c: f64,
    /// Sample rate (Hz).
    fs: f64,
    /// Port resistance: `Rp = 1/(2·C·fs)`.
    rp: f64,
    /// Pending impedance change, cleared by `refresh()`.
    pending: bool,
    /// Unit-delay state register.
    z: f64,
    a: f64,
    b: f64,
}

impl Capacitor {
    /// Create a capacitor with capacitance `c` (F) at sample rate `fs` (Hz).
    pub fn new(c: f64, fs: f64) -> Self {
        debug_assert!(
            c.is_finite() && c > 0.0,
            "Capacitor: invalid capacitance {c}"
        );
        debug_assert!(
            fs.is_finite() && fs > 0.0,
            "Capacitor: invalid sample rate {fs}"
        );
        Self {
            c,
            fs,
            rp: Self::rp_of(c, fs),
            pending: false,
            z: 0.0,
            a: 0.0,
            b: 0.0,
        }
    }

    #[inline]
    fn rp_of(c: f64, fs: f64) -> f64 {
        1.0 / (2.0 * c * fs)
    }

    /// Recompute `Rp` from the current parameters and flag the leaf if it
    /// changed.
    fn update_rp(&mut self) -> bool {
        let rp = Self::rp_of(self.c, self.fs);
        if rp == self.rp {
            return false;
        }
        self.rp = rp;
        self.pending = true;
        true
    }

    /// Update the sample rate (Hz) and recompute the port impedance.
    ///
    /// This is an impedance change like [`set_capacitance`](Self::set_capacitance):
    /// it returns `true` if `Rp` changed. It does **not** reset the wave
    /// state; the stored state is no longer meaningful at the new sample
    /// rate, so the whole circuit must be reset afterwards (see
    /// [`Circuit::set_sample_rate`](crate::circuit::Circuit::set_sample_rate)).
    #[must_use]
    pub fn prepare(&mut self, new_fs: f64) -> bool {
        debug_assert!(
            new_fs.is_finite() && new_fs > 0.0,
            "Capacitor: invalid sample rate {new_fs}"
        );
        self.fs = new_fs;
        self.update_rp()
    }

    /// Update the capacitance value (F).
    ///
    /// Returns `true` if `Rp` changed; see the type-level documentation.
    #[must_use]
    pub fn set_capacitance(&mut self, new_c: f64) -> bool {
        debug_assert!(
            new_c.is_finite() && new_c > 0.0,
            "Capacitor: invalid capacitance {new_c}"
        );
        self.c = new_c;
        self.update_rp()
    }

    /// Capacitance value (F).
    #[inline]
    pub fn capacitance(&self) -> f64 {
        self.c
    }

    /// Sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
    /// Set the stored state: the capacitor at rest with port voltage `v`
    /// (V), charged to `v` with no current (`a = b = z = v`).
    ///
    /// The next reflected wave is `v`. Meant for initial conditions, for
    /// example to start a circuit at its DC operating point without a
    /// power-on transient (as assigning `z`, `a`, `b` of a pywdf
    /// `Capacitor`). The sign of `v` follows the port orientation of the
    /// leaf. It is not an impedance change: no refresh is needed.
    /// [`reset`](WdfNode::reset) sets the state back to 0 V.
    pub fn set_state(&mut self, v: f64) {
        debug_assert!(v.is_finite(), "Capacitor: invalid state {v}");
        self.a = v;
        self.b = v;
        self.z = v;
    }

    /// Unit-delay register `z` (V): the reflected wave of the next sample.
    /// Equal to the port voltage only at rest (for example right after
    /// [`set_state`](Self::set_state)).
    #[inline]
    pub fn state(&self) -> f64 {
        self.z
    }
}

impl WdfNode for Capacitor {
    /// `b[n] = z[n] = a[n-1]` — unit delay.
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = self.z;
        self.b
    }

    /// Store `a` and update the delay register: `z ← a`.
    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
        self.z = wave;
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rp
    }

    /// Recalculate `Rp = 1/(2·C·fs)` from current parameters.
    fn calc_impedance(&mut self) {
        self.rp = Self::rp_of(self.c, self.fs);
    }

    fn refresh(&mut self) -> bool {
        std::mem::take(&mut self.pending)
    }

    fn has_pending(&self) -> bool {
        self.pending
    }

    #[inline]
    fn a_wave(&self) -> f64 {
        self.a
    }

    #[inline]
    fn b_wave(&self) -> f64 {
        self.b
    }

    fn reset(&mut self) {
        self.a = 0.0;
        self.b = 0.0;
        self.z = 0.0;
    }
}
