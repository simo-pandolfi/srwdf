// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Linear inductor — first-order WDF one-port with bilinear transform.
//!
//! The port impedance is `Rp = 2 · L · fs`.
//! State is stored in `z`; the reflected wave is `b[n] = -z[n] = -a[n-1]`
//! (note the sign inversion, opposite to the capacitor).

use crate::node::WdfNode;

/// A linear inductor.
///
/// # Bilinear-transform mapping
///
/// The continuous-time inductor impedance `Z_L(s) = sL` maps to
/// `Rp = 2·L·fs`, and the reflected wave includes a sign inversion:
/// `b[n] = -a[n-1]`.
///
/// # Impedance changes
///
/// [`set_inductance`](Self::set_inductance) and [`prepare`](Self::prepare)
/// return `true` if `Rp` changed (comparison on the resulting `Rp`, so a new
/// value that maps to a bit-identical `Rp` returns `false`). On `true` the
/// circuit must mark the root that owns this leaf.
///
/// # Example
/// ```
/// use srwdf::elements::Inductor;
/// use srwdf::node::WdfNode;
///
/// let fs = 48_000.0_f64;
/// let mut l = Inductor::new(100e-3, fs); // 100 mH
/// let expected_rp = 2.0 * 100e-3 * fs;
/// let tol = 1e-10;
/// assert!((l.port_resistance() - expected_rp).abs() < tol);
///
/// assert!(l.set_inductance(47e-3));  // changed
/// assert!(!l.set_inductance(47e-3)); // unchanged
/// ```
#[derive(Debug, Clone)]
pub struct Inductor {
    /// Inductance (H).
    l: f64,
    /// Sample rate (Hz).
    fs: f64,
    /// Port resistance: `Rp = 2·L·fs`.
    rp: f64,
    /// Pending impedance change, cleared by `refresh()`.
    pending: bool,
    /// Unit-delay state register.
    z: f64,
    a: f64,
    b: f64,
}

impl Inductor {
    /// Create an inductor with inductance `l` (H) at sample rate `fs` (Hz).
    pub fn new(l: f64, fs: f64) -> Self {
        debug_assert!(l.is_finite() && l > 0.0, "Inductor: invalid inductance {l}");
        debug_assert!(
            fs.is_finite() && fs > 0.0,
            "Inductor: invalid sample rate {fs}"
        );
        Self {
            l,
            fs,
            rp: Self::rp_of(l, fs),
            pending: false,
            z: 0.0,
            a: 0.0,
            b: 0.0,
        }
    }

    #[inline]
    fn rp_of(l: f64, fs: f64) -> f64 {
        2.0 * l * fs
    }

    /// Recompute `Rp` from the current parameters and flag the leaf if it
    /// changed.
    fn update_rp(&mut self) -> bool {
        let rp = Self::rp_of(self.l, self.fs);
        if rp == self.rp {
            return false;
        }
        self.rp = rp;
        self.pending = true;
        true
    }

    /// Update the sample rate (Hz) and recompute the port impedance.
    ///
    /// This is an impedance change like [`set_inductance`](Self::set_inductance):
    /// it returns `true` if `Rp` changed. It does **not** reset the wave
    /// state; the stored state is no longer meaningful at the new sample
    /// rate, so the whole circuit must be reset afterwards (see
    /// [`Circuit::set_sample_rate`](crate::circuit::Circuit::set_sample_rate)).
    #[must_use]
    pub fn prepare(&mut self, new_fs: f64) -> bool {
        debug_assert!(
            new_fs.is_finite() && new_fs > 0.0,
            "Inductor: invalid sample rate {new_fs}"
        );
        self.fs = new_fs;
        self.update_rp()
    }

    /// Update the inductance value (H).
    ///
    /// Returns `true` if `Rp` changed; see the type-level documentation.
    #[must_use]
    pub fn set_inductance(&mut self, new_l: f64) -> bool {
        debug_assert!(
            new_l.is_finite() && new_l > 0.0,
            "Inductor: invalid inductance {new_l}"
        );
        self.l = new_l;
        self.update_rp()
    }

    /// Inductance value (H).
    #[inline]
    pub fn inductance(&self) -> f64 {
        self.l
    }

    /// Sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
    /// Set the stored state: the inductor at rest with current `i` (A), from
    /// the junction into the leaf, and no voltage (`a = i·Rp`, `b = −i·Rp`,
    /// `z = a`).
    ///
    /// The next reflected wave is `−i·Rp`. Meant for initial conditions, for
    /// example to start a circuit at its DC operating point (an inductor
    /// carrying a DC current) without a power-on transient. The sign of `i`
    /// follows the port orientation of the leaf. It is not an impedance
    /// change: no refresh is needed. [`reset`](WdfNode::reset) sets the state
    /// back to 0 A.
    pub fn set_state(&mut self, i: f64) {
        debug_assert!(i.is_finite(), "Inductor: invalid state {i}");
        let a = i * self.rp;
        self.a = a;
        self.b = -a;
        self.z = a;
    }

    /// Unit-delay register `z` (V, a wave): the next reflected wave is `−z`.
    /// At rest (for example right after [`set_state`](Self::set_state)) the
    /// current is `z / Rp`.
    #[inline]
    pub fn state(&self) -> f64 {
        self.z
    }
}

impl WdfNode for Inductor {
    /// `b[n] = -z[n] = -a[n-1]` — unit delay with sign inversion.
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = -self.z;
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

    /// Recalculate `Rp = 2·L·fs` from current parameters.
    fn calc_impedance(&mut self) {
        self.rp = Self::rp_of(self.l, self.fs);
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
