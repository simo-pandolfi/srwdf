// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Voltage source elements.
//!
//! Two variants are provided:
//!
//! * [`ResistiveVoltageSource`] — a Thévenin source with finite source
//!   resistance.  Implements [`WdfNode`] and can appear anywhere in the tree.
//!
//! * [`IdealVoltageSource`] — an ideal (zero-impedance) source that forms
//!   the *root* of a two-port WDF tree.  It owns its child subtree and drives
//!   the WDF cycle via [`WdfRoot::cycle`].

use crate::node::{WdfNode, WdfRoot};

// ── ResistiveVoltageSource ────────────────────────────────────────────────────

/// A Thévenin voltage source: ideal source `Vs` in series with `Rs`.
///
/// The reflected wave is `b = Vs` (independent of `a`), and the port
/// resistance equals the source resistance: `Rp = Rs`.
///
/// [`set_voltage`](Self::set_voltage) is an input setter: it changes no
/// impedance and flags nothing. [`set_resistance`](Self::set_resistance) is an
/// impedance setter: it returns `true` if `Rs` changed, in which case the
/// circuit must mark the root that owns this leaf.
///
/// # Example
/// ```
/// use srwdf::elements::ResistiveVoltageSource;
/// use srwdf::node::WdfNode;
///
/// let mut src = ResistiveVoltageSource::new(1_000.0);
/// src.set_voltage(1.5);
/// assert_eq!(src.reflected_wave(), 1.5);
///
/// assert!(src.set_resistance(470.0));  // changed
/// assert!(!src.set_resistance(470.0)); // unchanged
/// ```
#[derive(Debug, Clone)]
pub struct ResistiveVoltageSource {
    /// Source (port) resistance (Ω).
    rs: f64,
    /// Source voltage (V).
    vs: f64,
    /// Pending impedance change, cleared by `refresh()`.
    pending: bool,
    a: f64,
    b: f64,
}

impl ResistiveVoltageSource {
    /// Create a source with source resistance `rs` (Ω) and initial voltage 0 V.
    pub fn new(rs: f64) -> Self {
        debug_assert!(
            rs.is_finite() && rs > 0.0,
            "ResistiveVoltageSource: invalid resistance {rs}"
        );
        Self {
            rs,
            vs: 0.0,
            pending: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Set the source voltage (V).
    #[inline]
    pub fn set_voltage(&mut self, v: f64) {
        self.vs = v;
    }

    /// Current source voltage (V).
    #[inline]
    pub fn voltage(&self) -> f64 {
        self.vs
    }

    /// Update the source resistance (Ω).
    ///
    /// Returns `true` if the port resistance changed; returns `false`, and
    /// flags nothing, if the value is unchanged.
    #[must_use]
    pub fn set_resistance(&mut self, rs: f64) -> bool {
        debug_assert!(
            rs.is_finite() && rs > 0.0,
            "ResistiveVoltageSource: invalid resistance {rs}"
        );
        if rs == self.rs {
            return false;
        }
        self.rs = rs;
        self.pending = true;
        true
    }

    /// Current source resistance (Ω).
    #[inline]
    pub fn resistance(&self) -> f64 {
        self.rs
    }
}

impl WdfNode for ResistiveVoltageSource {
    /// `b = Vs` — the reflected wave equals the source voltage.
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = self.vs;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rs
    }

    /// No derived quantities: `Rp` is the source resistance itself.
    fn calc_impedance(&mut self) {}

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
    }
}

// ── IdealVoltageSource (root) ─────────────────────────────────────────────────

/// An ideal voltage source that serves as the *root* of a WDF tree.
///
/// Unlike [`ResistiveVoltageSource`], this element has zero source impedance
/// and is **not** a [`WdfNode`]; it cannot appear as a leaf in an adaptor.
/// Instead it *owns* the entire child subtree and drives the WDF cycle
/// through [`WdfRoot`].
///
/// # WDF cycle
///
/// Each call to [`cycle`](WdfRoot::cycle) performs:
/// 1. If marked with [`request_refresh`](WdfRoot::request_refresh): refresh
///    the child tree (the source itself has no impedance-dependent
///    coefficients).
/// 2. Collect the reflected wave from `next` (upward pass).
/// 3. Root scattering: `b = -a + 2·Vs`.
/// 4. Push the incident wave back down into `next` (downward pass).
///
/// # Accessing output
///
/// Because the child subtree is owned by `next`, callers probe interior nodes
/// by traversing `self.next` directly (the field is `pub`).
///
/// ```
/// use srwdf::elements::{IdealVoltageSource, Resistor, Capacitor};
/// use srwdf::adaptors::SeriesAdaptor;
/// use srwdf::node::{WdfNode, WdfRoot};
///
/// let fs = 48_000.0_f64;
/// // RC low-pass: probe the capacitor voltage as output.
/// let cap = Capacitor::new(10e-6, fs);
/// let res = Resistor::new(1_000.0);
/// let series = SeriesAdaptor::new(res, cap);
/// let mut root = IdealVoltageSource::new(series);
/// root.set_voltage(1.0);
/// root.cycle();
/// let v_out = root.next.p2.wave_to_voltage(); // capacitor voltage
///
/// // Impedance change: mark the root, applied by the next cycle.
/// if root.next.p1.set_resistance(2_200.0) {
///     root.request_refresh();
/// }
/// root.cycle();
/// ```
#[derive(Debug)]
pub struct IdealVoltageSource<N: WdfNode> {
    /// The child subtree (entire circuit, minus the source itself).
    pub next: N,
    /// Source voltage (V).
    vs: f64,
    /// Set by `request_refresh()`, cleared by the next `cycle()`.
    dirty: bool,
    a: f64,
    b: f64,
}

impl<N: WdfNode> IdealVoltageSource<N> {
    /// Create an ideal source driving subtree `next`, initially at 0 V.
    pub fn new(next: N) -> Self {
        Self {
            next,
            vs: 0.0,
            dirty: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Set the source voltage (V).
    #[inline]
    pub fn set_voltage(&mut self, v: f64) {
        self.vs = v;
    }

    /// Current source voltage (V).
    #[inline]
    pub fn voltage(&self) -> f64 {
        self.vs
    }

    /// Root voltage (half-sum convention): `V = (a + b) / 2`.
    #[inline]
    pub fn wave_to_voltage(&self) -> f64 {
        (self.a + self.b) * 0.5
    }
}

impl<N: WdfNode> WdfRoot for IdealVoltageSource<N> {
    #[inline]
    fn request_refresh(&mut self) {
        self.dirty = true;
    }

    #[inline]
    fn cycle(&mut self) {
        debug_assert!(
            self.dirty || !self.next.has_pending(),
            "IdealVoltageSource: pending impedance change in a root that was not marked"
        );
        if self.dirty {
            self.dirty = false;
            // No coefficients of its own: only the tree needs refreshing.
            let _ = self.next.refresh();
        }
        // Upward pass: collect reflected wave from child.
        self.a = self.next.reflected_wave();
        // Root scattering (ideal source, Rp = 0):
        //   b = -a + 2·Vs
        self.b = -self.a + 2.0 * self.vs;
        // Downward pass: push incident wave into child.
        self.next.accept_incident(self.b);
    }

    fn reset(&mut self) {
        self.a = 0.0;
        self.b = 0.0;
        self.next.reset();
    }
}
