// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Ideal termination elements: short circuit, open circuit, and switch.
//!
//! These are memoryless one-ports. [`ShortCircuit`] and [`OpenCircuit`]
//! reflect the incident wave (`b = ∓a`), as in pywdf; [`Switch`] is an
//! adapted port (`b = 0`) whose resistance toggles between a tiny and a huge
//! value. These three are leaves; [`RootSwitch`] is a switch used as the root
//! of a tree.

use crate::node::{WdfNode, WdfRoot};

// ── ShortCircuit ─────────────────────────────────────────────────────────────

/// Ideal short circuit: `b = -a`, port resistance ≈ 0 Ω.
///
/// Corresponds to pywdf `ShortCircuit`.  Total negative reflection means all
/// incident voltage is cancelled — the port behaves like a dead short.
///
/// The port resistance is stored as a small positive value (`1e-15`) rather
/// than exactly zero to avoid division-by-zero in conductance sums.
#[derive(Debug, Clone)]
pub struct ShortCircuit {
    a: f64,
    b: f64,
}

impl ShortCircuit {
    pub fn new() -> Self {
        Self { a: 0.0, b: 0.0 }
    }
}

impl Default for ShortCircuit {
    fn default() -> Self {
        Self::new()
    }
}

impl WdfNode for ShortCircuit {
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = -self.a;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
    }

    /// Effectively zero resistance (stored as `1e-15` to avoid ÷0).
    #[inline]
    fn port_resistance(&self) -> f64 {
        1e-15
    }

    /// Fixed impedance: nothing to recompute.
    fn calc_impedance(&mut self) {}

    /// Fixed impedance: never changes.
    fn refresh(&mut self) -> bool {
        false
    }

    fn has_pending(&self) -> bool {
        false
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

// ── OpenCircuit ───────────────────────────────────────────────────────────────

/// Ideal open circuit: `b = +a`, port resistance → ∞.
///
/// Corresponds to pywdf `OpenCircuit`.  Total positive reflection means the
/// incident wave is returned unchanged — no current flows.
///
/// The port resistance is stored as a large positive value (`1e15`) rather
/// than `f64::INFINITY` to allow safe arithmetic in adaptor impedance
/// calculations.
///
/// **Note**: pywdf sets `Rp = 0` and `G = 1e16` for `OpenCircuit`, which
/// appears to be a bug.  srwdf uses the physically correct values.
#[derive(Debug, Clone)]
pub struct OpenCircuit {
    a: f64,
    b: f64,
}

impl OpenCircuit {
    pub fn new() -> Self {
        Self { a: 0.0, b: 0.0 }
    }
}

impl Default for OpenCircuit {
    fn default() -> Self {
        Self::new()
    }
}

impl WdfNode for OpenCircuit {
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = self.a;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
    }

    /// Effectively infinite resistance (stored as `1e15`).
    #[inline]
    fn port_resistance(&self) -> f64 {
        1e15
    }

    /// Fixed impedance: nothing to recompute.
    fn calc_impedance(&mut self) {}

    /// Fixed impedance: never changes.
    fn refresh(&mut self) -> bool {
        false
    }

    fn has_pending(&self) -> bool {
        false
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

// ── Switch ────────────────────────────────────────────────────────────────────

/// A controllable switch used as a leaf: an adapted port (`b = 0`, like a
/// resistor) whose port resistance is `1e-15` Ω when closed and `1e15` Ω when
/// open.
///
/// pywdf has no leaf switch: its `Switch` is a root, ported as
/// [`RootSwitch`]. The leaf is adapted instead of reflecting `b = ∓a` of the
/// previous sample, like [`ShortCircuit`] and [`OpenCircuit`]: with a
/// reflecting leaf, a rounding-level current through the open switch becomes
/// a wave `Rp·i` of order 0.1, which is injected into the circuit when the
/// switch closes again. The adapted port behaves exactly as a resistor
/// switched between the two values (see `VALIDATION.md`, D4).
///
/// Toggling the switch changes its port resistance, so
/// [`set_closed`](Self::set_closed) is an impedance setter: it returns `true`
/// if the state changed, in which case the circuit must mark the root that
/// owns this leaf.
///
/// # Example
/// ```
/// use srwdf::elements::Switch;
/// use srwdf::node::WdfNode;
///
/// let mut sw = Switch::new(true); // closed
/// sw.accept_incident(1.0);
/// assert_eq!(sw.reflected_wave(), 0.0); // adapted: b = 0
/// assert_eq!(sw.port_resistance(), 1e-15);
///
/// assert!(sw.set_closed(false));  // changed: mark the owning root
/// assert!(!sw.set_closed(false)); // unchanged
/// assert!(sw.refresh());
/// assert_eq!(sw.port_resistance(), 1e15);
/// ```
#[derive(Debug, Clone)]
pub struct Switch {
    closed: bool,
    /// Pending impedance change, cleared by `refresh()`.
    pending: bool,
    a: f64,
    b: f64,
}

impl Switch {
    /// Create a switch, closed (`1e-15` Ω) if `closed`, open (`1e15` Ω)
    /// otherwise.
    pub fn new(closed: bool) -> Self {
        Self {
            closed,
            pending: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Open or close the switch.
    ///
    /// Returns `true` if the state changed; returns `false`, and flags
    /// nothing, if the switch was already in the requested state.
    #[inline]
    #[must_use]
    pub fn set_closed(&mut self, closed: bool) -> bool {
        if closed == self.closed {
            return false;
        }
        self.closed = closed;
        self.pending = true;
        true
    }

    #[inline]
    pub fn is_closed(&self) -> bool {
        self.closed
    }
}

impl WdfNode for Switch {
    /// Adapted port: the reflected wave is always 0.
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = 0.0;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
    }

    /// Port resistance follows current state:
    /// closed ≈ 0 Ω (`1e-15`), open ≈ ∞ Ω (`1e15`).
    #[inline]
    fn port_resistance(&self) -> f64 {
        if self.closed { 1e-15 } else { 1e15 }
    }

    /// No stored `Rp`: it is derived from the state on every read.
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

// ── RootSwitch (root) ─────────────────────────────────────────────────────────

/// A controllable switch used as the *root* of a WDF tree: closed → short
/// (`b = -a`), open → open circuit (`b = +a`).
///
/// Corresponds to pywdf `Switch`, which is a root element. Unlike the leaf
/// [`Switch`], this element owns its child subtree and drives the WDF cycle
/// through [`WdfRoot`].
///
/// The reflection of an ideal short or open does not depend on the port
/// resistance of `next`, so toggling the switch changes no impedance:
/// [`set_closed`](Self::set_closed) marks nothing and returns nothing, like
/// the `set_voltage` of a source. The new state applies from the next
/// [`cycle`](WdfRoot::cycle).
///
/// # WDF cycle
///
/// Each call to [`cycle`](WdfRoot::cycle) performs:
/// 1. If marked with [`request_refresh`](WdfRoot::request_refresh): refresh
///    the child tree (the switch itself has no impedance-dependent
///    coefficients).
/// 2. Collect the reflected wave from `next` (upward pass).
/// 3. Root reflection: `b = -a` when closed, `b = a` when open.
/// 4. Push the incident wave back down into `next` (downward pass).
///
/// # Example
/// ```
/// use srwdf::adaptors::SeriesAdaptor;
/// use srwdf::elements::{Capacitor, ResistiveVoltageSource, RootSwitch};
/// use srwdf::node::{WdfNode, WdfRoot};
///
/// // A 1 V source charges C through 1 kΩ while the switch is closed.
/// let mut vs = ResistiveVoltageSource::new(1_000.0);
/// vs.set_voltage(1.0);
/// let loop_ = SeriesAdaptor::new(vs, Capacitor::new(1e-6, 48_000.0));
/// let mut root = RootSwitch::new(loop_, true);
/// for _ in 0..480 {
///     root.cycle();
/// }
/// assert!(root.next.p2.wave_to_voltage().abs() > 0.99); // charged
/// assert_eq!(root.wave_to_voltage(), 0.0); // closed: no voltage across it
///
/// // Open: from the first open sample no current flows and the capacitor
/// // holds its charge.
/// root.set_closed(false);
/// root.cycle();
/// let v_c = root.next.p2.wave_to_voltage();
/// for _ in 0..480 {
///     root.cycle();
/// }
/// assert_eq!(root.next.p2.wave_to_voltage(), v_c);
/// ```
#[derive(Debug)]
pub struct RootSwitch<N: WdfNode> {
    /// The child subtree (entire circuit, minus the switch itself).
    pub next: N,
    closed: bool,
    /// Set by `request_refresh()`, cleared by the next `cycle()`.
    dirty: bool,
    a: f64,
    b: f64,
}

impl<N: WdfNode> RootSwitch<N> {
    /// Create a switch driving subtree `next`; `closed = true` means
    /// short-circuit behaviour.
    pub fn new(next: N, closed: bool) -> Self {
        Self {
            next,
            closed,
            dirty: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Open or close the switch. Not an impedance setter: nothing is marked.
    #[inline]
    pub fn set_closed(&mut self, closed: bool) {
        self.closed = closed;
    }

    /// `true` if the switch is closed.
    #[inline]
    pub fn is_closed(&self) -> bool {
        self.closed
    }

    /// Voltage across the switch (half-sum convention): `V = (a + b) / 2`.
    /// Zero when closed.
    #[inline]
    pub fn wave_to_voltage(&self) -> f64 {
        (self.a + self.b) * 0.5
    }
}

impl<N: WdfNode> WdfRoot for RootSwitch<N> {
    #[inline]
    fn request_refresh(&mut self) {
        self.dirty = true;
    }

    #[inline]
    fn cycle(&mut self) {
        debug_assert!(
            self.dirty || !self.next.has_pending(),
            "RootSwitch: pending impedance change in a root that was not marked"
        );
        if self.dirty {
            self.dirty = false;
            // No coefficients of its own: only the tree needs refreshing.
            let _ = self.next.refresh();
        }
        // Upward pass: collect reflected wave from child.
        self.a = self.next.reflected_wave();
        // Root reflection: ideal short (closed) or open (open).
        self.b = if self.closed { -self.a } else { self.a };
        // Downward pass: push incident wave into child.
        self.next.accept_incident(self.b);
    }

    /// Reset all wave state; the switch state is kept.
    fn reset(&mut self) {
        self.a = 0.0;
        self.b = 0.0;
        self.next.reset();
    }
}
