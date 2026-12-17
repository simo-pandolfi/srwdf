// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Series adaptor — connects two sub-trees in series.
//!
//! Port impedance: `Rp = Rp₁ + Rp₂`.
//!
//! Reference: Fettweis (1986), §4.1.

use crate::node::WdfNode;

/// Two-port series adaptor `P1 — P2`.
///
/// The port facing the *parent* has impedance `Rp = Rp₁ + Rp₂`.
/// Each child port's incident wave is computed to enforce KVL/KCL at the
/// junction.
///
/// Both children are owned by value, enabling zero-cost monomorphisation
/// when the topology is fixed at compile time.
///
/// # Impedance changes
///
/// Changing a child's impedance does not update the adaptor immediately: the
/// change is applied by [`refresh`](WdfNode::refresh), which the owning root
/// calls in its `cycle()` once it has been marked.
///
/// # Example
/// ```
/// use srwdf::elements::{Resistor, Capacitor};
/// use srwdf::adaptors::SeriesAdaptor;
/// use srwdf::node::WdfNode;
///
/// let fs = 48_000.0_f64;
/// let r = Resistor::new(1_000.0);
/// let c = Capacitor::new(10e-6, fs);
/// let mut s = SeriesAdaptor::new(r, c);
/// let rp_c = 1.0 / (2.0 * 10e-6 * fs);
/// assert!((s.port_resistance() - (1_000.0 + rp_c)).abs() < 1e-6);
///
/// // A child change is applied by refresh(), normally called by the root.
/// assert!(s.p1.set_resistance(2_000.0));
/// assert!(s.has_pending());
/// assert!(s.refresh());
/// assert!(!s.has_pending());
/// assert!((s.port_resistance() - (2_000.0 + rp_c)).abs() < 1e-6);
/// ```
#[derive(Debug)]
pub struct SeriesAdaptor<P1: WdfNode, P2: WdfNode> {
    /// First child port.
    pub p1: P1,
    /// Second child port.
    pub p2: P2,
    /// Combined port resistance seen from parent: `Rp₁ + Rp₂`.
    rp: f64,
    /// Reflection coefficient toward p1: `Rp₁ / (Rp₁ + Rp₂)`.
    p1_reflect: f64,
    a: f64,
    b: f64,
}

impl<P1: WdfNode, P2: WdfNode> SeriesAdaptor<P1, P2> {
    /// Create a series adaptor and compute initial impedance.
    pub fn new(p1: P1, p2: P2) -> Self {
        let rp = p1.port_resistance() + p2.port_resistance();
        let p1r = p1.port_resistance() / rp;
        Self {
            p1,
            p2,
            rp,
            p1_reflect: p1r,
            a: 0.0,
            b: 0.0,
        }
    }
}

impl<P1: WdfNode, P2: WdfNode> WdfNode for SeriesAdaptor<P1, P2> {
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        // b = -(b₁ + b₂)  — sum of children's reflected waves, negated.
        self.b = -(self.p1.reflected_wave() + self.p2.reflected_wave());
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        // b₁ = p1.b - p1_reflect · (a + p1.b + p2.b)
        let b1_new =
            self.p1.b_wave() - self.p1_reflect * (wave + self.p1.b_wave() + self.p2.b_wave());
        self.p1.accept_incident(b1_new);
        // b₂ = -(a + b₁)
        self.p2.accept_incident(-(wave + b1_new));
        self.a = wave;
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rp
    }

    /// Recompute `Rp` and the reflection coefficient from the children's
    /// current port resistances. Local: does not refresh the children.
    fn calc_impedance(&mut self) {
        self.rp = self.p1.port_resistance() + self.p2.port_resistance();
        self.p1_reflect = self.p1.port_resistance() / self.rp;
    }

    fn refresh(&mut self) -> bool {
        // `|`, not `||`: both children must be visited.
        let changed = self.p1.refresh() | self.p2.refresh();
        if !changed {
            return false;
        }
        let old_rp = self.rp;
        self.calc_impedance();
        self.rp != old_rp
    }

    fn has_pending(&self) -> bool {
        self.p1.has_pending() || self.p2.has_pending()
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
        self.p1.reset();
        self.p2.reset();
    }
}
