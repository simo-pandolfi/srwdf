// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Parallel adaptor — connects two sub-trees in parallel.
//!
//! Port conductance: `G = G₁ + G₂`,  `Rp = 1 / G`.
//!
//! Reference: Fettweis (1986), §4.2.

use crate::node::WdfNode;

/// Two-port parallel adaptor `P1 ‖ P2`.
///
/// The port facing the parent has conductance `G = G₁ + G₂`.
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
/// use srwdf::adaptors::ParallelAdaptor;
/// use srwdf::node::WdfNode;
///
/// let r  = Resistor::new(1_000.0);
/// let c  = Capacitor::new(10e-6, 48_000.0);
/// let mut pa = ParallelAdaptor::new(r, c);
/// // Rp = 1 / (1/R + 1/Rp_C)
/// let g_c = 2.0 * 10e-6 * 48_000.0;
/// let expected = 1.0 / (1.0/1_000.0 + g_c);
/// assert!((pa.port_resistance() - expected).abs() < 1e-6);
///
/// // A child change is applied by refresh(), normally called by the root.
/// assert!(pa.p1.set_resistance(2_000.0));
/// assert!(pa.refresh());
/// let expected = 1.0 / (1.0/2_000.0 + g_c);
/// assert!((pa.port_resistance() - expected).abs() < 1e-6);
/// ```
#[derive(Debug)]
pub struct ParallelAdaptor<P1: WdfNode, P2: WdfNode> {
    /// First child port.
    pub p1: P1,
    /// Second child port.
    pub p2: P2,
    /// Combined port resistance: `Rp = 1/(G₁+G₂)`.
    rp: f64,
    /// Conductance weight of p1: `G₁ / (G₁+G₂)`.
    p1_reflect: f64,
    /// Temporary storage used across propagate/accept calls.
    b_temp: f64,
    b_diff: f64,
    a: f64,
    b: f64,
}

impl<P1: WdfNode, P2: WdfNode> ParallelAdaptor<P1, P2> {
    /// Create a parallel adaptor and compute initial impedance.
    pub fn new(p1: P1, p2: P2) -> Self {
        let g = 1.0 / p1.port_resistance() + 1.0 / p2.port_resistance();
        let rp = 1.0 / g;
        let p1r = (1.0 / p1.port_resistance()) / g;
        Self {
            p1,
            p2,
            rp,
            p1_reflect: p1r,
            b_temp: 0.0,
            b_diff: 0.0,
            a: 0.0,
            b: 0.0,
        }
    }
}

impl<P1: WdfNode, P2: WdfNode> WdfNode for ParallelAdaptor<P1, P2> {
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        // b_diff = b₂ - b₁
        let b2 = self.p2.reflected_wave();
        let b1 = self.p1.reflected_wave();
        self.b_diff = b2 - b1;
        // b_temp = -p1_reflect · b_diff
        self.b_temp = -self.p1_reflect * self.b_diff;
        // b = b₂ + b_temp
        self.b = b2 + self.b_temp;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        // b₂_new = a + b_temp  (common to both ports)
        let b2_new = wave + self.b_temp;
        self.p1.accept_incident(self.b_diff + b2_new);
        self.p2.accept_incident(b2_new);
        self.a = wave;
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rp
    }

    /// Recompute `Rp` and the conductance weight from the children's current
    /// port resistances. Local: does not refresh the children.
    fn calc_impedance(&mut self) {
        let g = 1.0 / self.p1.port_resistance() + 1.0 / self.p2.port_resistance();
        self.rp = 1.0 / g;
        self.p1_reflect = (1.0 / self.p1.port_resistance()) / g;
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
        self.b_temp = 0.0;
        self.b_diff = 0.0;
        self.p1.reset();
        self.p2.reset();
    }
}
