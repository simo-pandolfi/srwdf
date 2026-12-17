// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Polarity-inverter adaptor — negates both incident and reflected waves.
//!
//! The inverter is transparent with respect to port impedance (`Rp` passes
//! through unchanged) but negates both wave directions, effectively placing
//! a sign-inversion in the signal path.

use crate::node::WdfNode;

/// Polarity inverter: `b = -b_child`, `a_child = -a`.
///
/// Wraps a single child node.  Port resistance equals the child's, so the
/// inverter stores no impedance of its own: [`refresh`](WdfNode::refresh)
/// forwards the child's result unchanged.
///
/// # Example
/// ```
/// use srwdf::elements::Resistor;
/// use srwdf::adaptors::PolarityInverter;
/// use srwdf::node::WdfNode;
///
/// let mut inv = PolarityInverter::new(Resistor::new(1_000.0));
/// assert_eq!(inv.port_resistance(), 1_000.0);
/// // Resistor always reflects 0, so inverter also reflects 0 (negated 0).
/// assert_eq!(inv.reflected_wave(), 0.0);
///
/// assert!(inv.inner.set_resistance(2_000.0));
/// assert!(inv.refresh());
/// assert_eq!(inv.port_resistance(), 2_000.0);
/// ```
#[derive(Debug)]
pub struct PolarityInverter<N: WdfNode> {
    /// The wrapped child node.
    pub inner: N,
    a: f64,
    b: f64,
}

impl<N: WdfNode> PolarityInverter<N> {
    /// Create an inverter wrapping `inner`.
    pub fn new(inner: N) -> Self {
        Self {
            inner,
            a: 0.0,
            b: 0.0,
        }
    }
}

impl<N: WdfNode> WdfNode for PolarityInverter<N> {
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = -self.inner.reflected_wave();
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
        self.inner.accept_incident(-wave);
    }

    /// Pass-through: same impedance as child.
    #[inline]
    fn port_resistance(&self) -> f64 {
        self.inner.port_resistance()
    }

    /// Nothing stored locally: `Rp` is read from the child.
    fn calc_impedance(&mut self) {}

    fn refresh(&mut self) -> bool {
        self.inner.refresh()
    }

    fn has_pending(&self) -> bool {
        self.inner.has_pending()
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
        self.inner.reset();
    }
}
