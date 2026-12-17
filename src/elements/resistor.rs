// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Linear resistor — the simplest WDF one-port — and its negative
//! counterpart.
//!
//! A resistor is *memoryless*: its reflected wave is always zero (`b = 0`).
//! The port impedance equals the resistance value `R`. [`Resistor`] accepts
//! only positive values; [`NegativeResistor`] only negative ones, for the
//! circuits that need them (e.g. the passive all-pass filter of pywdf).

use crate::node::WdfNode;

/// A linear resistor with port resistance `Rp = R`.
///
/// # Example
/// ```
/// use srwdf::elements::Resistor;
/// use srwdf::node::WdfNode;
///
/// let mut r = Resistor::new(1_000.0); // 1 kΩ
/// assert_eq!(r.port_resistance(), 1_000.0);
/// // A resistor always reflects zero regardless of incident wave.
/// assert_eq!(r.reflected_wave(), 0.0);
///
/// assert!(r.set_resistance(2_200.0));  // changed: the owning root must be marked
/// assert!(!r.set_resistance(2_200.0)); // unchanged: nothing to do
/// ```
#[derive(Debug, Clone)]
pub struct Resistor {
    /// Port resistance (Ω).
    rp: f64,
    /// Pending impedance change, cleared by `refresh()`.
    pending: bool,
    a: f64,
    b: f64,
}

impl Resistor {
    /// Create a resistor with resistance `r` (Ω).
    pub fn new(r: f64) -> Self {
        debug_assert!(r.is_finite() && r > 0.0, "Resistor: invalid resistance {r}");
        Self {
            rp: r,
            pending: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Update the resistance value (Ω).
    ///
    /// Returns `true` if the port resistance changed. In that case the leaf is
    /// flagged and the circuit must mark the root that owns it; the change is
    /// applied by the root's next `cycle()`. Returns `false`, and flags
    /// nothing, if the value is unchanged.
    #[must_use]
    pub fn set_resistance(&mut self, r: f64) -> bool {
        debug_assert!(r.is_finite() && r > 0.0, "Resistor: invalid resistance {r}");
        if r == self.rp {
            return false;
        }
        self.rp = r;
        self.pending = true;
        true
    }

    /// Current resistance value (Ω).
    #[inline]
    pub fn resistance(&self) -> f64 {
        self.rp
    }
}

impl WdfNode for Resistor {
    /// A resistor absorbs all incident energy: `b = 0` always.
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = 0.0;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rp
    }

    /// No derived quantities: `Rp` is the resistance itself.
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

/// A linear resistor with negative resistance, port resistance `Rp = R < 0`.
///
/// It behaves as [`Resistor`] (`b = 0`, impedance setter with `#[must_use]`)
/// but accepts only finite negative values, so that a sign error on a
/// [`Resistor`] is still caught in debug builds.
///
/// A negative port resistance is algebraically valid in a WDF, but the
/// network is no longer passive: the pseudo-passivity guarantees of wave
/// digital filters (stability under rounding and parameter changes) are
/// lost, and stability rests on the analogue circuit itself. A junction
/// whose total resistance or conductance is zero has no finite scattering.
///
/// # Example
/// ```
/// use srwdf::elements::NegativeResistor;
/// use srwdf::node::WdfNode;
///
/// let mut r = NegativeResistor::new(-10.8e3);
/// assert_eq!(r.port_resistance(), -10.8e3);
/// assert_eq!(r.reflected_wave(), 0.0);
///
/// assert!(r.set_resistance(-5.4e3));  // changed: the owning root must be marked
/// assert!(!r.set_resistance(-5.4e3)); // unchanged
/// ```
#[derive(Debug, Clone)]
pub struct NegativeResistor {
    /// Port resistance (Ω), negative.
    rp: f64,
    /// Pending impedance change, cleared by `refresh()`.
    pending: bool,
    a: f64,
    b: f64,
}

impl NegativeResistor {
    /// Create a negative resistor with resistance `r` (Ω), `r < 0`.
    pub fn new(r: f64) -> Self {
        debug_assert!(
            r.is_finite() && r < 0.0,
            "NegativeResistor: invalid resistance {r}"
        );
        Self {
            rp: r,
            pending: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Update the resistance value (Ω), `r < 0`.
    ///
    /// Returns `true` if the port resistance changed; then the circuit must
    /// mark the root that owns this leaf. Returns `false`, and flags nothing,
    /// if the value is unchanged.
    #[must_use]
    pub fn set_resistance(&mut self, r: f64) -> bool {
        debug_assert!(
            r.is_finite() && r < 0.0,
            "NegativeResistor: invalid resistance {r}"
        );
        if r == self.rp {
            return false;
        }
        self.rp = r;
        self.pending = true;
        true
    }

    /// Current resistance value (Ω).
    #[inline]
    pub fn resistance(&self) -> f64 {
        self.rp
    }
}

impl WdfNode for NegativeResistor {
    /// Adapted port: `b = 0` always.
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.b = 0.0;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a = wave;
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rp
    }

    /// No derived quantities: `Rp` is the resistance itself.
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "NegativeResistor: invalid resistance")]
    fn negative_resistor_rejects_positive_values() {
        let _ = NegativeResistor::new(1.0);
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "Resistor: invalid resistance")]
    fn resistor_rejects_negative_values() {
        let _ = Resistor::new(-1.0);
    }

    /// A negative resistor in series with a positive one of larger value
    /// gives the same port resistance and divider ratio as the formula.
    #[test]
    fn negative_resistor_in_a_divider() {
        use crate::adaptors::SeriesAdaptor;
        use crate::elements::IdealVoltageSource;
        use crate::node::WdfRoot;
        let mut root = IdealVoltageSource::new(SeriesAdaptor::new(
            NegativeResistor::new(-1e3),
            Resistor::new(3e3),
        ));
        assert_eq!(root.next.port_resistance(), 2e3);
        root.set_voltage(1.0);
        root.cycle();
        // Same current in both: v_neg / -1k = v_pos / 3k, v_neg + v_pos = ±1.
        let v_neg = root.next.p1.wave_to_voltage();
        let v_pos = root.next.p2.wave_to_voltage();
        assert!((v_neg / v_pos + 1.0 / 3.0).abs() < 1e-15, "{v_neg} {v_pos}");
        assert!(((v_neg + v_pos).abs() - 1.0).abs() < 1e-15);
    }
}
