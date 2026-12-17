// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Gated resonator: a parallel RLC circuit fed through a switch.
//!
//! ```text
//! Vi ──── Rs ──── SW ──┬──────┬──────┬──── Vo
//!                      │      │      │
//!                      R      L      C
//!                      │      │      │
//! ground ──────────────┴──────┴──────┘
//! ```
//!
//! While the gate is on (switch closed) the source drives the circuit
//! through Rs; when the gate goes off, the circuit is left alone and rings at
//! its resonance, with a decay set by R. With a constant input, the current
//! stored in L while the gate is on starts the ringing: a percussive sound.
//!
//! The switch is in series with the source, so opening it never interrupts
//! the current of L, which goes on flowing into C and R. A switch in series
//! with an inductor forces its current to zero in one sample, and with the
//! trapezoidal rule the voltage of the inductor then alternates in sign at
//! every sample without decaying.
//!
//! This is a textbook resonant circuit; topology, parameters and values were
//! chosen for this crate and do not follow a pywdf example.
//!
//! The tree has the switch at the root: `RootSwitch` →
//! `SeriesAdaptor(source with Rs, ParallelAdaptor(R, ParallelAdaptor(L, C)))`.
//! Toggling it changes no impedance, so it costs nothing.
//!
//! # Parameters
//!
//! The capacitance is fixed at [`CAPACITANCE`]; the frequency sets L and the
//! quality factor `Q = R/(ω0·L)` sets R. They describe the circuit with the
//! gate off: while it is on, Rs is in parallel with R and lowers the Q. The
//! amplitude of the ringing falls by 60 dB in about `2.2·Q/f` seconds.
//!
//! As in [`rlc_filter`](super::rlc_filter), L is computed from the frequency
//! warped by the bilinear transform, so the resonance `ω0` is at the
//! requested frequency at every sample rate. The frequency of the ringing is
//! slightly lower, by the factor `√(1 − 1/(4·Q²))` in the analog circuit
//! (0.1 % for Q = 10).

use crate::adaptors::{ParallelAdaptor, SeriesAdaptor};
use crate::circuit::Circuit;
use crate::elements::{Capacitor, Inductor, ResistiveVoltageSource, Resistor, RootSwitch};
use crate::node::{WdfNode, WdfRoot};

/// Capacitance (F).
pub const CAPACITANCE: f64 = 100e-9;
/// Source resistance (Ω).
pub const SOURCE_RESISTANCE: f64 = 10e3;
/// Smallest resonance frequency (Hz); lower values are raised to it.
pub const MIN_FREQUENCY: f64 = 1.0;
/// Largest resonance frequency as a fraction of the sample rate; higher
/// values are lowered to it.
pub const MAX_FREQUENCY_RATIO: f64 = 0.49;
/// Range of the quality factor; values outside are clamped.
pub const Q_RANGE: (f64, f64) = (0.01, 1e4);

/// WDF tree of [`GatedResonator`].
pub type GatedResonatorTree = RootSwitch<
    SeriesAdaptor<
        ResistiveVoltageSource,
        ParallelAdaptor<Resistor, ParallelAdaptor<Inductor, Capacitor>>,
    >,
>;

/// Inductance (H) and resistance (Ω) for a resonance at `frequency` (Hz)
/// with quality factor `q`, at sample rate `fs` (Hz).
fn element_values(fs: f64, frequency: f64, q: f64) -> (f64, f64) {
    let f = frequency.min(MAX_FREQUENCY_RATIO * fs).max(MIN_FREQUENCY);
    let w0 = 2.0 * fs * (std::f64::consts::PI * f / fs).tan();
    let l = 1.0 / (w0 * w0 * CAPACITANCE);
    let r = q.clamp(Q_RANGE.0, Q_RANGE.1) * w0 * l;
    (l, r)
}

/// Parallel RLC circuit fed through a switch.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::GatedResonator;
///
/// // 200 Hz, Q = 30, gate off.
/// let mut drum = GatedResonator::new(48_000.0, 200.0, 30.0);
/// assert_eq!(drum.process_sample(1.0), 0.0); // nothing gets through
///
/// drum.set_gate(true); // 10 ms with the gate on
/// for _ in 0..480 {
///     drum.process_sample(1.0);
/// }
/// drum.set_gate(false); // the circuit rings, whatever the input
/// let y: Vec<f64> = (0..480).map(|_| drum.process_sample(1.0)).collect();
/// let peak = y.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
/// assert!(peak > 0.5);
/// ```
pub struct GatedResonator {
    /// WDF tree: `root.next.p1` is the source with Rs, `root.next.p2` holds R
    /// (`p1`) and the pair L (`p2.p1`), C (`p2.p2`).
    pub root: GatedResonatorTree,
    fs: f64,
    frequency: f64,
    q: f64,
}

impl GatedResonator {
    /// Create the circuit at sample rate `fs` (Hz) with the resonance at
    /// `frequency` (Hz), quality factor `q` and the gate off.
    pub fn new(fs: f64, frequency: f64, q: f64) -> Self {
        let (l, r) = element_values(fs, frequency, q);
        Self {
            root: RootSwitch::new(
                SeriesAdaptor::new(
                    ResistiveVoltageSource::new(SOURCE_RESISTANCE),
                    ParallelAdaptor::new(
                        Resistor::new(r),
                        ParallelAdaptor::new(Inductor::new(l, fs), Capacitor::new(CAPACITANCE, fs)),
                    ),
                ),
                false,
            ),
            fs,
            frequency,
            q,
        }
    }

    /// Apply frequency, Q and sample rate to L and R; `true` if a value
    /// changed.
    fn update_elements(&mut self) -> bool {
        let (l, r) = element_values(self.fs, self.frequency, self.q);
        let tank = &mut self.root.next.p2;
        let resistance = tank.p1.set_resistance(r);
        let inductance = tank.p2.p1.set_inductance(l);
        let changed = resistance || inductance;
        if changed {
            self.root.request_refresh();
        }
        changed
    }

    /// Set the resonance frequency (Hz); applied at the next sample.
    /// [`MIN_FREQUENCY`] and [`MAX_FREQUENCY_RATIO`] limit the value used.
    pub fn set_frequency(&mut self, frequency: f64) {
        if frequency != self.frequency {
            self.frequency = frequency;
            self.update_elements();
        }
    }

    /// Set the quality factor with the gate off; applied at the next sample.
    /// [`Q_RANGE`] limits the value used.
    pub fn set_q(&mut self, q: f64) {
        if q != self.q {
            self.q = q;
            self.update_elements();
        }
    }

    /// Turn the gate on (switch closed) or off (open); applied at the next
    /// sample. [`reset`](Circuit::reset) does not change it.
    #[inline]
    pub fn set_gate(&mut self, on: bool) {
        self.root.set_closed(on);
    }

    /// `true` if the gate is on.
    #[inline]
    pub fn gate(&self) -> bool {
        self.root.is_closed()
    }

    /// Resonance frequency (Hz), as set.
    #[inline]
    pub fn frequency(&self) -> f64 {
        self.frequency
    }

    /// Quality factor, as set.
    #[inline]
    pub fn q(&self) -> f64 {
        self.q
    }

    /// Inductance in use (H).
    pub fn inductance(&self) -> f64 {
        element_values(self.fs, self.frequency, self.q).0
    }

    /// Resistance in use (Ω).
    pub fn resistance(&self) -> f64 {
        element_values(self.fs, self.frequency, self.q).1
    }

    /// Current sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
}

impl Circuit for GatedResonator {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.next.p1.set_voltage(x);
        self.root.cycle();
        // The series adaptor inverts the voltage of its children.
        -self.root.next.p2.p2.p2.wave_to_voltage()
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
        let lc = &mut self.root.next.p2.p2;
        let changed = [lc.p1.prepare(fs), lc.p2.prepare(fs)].contains(&true);
        if changed {
            self.root.request_refresh();
        }
        // L and R also depend on the sample rate through the frequency
        // warping.
        self.update_elements() || changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}
