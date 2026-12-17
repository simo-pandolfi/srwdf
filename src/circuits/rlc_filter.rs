// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Resonant second-order filter: series RLC circuit driven by a voltage
//! source.
//!
//! ```text
//! Vi ──── R ──── L ──┐
//!                    │
//!                    C
//!                    │
//! ground ────────────┘
//! ```
//!
//! The voltages of the three elements add up to the input. With
//! `ω0 = 1/√(L·C)` and `Q = √(L/C)/R`, and the common denominator
//! `D = 1 + (s/ω0)/Q + (s/ω0)²`:
//!
//! | Output | Voltage of | Transfer function | Gain at `ω0` |
//! |---|---|---|---|
//! | [`Output::LowPass`] | C | `1 / D` | `Q` |
//! | [`Output::BandPass`] | R | `(s/ω0)/Q / D` | 1 |
//! | [`Output::HighPass`] | L | `(s/ω0)² / D` | `Q` |
//!
//! This is the textbook series resonant circuit; tree, parameters and values
//! were chosen for this crate and do not follow a pywdf example.
//!
//! The network has no loop besides the main one, so two series adaptors are
//! enough: `IdealVoltageSource` → `SeriesAdaptor(SeriesAdaptor(R, L), C)`.
//!
//! # Parameters
//!
//! The capacitance is fixed at [`CAPACITANCE`]; frequency and `Q` set L and R.
//! The bilinear transform behind the reactive elements maps the analog
//! frequency `ω` to `2·atan(ω/(2·fs))·fs`. L is computed from the frequency
//! warped the other way, `2·fs·tan(π·f/fs)`, so the resonance is exactly at
//! the requested frequency at every sample rate.

use crate::adaptors::SeriesAdaptor;
use crate::circuit::Circuit;
use crate::elements::{Capacitor, IdealVoltageSource, Inductor, Resistor};
use crate::node::{WdfNode, WdfRoot};

/// Capacitance (F).
pub const CAPACITANCE: f64 = 100e-9;
/// Smallest resonance frequency (Hz); lower values are raised to it.
pub const MIN_FREQUENCY: f64 = 1.0;
/// Largest resonance frequency as a fraction of the sample rate; higher
/// values are lowered to it.
pub const MAX_FREQUENCY_RATIO: f64 = 0.49;
/// Range of the quality factor; values outside are clamped.
pub const Q_RANGE: (f64, f64) = (0.01, 1e4);

/// Element whose voltage is the output of [`RlcFilter`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Output {
    /// Capacitor voltage.
    #[default]
    LowPass,
    /// Resistor voltage.
    BandPass,
    /// Inductor voltage.
    HighPass,
}

/// WDF tree of [`RlcFilter`].
pub type RlcFilterTree =
    IdealVoltageSource<SeriesAdaptor<SeriesAdaptor<Resistor, Inductor>, Capacitor>>;

/// Inductance (H) and resistance (Ω) for a resonance at `frequency` (Hz)
/// with quality factor `q`, at sample rate `fs` (Hz).
fn element_values(fs: f64, frequency: f64, q: f64) -> (f64, f64) {
    let f = frequency.min(MAX_FREQUENCY_RATIO * fs).max(MIN_FREQUENCY);
    let w0 = 2.0 * fs * (std::f64::consts::PI * f / fs).tan();
    let l = 1.0 / (w0 * w0 * CAPACITANCE);
    let r = (l / CAPACITANCE).sqrt() / q.clamp(Q_RANGE.0, Q_RANGE.1);
    (l, r)
}

/// Resonant RLC filter with low-pass, band-pass and high-pass outputs.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::rlc_filter::{Output, RlcFilter};
///
/// // Low-pass output, resonance at 1 kHz, Q = 5.
/// let mut filter = RlcFilter::new(48_000.0, 1_000.0, 5.0);
/// let y = filter.process_signal(&[1.0; 4_800]);
/// assert!((y[4_799] - 1.0).abs() < 1e-6); // unity gain at 0 Hz
///
/// filter.set_output(Output::BandPass);
/// filter.set_frequency(2_000.0); // applied at the next sample
/// ```
pub struct RlcFilter {
    /// WDF tree: `root.next.p1` holds R (`p1`) and L (`p2`), `root.next.p2`
    /// is C.
    pub root: RlcFilterTree,
    fs: f64,
    frequency: f64,
    q: f64,
    output: Output,
}

impl RlcFilter {
    /// Create the filter at sample rate `fs` (Hz) with the resonance at
    /// `frequency` (Hz), quality factor `q` and the low-pass output.
    pub fn new(fs: f64, frequency: f64, q: f64) -> Self {
        let (l, r) = element_values(fs, frequency, q);
        Self {
            root: IdealVoltageSource::new(SeriesAdaptor::new(
                SeriesAdaptor::new(Resistor::new(r), Inductor::new(l, fs)),
                Capacitor::new(CAPACITANCE, fs),
            )),
            fs,
            frequency,
            q,
            output: Output::default(),
        }
    }

    /// Apply frequency, Q and sample rate to L and R; `true` if a value
    /// changed.
    fn update_elements(&mut self) -> bool {
        let (l, r) = element_values(self.fs, self.frequency, self.q);
        let rl = &mut self.root.next.p1;
        let resistance = rl.p1.set_resistance(r);
        let inductance = rl.p2.set_inductance(l);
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

    /// Set the quality factor; applied at the next sample. [`Q_RANGE`]
    /// limits the value used.
    pub fn set_q(&mut self, q: f64) {
        if q != self.q {
            self.q = q;
            self.update_elements();
        }
    }

    /// Select the output; applied at the next sample.
    pub fn set_output(&mut self, output: Output) {
        self.output = output;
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

    /// Selected output.
    #[inline]
    pub fn output(&self) -> Output {
        self.output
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

impl Circuit for RlcFilter {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        // Each series adaptor inverts the voltage of its children with
        // respect to the parent: C is below one of them, R and L below two.
        let tree = &self.root.next;
        match self.output {
            Output::LowPass => -tree.p2.wave_to_voltage(),
            Output::BandPass => tree.p1.p1.wave_to_voltage(),
            Output::HighPass => tree.p1.p2.wave_to_voltage(),
        }
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
        let tree = &mut self.root.next;
        let changed = [tree.p1.p2.prepare(fs), tree.p2.prepare(fs)].contains(&true);
        if changed {
            self.root.request_refresh();
        }
        // L also depends on the sample rate through the frequency warping.
        self.update_elements() || changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}
