// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Second-order RC low-pass: ladder of two equal RC sections.
//!
//! ```text
//! Vi ── R ──┬── R ──┬── Vo
//!           C       C
//!           │       │
//! ground ───┴───────┘
//! ```
//!
//! The second section loads the first, so the response is not the product of
//! two first-order ones: with `τ = R·C`,
//!
//! `Vo/Vi = 1 / (1 + 3·s·τ + (s·τ)²)`
//!
//! Both poles are real (no resonance, `Q = 1/3`) and the slope above the
//! cutoff tends to −12 dB per octave. This is a textbook circuit; parameters
//! and values were chosen for this crate and do not follow a pywdf example.
//!
//! The network is a nesting of series and parallel connections, which gives
//! the tree directly: `IdealVoltageSource` →
//! `SeriesAdaptor(R, ParallelAdaptor(C, SeriesAdaptor(R, C)))`.
//!
//! # Cutoff
//!
//! The parameter is the frequency at which the gain is −3 dB (`1/√2`).
//! Setting the squared modulus of the response to 1/2 gives
//! `x⁴ + 7·x² − 1 = 0` for `x = ω·τ`, that is `x = √((√53 − 7)/2)`
//! ([`CUTOFF_FACTOR`]). Both capacitances are fixed at [`CAPACITANCE`] and
//! the cutoff sets both resistances, like a dual-gang potentiometer. The
//! frequency is warped as `2·fs·tan(π·f/fs)`, to compensate the bilinear
//! transform behind the capacitors: the −3 dB point is exact at every sample
//! rate.

use crate::adaptors::{ParallelAdaptor, SeriesAdaptor};
use crate::circuit::Circuit;
use crate::elements::{Capacitor, IdealVoltageSource, Resistor};
use crate::node::{WdfNode, WdfRoot};

/// Capacitance of each section (F).
pub const CAPACITANCE: f64 = 10e-9;
/// `ω·R·C` at the −3 dB frequency: `√((√53 − 7)/2)`.
pub const CUTOFF_FACTOR: f64 = 0.374_239_154_338_852_1;
/// Smallest cutoff (Hz); lower values are raised to it.
pub const MIN_CUTOFF: f64 = 1.0;
/// Largest cutoff as a fraction of the sample rate; higher values are
/// lowered to it.
pub const MAX_CUTOFF_RATIO: f64 = 0.49;

/// WDF tree of [`RcLadder`].
pub type RcLadderTree = IdealVoltageSource<
    SeriesAdaptor<Resistor, ParallelAdaptor<Capacitor, SeriesAdaptor<Resistor, Capacitor>>>,
>;

/// Resistance (Ω) of each section for a −3 dB frequency of `cutoff` (Hz) at
/// sample rate `fs` (Hz).
fn section_resistance(fs: f64, cutoff: f64) -> f64 {
    let f = cutoff.min(MAX_CUTOFF_RATIO * fs).max(MIN_CUTOFF);
    let w = 2.0 * fs * (std::f64::consts::PI * f / fs).tan();
    CUTOFF_FACTOR / (w * CAPACITANCE)
}

/// Low-pass ladder of two equal RC sections.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::RcLadder;
///
/// let mut ladder = RcLadder::new(48_000.0, 1_000.0);
/// let y = ladder.process_signal(&[1.0; 4_800]);
/// assert!((y[4_799] - 1.0).abs() < 1e-9); // unity gain at 0 Hz
///
/// ladder.set_cutoff(4_000.0); // applied at the next sample
/// ```
pub struct RcLadder {
    /// WDF tree: `root.next.p1` is the first resistor, `root.next.p2` holds
    /// the first capacitor (`p1`) and the second section (`p2`).
    pub root: RcLadderTree,
    fs: f64,
    cutoff: f64,
}

impl RcLadder {
    /// Create the ladder at sample rate `fs` (Hz) with the −3 dB frequency
    /// `cutoff` (Hz).
    pub fn new(fs: f64, cutoff: f64) -> Self {
        let r = section_resistance(fs, cutoff);
        let section = SeriesAdaptor::new(Resistor::new(r), Capacitor::new(CAPACITANCE, fs));
        let load = ParallelAdaptor::new(Capacitor::new(CAPACITANCE, fs), section);
        Self {
            root: IdealVoltageSource::new(SeriesAdaptor::new(Resistor::new(r), load)),
            fs,
            cutoff,
        }
    }

    /// Apply cutoff and sample rate to the resistors; `true` if their value
    /// changed.
    fn update_resistors(&mut self) -> bool {
        let r = section_resistance(self.fs, self.cutoff);
        let first = self.root.next.p1.set_resistance(r);
        let second = self.root.next.p2.p2.p1.set_resistance(r);
        let changed = first || second;
        if changed {
            self.root.request_refresh();
        }
        changed
    }

    /// Set the −3 dB frequency (Hz); applied at the next sample.
    /// [`MIN_CUTOFF`] and [`MAX_CUTOFF_RATIO`] limit the value used.
    pub fn set_cutoff(&mut self, cutoff: f64) {
        if cutoff != self.cutoff {
            self.cutoff = cutoff;
            self.update_resistors();
        }
    }

    /// The −3 dB frequency (Hz), as set.
    #[inline]
    pub fn cutoff(&self) -> f64 {
        self.cutoff
    }

    /// Resistance of each section in use (Ω).
    pub fn resistance(&self) -> f64 {
        section_resistance(self.fs, self.cutoff)
    }

    /// Current sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
}

impl Circuit for RcLadder {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        // The second capacitor is below two series adaptors, each of which
        // inverts the voltage: the signs cancel.
        self.root.next.p2.p2.p2.wave_to_voltage()
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
        let load = &mut self.root.next.p2;
        let changed = [load.p1.prepare(fs), load.p2.p2.prepare(fs)].contains(&true);
        if changed {
            self.root.request_refresh();
        }
        // R also depends on the sample rate through the frequency warping.
        self.update_resistors() || changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}
