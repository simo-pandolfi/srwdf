// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Diode clipper with an embedded low-pass filter: the limiter stage of a
//! guitar distortion circuit.
//!
//! Circuit, component values and diode parameters are from:
//!
//! > D. T. Yeh, "Digital Implementation of Musical Distortion Circuits by
//! > Analysis and Simulation", Ph.D. dissertation, Stanford University, 2009,
//! > figure 2.18 and section 3.4.1.
//!
//! The WDF tree was derived for this crate from that circuit and does not
//! follow the pywdf diode clipper example.
//!
//! ```text
//! Vi ── R ──┬──────┬──────┬── Vo
//!           C      D1     D2     (D1 and D2 in opposite directions)
//! ground ───┴──────┴──────┴──
//! ```
//!
//! The output voltage follows
//! `dVo/dt = (Vi − Vo)/(R·C) − (2·Is/C)·sinh(Vo/VT)`
//! (equation 3.15 of the dissertation). For a small signal the diodes are a
//! large resistance and the circuit is a low-pass at `1/(2π·R·C)`, 7.2 kHz;
//! for a large one they limit the output to a fraction of a volt.
//!
//! # WDF tree
//!
//! R is the internal resistance of the source, so a single adaptor is
//! enough: `DiodePair` → `ParallelAdaptor(ResistiveVoltageSource, Capacitor)`.
//! The diode pair is non-linear and must be the root.
//!
//! # Accuracy and aliasing
//!
//! [`DiodePair`] uses the approximation
//! [`omega4`](crate::elements::nonlinear::omega4) of the Wright omega
//! function. Against an accurate solution of the same discretised equation
//! the output is off by up to about 3 mV (`tests/diode_clipper.rs`).
//!
//! The circuit creates harmonics above half the sample rate, which fold back
//! as aliasing. It does not oversample: at high gain, run it at a multiple of
//! the audio sample rate, between an upsampler and a downsampler.

use crate::adaptors::ParallelAdaptor;
use crate::circuit::Circuit;
use crate::elements::nonlinear::DiodePair;
use crate::elements::{Capacitor, ResistiveVoltageSource};
use crate::node::{WdfNode, WdfRoot};

/// Series resistance R (Ω).
pub const RESISTANCE: f64 = 2.2e3;
/// Capacitance C (F).
pub const CAPACITANCE: f64 = 10e-9;

/// Parameters of the diode law `I = Is·(exp(V/VT) − 1)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiodeModel {
    /// Saturation current `Is` (A); greater than 0.
    pub saturation_current: f64,
    /// Voltage `VT` (V) of the exponential, ideality factor included;
    /// greater than 0.
    pub emission_voltage: f64,
}

impl DiodeModel {
    /// N914 silicon diode, with the values of the dissertation.
    pub const N914: DiodeModel = DiodeModel {
        saturation_current: 2.52e-9,
        emission_voltage: 45.3e-3,
    };
}

/// WDF tree of [`DiodeClipper`].
pub type DiodeClipperTree = DiodePair<ParallelAdaptor<ResistiveVoltageSource, Capacitor>>;

/// Diode clipper with input gain.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::diode_clipper::{DiodeClipper, DiodeModel};
///
/// let mut clipper = DiodeClipper::new(48_000.0, 20.0, DiodeModel::N914);
/// let y = clipper.process_signal(&[1.0; 480]); // 10 V after the gain
/// assert!(y[479] > 0.6 && y[479] < 0.7);
///
/// clipper.set_gain_db(0.0);
/// ```
pub struct DiodeClipper {
    /// WDF tree: `root.next.p1` is the source with R, `root.next.p2` is C.
    pub root: DiodeClipperTree,
    fs: f64,
    gain_db: f64,
    gain: f64,
    diodes: DiodeModel,
}

/// Amplitude ratio for a gain in dB.
fn db_to_ratio(db: f64) -> f64 {
    10f64.powf(db / 20.0)
}

impl DiodeClipper {
    /// Create the clipper at sample rate `fs` (Hz), with the gain `gain_db`
    /// (dB) applied to the input and two equal diodes `diodes`.
    pub fn new(fs: f64, gain_db: f64, diodes: DiodeModel) -> Self {
        let tree = ParallelAdaptor::new(
            ResistiveVoltageSource::new(RESISTANCE),
            Capacitor::new(CAPACITANCE, fs),
        );
        Self {
            root: DiodePair::new(
                tree,
                diodes.saturation_current,
                diodes.emission_voltage,
                1.0,
            ),
            fs,
            gain_db,
            gain: db_to_ratio(gain_db),
            diodes,
        }
    }

    /// Set the input gain (dB).
    pub fn set_gain_db(&mut self, gain_db: f64) {
        if gain_db != self.gain_db {
            self.gain_db = gain_db;
            self.gain = db_to_ratio(gain_db);
        }
    }

    /// Replace both diodes.
    pub fn set_diodes(&mut self, diodes: DiodeModel) {
        if diodes == self.diodes {
            return;
        }
        self.diodes = diodes;
        self.root
            .set_diode_params(diodes.saturation_current, diodes.emission_voltage, 1.0);
    }

    /// Input gain (dB).
    #[inline]
    pub fn gain_db(&self) -> f64 {
        self.gain_db
    }

    /// Diode parameters.
    #[inline]
    pub fn diodes(&self) -> DiodeModel {
        self.diodes
    }

    /// Current sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
}

impl Circuit for DiodeClipper {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.next.p1.set_voltage(self.gain * x);
        self.root.cycle();
        // All the elements are in parallel: same voltage, same sign.
        self.root.next.p2.wave_to_voltage()
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
        let changed = self.root.next.p2.prepare(fs);
        if changed {
            self.root.request_refresh();
        }
        changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}
