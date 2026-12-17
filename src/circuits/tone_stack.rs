// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Passive guitar-amplifier tone stack (bass, middle, treble) with the
//! component values of the '59 Fender Bassman.
//!
//! Circuit, component values and control conventions are from figure 1 of:
//!
//! > D. T. Yeh, J. O. Smith, "Discretization of the '59 Fender Bassman Tone
//! > Stack", *Proc. DAFx-06*, Montreal, 2006.
//!
//! The WDF tree and the scattering matrix were derived for this crate from
//! that schematic; they are not a port of the pywdf Bassman example, which uses
//! another tree.
//!
//! ```text
//! Vi ── i ──┬── C1 ── (1−t)·R1 ──┬── t·R1 ──┐
//!           │                    Vo         │
//!           R4                              │
//!           │                               │
//!           n ──┬────────── C2 ─────────────b
//!               │                           │
//!               │                          l·R2
//!               │                           │
//!               │                        (1−m)·R3
//!               │                           │
//!               └────────── C3 ─────────────x ── m·R3 ── ground
//! ```
//!
//! # WDF tree
//!
//! The source and `m·R3` are in series, so the rest of the network is a
//! one-port between `i` and `x`: a bridge on the four nodes `i`, `n`, `b`,
//! `x`, with one branch between every pair of nodes. A bridge is neither
//! series nor parallel and needs an R-type adaptor, here with six ports:
//!
//! | Port | Branch | Elements |
//! |---|---|---|
//! | 0 (up) | `i`–`x` | towards `m·R3` and the source |
//! | 1 | `i`–`b` | C1, `(1−t)·R1`, `t·R1` in series |
//! | 2 | `i`–`n` | R4 |
//! | 3 | `n`–`b` | C2 |
//! | 4 | `n`–`x` | C3 |
//! | 5 | `b`–`x` | `l·R2`, `(1−m)·R3` in series |
//!
//! The scattering matrix is computed by [`BridgeScatter`] in closed form.
//!
//! # Controls
//!
//! Middle and treble are linear (`m`, `t`). The bass control goes through a
//! logarithmic taper, [`bass_taper`]: the paper states that the bass
//! potentiometer is logarithmic without giving the curve, so the curve is a
//! choice of this crate.
//!
//! The input is an ideal source and the output is not loaded. The paper
//! reports no effect on the response from the typical 1 kΩ source and 1 MΩ
//! load.

use crate::adaptors::SeriesAdaptor;
use crate::adaptors::rtype::{RTypeAdaptor, Scatter};
use crate::circuit::Circuit;
use crate::elements::{Capacitor, IdealVoltageSource, Resistor};
use crate::node::{WdfNode, WdfRoot};

/// Treble capacitor C1 (F).
pub const C1: f64 = 0.25e-9;
/// Bass capacitor C2 (F).
pub const C2: f64 = 20e-9;
/// Middle capacitor C3 (F).
pub const C3: f64 = 20e-9;
/// Treble potentiometer R1 (Ω).
pub const R1: f64 = 250e3;
/// Bass potentiometer R2 (Ω).
pub const R2: f64 = 1e6;
/// Middle potentiometer R3 (Ω).
pub const R3: f64 = 25e3;
/// Slope resistor R4 (Ω).
pub const R4: f64 = 56e3;

/// Smallest fraction of a potentiometer track on either side of the wiper.
/// The track fractions `l`, `m`, `t` are limited to
/// `[MIN_FRACTION, 1 − MIN_FRACTION]`, because a zero resistance is not a
/// valid [`Resistor`]. The residual is at most 1 Ω.
pub const MIN_FRACTION: f64 = 1e-6;

/// Base of the bass taper: with 81 the track fraction is 10 % at half
/// rotation, as a common "10 %" audio potentiometer.
pub const BASS_TAPER_BASE: f64 = 81.0;

/// Track fraction `l` of the bass potentiometer for a control position from
/// 0 to 1: `(Bˣ − 1)/(B − 1)` with `B` = [`BASS_TAPER_BASE`]. Positions
/// outside the range are clamped.
///
/// ```
/// use srwdf::circuits::tone_stack::bass_taper;
///
/// assert_eq!(bass_taper(0.0), 0.0);
/// assert!((bass_taper(0.5) - 0.1).abs() < 1e-12);
/// assert!((bass_taper(1.0) - 1.0).abs() < 1e-12);
/// ```
pub fn bass_taper(position: f64) -> f64 {
    (BASS_TAPER_BASE.powf(position.clamp(0.0, 1.0)) - 1.0) / (BASS_TAPER_BASE - 1.0)
}

/// Track fraction limited to `[MIN_FRACTION, 1 − MIN_FRACTION]`.
fn limit(fraction: f64) -> f64 {
    fraction.clamp(MIN_FRACTION, 1.0 - MIN_FRACTION)
}

/// Scattering matrix of a six-port bridge, adapted at port 0.
///
/// The ports are the six branches between the nodes `i`, `n`, `b` and the
/// reference `x`, oriented `i→x`, `i→b`, `i→n`, `n→b`, `n→x`, `b→x`.
///
/// With port conductances `g`, each port is a source `a_j` in series with
/// its port resistance, that is a current `g_j·a_j` into the network. If
/// `z_kj` is the voltage at port `k` for a unit current at port `j`, then
/// `b = 2·v − a` gives `S_kj = 2·g_j·z_kj − δ_kj`.
///
/// `z` is the sum of two parts, for node `i` driven and for node `i` held at
/// `x`. Both follow from the 2×2 nodal equations of `n` and `b`, whose
/// determinant is written without subtractions.
#[derive(Debug, Clone, Copy, Default)]
pub struct BridgeScatter;

impl Scatter<6> for BridgeScatter {
    fn scatter(&mut self, rp: &[f64; 6], s: &mut [[f64; 6]; 6]) -> f64 {
        let g1 = 1.0 / rp[1];
        let g2 = 1.0 / rp[2];
        let g3 = 1.0 / rp[3];
        let g4 = 1.0 / rp[4];
        let g5 = 1.0 / rp[5];

        // Nodal equations of n and b: [gn, −g3; −g3, gb].
        let gn = g2 + g3 + g4;
        let gb = g1 + g3 + g5;
        let det = (g2 + g4) * gb + g3 * (g1 + g5);

        // Port voltages with 1 V at i (port 0 open).
        let vn = (g2 * gb + g3 * g1) / det;
        let vb = (g1 * gn + g3 * g2) / det;
        let driven = [
            1.0,
            (g5 * gn + g3 * g4) / det, // 1 − vb
            (g4 * gb + g3 * g5) / det, // 1 − vn
            (g2 * g5 - g1 * g4) / det, // vn − vb
            vn,
            vb,
        ];
        // Conductance seen from port 0: the current that reaches x.
        let g0 = g4 * vn + g5 * vb;

        // Node i held at x: ports as combinations of the voltages of n and b,
        // and the inverse of the nodal matrix.
        const HELD: [[f64; 2]; 6] = [
            [0.0, 0.0],
            [0.0, -1.0],
            [-1.0, 0.0],
            [1.0, -1.0],
            [1.0, 0.0],
            [0.0, 1.0],
        ];
        let (znn, znb, zbb) = (gb / det, g3 / det, gn / det);

        // Port 0 is terminated by its own conductance g0, so i sees 2·g0.
        let zi = 0.5 / g0;
        let g = [g0, g1, g2, g3, g4, g5];
        for (k, row) in s.iter_mut().enumerate() {
            let [pn, pb] = HELD[k];
            for (j, skj) in row.iter_mut().enumerate() {
                let [qn, qb] = HELD[j];
                let z = zi * driven[k] * driven[j]
                    + pn * (znn * qn + znb * qb)
                    + pb * (znb * qn + zbb * qb);
                let delta = if k == j { 1.0 } else { 0.0 };
                *skj = 2.0 * g[j] * z - delta;
            }
        }
        // Reflection-free by construction; remove the rounding residue.
        s[0][0] = 0.0;
        1.0 / g0
    }
}

/// Child ports 1 to 5 of the R-type adaptor.
pub type BridgePorts = (
    SeriesAdaptor<SeriesAdaptor<Capacitor, Resistor>, Resistor>,
    Resistor,
    Capacitor,
    Capacitor,
    SeriesAdaptor<Resistor, Resistor>,
);

/// WDF tree of [`ToneStack`].
pub type ToneStackTree =
    IdealVoltageSource<SeriesAdaptor<RTypeAdaptor<BridgePorts, BridgeScatter, 6, 0>, Resistor>>;

/// Passive tone stack with bass, middle and treble controls.
///
/// # Example
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::circuits::ToneStack;
///
/// let mut stack = ToneStack::new(44_100.0, 0.5, 0.5, 0.5);
/// let ir = stack.get_impulse_response(1_000, 1.0);
/// assert!(ir.iter().all(|v| v.is_finite()));
///
/// stack.set_treble(1.0); // applied at the next sample
/// assert_eq!(stack.treble(), 1.0);
/// ```
pub struct ToneStack {
    /// WDF tree: `root.next.p1` is the R-type adaptor and `root.next.p2` the
    /// grounded part of the middle potentiometer.
    pub root: ToneStackTree,
    fs: f64,
    bass: f64,
    mid: f64,
    treble: f64,
}

impl ToneStack {
    /// Create the tone stack at sample rate `fs` (Hz) with the control
    /// positions `bass`, `mid` and `treble` from 0 to 1.
    pub fn new(fs: f64, bass: f64, mid: f64, treble: f64) -> Self {
        let (bass, mid, treble) = (
            bass.clamp(0.0, 1.0),
            mid.clamp(0.0, 1.0),
            treble.clamp(0.0, 1.0),
        );
        let (l, m, t) = (limit(bass_taper(bass)), limit(mid), limit(treble));
        let ports = (
            SeriesAdaptor::new(
                SeriesAdaptor::new(Capacitor::new(C1, fs), Resistor::new((1.0 - t) * R1)),
                Resistor::new(t * R1),
            ),
            Resistor::new(R4),
            Capacitor::new(C2, fs),
            Capacitor::new(C3, fs),
            SeriesAdaptor::new(Resistor::new(l * R2), Resistor::new((1.0 - m) * R3)),
        );
        Self {
            root: IdealVoltageSource::new(SeriesAdaptor::new(
                RTypeAdaptor::new(ports, BridgeScatter),
                Resistor::new(m * R3),
            )),
            fs,
            bass,
            mid,
            treble,
        }
    }

    /// Set the bass control (position from 0 to 1, clamped). The track
    /// fraction follows [`bass_taper`]. Applied at the next sample.
    pub fn set_bass(&mut self, bass: f64) {
        let bass = bass.clamp(0.0, 1.0);
        if bass == self.bass {
            return;
        }
        self.bass = bass;
        let l = limit(bass_taper(self.bass));
        if self.root.next.p1.ports.4.p1.set_resistance(l * R2) {
            self.root.request_refresh();
        }
    }

    /// Set the middle control (position from 0 to 1, clamped). Applied at
    /// the next sample.
    pub fn set_mid(&mut self, mid: f64) {
        let mid = mid.clamp(0.0, 1.0);
        if mid == self.mid {
            return;
        }
        self.mid = mid;
        let m = limit(self.mid);
        let upper = self.root.next.p1.ports.4.p2.set_resistance((1.0 - m) * R3);
        let lower = self.root.next.p2.set_resistance(m * R3);
        if upper || lower {
            self.root.request_refresh();
        }
    }

    /// Set the treble control (position from 0 to 1, clamped). Applied at
    /// the next sample.
    pub fn set_treble(&mut self, treble: f64) {
        let treble = treble.clamp(0.0, 1.0);
        if treble == self.treble {
            return;
        }
        self.treble = treble;
        let t = limit(self.treble);
        let branch = &mut self.root.next.p1.ports.0;
        let upper = branch.p1.p2.set_resistance((1.0 - t) * R1);
        let lower = branch.p2.set_resistance(t * R1);
        if upper || lower {
            self.root.request_refresh();
        }
    }

    /// Bass control position.
    #[inline]
    pub fn bass(&self) -> f64 {
        self.bass
    }

    /// Middle control position.
    #[inline]
    pub fn mid(&self) -> f64 {
        self.mid
    }

    /// Treble control position.
    #[inline]
    pub fn treble(&self) -> f64 {
        self.treble
    }

    /// Current sample rate (Hz).
    #[inline]
    pub fn sample_rate(&self) -> f64 {
        self.fs
    }
}

impl Circuit for ToneStack {
    #[inline]
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        // Vo = sum of the drops from the treble wiper to ground: t·R1, l·R2,
        // (1−m)·R3, m·R3. Every series adaptor inverts the voltage of its
        // children with respect to the parent: m·R3 is below one of them,
        // the other three below two.
        let stack = &self.root.next;
        let ports = &stack.p1.ports;
        ports.0.p2.wave_to_voltage() + ports.4.p1.wave_to_voltage() + ports.4.p2.wave_to_voltage()
            - stack.p2.wave_to_voltage()
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        self.fs = fs;
        let ports = &mut self.root.next.p1.ports;
        let changed = [
            ports.0.p1.p1.prepare(fs),
            ports.2.prepare(fs),
            ports.3.prepare(fs),
        ]
        .contains(&true);
        if changed {
            self.root.request_refresh();
        }
        changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}
