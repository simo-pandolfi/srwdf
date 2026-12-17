// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `circuits::GatedResonator` against models of the circuit that do not use
//! WDFs: nodal equation with the trapezoidal rule (also while the switch
//! toggles), transfer function with the gate on, poles with the gate off.
//! The same circuit is also built with the leaf `Switch`. Run with
//! `--nocapture` to see the measured errors.

#![cfg(feature = "circuits")]
#![deny(unused_must_use)]

mod common;

use common::{Cx, GND, Nodal, VIN, bilinear_s, dft, max_abs_err, test_signal, z_at};
use srwdf::adaptors::{ParallelAdaptor, SeriesAdaptor};
use srwdf::circuit::Circuit;
use srwdf::circuits::GatedResonator;
use srwdf::circuits::gated_resonator::{CAPACITANCE, SOURCE_RESISTANCE};
use srwdf::elements::{
    Capacitor, IdealVoltageSource, Inductor, ResistiveVoltageSource, Resistor, Switch,
};
use srwdf::node::{WdfNode, WdfRoot};

/// (sample rate, frequency, Q).
const SETTINGS: [(f64, f64, f64); 5] = [
    (44_100.0, 60.0, 5.0),
    (48_000.0, 200.0, 30.0),
    (48_000.0, 1_000.0, 0.5),
    (96_000.0, 3_000.0, 100.0),
    (48_000.0, 15_000.0, 10.0),
];
/// The gate toggles every `TOGGLE` samples, starting from on.
const TOGGLE: usize = 701;
const N_SAMPLES: usize = 20_000;

fn gate_at(k: usize) -> bool {
    (k / TOGGLE) % 2 == 0
}

/// Output of the circuit for the input `x`, with the gate toggling.
fn run(circuit: &mut GatedResonator, x: &[f64]) -> Vec<f64> {
    x.iter()
        .enumerate()
        .map(|(k, &xk)| {
            circuit.set_gate(gate_at(k));
            circuit.process_sample(xk)
        })
        .collect()
}

/// Nodal equation of the circuit, with C and L replaced by their trapezoidal
/// companion models and the switch by the presence of the source branch.
fn nodal_trapezoidal(fs: f64, r: f64, l: f64, x: &[f64]) -> Vec<f64> {
    let gc = 2.0 * fs * CAPACITANCE;
    let gl = 1.0 / (2.0 * fs * l);
    // Voltage, capacitor current and inductor current of the last sample.
    let (mut v, mut ic, mut il) = (0.0, 0.0, 0.0);
    x.iter()
        .enumerate()
        .map(|(k, &xk)| {
            let gs = if gate_at(k) {
                1.0 / SOURCE_RESISTANCE
            } else {
                0.0
            };
            let new = (gs * xk + gc * v + ic - il - gl * v) / (gs + 1.0 / r + gc + gl);
            ic = gc * (new - v) - ic;
            il += gl * (new + v);
            v = new;
            v
        })
        .collect()
}

#[test]
fn matches_nodal_equation_while_toggling() {
    let x = test_signal(N_SAMPLES);
    let mut worst = 0.0_f64;
    for (fs, frequency, q) in SETTINGS {
        let mut circuit = GatedResonator::new(fs, frequency, q);
        let y = run(&mut circuit, &x);
        let model = nodal_trapezoidal(fs, circuit.resistance(), circuit.inductance(), &x);
        let err = max_abs_err(&y, &model);
        println!("gated_resonator vs nodal equation, {frequency} Hz, Q {q}: max err {err:.3e}");
        worst = worst.max(err);
    }
    assert!(worst < 1e-11, "{worst:e}");
}

/// The same circuit with the switch as a leaf in series with the source: its
/// open resistance is 1e15 Ω, not infinite, hence the larger tolerance.
#[test]
fn leaf_switch_gives_the_same_circuit() {
    let x = test_signal(N_SAMPLES);
    let mut worst = 0.0_f64;
    for (fs, frequency, q) in SETTINGS {
        let mut circuit = GatedResonator::new(fs, frequency, q);
        let mut root = IdealVoltageSource::new(SeriesAdaptor::new(
            SeriesAdaptor::new(
                ResistiveVoltageSource::new(SOURCE_RESISTANCE),
                Switch::new(false),
            ),
            ParallelAdaptor::new(
                Resistor::new(circuit.resistance()),
                ParallelAdaptor::new(
                    Inductor::new(circuit.inductance(), fs),
                    Capacitor::new(CAPACITANCE, fs),
                ),
            ),
        ));
        let y_leaf: Vec<f64> = x
            .iter()
            .enumerate()
            .map(|(k, &xk)| {
                if root.next.p1.p2.set_closed(gate_at(k)) {
                    root.request_refresh();
                }
                root.next.p1.p1.set_voltage(xk);
                root.cycle();
                // Two series adaptors above the source, one above C: the
                // voltage of C has the sign of the input (in the circuit
                // there is one above each, and the output is negated).
                root.next.p2.p2.p2.wave_to_voltage()
            })
            .collect();
        let err = max_abs_err(&run(&mut circuit, &x), &y_leaf);
        println!("RootSwitch vs leaf Switch, {frequency} Hz, Q {q}: max err {err:.3e}");
        worst = worst.max(err);
    }
    assert!(worst < 1e-8, "{worst:e}");
}

/// Gate on: frequency response against nodal analysis.
#[test]
fn gate_on_matches_nodal_analysis() {
    let mut worst = 0.0_f64;
    for (fs, frequency, q) in SETTINGS {
        let mut circuit = GatedResonator::new(fs, frequency, q);
        circuit.set_gate(true);
        let ir = circuit.get_impulse_response(fs as usize, 1.0);
        for f in [20.0, 200.0, 1_000.0, 3_000.0, 15_000.0] {
            let s = bilinear_s(z_at(f, fs, 1.0), fs);
            let mut net = Nodal::new(1);
            net.branch(VIN, 0, Cx::real(1.0 / SOURCE_RESISTANCE))
                .branch(0, GND, Cx::real(1.0 / circuit.resistance()))
                .branch(0, GND, Cx::ONE / (s * Cx::real(circuit.inductance())))
                .branch(0, GND, s * Cx::real(CAPACITANCE));
            worst = worst.max((dft(&ir, f, fs) - net.solve()[0]).abs());
        }
    }
    println!("gated_resonator, gate on, vs nodal analysis: max err {worst:.3e}");
    assert!(worst < 1e-10, "{worst:e}");
}

/// Gate off: the output follows `y[n+1] = 2·Re(p)·y[n] − |p|²·y[n−1]`, where
/// `p` is the bilinear image of the pole `ω0·(−1/(2Q) + j·√(1 − 1/(4Q²)))`
/// of the parallel RLC circuit. This fixes frequency and decay.
#[test]
fn gate_off_rings_at_the_poles() {
    let mut worst = 0.0_f64;
    for (fs, frequency, q) in SETTINGS.into_iter().filter(|s| s.2 > 0.5) {
        let mut circuit = GatedResonator::new(fs, frequency, q);
        circuit.set_gate(true);
        for _ in 0..1_000 {
            circuit.process_sample(1.0);
        }
        circuit.set_gate(false);
        // The input no longer matters.
        let y: Vec<f64> = test_signal(2_000)
            .iter()
            .map(|&x| circuit.process_sample(x))
            .collect();
        assert!(y.iter().any(|v| v.abs() > 1e-3), "no ringing");

        let w0 = 2.0 * fs * (std::f64::consts::PI * frequency / fs).tan();
        let damping = 1.0 / (2.0 * q);
        let s = Cx::new(-w0 * damping, w0 * (1.0 - damping * damping).sqrt());
        let k = Cx::real(2.0 * fs);
        let p = (k + s) / (k - s);
        let (b, c) = (2.0 * p.re, p.re * p.re + p.im * p.im);
        for w in y.windows(3) {
            worst = worst.max((w[2] - (b * w[1] - c * w[0])).abs());
        }
    }
    println!("gated_resonator, gate off, vs the poles: max residual {worst:.3e}");
    assert!(worst < 1e-12, "{worst:e}");
}

/// Gate off from the start: no signal gets through.
#[test]
fn gate_off_blocks_the_input() {
    let mut circuit = GatedResonator::new(48_000.0, 200.0, 30.0);
    assert!(!circuit.gate());
    let y = circuit.process_signal(&test_signal(2_000));
    assert!(y.iter().all(|&v| v == 0.0));
}

/// Setters and sample-rate change give the same circuit as the constructor;
/// `reset` keeps the gate.
#[test]
fn setters_match_constructor() {
    let x = test_signal(5_000);
    let mut changed = GatedResonator::new(48_000.0, 200.0, 30.0);
    let _ = run(&mut changed, &x);
    changed.set_frequency(500.0);
    changed.set_q(8.0);
    changed.set_gate(true);
    changed.reset();
    assert!(changed.gate());
    let mut direct = GatedResonator::new(48_000.0, 500.0, 8.0);
    assert_eq!(run(&mut changed, &x), run(&mut direct, &x));

    changed.set_sample_rate(44_100.0);
    let mut direct = GatedResonator::new(44_100.0, 500.0, 8.0);
    assert_eq!(run(&mut changed, &x), run(&mut direct, &x));
}

/// Parameters out of range are limited, and the output stays finite.
#[test]
fn parameters_are_limited() {
    let x = test_signal(5_000);
    for (frequency, q) in [
        (0.0, 1.0),
        (-5.0, 1.0),
        (1e6, 1.0),
        (200.0, 0.0),
        (200.0, 1e9),
    ] {
        let y = run(&mut GatedResonator::new(48_000.0, frequency, q), &x);
        assert!(y.iter().all(|v| v.is_finite()), "f {frequency} q {q}");
    }
    let mut high = GatedResonator::new(48_000.0, 1e6, 1.0);
    let mut limit = GatedResonator::new(48_000.0, 0.49 * 48_000.0, 1.0);
    assert_eq!(run(&mut high, &x), run(&mut limit, &x));
}
