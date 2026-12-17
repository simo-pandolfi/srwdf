// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `circuits::RcLadder` against two independent models, discretised with the
//! bilinear transform: the analytic transfer function and a nodal analysis.
//! Run with `--nocapture` to see the measured errors.

#![cfg(feature = "circuits")]
#![deny(unused_must_use)]

mod common;

use common::{Cx, GND, Nodal, VIN, bilinear_s, dft, test_signal, z_at};
use srwdf::circuit::Circuit;
use srwdf::circuits::rc_ladder::{CAPACITANCE, CUTOFF_FACTOR, RcLadder};

/// Frequency response against `1/(1 + 3sτ + (sτ)²)` and the nodal analysis.
#[test]
fn matches_transfer_function_and_nodal_analysis() {
    let (mut worst_tf, mut worst_nodal) = (0.0_f64, 0.0_f64);
    for fs in [44_100.0, 96_000.0] {
        for cutoff in [50.0, 1_000.0, 12_000.0] {
            let mut ladder = RcLadder::new(fs, cutoff);
            let ir = ladder.get_impulse_response(fs as usize, 1.0);
            let r = ladder.resistance();
            for f in [20.0, 100.0, 1_000.0, 5_000.0, 20_000.0] {
                let s = bilinear_s(z_at(f, fs, 1.0), fs);
                let measured = dft(&ir, f, fs);

                let st = s * Cx::real(r * CAPACITANCE);
                let tf = Cx::ONE / (Cx::ONE + Cx::real(3.0) * st + st * st);
                worst_tf = worst_tf.max((measured - tf).abs());

                let (g, yc) = (Cx::real(1.0 / r), s * Cx::real(CAPACITANCE));
                let mut n = Nodal::new(2);
                n.branch(VIN, 0, g)
                    .branch(0, GND, yc)
                    .branch(0, 1, g)
                    .branch(1, GND, yc);
                worst_nodal = worst_nodal.max((measured - n.solve()[1]).abs());
            }
        }
    }
    println!("rc_ladder: max err {worst_tf:.3e} (transfer function), {worst_nodal:.3e} (nodal)");
    assert!(worst_tf < 1e-11 && worst_nodal < 1e-11);
}

/// The gain is exactly −3 dB at the cutoff, also near half the sample rate.
#[test]
fn cutoff_is_the_half_power_frequency() {
    let x2 = CUTOFF_FACTOR * CUTOFF_FACTOR;
    assert!((x2 * x2 + 7.0 * x2 - 1.0).abs() < 1e-15);
    for (fs, cutoff) in [
        (44_100.0, 1_000.0),
        (44_100.0, 18_000.0),
        (96_000.0, 18_000.0),
    ] {
        let ir = RcLadder::new(fs, cutoff).get_impulse_response(fs as usize, 1.0);
        let gain = dft(&ir, cutoff, fs).abs();
        assert!(
            (gain - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-11,
            "{cutoff} Hz at fs {fs}: gain {gain}"
        );
    }
}

/// Setter and sample-rate change give the same filter as the constructor.
#[test]
fn setters_match_constructor() {
    let x = test_signal(2_000);
    let mut changed = RcLadder::new(48_000.0, 1_000.0);
    let _ = changed.process_signal(&x);
    changed.set_cutoff(3_000.0);
    let mut direct = RcLadder::new(48_000.0, 3_000.0);
    assert_eq!(changed.process_signal(&x), direct.process_signal(&x));

    changed.set_sample_rate(44_100.0);
    let mut direct = RcLadder::new(44_100.0, 3_000.0);
    assert_eq!(changed.process_signal(&x), direct.process_signal(&x));
}

/// A cutoff out of range is limited, and the output stays finite.
#[test]
fn cutoff_is_limited() {
    let x = test_signal(2_000);
    for (value, limit) in [(0.0, 1.0), (-5.0, 1.0), (1e6, 0.49 * 48_000.0)] {
        let y = RcLadder::new(48_000.0, value).process_signal(&x);
        assert!(y.iter().all(|v| v.is_finite()));
        assert_eq!(y, RcLadder::new(48_000.0, limit).process_signal(&x));
    }
}
