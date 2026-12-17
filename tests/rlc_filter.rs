// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `circuits::RlcFilter` against the analytic transfer functions of the
//! series RLC circuit, discretised with the bilinear transform. Run with
//! `--nocapture` to see the measured errors.

#![cfg(feature = "circuits")]
#![deny(unused_must_use)]

mod common;

use common::{Cx, bilinear_s, dft, max_abs_err, test_signal, z_at};
use srwdf::circuit::Circuit;
use srwdf::circuits::rlc_filter::{CAPACITANCE, Output, RlcFilter};

const OUTPUTS: [Output; 3] = [Output::LowPass, Output::BandPass, Output::HighPass];

/// Voltage divider `Z / (R + s·L + 1/(s·C))` of the selected element.
fn divider(s: Cx, r: f64, l: f64, output: Output) -> Cx {
    let zr = Cx::real(r);
    let zl = s * Cx::real(l);
    let zc = Cx::ONE / (s * Cx::real(CAPACITANCE));
    let z = match output {
        Output::LowPass => zc,
        Output::BandPass => zr,
        Output::HighPass => zl,
    };
    z / (zr + zl + zc)
}

/// Frequency response of the three outputs, at two sample rates.
#[test]
fn matches_transfer_function() {
    let mut worst = 0.0_f64;
    for fs in [44_100.0, 96_000.0] {
        for (frequency, q) in [
            (100.0, 0.5),
            (1_000.0, 0.707),
            (1_000.0, 20.0),
            (12_000.0, 3.0),
        ] {
            for output in OUTPUTS {
                let mut filter = RlcFilter::new(fs, frequency, q);
                filter.set_output(output);
                let ir = filter.get_impulse_response(fs as usize, 1.0);
                let (r, l) = (filter.resistance(), filter.inductance());
                for f in [20.0, 100.0, 990.0, 1_000.0, 5_000.0, 12_000.0, 20_000.0] {
                    let model = divider(bilinear_s(z_at(f, fs, 1.0), fs), r, l, output);
                    worst = worst.max((dft(&ir, f, fs) - model).abs());
                }
            }
        }
    }
    println!("rlc_filter vs transfer function: max err {worst:.3e}");
    assert!(worst < 1e-10, "{worst:e}");
}

/// The resonance is at the requested frequency, not at its warped image:
/// there the band-pass gain is 1 and the other two gains are Q.
#[test]
fn resonance_is_at_the_requested_frequency() {
    for (fs, frequency) in [
        (44_100.0, 1_000.0),
        (44_100.0, 15_000.0),
        (96_000.0, 15_000.0),
    ] {
        let q = 8.0;
        for (output, gain) in OUTPUTS.into_iter().zip([q, 1.0, q]) {
            let mut filter = RlcFilter::new(fs, frequency, q);
            filter.set_output(output);
            let ir = filter.get_impulse_response(fs as usize, 1.0);
            let measured = dft(&ir, frequency, fs).abs();
            assert!(
                (measured - gain).abs() < 1e-9,
                "{output:?}, {frequency} Hz at fs {fs}: gain {measured}"
            );
        }
    }
}

/// Kirchhoff's voltage law: the three outputs add up to the input.
#[test]
fn outputs_add_up_to_the_input() {
    let x = test_signal(4_000);
    let mut sum = vec![0.0; x.len()];
    for output in OUTPUTS {
        let mut filter = RlcFilter::new(48_000.0, 700.0, 4.0);
        filter.set_output(output);
        for (s, y) in sum.iter_mut().zip(filter.process_signal(&x)) {
            *s += y;
        }
    }
    let err = max_abs_err(&sum, &x);
    println!("rlc_filter, sum of the outputs vs input: max err {err:.3e}");
    assert!(err < 1e-13, "{err:e}");
}

/// Setters and sample-rate change give the same filter as the constructor.
#[test]
fn setters_match_constructor() {
    let x = test_signal(2_000);
    let mut changed = RlcFilter::new(48_000.0, 1_000.0, 1.0);
    let _ = changed.process_signal(&x);
    changed.set_frequency(3_000.0);
    changed.set_q(6.0);
    let mut direct = RlcFilter::new(48_000.0, 3_000.0, 6.0);
    assert_eq!(changed.process_signal(&x), direct.process_signal(&x));

    changed.set_sample_rate(44_100.0);
    let mut direct = RlcFilter::new(44_100.0, 3_000.0, 6.0);
    assert_eq!(changed.process_signal(&x), direct.process_signal(&x));
}

/// Parameters out of range are limited, and the output stays finite.
#[test]
fn parameters_are_limited() {
    let x = test_signal(2_000);
    for (frequency, q) in [
        (0.0, 1.0),
        (-5.0, 1.0),
        (1e6, 1.0),
        (1_000.0, 0.0),
        (1_000.0, 1e9),
    ] {
        let y = RlcFilter::new(48_000.0, frequency, q).process_signal(&x);
        assert!(y.iter().all(|v| v.is_finite()), "f {frequency} q {q}");
    }
    let mut high = RlcFilter::new(48_000.0, 1e6, 1.0);
    let mut limit = RlcFilter::new(48_000.0, 0.49 * 48_000.0, 1.0);
    assert_eq!(high.process_signal(&x), limit.process_signal(&x));
}
