// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Resonant RLC filter example: one circuit, three outputs.
//!
//! The circuit is [`srwdf::circuits::RlcFilter`] at 48 kHz, resonance at
//! 1 kHz. The program prints the gain of the three outputs at a few
//! frequencies, then the gain of the low-pass output while Q is swept; with
//! the `analysis` feature it also writes the frequency responses of the
//! sweep as `rlc_filter_q.svg` in the current folder.
//!
//! Requires the `circuits` feature. Run with:
//! ```bash
//! cargo run --example rlc_filter --features circuits
//! cargo run --example rlc_filter --features analysis,circuits   # also writes the plot
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::rlc_filter::{Output, RlcFilter};

const FS: f64 = 48_000.0;
const FREQUENCY: f64 = 1_000.0;
const FREQS: [f64; 5] = [100.0, 500.0, 1_000.0, 2_000.0, 10_000.0];

/// Print the gain (dB) of `filter` at [`FREQS`], from its impulse response.
fn print_gains(label: &str, filter: &mut RlcFilter) {
    let ir = filter.get_impulse_response(FS as usize, 1.0);
    print!("{label:>10}");
    for f in FREQS {
        let w = 2.0 * std::f64::consts::PI * f / FS;
        let (mut re, mut im) = (0.0, 0.0);
        for (n, &v) in ir.iter().enumerate() {
            let (sin, cos) = (w * n as f64).sin_cos();
            re += v * cos;
            im -= v * sin;
        }
        print!("{:>11.2}", 10.0 * (re * re + im * im).log10());
    }
    println!();
}

pub fn main() -> Result<(), Box<dyn std::error::Error>> {
    print!("{:>10}", "gain (dB)");
    for f in FREQS {
        print!("{f:>8} Hz");
    }
    println!();

    let mut filter = RlcFilter::new(FS, FREQUENCY, 5.0);
    for output in [Output::LowPass, Output::BandPass, Output::HighPass] {
        filter.set_output(output);
        print_gains(&format!("{output:?}"), &mut filter);
    }

    filter.set_output(Output::LowPass);
    let qs = [0.5, std::f64::consts::FRAC_1_SQRT_2, 2.0, 10.0];
    for q in qs {
        filter.set_q(q);
        print_gains(&format!("Q {q:.3}"), &mut filter);
    }

    #[cfg(feature = "analysis")]
    {
        filter.plot_freqz_list(FS, 1 << 15, &qs, |c, q| c.set_q(q), "Q", "rlc_filter_q.svg")?;
        println!("plot written: rlc_filter_q.svg");
    }
    Ok(())
}
