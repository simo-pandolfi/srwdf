// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! RC ladder example: nested series and parallel adaptors.
//!
//! The circuit is [`srwdf::circuits::RcLadder`] at 48 kHz. The program prints
//! the gain at a few frequencies for several cutoffs; with the `analysis`
//! feature it also writes the frequency responses as `rc_ladder_cutoff.svg`
//! in the current folder.
//!
//! Requires the `circuits` feature. Run with:
//! ```bash
//! cargo run --example rc_ladder --features circuits
//! cargo run --example rc_ladder --features analysis,circuits   # also writes the plot
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::RcLadder;

const FS: f64 = 48_000.0;
const CUTOFFS: [f64; 4] = [100.0, 500.0, 2_000.0, 10_000.0];

/// Gain (dB) at `f` (Hz), from the impulse response `ir`.
fn gain_db(ir: &[f64], f: f64) -> f64 {
    let w = 2.0 * std::f64::consts::PI * f / FS;
    let (mut re, mut im) = (0.0, 0.0);
    for (n, &v) in ir.iter().enumerate() {
        let (sin, cos) = (w * n as f64).sin_cos();
        re += v * cos;
        im -= v * sin;
    }
    10.0 * (re * re + im * im).log10()
}

pub fn main() -> Result<(), Box<dyn std::error::Error>> {
    print!("{:>14}", "gain (dB) at");
    for f in CUTOFFS {
        print!("{f:>8} Hz");
    }
    println!();

    let mut ladder = RcLadder::new(FS, CUTOFFS[0]);
    for cutoff in CUTOFFS {
        ladder.set_cutoff(cutoff);
        let ir = ladder.get_impulse_response(FS as usize, 1.0);
        print!("cutoff {cutoff:>7}");
        for f in CUTOFFS {
            print!("{:>11.2}", gain_db(&ir, f));
        }
        println!();
    }

    #[cfg(feature = "analysis")]
    {
        let path = "rc_ladder_cutoff.svg";
        ladder.plot_freqz_list(
            FS,
            1 << 15,
            &CUTOFFS,
            |c, v| c.set_cutoff(v),
            "cutoff",
            path,
        )?;
        println!("plot written: {path}");
    }
    Ok(())
}
