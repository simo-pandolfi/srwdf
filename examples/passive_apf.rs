// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Passive all-pass filter example, port of pywdf `examples/passive_apf.py`
//! (corrected in pywdf-ref, E12 and E13).
//!
//! The circuit is [`srwdf::circuits::PassiveApf`] at 48 kHz with the default
//! cutoff (1000 rad/s), as in the pywdf program. The program prints magnitude
//! and phase at a few frequencies for the cutoffs of the pywdf program (the
//! magnitude is 0 dB, the phase is −90° at `cutoff / 2π` Hz); with the
//! `analysis` feature it also writes the two frequency-response plots of the
//! pywdf program as `passive_apf_freqz.svg` and
//! `passive_apf_cutoff_list.svg` in the current folder.
//!
//! Requires the `circuits` feature. Run with:
//! ```bash
//! cargo run --example passive_apf --features circuits
//! cargo run --example passive_apf --features analysis,circuits   # also writes the plots
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::PassiveApf;

/// FFT size of the frequency-response plots (pywdf default).
#[cfg(feature = "analysis")]
const FFT_SIZE: usize = 1 << 15;

/// Cutoffs (rad/s) of the pywdf program.
const CUTOFFS: [f64; 7] = [100.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0];

/// Magnitude (dB) and phase (degrees) at `f` (Hz), from one second of
/// impulse response.
fn response(apf: &mut PassiveApf, fs: f64, f: f64) -> (f64, f64) {
    let ir = apf.get_impulse_response(fs as usize, 1.0);
    let w = 2.0 * std::f64::consts::PI * f / fs;
    let (re, im) = ir.iter().enumerate().fold((0.0, 0.0), |(re, im), (n, &v)| {
        (re + v * (w * n as f64).cos(), im - v * (w * n as f64).sin())
    });
    (
        10.0 * (re * re + im * im).log10(),
        im.atan2(re).to_degrees(),
    )
}

pub fn main() -> Result<(), Box<dyn std::error::Error>> {
    let fs = 48_000.0;
    let freqs = [10.0, 100.0, 1_000.0, 10_000.0];

    println!("magnitude (dB) / phase (deg) at {freqs:?} Hz");
    let mut apf = PassiveApf::new(fs, 1000.0);
    for cutoff in CUTOFFS {
        apf.set_cutoff(cutoff);
        let cells: Vec<String> = freqs
            .iter()
            .map(|&f| {
                let (mag, phase) = response(&mut apf, fs, f);
                format!("{mag:6.3} / {phase:7.2}")
            })
            .collect();
        println!("cutoff {cutoff:6} rad/s: {}", cells.join("   "));
    }

    // pywdf: plot_freqz() and plot_freqz_list(cutoffs, set_cutoff).
    #[cfg(feature = "analysis")]
    {
        let mut apf = PassiveApf::new(fs, 1000.0);
        apf.plot_freqz(fs, FFT_SIZE, "passive_apf_freqz.svg")?;
        apf.plot_freqz_list(
            fs,
            FFT_SIZE,
            &CUTOFFS,
            |c, v| c.set_cutoff(v),
            "cutoff",
            "passive_apf_cutoff_list.svg",
        )?;
        println!("Plots written: passive_apf_freqz.svg, passive_apf_cutoff_list.svg");
    }

    Ok(())
}
