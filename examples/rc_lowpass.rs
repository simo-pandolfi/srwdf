// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! RC low-pass filter example, port of pywdf `examples/rclowpass.py`.
//!
//! The circuit is [`srwdf::circuits::RcLowpass`]: a first-order RC low-pass
//! filter driven by an ideal voltage source, with the capacitor voltage as
//! output. This program prints the port resistances and checks the step
//! response at one time constant, then writes the plots of the pywdf
//! program as SVG files in the current folder: frequency response,
//! frequency responses for cutoffs from 1 to 9 kHz, AC transient analysis.
//!
//! Requires the `analysis` and `circuits` features. Run with:
//! ```bash
//! cargo run --example rc_lowpass --features analysis,circuits
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::RcLowpass;
use srwdf::circuits::rc_lowpass::CAPACITANCE;
use srwdf::node::WdfNode;

/// FFT size of the frequency-response plots (pywdf default).
const FFT_SIZE: usize = 1 << 15;

pub fn main() -> Result<(), Box<dyn std::error::Error>> {
    let fs = 44100.0;
    let cutoff = 1000.0;

    let mut lp = RcLowpass::new(fs, cutoff);
    let tau = lp.resistance() * CAPACITANCE;

    // Initial port resistances.
    println!("--- WDF Port Resistances ---");
    println!(
        "Resistor Rp:  {} Ω",
        lp.root.next.inner.p1.port_resistance()
    );
    println!(
        "Capacitor Rp: {} Ω",
        lp.root.next.inner.p2.port_resistance()
    );
    println!("Adaptor Rp:   {} Ω", lp.root.next.port_resistance());

    // Step response at one time constant (process_signal resets the circuit).
    let n_tau = (tau * fs).round() as usize;
    let step_response = lp.process_signal(&vec![1.0; n_tau + 1]);
    println!("Tau (τ):      {:.6} s", tau);
    println!(
        "Sample at τ:  {:.4} (expected ≈ 0.632)",
        step_response[n_tau]
    );

    // Plots of the pywdf program.
    lp.plot_freqz(fs, FFT_SIZE, "rc_lowpass_freqz.svg")?;
    let cutoffs: Vec<f64> = (1..10).map(|k| 1000.0 * k as f64).collect();
    lp.plot_freqz_list(
        fs,
        FFT_SIZE,
        &cutoffs,
        |c, v| c.set_cutoff(v),
        "cutoff",
        "rc_lowpass_freqz_list.svg",
    )?;
    // As in pywdf, the AC transient analysis runs after the cutoff sweep, so
    // with the last cutoff of the list (9 kHz).
    lp.ac_transient_analysis(fs, 1000.0, 1.0, 5.0, "rc_lowpass_ac_transient.svg")?;
    println!(
        "Plots written: rc_lowpass_freqz.svg, rc_lowpass_freqz_list.svg, rc_lowpass_ac_transient.svg"
    );

    Ok(())
}
