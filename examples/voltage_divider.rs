// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Voltage divider example, port of pywdf `examples/voltagedivider.py`.
//!
//! The circuit is [`srwdf::circuits::VoltageDivider`]: two resistors in series
//! driven by an ideal voltage source, with the R1 port voltage as output.
//! Same values as the pywdf example (R1 = 100 kΩ, R2 = 10 GΩ). The program
//! prints the gain and checks it against `-R1 / (R1 + R2)`; with the
//! `analysis` feature it also writes the plot of the pywdf program, the
//! frequency response (flat for a resistive divider), as
//! `voltage_divider_freqz.svg` in the current folder.
//!
//! Requires the `circuits` feature. Run with:
//! ```bash
//! cargo run --example voltage_divider --features circuits
//! cargo run --example voltage_divider --features analysis,circuits   # also writes the plot
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::VoltageDivider;
use srwdf::node::WdfNode;

/// FFT size of the frequency-response plot (pywdf default).
#[cfg(feature = "analysis")]
const FFT_SIZE: usize = 1 << 15;

pub fn main() -> Result<(), Box<dyn std::error::Error>> {
    let fs = 44100.0;
    let (r1, r2) = (1e5, 1e10);
    let mut vd = VoltageDivider::new(fs, r1, r2);

    println!("--- WDF Port Resistances ---");
    println!("R1 Rp:      {} Ω", vd.root.next.p1.port_resistance());
    println!("R2 Rp:      {} Ω", vd.root.next.p2.port_resistance());
    println!("Adaptor Rp: {} Ω", vd.root.next.port_resistance());

    // Plot of the pywdf program, before any parameter change.
    #[cfg(feature = "analysis")]
    {
        vd.plot_freqz(fs, FFT_SIZE, "voltage_divider_freqz.svg")?;
        println!("Plot written: voltage_divider_freqz.svg");
    }

    let ir = vd.get_impulse_response(8, 1.0);
    let expected = -r1 / (r1 + r2);
    println!("Gain:       {:e} (expected {:e})", ir[0], expected);
    println!("IR[1..8]:   {:?} (expected all zero)", &ir[1..]);

    // Change R2: the gain follows from the next sample.
    vd.set_r2(1e5);
    let y = vd.process_signal(&[1.0]);
    println!("Gain with R2 = 100 kΩ: {} (expected -0.5)", y[0]);

    Ok(())
}
