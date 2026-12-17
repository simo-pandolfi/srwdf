// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Tone stack example: an R-type adaptor in a complete circuit.
//!
//! The circuit is [`srwdf::circuits::ToneStack`] at 44.1 kHz. The program
//! prints the gain at a few frequencies while each control is swept with the
//! others at half; with the `analysis` feature it also writes one
//! frequency-response plot per control (`tone_stack_bass.svg`,
//! `tone_stack_mid.svg`, `tone_stack_treble.svg`) in the current folder.
//!
//! Requires the `circuits` feature. Run with:
//! ```bash
//! cargo run --example tone_stack --features circuits
//! cargo run --example tone_stack --features analysis,circuits   # also writes the plots
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::ToneStack;

type Setter = fn(&mut ToneStack, f64);

const FS: f64 = 44_100.0;
const FREQS: [f64; 5] = [50.0, 200.0, 1_000.0, 5_000.0, 15_000.0];
const POSITIONS: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];
const CONTROLS: [(&str, Setter); 3] = [
    ("bass", ToneStack::set_bass),
    ("mid", ToneStack::set_mid),
    ("treble", ToneStack::set_treble),
];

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
    print!("{:>12}", "gain (dB) at");
    for f in FREQS {
        print!("{f:>8} Hz");
    }
    println!();
    for (name, set) in CONTROLS {
        let mut stack = ToneStack::new(FS, 0.5, 0.5, 0.5);
        for position in POSITIONS {
            set(&mut stack, position);
            let ir = stack.get_impulse_response(FS as usize, 1.0);
            print!("{name:>7} {position:>4}");
            for f in FREQS {
                print!("{:>11.2}", gain_db(&ir, f));
            }
            println!();
        }
        #[cfg(feature = "analysis")]
        {
            let path = format!("tone_stack_{name}.svg");
            stack.plot_freqz_list(FS, 1 << 15, &POSITIONS, set, name, &path)?;
            println!("plot written: {path}");
        }
    }
    Ok(())
}
