// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Ready-made circuits (feature `circuits`): examples of use of the library
//! and test cases for its validation (see `VALIDATION.md`).
//!
//! Circuits built for this crate from textbook or published schematics:
//!
//! | Module | Circuit | Shows |
//! |---|---|---|
//! | [`rc_ladder`] | two-section RC low-pass | nested series and parallel adaptors |
//! | [`rlc_filter`] | series RLC with low-pass, band-pass and high-pass outputs | inductor, frequency warping |
//! | [`tone_stack`] | guitar-amplifier tone stack | R-type adaptor with a hand-derived scattering matrix |
//! | [`diode_clipper`] | diode clipper with low-pass | non-linear root |
//! | [`gated_resonator`] | parallel RLC fed through a switch | switch at the root |
//!
//! Circuits ported from the pywdf examples, with the same structure,
//! parameters and setters:
//!
//! | Module | pywdf example |
//! |---|---|
//! | [`rc_lowpass`] | `examples/rclowpass.py` (`RCLowPass`) |
//! | [`voltage_divider`] | `examples/voltagedivider.py` (`VoltageDivider`) |
//! | [`passive_apf`] | `examples/passive_apf.py` (`PassiveAPF`, corrected: E12, E13) |
//!
//! The all-pass filter keeps two choices of the pywdf example: a negative
//! resistor and a cutoff in rad/s.

pub mod diode_clipper;
pub mod gated_resonator;
pub mod passive_apf;
pub mod rc_ladder;
pub mod rc_lowpass;
pub mod rlc_filter;
mod scatter;
pub mod tone_stack;
pub mod voltage_divider;

pub use diode_clipper::DiodeClipper;
pub use gated_resonator::GatedResonator;
pub use passive_apf::PassiveApf;
pub use rc_ladder::RcLadder;
pub use rc_lowpass::RcLowpass;
pub use rlc_filter::RlcFilter;
pub use tone_stack::ToneStack;
pub use voltage_divider::VoltageDivider;
