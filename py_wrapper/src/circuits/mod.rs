// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Python classes of the `srwdf::circuits` circuits, one file per circuit.

pub mod py_diode_clipper;
pub mod py_gated_resonator;
pub mod py_passive_apf;
pub mod py_rc_ladder;
pub mod py_rc_lowpass;
pub mod py_rlc_filter;
pub mod py_tone_stack;
pub mod py_voltage_divider;

use numpy::PyReadonlyArray1;
use srwdf::circuit::Circuit;

/// Run `circuit.process_sample` over `x` without resetting the circuit.
///
/// Shared by the `process_block` methods: unlike `Circuit::process_signal`,
/// the state carries over between calls, so that a parameter can be changed
/// in the middle of a signal.
pub(crate) fn process_block<C: Circuit>(circuit: &mut C, x: PyReadonlyArray1<'_, f64>) -> Vec<f64> {
    x.as_array()
        .iter()
        .map(|&s| circuit.process_sample(s))
        .collect()
}
