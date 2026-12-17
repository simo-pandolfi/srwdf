// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `srwdf_py`: Python bindings (PyO3) of the srwdf circuits, used by the
//! comparison scripts in `tools/` to validate srwdf against pywdf.
//!
//! The classes wrap the production circuits of `srwdf::circuits`; they do not
//! re-implement any part of the WDF tree. The function `omega4` exposes the
//! Wright omega approximation of `srwdf::elements::nonlinear`, for the
//! accuracy measurement in `tools/omega4_accuracy.py`. All arrays are `float64` numpy
//! arrays, like the srwdf arithmetic.

#![deny(unused_must_use)]

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;

pub mod circuits;

use circuits::py_diode_clipper::PyDiodeClipper;
use circuits::py_gated_resonator::PyGatedResonator;
use circuits::py_passive_apf::PyPassiveApf;
use circuits::py_rc_ladder::PyRcLadder;
use circuits::py_rc_lowpass::PyRcLowpass;
use circuits::py_rlc_filter::PyRlcFilter;
use circuits::py_tone_stack::PyToneStack;
use circuits::py_voltage_divider::PyVoltageDivider;

/// `srwdf::elements::nonlinear::omega4` applied to every element of `x`
/// (the Wright omega approximation used by the diode roots).
#[pyfunction]
fn omega4<'py>(py: Python<'py>, x: PyReadonlyArray1<'py, f64>) -> Bound<'py, PyArray1<f64>> {
    x.as_array()
        .iter()
        .map(|&v| srwdf::elements::nonlinear::omega4(v))
        .collect::<Vec<f64>>()
        .into_pyarray(py)
}

/// Track fraction of the bass potentiometer of `ToneStack`
/// (`srwdf::circuits::tone_stack::bass_taper`).
#[pyfunction]
fn bass_taper(position: f64) -> f64 {
    srwdf::circuits::tone_stack::bass_taper(position)
}

/// Entry point of the Python module: the function name must match
/// `[lib] name` in Cargo.toml.
#[pymodule]
fn srwdf_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyRcLowpass>()?;
    m.add_class::<PyVoltageDivider>()?;
    m.add_class::<PyDiodeClipper>()?;
    m.add_class::<PyGatedResonator>()?;
    m.add_class::<PyPassiveApf>()?;
    m.add_class::<PyRcLadder>()?;
    m.add_class::<PyRlcFilter>()?;
    m.add_class::<PyToneStack>()?;
    m.add_function(wrap_pyfunction!(bass_taper, m)?)?;
    m.add_function(wrap_pyfunction!(omega4, m)?)?;
    Ok(())
}
