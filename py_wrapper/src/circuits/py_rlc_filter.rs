// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Python wrapper of `srwdf::circuits::RlcFilter`.
//!
//! Method names and semantics follow the pywdf `Circuit` class:
//! `process_signal` and `get_impulse_response` reset the circuit first,
//! `process_sample` does not. `process_block` is the non-resetting
//! counterpart of `process_signal`.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use srwdf::circuit::Circuit;
use srwdf::circuits::rlc_filter::{Output, RlcFilter};

use super::process_block;

/// Resonant RLC filter (`srwdf::circuits::RlcFilter`).
#[pyclass(name = "RlcFilter")]
pub struct PyRlcFilter {
    inner: RlcFilter,
}

#[pymethods]
impl PyRlcFilter {
    /// `fs` and `frequency` in Hz; the output is the low-pass one.
    #[new]
    pub fn new(fs: f64, frequency: f64, q: f64) -> Self {
        Self {
            inner: RlcFilter::new(fs, frequency, q),
        }
    }

    pub fn set_frequency(&mut self, frequency: f64) {
        self.inner.set_frequency(frequency);
    }

    pub fn set_q(&mut self, q: f64) {
        self.inner.set_q(q);
    }

    /// Select the output: `"lowpass"`, `"bandpass"` or `"highpass"`.
    pub fn set_output(&mut self, output: &str) -> PyResult<()> {
        self.inner.set_output(match output {
            "lowpass" => Output::LowPass,
            "bandpass" => Output::BandPass,
            "highpass" => Output::HighPass,
            _ => return Err(PyValueError::new_err(format!("unknown output: {output}"))),
        });
        Ok(())
    }

    /// Inductance in use (H).
    #[getter]
    pub fn inductance(&self) -> f64 {
        self.inner.inductance()
    }

    /// Resistance in use (Ω).
    #[getter]
    pub fn resistance(&self) -> f64 {
        self.inner.resistance()
    }

    /// `Circuit::set_sample_rate`: re-prepares the reactive elements and resets the circuit.
    pub fn set_sample_rate(&mut self, sample_rate: f64) {
        self.inner.set_sample_rate(sample_rate);
    }

    pub fn reset(&mut self) {
        self.inner.reset();
    }

    pub fn process_sample(&mut self, sample: f64) -> f64 {
        self.inner.process_sample(sample)
    }

    /// Reset, then process `x` (pywdf `process_signal`).
    pub fn process_signal<'py>(
        &mut self,
        py: Python<'py>,
        x: PyReadonlyArray1<'py, f64>,
    ) -> Bound<'py, PyArray1<f64>> {
        self.inner.reset();
        process_block(&mut self.inner, x).into_pyarray(py)
    }

    /// Process `x` without resetting: the state carries over between calls.
    pub fn process_block<'py>(
        &mut self,
        py: Python<'py>,
        x: PyReadonlyArray1<'py, f64>,
    ) -> Bound<'py, PyArray1<f64>> {
        process_block(&mut self.inner, x).into_pyarray(py)
    }

    /// Reset, then feed a Kronecker delta of amplitude `amp` and length
    /// `n_samples` (pywdf takes a duration in seconds instead).
    #[pyo3(signature = (n_samples, amp = 1.0))]
    pub fn get_impulse_response<'py>(
        &mut self,
        py: Python<'py>,
        n_samples: usize,
        amp: f64,
    ) -> Bound<'py, PyArray1<f64>> {
        self.inner
            .get_impulse_response(n_samples, amp)
            .into_pyarray(py)
    }
}
