// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Python wrapper of `srwdf::circuits::RcLowpass` (pywdf `RCLowPass`).
//!
//! Method names and semantics follow the pywdf `Circuit` class:
//! `process_signal` and `get_impulse_response` reset the circuit first,
//! `process_sample` does not. `process_block` is the non-resetting
//! counterpart of `process_signal`.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;

use srwdf::circuit::Circuit;
use srwdf::circuits::RcLowpass;

use super::process_block;

/// RC low-pass filter (`srwdf::circuits::RcLowpass`).
#[pyclass(name = "RcLowpass")]
pub struct PyRcLowpass {
    inner: RcLowpass,
}

#[pymethods]
impl PyRcLowpass {
    /// `sample_rate` and `cutoff` in Hz, as pywdf `RCLowPass(sample_rate, cutoff)`.
    #[new]
    pub fn new(sample_rate: f64, cutoff: f64) -> Self {
        Self {
            inner: RcLowpass::new(sample_rate, cutoff),
        }
    }

    pub fn set_cutoff(&mut self, cutoff: f64) {
        self.inner.set_cutoff(cutoff);
    }

    #[getter]
    pub fn cutoff(&self) -> f64 {
        self.inner.cutoff()
    }

    #[getter]
    pub fn fs(&self) -> f64 {
        self.inner.sample_rate()
    }

    #[getter]
    pub fn resistance(&self) -> f64 {
        self.inner.resistance()
    }

    /// `Circuit::set_sample_rate`: prepares C and resets if the rate changed.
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
