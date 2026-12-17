// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Python wrapper of `srwdf::circuits::PassiveApf` (pywdf `PassiveAPF`,
//! corrected: E12, E13).
//!
//! Method names and semantics follow the pywdf `Circuit` class:
//! `process_signal` and `get_impulse_response` reset the circuit first,
//! `process_sample` does not. `process_block` is the non-resetting
//! counterpart of `process_signal`.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;

use srwdf::circuit::Circuit;
use srwdf::circuits::PassiveApf;

use super::process_block;

/// Passive all-pass filter (`srwdf::circuits::PassiveApf`).
#[pyclass(name = "PassiveApf")]
pub struct PyPassiveApf {
    inner: PassiveApf,
}

#[pymethods]
impl PyPassiveApf {
    /// `sample_rate` in Hz, `cutoff` in rad/s, as pywdf
    /// `PassiveAPF(sample_rate, cutoff=1000)`.
    #[new]
    #[pyo3(signature = (sample_rate, cutoff = srwdf::circuits::passive_apf::DEFAULT_CUTOFF))]
    pub fn new(sample_rate: f64, cutoff: f64) -> Self {
        Self {
            inner: PassiveApf::new(sample_rate, cutoff),
        }
    }

    pub fn set_cutoff(&mut self, cutoff: f64) {
        self.inner.set_cutoff(cutoff);
    }

    #[getter]
    pub fn cutoff(&self) -> f64 {
        self.inner.cutoff()
    }

    /// Current capacitance of C1 (F), pywdf `C1_value`.
    #[getter]
    #[pyo3(name = "C1_value")]
    pub fn c1_value(&self) -> f64 {
        self.inner.capacitance()
    }

    #[getter]
    pub fn fs(&self) -> f64 {
        self.inner.sample_rate()
    }

    /// `Circuit::set_sample_rate`: re-prepares the capacitors and resets the circuit.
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
