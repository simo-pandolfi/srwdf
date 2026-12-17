// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Python wrapper of `srwdf::circuits::VoltageDivider` (pywdf `VoltageDivider`).
//!
//! Method names and semantics follow the pywdf `Circuit` class:
//! `process_signal` and `get_impulse_response` reset the circuit first,
//! `process_sample` does not. `process_block` is the non-resetting
//! counterpart of `process_signal`. The setters keep the pywdf names
//! `set_R1` and `set_R2`.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;

use srwdf::circuit::Circuit;
use srwdf::circuits::VoltageDivider;

use super::process_block;

/// Voltage divider (`srwdf::circuits::VoltageDivider`).
#[pyclass(name = "VoltageDivider")]
pub struct PyVoltageDivider {
    inner: VoltageDivider,
}

#[pymethods]
impl PyVoltageDivider {
    /// `fs` in Hz, `R1_val` and `R2_val` in Ω, as pywdf
    /// `VoltageDivider(fs, R1_val, R2_val)`.
    #[new]
    pub fn new(fs: f64, r1_val: f64, r2_val: f64) -> Self {
        Self {
            inner: VoltageDivider::new(fs, r1_val, r2_val),
        }
    }

    #[pyo3(name = "set_R1")]
    pub fn set_r1(&mut self, new_r: f64) {
        self.inner.set_r1(new_r);
    }

    #[pyo3(name = "set_R2")]
    pub fn set_r2(&mut self, new_r: f64) {
        self.inner.set_r2(new_r);
    }

    #[getter(R1)]
    pub fn r1(&self) -> f64 {
        self.inner.r1()
    }

    #[getter(R2)]
    pub fn r2(&self) -> f64 {
        self.inner.r2()
    }

    #[getter]
    pub fn fs(&self) -> f64 {
        self.inner.sample_rate()
    }

    /// `Circuit::set_sample_rate`: stores the rate (no reactive elements).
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
