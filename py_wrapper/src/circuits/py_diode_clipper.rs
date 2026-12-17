// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Python wrapper of `srwdf::circuits::DiodeClipper`.
//!
//! Method names and semantics follow the pywdf `Circuit` class:
//! `process_signal` and `get_impulse_response` reset the circuit first,
//! `process_sample` does not. `process_block` is the non-resetting
//! counterpart of `process_signal`.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;

use srwdf::circuit::Circuit;
use srwdf::circuits::diode_clipper::{DiodeClipper, DiodeModel};

use super::process_block;

/// Diode clipper (`srwdf::circuits::DiodeClipper`).
#[pyclass(name = "DiodeClipper")]
pub struct PyDiodeClipper {
    inner: DiodeClipper,
}

#[pymethods]
impl PyDiodeClipper {
    /// `fs` in Hz, `gain_db` in dB; N914 diodes by default, otherwise
    /// `saturation_current` in A and `emission_voltage` in V.
    #[new]
    #[pyo3(signature = (
        fs,
        gain_db = 0.0,
        saturation_current = DiodeModel::N914.saturation_current,
        emission_voltage = DiodeModel::N914.emission_voltage,
    ))]
    pub fn new(fs: f64, gain_db: f64, saturation_current: f64, emission_voltage: f64) -> Self {
        let diodes = DiodeModel {
            saturation_current,
            emission_voltage,
        };
        Self {
            inner: DiodeClipper::new(fs, gain_db, diodes),
        }
    }

    pub fn set_gain_db(&mut self, gain_db: f64) {
        self.inner.set_gain_db(gain_db);
    }

    pub fn set_diodes(&mut self, saturation_current: f64, emission_voltage: f64) {
        self.inner.set_diodes(DiodeModel {
            saturation_current,
            emission_voltage,
        });
    }

    /// `Circuit::set_sample_rate`: re-prepares the capacitor and resets the circuit.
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
