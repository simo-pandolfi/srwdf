// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! # srwdf — Wave Digital Filter framework for Rust
//!
//! `srwdf` is a Rust port of [pywdf](https://github.com/gusanthon/pywdf),
//! a Python framework for modelling and simulating Wave Digital Filter (WDF)
//! circuits.  It provides all the building blocks needed to assemble and
//! simulate virtual-analog circuit models in real time.
//!
//! ## Crate structure
//!
//! | Module | Contents |
//! |---|---|
//! | [`node`] | Core traits: [`WdfNode`] (tree ports) and [`WdfRoot`] (tree roots) |
//! | [`elements`] | Resistor, NegativeResistor, Capacitor, Inductor, sources, terminations, diodes |
//! | [`adaptors`] | Series, Parallel, PolarityInverter, N-port parallel, R-type (N-port) |
//! | [`circuit`] | [`Circuit`] trait with batch and lifecycle helpers |
//! | `circuits` | Ready-made circuits (feature `circuits`) |
//!
//! ## Quick start: RC low-pass filter
//!
//! As in pywdf `rclowpass.py`, a polarity inverter between the source and
//! the series adaptor makes the capacitor voltage the non-inverted output.
//!
//! ```rust
//! use srwdf::circuit::Circuit;
//! use srwdf::elements::{Resistor, Capacitor, IdealVoltageSource};
//! use srwdf::adaptors::{PolarityInverter, SeriesAdaptor};
//! use srwdf::node::{WdfNode, WdfRoot};
//!
//! struct RcLowpass {
//!     root: IdealVoltageSource<PolarityInverter<SeriesAdaptor<Resistor, Capacitor>>>,
//! }
//!
//! impl RcLowpass {
//!     fn new(r: f64, c: f64, fs: f64) -> Self {
//!         Self {
//!             root: IdealVoltageSource::new(PolarityInverter::new(
//!                 SeriesAdaptor::new(Resistor::new(r), Capacitor::new(c, fs)),
//!             )),
//!         }
//!     }
//!
//!     /// Impedance change: the setter reports a change, the root is marked
//!     /// and applies it in its next cycle.
//!     fn set_resistance(&mut self, r: f64) {
//!         if self.root.next.inner.p1.set_resistance(r) {
//!             self.root.request_refresh();
//!         }
//!     }
//! }
//!
//! impl Circuit for RcLowpass {
//!     #[inline]
//!     fn process_sample(&mut self, x: f64) -> f64 {
//!         self.root.set_voltage(x);
//!         self.root.cycle();
//!         self.root.next.inner.p2.wave_to_voltage()
//!     }
//!     fn update_sample_rate(&mut self, fs: f64) -> bool {
//!         let changed = self.root.next.inner.p2.prepare(fs);
//!         if changed {
//!             self.root.request_refresh();
//!         }
//!         changed
//!     }
//!     fn reset(&mut self) { self.root.reset(); }
//! }
//!
//! let mut lp = RcLowpass::new(1_000.0, 10e-6, 48_000.0);
//! let ir = lp.get_impulse_response(512, 1.0);
//! assert!(ir[0] > 0.0);
//!
//! lp.set_resistance(2_200.0);
//! let ir = lp.get_impulse_response(512, 1.0);
//! ```
//!
//! ## Credits & Attribution
//!
//! srwdf is a Rust port of **pywdf** by Gustav Anthon
//! (MIT License — <https://github.com/gusanthon/pywdf>).
//!
//! The library is described in:
//! > G. Anthon, X. Lizarraga-Seijas, F. Font, "pywdf: An Open Source Library
//! > for Prototyping and Simulating Wave Digital Filter Circuits in Python",
//! > *Proc. DAFx-23*, Copenhagen, 2023, pp. 335–341.
//!
//! pywdf is in turn based on chowdsp_wdf by Jatin Chowdhury (BSD 3-Clause —
//! <https://github.com/Chowdhury-DSP/chowdsp_wdf>), whose design also
//! informed the N-port R-type adaptors, and the `omega4` approximation comes
//! from code by Stefano D'Angelo (MIT License).
//!
//! The Wave Digital Filter theory is due to A. Fettweis, "Wave digital
//! filters: Theory and practice", *Proc. IEEE*, vol. 74, no. 2, 1986.
//!
//! See `ATTRIBUTION.md` for the notices and full details.
//!
//! ## Features
//!
//! | Feature | Adds |
//! |---|---|
//! | *(default)* | Core WDF elements, no extra deps |
//! | `wav-io` | `circuit::wav_io` via `hound` |
//! | `analysis` | `circuit::analysis` and the SVG plots of `Circuit` (`plot_impulse_response`, `plot_freqz`, `plot_freqz_list`, `ac_transient_analysis`) via `rustfft` and `plotters` (SVG backend only) |
//! | `circuits` | `circuits`: ready-made circuits, no extra deps |

pub mod adaptors;
pub mod circuit;
#[cfg(feature = "circuits")]
pub mod circuits;
pub mod elements;
pub mod node;

// Convenience re-exports at crate root.
pub use adaptors::{
    ParallelAdaptor, ParallelNAdaptor, PolarityInverter, PortTuple, RTypeAdaptor,
    RootParallelNAdaptor, RootRTypeAdaptor, Scatter, SeriesAdaptor,
};
pub use circuit::Circuit;
pub use elements::{
    Capacitor, Diode, DiodePair, IdealVoltageSource, Inductor, NegativeResistor, OpenCircuit,
    ResistiveVoltageSource, Resistor, RootSwitch, ShortCircuit, Switch,
};
pub use node::{WdfNode, WdfRoot};
