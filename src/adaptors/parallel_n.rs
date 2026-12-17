// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! N-port parallel adaptor — connects N sub-trees in parallel.
//!
//! All ports share the same voltage. With child conductances `Gⱼ = 1/Rpⱼ`,
//! the port facing the parent (up-port) is made reflection-free by choosing
//! `G_up = Σ Gⱼ`, i.e. `Rp = 1 / Σ Gⱼ`. With the weights `γⱼ = Gⱼ / G_up`
//! (which sum to 1):
//!
//! ```text
//! b_up = s = Σ γⱼ·aⱼ        (does not depend on a_up)
//! bⱼ   = s + a_up − aⱼ
//! ```
//!
//! where `aⱼ` is the wave arriving from child `j` (the child's reflected
//! wave) and `bⱼ` is the wave sent back to it. This is the scattering of the
//! full parallel junction, `b = S·a` with `S = 2·𝟙·Gᵀ/Gt − I`, evaluated in
//! O(N) without the matrix. Rounding differs from an explicit `S·a`
//! (expected relative error ~1e-15).
//!
//! [`RootParallelNAdaptor`] is the root variant (no up-port). With
//! `γⱼ = Gⱼ / Gt` over all its ports:
//!
//! ```text
//! bᵢ = 2·Σ γⱼ·aⱼ − aᵢ
//! ```
//!
//! Not present in pywdf, which builds N-port parallel junctions as R-type
//! adaptors.

use crate::adaptors::ports::PortTuple;
use crate::node::{WdfNode, WdfRoot};

/// N-port parallel adaptor with an up-port.
///
/// The children are a [`PortTuple`] of `N` concrete port types, owned by
/// value and accessible as `ports.0`, `ports.1`, …. `N` is the number of
/// children; the up-port is not counted. A tuple whose length differs from
/// `N` is rejected at compile time.
///
/// # Impedance changes
///
/// Changing a child's impedance does not update the adaptor immediately: the
/// change is applied by [`refresh`](WdfNode::refresh), which the owning root
/// calls in its `cycle()` once it has been marked.
///
/// # Example
/// ```
/// use srwdf::elements::{Resistor, Capacitor};
/// use srwdf::adaptors::ParallelNAdaptor;
/// use srwdf::node::WdfNode;
///
/// let fs = 48_000.0_f64;
/// let mut p: ParallelNAdaptor<_, 3> = ParallelNAdaptor::new((
///     Resistor::new(1_000.0),
///     Resistor::new(2_200.0),
///     Capacitor::new(10e-6, fs),
/// ));
/// let g_c = 2.0 * 10e-6 * fs;
/// let expected = 1.0 / (1.0 / 1_000.0 + 1.0 / 2_200.0 + g_c);
/// assert!((p.port_resistance() - expected).abs() < 1e-12);
///
/// // A child change is applied by refresh(), normally called by the root.
/// assert!(p.ports.1.set_resistance(4_700.0));
/// assert!(p.refresh());
/// let expected = 1.0 / (1.0 / 1_000.0 + 1.0 / 4_700.0 + g_c);
/// assert!((p.port_resistance() - expected).abs() < 1e-12);
/// ```
#[derive(Debug)]
pub struct ParallelNAdaptor<P: PortTuple, const N: usize> {
    /// Child ports.
    pub ports: P,
    /// Up-port resistance: `Rp = 1 / Σ Gⱼ`.
    rp: f64,
    /// Child weights `γⱼ = Gⱼ / Σ G`.
    gamma: [f64; N],
    /// Waves arriving from the children (their reflected waves).
    a_ports: [f64; N],
    /// Incident wave at the up-port.
    a: f64,
    /// Reflected wave at the up-port (`s = Σ γⱼ·aⱼ`).
    b: f64,
}

impl<P: PortTuple, const N: usize> ParallelNAdaptor<P, N> {
    /// Create an N-port parallel adaptor and compute its initial impedance.
    pub fn new(ports: P) -> Self {
        const { assert!(P::LEN == N, "ParallelNAdaptor: tuple length must equal N") };
        let mut adaptor = Self {
            ports,
            rp: 0.0,
            gamma: [0.0; N],
            a_ports: [0.0; N],
            a: 0.0,
            b: 0.0,
        };
        adaptor.calc_impedance();
        adaptor
    }
}

impl<P: PortTuple, const N: usize> WdfNode for ParallelNAdaptor<P, N> {
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.ports.collect_reflected(&mut self.a_ports, N);
        let mut s = 0.0;
        for (&g, &a) in self.gamma.iter().zip(&self.a_ports) {
            s += g * a;
        }
        self.b = s;
        self.b
    }

    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        // Twice the junction voltage: 2v = s + a_up.
        let c = self.b + wave;
        let mut b_ports = [0.0_f64; N];
        for (b, &a) in b_ports.iter_mut().zip(&self.a_ports) {
            *b = c - a;
        }
        self.ports.distribute_incident(&b_ports, N);
        self.a = wave;
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rp
    }

    /// Recompute `Rp` and the weights from the children's current port
    /// resistances. Local: does not refresh the children.
    fn calc_impedance(&mut self) {
        let mut rp_ports = [0.0_f64; N];
        self.ports.port_resistances(&mut rp_ports, N);
        let mut g_sum = 0.0;
        for (g, &r) in self.gamma.iter_mut().zip(&rp_ports) {
            *g = 1.0 / r;
            g_sum += *g;
        }
        for g in &mut self.gamma {
            *g /= g_sum;
        }
        self.rp = 1.0 / g_sum;
    }

    fn refresh(&mut self) -> bool {
        if !self.ports.refresh_all() {
            return false;
        }
        let old_rp = self.rp;
        self.calc_impedance();
        self.rp != old_rp
    }

    fn has_pending(&self) -> bool {
        self.ports.has_pending()
    }

    #[inline]
    fn a_wave(&self) -> f64 {
        self.a
    }

    #[inline]
    fn b_wave(&self) -> f64 {
        self.b
    }

    fn reset(&mut self) {
        self.a = 0.0;
        self.b = 0.0;
        self.a_ports = [0.0; N];
        self.ports.reset_all();
    }
}

// ── RootParallelNAdaptor ─────────────────────────────────────────────────────

/// N-port parallel junction as a root (no up-port).
///
/// The ports are a [`PortTuple`] of `N` concrete port types, accessible as
/// `ports.0`, `ports.1`, …. A tuple whose length differs from `N` is rejected
/// at compile time. Call [`cycle`](WdfRoot::cycle) once per sample.
///
/// # Example
/// ```
/// use srwdf::elements::{Capacitor, Resistor, ResistiveVoltageSource};
/// use srwdf::adaptors::RootParallelNAdaptor;
/// use srwdf::node::{WdfNode, WdfRoot};
///
/// let fs = 48_000.0_f64;
/// let mut root: RootParallelNAdaptor<_, 3> = RootParallelNAdaptor::new((
///     ResistiveVoltageSource::new(1_000.0),
///     Resistor::new(10_000.0),
///     Capacitor::new(1e-6, fs),
/// ));
/// root.ports.0.set_voltage(1.0);
/// root.cycle();
/// assert!(root.ports.2.wave_to_voltage() > 0.0);
///
/// // Impedance change: mark the root, applied by the next cycle.
/// if root.ports.1.set_resistance(4_700.0) {
///     root.request_refresh();
/// }
/// root.cycle();
/// assert_eq!(root.port_resistances()[1], 4_700.0);
/// ```
#[derive(Debug)]
pub struct RootParallelNAdaptor<P: PortTuple, const N: usize> {
    /// All ports.
    pub ports: P,
    /// Port resistances used by the current weights.
    rp: [f64; N],
    /// Port weights `γⱼ = Gⱼ / Gt`.
    gamma: [f64; N],
    /// Waves arriving at the junction (the ports' reflected waves).
    a: [f64; N],
    /// Waves sent to the ports.
    b: [f64; N],
    /// Set by `request_refresh()`, cleared by the next `cycle()`.
    dirty: bool,
}

impl<P: PortTuple, const N: usize> RootParallelNAdaptor<P, N> {
    /// Create the root and compute its initial weights.
    pub fn new(ports: P) -> Self {
        const {
            assert!(
                P::LEN == N,
                "RootParallelNAdaptor: tuple length must equal N"
            )
        };
        let mut root = Self {
            ports,
            rp: [0.0; N],
            gamma: [0.0; N],
            a: [0.0; N],
            b: [0.0; N],
            dirty: false,
        };
        root.update_weights();
        root
    }

    /// Recompute the weights from the ports' current port resistances.
    fn update_weights(&mut self) {
        self.ports.port_resistances(&mut self.rp, N);
        let mut g_sum = 0.0;
        for (g, &r) in self.gamma.iter_mut().zip(&self.rp) {
            *g = 1.0 / r;
            g_sum += *g;
        }
        for g in &mut self.gamma {
            *g /= g_sum;
        }
    }

    /// Port resistances used by the current weights.
    #[inline]
    pub fn port_resistances(&self) -> &[f64; N] {
        &self.rp
    }

    /// Waves arriving at the junction in the last cycle (the ports'
    /// reflected waves, collected before scattering).
    #[inline]
    pub fn a_vals(&self) -> &[f64; N] {
        &self.a
    }

    /// Waves sent to the ports in the last cycle.
    #[inline]
    pub fn b_vals(&self) -> &[f64; N] {
        &self.b
    }
}

impl<P: PortTuple, const N: usize> WdfRoot for RootParallelNAdaptor<P, N> {
    #[inline]
    fn request_refresh(&mut self) {
        self.dirty = true;
    }

    /// Execute one sample: refresh if marked (recomputing the weights once if
    /// a port resistance changed), collect, scatter, distribute.
    #[inline]
    fn cycle(&mut self) {
        debug_assert!(
            self.dirty || !self.ports.has_pending(),
            "RootParallelNAdaptor: pending impedance change in a root that was not marked"
        );
        if self.dirty {
            self.dirty = false;
            if self.ports.refresh_all() {
                self.update_weights();
            }
        }
        self.ports.collect_reflected(&mut self.a, N);
        // Twice the junction voltage: 2v = 2·Σ γⱼ·aⱼ.
        let mut s = 0.0;
        for (&g, &a) in self.gamma.iter().zip(&self.a) {
            s += g * a;
        }
        let v2 = 2.0 * s;
        for (b, &a) in self.b.iter_mut().zip(&self.a) {
            *b = v2 - a;
        }
        self.ports.distribute_incident(&self.b, N);
    }

    /// Reset all wave state, in the root and in every port.
    fn reset(&mut self) {
        self.a = [0.0; N];
        self.b = [0.0; N];
        self.ports.reset_all();
    }
}
