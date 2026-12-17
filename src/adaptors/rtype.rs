// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! R-type adaptors: general N-port scattering junctions.
//!
//! An R-type adaptor connects `N` ports through an `N×N` scattering matrix
//! `S`, with `b = S·a`, where `a[i]` is the wave arriving at port `i` and
//! `b[i]` the wave leaving it. `S` depends on the port resistances and is
//! computed by a circuit-specific [`Scatter`] implementation.
//!
//! Two variants are provided:
//!
//! * [`RTypeAdaptor`] — has a port facing the parent (up-port) at index `UP`;
//!   implements [`WdfNode`] and can appear inside a larger tree.
//! * [`RootRTypeAdaptor`] — a root: owns all its ports and drives the sample
//!   cycle through [`WdfRoot`].
//!
//! Ports are a [`PortTuple`] of concrete types; `N`, `S` and the wave arrays
//! live on the stack (`[f64; N]`, `[[f64; N]; N]`). There is no heap
//! allocation and no dynamic dispatch.
//!
//! # Port indices
//!
//! `S`, the waves and the port resistances use the adaptor's port indices
//! `0 … N-1`. For [`RTypeAdaptor`] the up-port sits at index `UP` and tuple
//! element `i` maps to index [`port_index(i, UP)`](crate::adaptors::ports::port_index)
//! (`i` below `UP`, `i + 1` from `UP` on). This matches pywdf's
//! `up_port_idx`, so matrices derived for pywdf can be used unchanged.
//!
//! # Evaluation order (differences from pywdf)
//!
//! srwdf uses the standard WDF order, which differs from pywdf at commit
//! 3a1dac9 in two places:
//!
//! * **E1** — pywdf `RootRTypeAdaptor.compute()` scatters with the waves of
//!   the previous sample. [`RootRTypeAdaptor`]'s `cycle()` collects the reflected
//!   waves first, then scatters, then distributes.
//! * **E2** — pywdf `RTypeAdaptor` returns to its parent the up-port wave of
//!   the previous sample's scattering. [`RTypeAdaptor`] computes the up-port
//!   row of `S·a` from the current waves in `reflected_wave()`, and the other
//!   rows in `accept_incident()`. This requires the up-port to be
//!   reflection-free, `S[UP][UP] = 0`, which [`Scatter`] implementations for
//!   an up-port adaptor must guarantee (checked in debug builds).
//!
//! # Impedance changes
//!
//! `S` is recomputed once per refresh, never in the per-sample path. For
//! [`RTypeAdaptor`] this happens in [`refresh`](WdfNode::refresh), called by
//! the owning root once it has been marked; [`RootRTypeAdaptor`] does it in
//! its own [`cycle`](WdfRoot::cycle) once marked with
//! [`request_refresh`](WdfRoot::request_refresh).

use crate::adaptors::ports::PortTuple;
use crate::node::{WdfNode, WdfRoot};

// ── Scattering-matrix provider ───────────────────────────────────────────────

/// Circuit-specific computation of the scattering matrix.
///
/// Implemented by a (usually small) user type, which may hold the circuit's
/// constants (e.g. op-amp gain and impedances). It is also implemented for
/// plain function pointers with the same signature, for matrices that need
/// no constants.
///
/// Called at construction and on every refresh in which a port resistance
/// changed; never in the per-sample path.
pub trait Scatter<const N: usize>: Send {
    /// Fill `s` from the port resistances `rp`.
    ///
    /// * [`RTypeAdaptor`]: `rp[UP]` is **not** an input (it is set to NaN
    ///   before the call); return the up-port resistance, and make the
    ///   up-port reflection-free (`s[UP][UP] = 0`).
    /// * [`RootRTypeAdaptor`]: all `rp` entries are inputs; the return value
    ///   is ignored.
    ///
    /// `s` holds the previous matrix on entry; every entry must be written.
    fn scatter(&mut self, rp: &[f64; N], s: &mut [[f64; N]; N]) -> f64;
}

impl<const N: usize> Scatter<N> for fn(&[f64; N], &mut [[f64; N]; N]) -> f64 {
    #[inline]
    fn scatter(&mut self, rp: &[f64; N], s: &mut [[f64; N]; N]) -> f64 {
        self(rp, s)
    }
}

/// Tolerance for the reflection-free check `|S[UP][UP]|` in debug builds.
/// Numerically derived matrices (e.g. via a matrix inverse) may leave a
/// rounding residue instead of an exact zero.
const UP_REFLECTION_TOL: f64 = 1e-12;

// ── RTypeAdaptor (with up-port) ──────────────────────────────────────────────

/// N-port R-type adaptor with an up-port at index `UP`.
///
/// `N` counts all ports, the up-port included; the tuple `P` holds the
/// `N - 1` children. Mismatched sizes, or `UP >= N`, are rejected at
/// compile time.
///
/// # Example
///
/// RC low-pass as a three-port series junction (up-port 0, children R and C).
///
/// ```
/// use srwdf::adaptors::rtype::{RTypeAdaptor, Scatter};
/// use srwdf::elements::{Capacitor, IdealVoltageSource, Resistor};
/// use srwdf::node::{WdfNode, WdfRoot};
///
/// /// Series junction, up-port 0 adapted: Ra = Rb + Rc.
/// struct SeriesRc;
///
/// impl Scatter<3> for SeriesRc {
///     fn scatter(&mut self, rp: &[f64; 3], s: &mut [[f64; 3]; 3]) -> f64 {
///         let ra = rp[1] + rp[2];
///         let r = [ra, rp[1], rp[2]];
///         let sum = 2.0 * ra;
///         for i in 0..3 {
///             for j in 0..3 {
///                 let delta = if i == j { 1.0 } else { 0.0 };
///                 s[i][j] = delta - 2.0 * r[i] / sum;
///             }
///         }
///         ra
///     }
/// }
///
/// let fs = 48_000.0;
/// let rtype: RTypeAdaptor<_, _, 3, 0> =
///     RTypeAdaptor::new((Resistor::new(1_000.0), Capacitor::new(1e-6, fs)), SeriesRc);
/// let rp_c = 1.0 / (2.0 * 1e-6 * fs);
/// assert!((rtype.port_resistance() - (1_000.0 + rp_c)).abs() < 1e-9);
///
/// let mut root = IdealVoltageSource::new(rtype);
/// root.set_voltage(1.0);
/// root.cycle();
/// ```
pub struct RTypeAdaptor<P, F, const N: usize, const UP: usize>
where
    P: PortTuple,
    F: Scatter<N>,
{
    /// Child ports (all ports except the up-port).
    pub ports: P,
    scatter: F,
    /// Port resistances; `rp[UP]` is the up-port resistance.
    rp: [f64; N],
    /// Scattering matrix.
    s: [[f64; N]; N],
    /// Waves arriving at the adaptor ports.
    a: [f64; N],
    /// Waves leaving the adaptor ports.
    b: [f64; N],
}

impl<P, F, const N: usize, const UP: usize> RTypeAdaptor<P, F, N, UP>
where
    P: PortTuple,
    F: Scatter<N>,
{
    /// Create the adaptor and compute its initial scattering matrix.
    pub fn new(ports: P, scatter: F) -> Self {
        const {
            assert!(P::LEN + 1 == N, "RTypeAdaptor: tuple length must be N - 1");
            assert!(UP < N, "RTypeAdaptor: UP must be < N");
        };
        let mut adaptor = Self {
            ports,
            scatter,
            rp: [0.0; N],
            s: [[0.0; N]; N],
            a: [0.0; N],
            b: [0.0; N],
        };
        adaptor.calc_impedance();
        adaptor
    }

    /// Current scattering matrix.
    #[inline]
    pub fn s_matrix(&self) -> &[[f64; N]; N] {
        &self.s
    }

    /// Current port resistances; index `UP` is the up-port resistance.
    #[inline]
    pub fn port_resistances(&self) -> &[f64; N] {
        &self.rp
    }

    /// Waves arriving at the adaptor ports after the last sample.
    #[inline]
    pub fn a_vals(&self) -> &[f64; N] {
        &self.a
    }

    /// Waves leaving the adaptor ports after the last sample.
    #[inline]
    pub fn b_vals(&self) -> &[f64; N] {
        &self.b
    }
}

impl<P, F, const N: usize, const UP: usize> WdfNode for RTypeAdaptor<P, F, N, UP>
where
    P: PortTuple,
    F: Scatter<N>,
{
    /// Collect the children's waves and compute the up-port row of `S·a`
    /// from them (E2). `S[UP][UP] = 0`, so `a[UP]` does not contribute.
    #[inline]
    fn reflected_wave(&mut self) -> f64 {
        self.ports.collect_reflected(&mut self.a, UP);
        let mut b_up = 0.0;
        for j in 0..N {
            if j != UP {
                b_up += self.s[UP][j] * self.a[j];
            }
        }
        self.b[UP] = b_up;
        b_up
    }

    /// Store the parent's wave, compute the remaining rows of `S·a` and
    /// distribute them to the children.
    #[inline]
    fn accept_incident(&mut self, wave: f64) {
        self.a[UP] = wave;
        for i in 0..N {
            if i != UP {
                let mut acc = 0.0;
                for j in 0..N {
                    acc += self.s[i][j] * self.a[j];
                }
                self.b[i] = acc;
            }
        }
        self.ports.distribute_incident(&self.b, UP);
    }

    #[inline]
    fn port_resistance(&self) -> f64 {
        self.rp[UP]
    }

    /// Recompute `S` and the up-port resistance from the children's current
    /// port resistances. Local: does not refresh the children.
    fn calc_impedance(&mut self) {
        self.ports.port_resistances(&mut self.rp, UP);
        self.rp[UP] = f64::NAN;
        let rp_up = self.scatter.scatter(&self.rp, &mut self.s);
        self.rp[UP] = rp_up;
        debug_assert!(
            rp_up.is_finite() && rp_up > 0.0,
            "RTypeAdaptor: invalid up-port resistance {rp_up}"
        );
        debug_assert!(
            self.s[UP][UP].abs() <= UP_REFLECTION_TOL,
            "RTypeAdaptor: up-port not reflection-free, S[UP][UP] = {}",
            self.s[UP][UP]
        );
        debug_assert!(
            self.s.iter().flatten().all(|v| v.is_finite()),
            "RTypeAdaptor: non-finite scattering matrix entry"
        );
    }

    fn refresh(&mut self) -> bool {
        if !self.ports.refresh_all() {
            return false;
        }
        let old_rp = self.rp[UP];
        self.calc_impedance();
        self.rp[UP] != old_rp
    }

    fn has_pending(&self) -> bool {
        self.ports.has_pending()
    }

    #[inline]
    fn a_wave(&self) -> f64 {
        self.a[UP]
    }

    #[inline]
    fn b_wave(&self) -> f64 {
        self.b[UP]
    }

    fn reset(&mut self) {
        self.a = [0.0; N];
        self.b = [0.0; N];
        self.ports.reset_all();
    }
}

// ── RootRTypeAdaptor ─────────────────────────────────────────────────────────

/// N-port R-type root (no up-port).
///
/// The tuple `P` holds all `N` ports; a mismatched size is rejected at
/// compile time. Call [`cycle`](WdfRoot::cycle) once per sample.
///
/// # Example
///
/// RC low-pass as a two-port parallel junction (resistive source ∥ C),
/// with a plain function as the [`Scatter`] provider.
///
/// ```
/// use srwdf::adaptors::rtype::RootRTypeAdaptor;
/// use srwdf::elements::{Capacitor, ResistiveVoltageSource};
/// use srwdf::node::{WdfNode, WdfRoot};
///
/// /// Parallel junction: S[i][j] = 2·G[j]/Gt − δ(i,j).
/// fn parallel2(rp: &[f64; 2], s: &mut [[f64; 2]; 2]) -> f64 {
///     let g = [1.0 / rp[0], 1.0 / rp[1]];
///     let gt = g[0] + g[1];
///     for i in 0..2 {
///         for j in 0..2 {
///             let delta = if i == j { 1.0 } else { 0.0 };
///             s[i][j] = 2.0 * g[j] / gt - delta;
///         }
///     }
///     0.0 // ignored by roots
/// }
///
/// type Parallel2 = fn(&[f64; 2], &mut [[f64; 2]; 2]) -> f64;
///
/// let fs = 48_000.0;
/// let mut root: RootRTypeAdaptor<_, Parallel2, 2> = RootRTypeAdaptor::new(
///     (ResistiveVoltageSource::new(1_000.0), Capacitor::new(1e-6, fs)),
///     parallel2,
/// );
/// root.ports.0.set_voltage(1.0);
/// root.cycle();
/// assert!(root.ports.1.wave_to_voltage() > 0.0);
///
/// // Impedance change: mark the root, S is recomputed by the next cycle.
/// if root.ports.0.set_resistance(2_200.0) {
///     root.request_refresh();
/// }
/// root.cycle();
/// assert_eq!(root.port_resistances()[0], 2_200.0);
/// ```
pub struct RootRTypeAdaptor<P, F, const N: usize>
where
    P: PortTuple,
    F: Scatter<N>,
{
    /// All ports.
    pub ports: P,
    scatter: F,
    /// Port resistances.
    rp: [f64; N],
    /// Scattering matrix.
    s: [[f64; N]; N],
    /// Waves arriving at the adaptor ports (the ports' reflected waves).
    a: [f64; N],
    /// Waves leaving the adaptor ports.
    b: [f64; N],
    /// Set by `request_refresh()`, cleared by the next `cycle()`.
    dirty: bool,
}

impl<P, F, const N: usize> RootRTypeAdaptor<P, F, N>
where
    P: PortTuple,
    F: Scatter<N>,
{
    /// Create the root and compute its initial scattering matrix.
    pub fn new(ports: P, scatter: F) -> Self {
        const { assert!(P::LEN == N, "RootRTypeAdaptor: tuple length must equal N") };
        let mut root = Self {
            ports,
            scatter,
            rp: [0.0; N],
            s: [[0.0; N]; N],
            a: [0.0; N],
            b: [0.0; N],
            dirty: false,
        };
        root.update_matrix();
        root
    }

    /// Recompute `S` from the ports' current port resistances.
    fn update_matrix(&mut self) {
        self.ports.port_resistances(&mut self.rp, N);
        let _ = self.scatter.scatter(&self.rp, &mut self.s);
        debug_assert!(
            self.s.iter().flatten().all(|v| v.is_finite()),
            "RootRTypeAdaptor: non-finite scattering matrix entry"
        );
    }

    /// Current scattering matrix.
    #[inline]
    pub fn s_matrix(&self) -> &[[f64; N]; N] {
        &self.s
    }

    /// Port resistances used by the current scattering matrix.
    #[inline]
    pub fn port_resistances(&self) -> &[f64; N] {
        &self.rp
    }

    /// Waves arriving at the adaptor ports in the last cycle (the ports'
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

impl<P, F, const N: usize> WdfRoot for RootRTypeAdaptor<P, F, N>
where
    P: PortTuple,
    F: Scatter<N>,
{
    #[inline]
    fn request_refresh(&mut self) {
        self.dirty = true;
    }

    /// Execute one sample: refresh if marked (recomputing `S` once if a port
    /// resistance changed), collect the ports' reflected waves, scatter
    /// `b = S·a`, distribute `b` to the ports (standard order, see E1 in the
    /// module documentation).
    #[inline]
    fn cycle(&mut self) {
        debug_assert!(
            self.dirty || !self.ports.has_pending(),
            "RootRTypeAdaptor: pending impedance change in a root that was not marked"
        );
        if self.dirty {
            self.dirty = false;
            if self.ports.refresh_all() {
                self.update_matrix();
            }
        }
        self.ports.collect_reflected(&mut self.a, N);
        for i in 0..N {
            let mut acc = 0.0;
            for j in 0..N {
                acc += self.s[i][j] * self.a[j];
            }
            self.b[i] = acc;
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
