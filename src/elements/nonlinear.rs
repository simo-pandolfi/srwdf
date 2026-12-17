// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Non-linear WDF one-ports: diode and anti-parallel diode pair.
//!
//! Both elements are *roots*: they own the subtree below them and drive the
//! sample cycle through [`WdfRoot`]. The reflected wave is computed in closed
//! form with the Wright omega function, as in pywdf. The wave-domain diode
//! equations are from:
//!
//! > K. J. Werner, V. Nangia, A. Bernardini, J. O. Smith III, A. Sarti,
//! > "An Improved and Generalized Diode Clipper Model for Wave Digital
//! > Filters", *AES 139th Convention*, New York, 2015.
//!
//! and the Wright omega approximation [`omega4`] is from:
//!
//! > S. D'Angelo, L. Gabrielli, L. Turchet, "Fast Approximation of the
//! > Lambert W Function for Virtual Analog Modelling", *Proc. DAFx-19*,
//! > Birmingham, 2019.
//!
//! Diode equations follow the Shockley ideal-diode model:
//! `I = Is · (exp(V / (n·Vt)) - 1)`, with no series resistance. The
//! `n_diodes` parameter only multiplies the thermal voltage: it stands for
//! `n` identical diodes in series, or equally for one diode with ideality
//! factor `n` (non-integer values are allowed).
//!
//! The cached coefficients depend on the child's port resistance and are
//! recomputed automatically by the refresh in [`cycle`](WdfRoot::cycle).

use crate::node::{WdfNode, WdfRoot};

// ── Wright-Omega approximation ─────────────────────────────────────────────

/// Approximation ω4 of the Wright omega function `ω(x)`, the solution of
/// `ω + ln ω = x`.
///
/// D'Angelo, Gabrielli, Turchet (DAFx-19, §3.1): ω3 is `0` below
/// `x1 ≈ −3.3415`, a cubic polynomial up to `x2 = 8` and `x − ln x` above;
/// ω4 is ω3 plus one Newton-Raphson step. Ported directly from pywdf
/// `omega4(x)`, with the standard library `exp` and `ln`. The relative error
/// against an accurate evaluation reaches a few percent (see
/// `VALIDATION.md`).
///
/// Used internally by [`Diode`] and [`DiodePair`].
#[inline]
pub fn omega4(x: f64) -> f64 {
    const X1: f64 = -3.341_459_552_768_62;
    const X2: f64 = 8.0;
    const A: f64 = -1.314_293_149_877_8e-3;
    const B: f64 = 4.775_931_364_975_583e-2;
    const C: f64 = 3.631_952_663_804_445e-1;
    const D: f64 = 6.313_183_464_296_682e-1;

    let y = if x < X1 {
        0.0
    } else if x < X2 {
        D + x * (C + x * (B + x * A))
    } else {
        x - x.ln()
    };
    // One Newton-Raphson refinement step.
    y - (y - (x - y).exp()) / (y + 1.0)
}

// ── Shared coefficients ──────────────────────────────────────────────────────

/// Diode parameters and the coefficients derived from them and from the
/// child's port resistance.
#[derive(Debug, Clone)]
struct DiodeCoeffs {
    /// Saturation current (A).
    is: f64,
    /// Thermal voltage × n_diodes (V).
    vt: f64,
    /// 1 / vt.
    one_over_vt: f64,
    /// `2 · Rp · Is`.
    two_r_is: f64,
    /// `Rp · Is / Vt`.
    r_is_over_vt: f64,
    /// `ln(Rp · Is / Vt)`.
    log_r_is_over_vt: f64,
}

impl DiodeCoeffs {
    fn new(is: f64, vt: f64, n_diodes: f64, rp: f64) -> Self {
        let mut c = Self {
            is: 0.0,
            vt: 0.0,
            one_over_vt: 0.0,
            two_r_is: 0.0,
            r_is_over_vt: 0.0,
            log_r_is_over_vt: 0.0,
        };
        c.set_params(is, vt, n_diodes, rp);
        c
    }

    fn set_params(&mut self, is: f64, vt: f64, n_diodes: f64, rp: f64) {
        debug_assert!(
            is.is_finite() && is > 0.0,
            "Diode: invalid saturation current {is}"
        );
        debug_assert!(
            vt.is_finite() && vt > 0.0,
            "Diode: invalid thermal voltage {vt}"
        );
        debug_assert!(
            n_diodes.is_finite() && n_diodes > 0.0,
            "Diode: invalid n_diodes {n_diodes}"
        );
        self.is = is;
        self.vt = vt * n_diodes;
        self.one_over_vt = 1.0 / self.vt;
        self.update_rp(rp);
    }

    fn update_rp(&mut self, rp: f64) {
        let r_is = rp * self.is;
        self.two_r_is = 2.0 * r_is;
        self.r_is_over_vt = r_is / self.vt;
        self.log_r_is_over_vt = self.r_is_over_vt.ln();
    }
}

// ── Diode ──────────────────────────────────────────────────────────────────

/// A single forward-biased diode (or stack of `n` identical diodes in series).
///
/// This is a **root** element: it cannot be placed inside an adaptor.
/// It owns the subtree below it (the child's `Rp` supplies the wave-domain
/// source resistance seen by the diode).
///
/// `N` is the concrete type of the child subtree.  Using a generic parameter
/// (rather than `Box<dyn WdfNode>`) keeps the child accessible by concrete type
/// so that setters like `set_voltage()` can be called without downcasting.
///
/// # Parameters
/// * `Is`  — saturation current in A (typical: 2.52e-9 for 1N4148)
/// * `Vt`  — thermal voltage in V    (typical: 25.85 mV at 300 K)
/// * `n_diodes` — number of diodes in series (multiplies `Vt`)
///
/// # Example
/// ```
/// use srwdf::elements::ResistiveVoltageSource;
/// use srwdf::elements::nonlinear::Diode;
/// use srwdf::node::WdfRoot;
///
/// let src = ResistiveVoltageSource::new(2_200.0);
/// let mut d = Diode::new(src, 2.52e-9, 25.85e-3, 1.0);
/// d.next.set_voltage(0.5);
/// d.cycle();
///
/// // Impedance change below the diode: mark the root; the coefficients are
/// // recomputed by the next cycle.
/// if d.next.set_resistance(4_700.0) {
///     d.request_refresh();
/// }
/// d.cycle();
/// println!("Diode voltage: {:.4}", d.voltage());
/// ```
#[derive(Debug, Clone)]
pub struct Diode<N: WdfNode> {
    /// Child subtree (owns the circuit below the diode).
    /// Public so callers can access setters (e.g. `set_voltage`) directly.
    pub next: N,
    coeffs: DiodeCoeffs,
    /// Set by `request_refresh()`, cleared by the next `cycle()`.
    dirty: bool,
    a: f64,
    b: f64,
}

impl<N: WdfNode> Diode<N> {
    /// Create a diode owning child subtree `next`.
    pub fn new(next: N, is: f64, vt: f64, n_diodes: f64) -> Self {
        let coeffs = DiodeCoeffs::new(is, vt, n_diodes, next.port_resistance());
        Self {
            next,
            coeffs,
            dirty: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Update the diode parameters and recompute the coefficients
    /// immediately. These are parameters of the root itself, not
    /// impedances: no marking is needed.
    pub fn set_diode_params(&mut self, is: f64, vt: f64, n_diodes: f64) {
        self.coeffs
            .set_params(is, vt, n_diodes, self.next.port_resistance());
    }

    /// Port voltage at the diode after the last cycle.
    #[inline]
    pub fn voltage(&self) -> f64 {
        (self.a + self.b) * 0.5
    }
}

impl<N: WdfNode> WdfRoot for Diode<N> {
    #[inline]
    fn request_refresh(&mut self) {
        self.dirty = true;
    }

    /// Execute one WDF cycle: refresh if marked, propagate, scatter
    /// (nonlinear), accept.
    #[inline]
    fn cycle(&mut self) {
        debug_assert!(
            self.dirty || !self.next.has_pending(),
            "Diode: pending impedance change in a root that was not marked"
        );
        if self.dirty {
            self.dirty = false;
            if self.next.refresh() {
                self.coeffs.update_rp(self.next.port_resistance());
            }
        }
        let c = &self.coeffs;
        self.a = self.next.reflected_wave();
        self.b = self.a + c.two_r_is
            - 2.0 * c.vt * omega4(c.log_r_is_over_vt + self.a * c.one_over_vt + c.r_is_over_vt);
        self.next.accept_incident(self.b);
    }

    /// Reset all wave state (root and subtree).
    fn reset(&mut self) {
        self.a = 0.0;
        self.b = 0.0;
        self.next.reset();
    }
}

// ── DiodePair ────────────────────────────────────────────────────────────────

/// Anti-parallel diode pair (two identical diodes, one in each direction).
///
/// Produces symmetric soft-clipping.  Parameters identical to [`Diode`].
/// The child subtree is owned by value and accessible as `self.next`.
#[derive(Debug, Clone)]
pub struct DiodePair<N: WdfNode> {
    /// Child subtree.
    pub next: N,
    coeffs: DiodeCoeffs,
    /// Set by `request_refresh()`, cleared by the next `cycle()`.
    dirty: bool,
    a: f64,
    b: f64,
}

impl<N: WdfNode> DiodePair<N> {
    /// Create an anti-parallel diode pair owning child subtree `next`.
    pub fn new(next: N, is: f64, vt: f64, n_diodes: f64) -> Self {
        let coeffs = DiodeCoeffs::new(is, vt, n_diodes, next.port_resistance());
        Self {
            next,
            coeffs,
            dirty: false,
            a: 0.0,
            b: 0.0,
        }
    }

    /// Update the diode parameters and recompute the coefficients
    /// immediately. These are parameters of the root itself, not
    /// impedances: no marking is needed.
    pub fn set_diode_params(&mut self, is: f64, vt: f64, n_diodes: f64) {
        self.coeffs
            .set_params(is, vt, n_diodes, self.next.port_resistance());
    }

    /// Port voltage at the diode pair after the last cycle.
    #[inline]
    pub fn voltage(&self) -> f64 {
        (self.a + self.b) * 0.5
    }
}

impl<N: WdfNode> WdfRoot for DiodePair<N> {
    #[inline]
    fn request_refresh(&mut self) {
        self.dirty = true;
    }

    /// Execute one WDF cycle (anti-parallel scattering), refreshing first if
    /// marked.
    #[inline]
    fn cycle(&mut self) {
        debug_assert!(
            self.dirty || !self.next.has_pending(),
            "DiodePair: pending impedance change in a root that was not marked"
        );
        if self.dirty {
            self.dirty = false;
            if self.next.refresh() {
                self.coeffs.update_rp(self.next.port_resistance());
            }
        }
        let c = &self.coeffs;
        self.a = self.next.reflected_wave();
        let lam = self.a.signum();
        let lam_a_over_vt = lam * self.a * c.one_over_vt;
        self.b = self.a
            - 2.0
                * c.vt
                * lam
                * (omega4(c.log_r_is_over_vt + lam_a_over_vt)
                    - omega4(c.log_r_is_over_vt - lam_a_over_vt));
        self.next.accept_incident(self.b);
    }

    /// Reset all wave state (root and subtree).
    fn reset(&mut self) {
        self.a = 0.0;
        self.b = 0.0;
        self.next.reset();
    }
}
