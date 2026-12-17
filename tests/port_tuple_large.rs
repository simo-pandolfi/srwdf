// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Port tuples of 13 to 16 elements against equivalent nested structures.
//!
//! Every tuple size added in 0.1.1 is used once as a root (no up-port,
//! `skip = N`) and once below a parent: `ParallelNAdaptor` (16 and 14
//! children) and `RTypeAdaptor` with the up-port in the middle (`N = 16`,
//! `UP = 7`, 15 children) and first (`N = 14`, `UP = 0`, 13 children), which
//! exercises the index mapping with `skip`. The reference is the same
//! parallel network built from tuples of at most 4 ports.
//!
//! Every port has its own element type and value, so a field mapped to the
//! wrong index changes the response. Per sample the test compares the
//! current of every port (not only the shared voltage, which a swap of two
//! ports could leave unchanged), and it changes one impedance mid-run to go
//! through `refresh_all` and `port_resistances`. Rounding differs between
//! the flat and the nested junction (expected relative error ~1e-15). Run
//! with `--nocapture` to print the error metrics.

#![deny(unused_must_use)]

mod common;

use common::{check, test_signal};
use srwdf::adaptors::rtype::{RTypeAdaptor, Scatter};
use srwdf::adaptors::{ParallelNAdaptor, RootParallelNAdaptor, SeriesAdaptor};
use srwdf::elements::{Capacitor, IdealVoltageSource, Inductor, ResistiveVoltageSource, Resistor};
use srwdf::node::{WdfNode, WdfRoot, wave_to_current};

const FS: f64 = 48_000.0;
const N_SAMPLES: usize = 4_000;
/// Tolerance on the port voltages [V] (signal of order 1).
const TOL_V: f64 = 1e-12;
/// Tolerance on the port currents, relative to the largest reference current.
const TOL_I_REL: f64 = 1e-12;
/// Sample at which one resistance is changed.
const K_CHANGE: usize = N_SAMPLES / 3;
/// New value of the changed resistance [Ω].
const R_CHANGED: f64 = 2_200.0;

fn r(k: u32) -> f64 {
    1_000.0 * (1.0 + 0.37 * f64::from(k))
}
fn c(k: u32) -> f64 {
    1e-8 * (1.0 + 0.5 * f64::from(k))
}
fn l(k: u32) -> f64 {
    1e-2 * (1.0 + 0.3 * f64::from(k))
}

/// Port `k`: the driving source for `k = 0`, then R, C, L in turn.
macro_rules! p {
    (0) => {
        ResistiveVoltageSource::new(1_000.0)
    };
    (1) => {
        Resistor::new(r(1))
    };
    (2) => {
        Capacitor::new(c(2), FS)
    };
    (3) => {
        Inductor::new(l(3), FS)
    };
    (4) => {
        Resistor::new(r(4))
    };
    (5) => {
        Capacitor::new(c(5), FS)
    };
    (6) => {
        Inductor::new(l(6), FS)
    };
    (7) => {
        Resistor::new(r(7))
    };
    (8) => {
        Capacitor::new(c(8), FS)
    };
    (9) => {
        Inductor::new(l(9), FS)
    };
    (10) => {
        Resistor::new(r(10))
    };
    (11) => {
        Capacitor::new(c(11), FS)
    };
    (12) => {
        Inductor::new(l(12), FS)
    };
    (13) => {
        Resistor::new(r(13))
    };
    (14) => {
        Capacitor::new(c(14), FS)
    };
    (15) => {
        Inductor::new(l(15), FS)
    };
    (16) => {
        Resistor::new(r(16))
    };
}

/// Current of a port, from its own waves.
fn cur<T: WdfNode>(x: &T) -> f64 {
    wave_to_current(x.a_wave(), x.b_wave(), x.port_resistance())
}

/// `[cur(&t.i), …]` for the listed tuple fields.
macro_rules! currents {
    ($t:expr; $($i:tt),+) => { vec![$(cur(&$t.$i)),+] };
}

/// `[t.i.port_resistance(), …]` for the listed tuple fields.
macro_rules! resistances {
    ($t:expr; $($i:tt),+) => { vec![$($t.$i.port_resistance()),+] };
}

/// Parallel junction with an adapted up-port at `UP`:
/// `G_up = Σ G_j` over the children, `S[i][j] = 2·G[j]/Gt − δ(i,j)`,
/// `Gt = 2·G_up`, so that `S[UP][UP] = 0`.
struct ParallelUp<const N: usize, const UP: usize>;

impl<const N: usize, const UP: usize> Scatter<N> for ParallelUp<N, UP> {
    #[allow(clippy::needless_range_loop)]
    fn scatter(&mut self, rp: &[f64; N], s: &mut [[f64; N]; N]) -> f64 {
        let mut g = [0.0; N];
        let mut g_up = 0.0;
        for j in 0..N {
            if j != UP {
                g[j] = 1.0 / rp[j];
                g_up += g[j];
            }
        }
        g[UP] = g_up;
        let gt = 2.0 * g_up;
        for i in 0..N {
            for j in 0..N {
                let delta = if i == j { 1.0 } else { 0.0 };
                s[i][j] = 2.0 * g[j] / gt - delta;
            }
        }
        1.0 / g_up
    }
}

/// Run both circuits on the test signal and compare, sample by sample, the
/// voltage of port 1 and the current of every port.
///
/// * `step`: set the input and run one sample;
/// * `change`: change the same resistance in both circuits (at `K_CHANGE`);
/// * `currents`: port currents in port order.
#[allow(clippy::too_many_arguments)]
fn compare<D, R>(
    label: &str,
    dut: &mut D,
    reference: &mut R,
    mut step_dut: impl FnMut(&mut D, f64),
    mut step_ref: impl FnMut(&mut R, f64),
    mut change: impl FnMut(&mut D, &mut R),
    currents_dut: impl Fn(&D) -> Vec<f64>,
    currents_ref: impl Fn(&R) -> Vec<f64>,
    v1_dut: impl Fn(&D) -> f64,
    v1_ref: impl Fn(&R) -> f64,
) {
    let x = test_signal(N_SAMPLES);
    let (mut va, mut vb) = (Vec::with_capacity(N_SAMPLES), Vec::with_capacity(N_SAMPLES));
    let mut i_err: f64 = 0.0;
    let mut i_max: f64 = 0.0;
    let mut n_ports = 0;
    for (k, &v) in x.iter().enumerate() {
        if k == K_CHANGE {
            change(dut, reference);
        }
        step_dut(dut, v);
        step_ref(reference, v);
        va.push(v1_dut(dut));
        vb.push(v1_ref(reference));
        let ia = currents_dut(dut);
        let ib = currents_ref(reference);
        assert_eq!(ia.len(), ib.len(), "{label}: port count");
        n_ports = ia.len();
        for (p, q) in ia.iter().zip(&ib) {
            i_err = i_err.max((p - q).abs());
            i_max = i_max.max(q.abs());
        }
    }
    check(&format!("{label}: port 1 voltage"), &va, &vb, TOL_V);
    let rel = i_err / i_max;
    println!(
        "{label}: currents of {n_ports} ports, max abs err = {i_err:.3e} (relative {rel:.3e})"
    );
    assert!(i_max > 0.0, "{label}: no current");
    assert!(rel < TOL_I_REL, "{label}: current error {rel:e} relative");
}

/// Check the port resistances of a root against those of its leaves, in
/// port order (exact: the root copies them).
fn check_resistances(label: &str, root: &[f64], leaves: &[f64]) {
    assert_eq!(root, leaves, "{label}: port resistances out of order");
}

// ── Roots: tuples of 13 to 16 ports ──────────────────────────────────────────

/// Root of 16 ports against four nested 4-port groups.
#[test]
fn root_parallel_16() {
    let mut dut: RootParallelNAdaptor<_, 16> = RootParallelNAdaptor::new((
        p!(0),
        p!(1),
        p!(2),
        p!(3),
        p!(4),
        p!(5),
        p!(6),
        p!(7),
        p!(8),
        p!(9),
        p!(10),
        p!(11),
        p!(12),
        p!(13),
        p!(14),
        p!(15),
    ));
    let mut rf: RootParallelNAdaptor<_, 4> = RootParallelNAdaptor::new((
        ParallelNAdaptor::<_, 4>::new((p!(0), p!(1), p!(2), p!(3))),
        ParallelNAdaptor::<_, 4>::new((p!(4), p!(5), p!(6), p!(7))),
        ParallelNAdaptor::<_, 4>::new((p!(8), p!(9), p!(10), p!(11))),
        ParallelNAdaptor::<_, 4>::new((p!(12), p!(13), p!(14), p!(15))),
    ));
    compare(
        "root 16",
        &mut dut,
        &mut rf,
        |d, v| {
            d.ports.0.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.ports.0.ports.0.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            if d.ports.13.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.ports.3.ports.1.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15),
        |r| {
            let mut i = currents!(r.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.ports.2.ports; 0, 1, 2, 3));
            i.extend(currents!(r.ports.3.ports; 0, 1, 2, 3));
            i
        },
        |d| d.ports.1.wave_to_voltage(),
        |r| r.ports.0.ports.1.wave_to_voltage(),
    );
    check_resistances(
        "root 16",
        dut.port_resistances(),
        &resistances!(dut.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15),
    );
    assert_eq!(dut.port_resistances()[13], R_CHANGED);
}

/// Root of 15 ports; the last group has 3.
#[test]
fn root_parallel_15() {
    let mut dut: RootParallelNAdaptor<_, 15> = RootParallelNAdaptor::new((
        p!(0),
        p!(1),
        p!(2),
        p!(3),
        p!(4),
        p!(5),
        p!(6),
        p!(7),
        p!(8),
        p!(9),
        p!(10),
        p!(11),
        p!(12),
        p!(13),
        p!(14),
    ));
    let mut rf: RootParallelNAdaptor<_, 4> = RootParallelNAdaptor::new((
        ParallelNAdaptor::<_, 4>::new((p!(0), p!(1), p!(2), p!(3))),
        ParallelNAdaptor::<_, 4>::new((p!(4), p!(5), p!(6), p!(7))),
        ParallelNAdaptor::<_, 4>::new((p!(8), p!(9), p!(10), p!(11))),
        ParallelNAdaptor::<_, 3>::new((p!(12), p!(13), p!(14))),
    ));
    compare(
        "root 15",
        &mut dut,
        &mut rf,
        |d, v| {
            d.ports.0.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.ports.0.ports.0.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            if d.ports.13.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.ports.3.ports.1.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14),
        |r| {
            let mut i = currents!(r.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.ports.2.ports; 0, 1, 2, 3));
            i.extend(currents!(r.ports.3.ports; 0, 1, 2));
            i
        },
        |d| d.ports.1.wave_to_voltage(),
        |r| r.ports.0.ports.1.wave_to_voltage(),
    );
    check_resistances(
        "root 15",
        dut.port_resistances(),
        &resistances!(dut.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14),
    );
}

/// Root of 14 ports; the last group has 2.
#[test]
fn root_parallel_14() {
    let mut dut: RootParallelNAdaptor<_, 14> = RootParallelNAdaptor::new((
        p!(0),
        p!(1),
        p!(2),
        p!(3),
        p!(4),
        p!(5),
        p!(6),
        p!(7),
        p!(8),
        p!(9),
        p!(10),
        p!(11),
        p!(12),
        p!(13),
    ));
    let mut rf: RootParallelNAdaptor<_, 4> = RootParallelNAdaptor::new((
        ParallelNAdaptor::<_, 4>::new((p!(0), p!(1), p!(2), p!(3))),
        ParallelNAdaptor::<_, 4>::new((p!(4), p!(5), p!(6), p!(7))),
        ParallelNAdaptor::<_, 4>::new((p!(8), p!(9), p!(10), p!(11))),
        ParallelNAdaptor::<_, 2>::new((p!(12), p!(13))),
    ));
    compare(
        "root 14",
        &mut dut,
        &mut rf,
        |d, v| {
            d.ports.0.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.ports.0.ports.0.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            if d.ports.13.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.ports.3.ports.1.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13),
        |r| {
            let mut i = currents!(r.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.ports.2.ports; 0, 1, 2, 3));
            i.extend(currents!(r.ports.3.ports; 0, 1));
            i
        },
        |d| d.ports.1.wave_to_voltage(),
        |r| r.ports.0.ports.1.wave_to_voltage(),
    );
    check_resistances(
        "root 14",
        dut.port_resistances(),
        &resistances!(dut.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13),
    );
}

/// Root of 13 ports; the last port is directly on the reference root.
#[test]
fn root_parallel_13() {
    let mut dut: RootParallelNAdaptor<_, 13> = RootParallelNAdaptor::new((
        p!(0),
        p!(1),
        p!(2),
        p!(3),
        p!(4),
        p!(5),
        p!(6),
        p!(7),
        p!(8),
        p!(9),
        p!(10),
        p!(11),
        p!(12),
    ));
    let mut rf: RootParallelNAdaptor<_, 4> = RootParallelNAdaptor::new((
        ParallelNAdaptor::<_, 4>::new((p!(0), p!(1), p!(2), p!(3))),
        ParallelNAdaptor::<_, 4>::new((p!(4), p!(5), p!(6), p!(7))),
        ParallelNAdaptor::<_, 4>::new((p!(8), p!(9), p!(10), p!(11))),
        p!(12),
    ));
    compare(
        "root 13",
        &mut dut,
        &mut rf,
        |d, v| {
            d.ports.0.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.ports.0.ports.0.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            if d.ports.10.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.ports.2.ports.2.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
        |r| {
            let mut i = currents!(r.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.ports.2.ports; 0, 1, 2, 3));
            i.push(cur(&r.ports.3));
            i
        },
        |d| d.ports.1.wave_to_voltage(),
        |r| r.ports.0.ports.1.wave_to_voltage(),
    );
    check_resistances(
        "root 13",
        dut.port_resistances(),
        &resistances!(dut.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
    );
}

// ── Below a parent: tuples of 16, 15, 14 and 13 children ────────────────────

/// `ParallelNAdaptor` with 16 children below a series resistor and an ideal
/// source, against four nested 4-port groups.
#[test]
fn parallel_n16_below_parent() {
    let mut dut = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelNAdaptor::<_, 16>::new((
            p!(1),
            p!(2),
            p!(3),
            p!(4),
            p!(5),
            p!(6),
            p!(7),
            p!(8),
            p!(9),
            p!(10),
            p!(11),
            p!(12),
            p!(13),
            p!(14),
            p!(15),
            p!(16),
        )),
    ));
    let mut rf = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelNAdaptor::<_, 4>::new((
            ParallelNAdaptor::<_, 4>::new((p!(1), p!(2), p!(3), p!(4))),
            ParallelNAdaptor::<_, 4>::new((p!(5), p!(6), p!(7), p!(8))),
            ParallelNAdaptor::<_, 4>::new((p!(9), p!(10), p!(11), p!(12))),
            ParallelNAdaptor::<_, 4>::new((p!(13), p!(14), p!(15), p!(16))),
        )),
    ));
    compare(
        "ParallelNAdaptor 16",
        &mut dut,
        &mut rf,
        |d, v| {
            d.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            if d.next.p2.ports.15.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.next.p2.ports.3.ports.3.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.next.p2.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15),
        |r| {
            let mut i = currents!(r.next.p2.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.next.p2.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.next.p2.ports.2.ports; 0, 1, 2, 3));
            i.extend(currents!(r.next.p2.ports.3.ports; 0, 1, 2, 3));
            i
        },
        |d| d.next.p2.ports.0.wave_to_voltage(),
        |r| r.next.p2.ports.0.ports.0.wave_to_voltage(),
    );
}

/// `ParallelNAdaptor` with 14 children; the last group has 2.
#[test]
fn parallel_n14_below_parent() {
    let mut dut = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelNAdaptor::<_, 14>::new((
            p!(1),
            p!(2),
            p!(3),
            p!(4),
            p!(5),
            p!(6),
            p!(7),
            p!(8),
            p!(9),
            p!(10),
            p!(11),
            p!(12),
            p!(13),
            p!(14),
        )),
    ));
    let mut rf = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelNAdaptor::<_, 4>::new((
            ParallelNAdaptor::<_, 4>::new((p!(1), p!(2), p!(3), p!(4))),
            ParallelNAdaptor::<_, 4>::new((p!(5), p!(6), p!(7), p!(8))),
            ParallelNAdaptor::<_, 4>::new((p!(9), p!(10), p!(11), p!(12))),
            ParallelNAdaptor::<_, 2>::new((p!(13), p!(14))),
        )),
    ));
    compare(
        "ParallelNAdaptor 14",
        &mut dut,
        &mut rf,
        |d, v| {
            d.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            if d.next.p2.ports.12.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.next.p2.ports.3.ports.0.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.next.p2.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13),
        |r| {
            let mut i = currents!(r.next.p2.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.next.p2.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.next.p2.ports.2.ports; 0, 1, 2, 3));
            i.extend(currents!(r.next.p2.ports.3.ports; 0, 1));
            i
        },
        |d| d.next.p2.ports.0.wave_to_voltage(),
        |r| r.next.p2.ports.0.ports.0.wave_to_voltage(),
    );
}

/// `RTypeAdaptor` with `N = 16`, up-port in the middle (`UP = 7`), 15
/// children: tuple element `i` maps to index `i` below 7 and `i + 1` above.
#[test]
fn rtype_15_children_up_port_7() {
    let mut dut = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        RTypeAdaptor::<_, ParallelUp<16, 7>, 16, 7>::new(
            (
                p!(1),
                p!(2),
                p!(3),
                p!(4),
                p!(5),
                p!(6),
                p!(7),
                p!(8),
                p!(9),
                p!(10),
                p!(11),
                p!(12),
                p!(13),
                p!(14),
                p!(15),
            ),
            ParallelUp,
        ),
    ));
    let mut rf = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelNAdaptor::<_, 4>::new((
            ParallelNAdaptor::<_, 4>::new((p!(1), p!(2), p!(3), p!(4))),
            ParallelNAdaptor::<_, 4>::new((p!(5), p!(6), p!(7), p!(8))),
            ParallelNAdaptor::<_, 4>::new((p!(9), p!(10), p!(11), p!(12))),
            ParallelNAdaptor::<_, 3>::new((p!(13), p!(14), p!(15))),
        )),
    ));
    compare(
        "RTypeAdaptor N=16 UP=7",
        &mut dut,
        &mut rf,
        |d, v| {
            d.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            // Element 9 (port 10) sits at adaptor index 10, above UP.
            if d.next.p2.ports.9.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.next.p2.ports.2.ports.1.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.next.p2.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14),
        |r| {
            let mut i = currents!(r.next.p2.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.next.p2.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.next.p2.ports.2.ports; 0, 1, 2, 3));
            i.extend(currents!(r.next.p2.ports.3.ports; 0, 1, 2));
            i
        },
        |d| d.next.p2.ports.0.wave_to_voltage(),
        |r| r.next.p2.ports.0.ports.0.wave_to_voltage(),
    );
    // Adaptor indices: element i at i (i < 7) or i + 1 (i >= 7); NaN-free.
    let rp = dut.next.p2.port_resistances();
    let leaves = resistances!(dut.next.p2.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
    for (i, &rl) in leaves.iter().enumerate() {
        let idx = if i < 7 { i } else { i + 1 };
        assert_eq!(rp[idx], rl, "element {i} not at adaptor index {idx}");
    }
}

/// `RTypeAdaptor` with `N = 14`, up-port first (`UP = 0`), 13 children.
#[test]
fn rtype_13_children_up_port_0() {
    let mut dut = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        RTypeAdaptor::<_, ParallelUp<14, 0>, 14, 0>::new(
            (
                p!(1),
                p!(2),
                p!(3),
                p!(4),
                p!(5),
                p!(6),
                p!(7),
                p!(8),
                p!(9),
                p!(10),
                p!(11),
                p!(12),
                p!(13),
            ),
            ParallelUp,
        ),
    ));
    let mut rf = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelNAdaptor::<_, 4>::new((
            ParallelNAdaptor::<_, 4>::new((p!(1), p!(2), p!(3), p!(4))),
            ParallelNAdaptor::<_, 4>::new((p!(5), p!(6), p!(7), p!(8))),
            ParallelNAdaptor::<_, 4>::new((p!(9), p!(10), p!(11), p!(12))),
            p!(13),
        )),
    ));
    compare(
        "RTypeAdaptor N=14 UP=0",
        &mut dut,
        &mut rf,
        |d, v| {
            d.set_voltage(v);
            d.cycle();
        },
        |r, v| {
            r.set_voltage(v);
            r.cycle();
        },
        |d, r| {
            if d.next.p2.ports.12.set_resistance(R_CHANGED) {
                d.request_refresh();
            }
            if r.next.p2.ports.3.set_resistance(R_CHANGED) {
                r.request_refresh();
            }
        },
        |d| currents!(d.next.p2.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
        |r| {
            let mut i = currents!(r.next.p2.ports.0.ports; 0, 1, 2, 3);
            i.extend(currents!(r.next.p2.ports.1.ports; 0, 1, 2, 3));
            i.extend(currents!(r.next.p2.ports.2.ports; 0, 1, 2, 3));
            i.push(cur(&r.next.p2.ports.3));
            i
        },
        |d| d.next.p2.ports.0.wave_to_voltage(),
        |r| r.next.p2.ports.0.ports.0.wave_to_voltage(),
    );
    let rp = dut.next.p2.port_resistances();
    let leaves = resistances!(dut.next.p2.ports; 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12);
    for (i, &rl) in leaves.iter().enumerate() {
        assert_eq!(rp[i + 1], rl, "element {i} not at adaptor index {}", i + 1);
    }
}
