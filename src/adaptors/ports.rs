// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Port tuples for N-port adaptors.
//!
//! N-port adaptors (the N-port parallel adaptor and the R-type adaptors) hold
//! their ports as a tuple of concrete types, e.g.
//! `(Resistor, Capacitor, ResistiveVoltageSource)`, and their waves as
//! `[f64; N]` arrays on the stack. [`PortTuple`] provides the operations they
//! need on all ports at once. Every operation is unrolled over the tuple
//! fields at compile time: there is no runtime loop over port indices and no
//! dynamic dispatch.
//!
//! # Index mapping
//!
//! The adaptor's arrays may contain one slot that does not belong to the
//! tuple: the port facing the parent (up-port) of a non-root adaptor. The
//! `skip` argument gives the index of that slot. Tuple element `i` maps to
//! array index [`port_index(i, skip)`](port_index):
//!
//! ```text
//! port_index(i, skip) = if i < skip { i } else { i + 1 }
//! ```
//!
//! Roots have no up-port and pass `skip = N` (any value `>= LEN` works), so
//! that tuple element `i` maps to index `i`.
//!
//! The adaptors check at compile time that the tuple length matches their
//! port count (`LEN == N` for roots, `LEN + 1 == N` with an up-port). The
//! methods themselves assume it and do not check it again.
//!
//! # Supported sizes
//!
//! [`PortTuple`] is implemented for tuples of 2 to 16 [`WdfNode`]s. To support
//! more ports, add one `impl_port_tuple!` invocation at the end of this file.
//!
//! The trait is not sealed: types other than tuples (e.g. structs with named
//! port fields) may implement it.
//!
//! # Example
//! ```
//! use srwdf::adaptors::PortTuple;
//! use srwdf::elements::{Resistor, Capacitor};
//!
//! let ports = (Resistor::new(1_000.0), Capacitor::new(1e-6, 48_000.0));
//! assert_eq!(<(Resistor, Capacitor) as PortTuple>::LEN, 2);
//!
//! // Three-slot array with the up-port at index 1:
//! // element 0 -> index 0, element 1 -> index 2.
//! let mut rp = [0.0_f64; 3];
//! ports.port_resistances(&mut rp, 1);
//! assert_eq!(rp[0], 1_000.0);
//! assert_eq!(rp[1], 0.0);
//! assert_eq!(rp[2], 1.0 / (2.0 * 1e-6 * 48_000.0));
//! ```

use crate::node::WdfNode;

/// Map tuple element `i` to the adaptor's array index, skipping the slot
/// `skip` (the up-port). See the [module documentation](self).
#[inline]
pub fn port_index(i: usize, skip: usize) -> usize {
    if i < skip { i } else { i + 1 }
}

/// Operations on all ports of an N-port adaptor.
///
/// `N` in the method signatures is the adaptor's array size; `skip` is the
/// array index excluded from the mapping (see the
/// [module documentation](self)).
pub trait PortTuple: Send {
    /// Number of ports in the tuple.
    const LEN: usize;

    /// Hot path. `a[port_index(i, skip)] = port_i.reflected_wave()` for every
    /// port `i`.
    fn collect_reflected<const N: usize>(&mut self, a: &mut [f64; N], skip: usize);

    /// Hot path. `port_i.accept_incident(b[port_index(i, skip)])` for every
    /// port `i`.
    fn distribute_incident<const N: usize>(&mut self, b: &[f64; N], skip: usize);

    /// `rp[port_index(i, skip)] = port_i.port_resistance()` for every port
    /// `i`. Slot `skip` is left untouched.
    fn port_resistances<const N: usize>(&self, rp: &mut [f64; N], skip: usize);

    /// Call [`WdfNode::refresh`] on every port (never short-circuited, so
    /// that all leaf flags are cleared). Returns `true` if at least one port
    /// resistance changed.
    #[must_use]
    fn refresh_all(&mut self) -> bool;

    /// `true` if any port has a pending impedance change
    /// ([`WdfNode::has_pending`]).
    #[must_use]
    fn has_pending(&self) -> bool;

    /// Call [`WdfNode::reset`] on every port.
    fn reset_all(&mut self);
}

/// Implement [`PortTuple`] for one tuple size.
///
/// Arguments: tuple length, then one `index Type` pair per element.
macro_rules! impl_port_tuple {
    ($len:expr; $($idx:tt $T:ident),+) => {
        impl<$($T: WdfNode),+> PortTuple for ($($T,)+) {
            const LEN: usize = $len;

            #[inline]
            fn collect_reflected<const N: usize>(&mut self, a: &mut [f64; N], skip: usize) {
                $( a[port_index($idx, skip)] = self.$idx.reflected_wave(); )+
            }

            #[inline]
            fn distribute_incident<const N: usize>(&mut self, b: &[f64; N], skip: usize) {
                $( self.$idx.accept_incident(b[port_index($idx, skip)]); )+
            }

            #[inline]
            fn port_resistances<const N: usize>(&self, rp: &mut [f64; N], skip: usize) {
                $( rp[port_index($idx, skip)] = self.$idx.port_resistance(); )+
            }

            fn refresh_all(&mut self) -> bool {
                // `|`, not `||`: every port must be visited.
                false $( | self.$idx.refresh() )+
            }

            fn has_pending(&self) -> bool {
                false $( || self.$idx.has_pending() )+
            }

            fn reset_all(&mut self) {
                $( self.$idx.reset(); )+
            }
        }
    };
}

impl_port_tuple!(2; 0 P0, 1 P1);
impl_port_tuple!(3; 0 P0, 1 P1, 2 P2);
impl_port_tuple!(4; 0 P0, 1 P1, 2 P2, 3 P3);
impl_port_tuple!(5; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4);
impl_port_tuple!(6; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5);
impl_port_tuple!(7; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6);
impl_port_tuple!(8; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7);
impl_port_tuple!(9; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8);
impl_port_tuple!(10; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8, 9 P9);
impl_port_tuple!(11; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8, 9 P9, 10 P10);
impl_port_tuple!(12; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8, 9 P9, 10 P10, 11 P11);
impl_port_tuple!(13; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8, 9 P9, 10 P10, 11 P11, 12 P12);
impl_port_tuple!(14; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8, 9 P9, 10 P10, 11 P11, 12 P12, 13 P13);
impl_port_tuple!(15; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8, 9 P9, 10 P10, 11 P11, 12 P12, 13 P13, 14 P14);
impl_port_tuple!(16; 0 P0, 1 P1, 2 P2, 3 P3, 4 P4, 5 P5, 6 P6, 7 P7, 8 P8, 9 P9, 10 P10, 11 P11, 12 P12, 13 P13, 14 P14, 15 P15);
