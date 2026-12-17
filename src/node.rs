// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Core WDF port trait and wave-voltage conversion helpers.
//!
//! Every element in a Wave Digital Filter tree implements [`WdfNode`].
//! The trait mirrors pywdf's `baseWDF`, translating Python's inheritance
//! hierarchy into a Rust trait.
//!
//! # Wave convention
//!
//! Following Fettweis (1986) and pywdf, wave variables are defined as:
//!
//! ```text
//! a = incident wave  (incoming)
//! b = reflected wave (outgoing)
//! V = (a + b) / 2    (port voltage)
//! I = (a - b) / (2 * Rp)  (port current)
//! ```
//!
//! # Impedance updates
//!
//! In pywdf, every impedance setter walks up the parent-pointer chain and
//! recomputes each ancestor adaptor immediately. srwdf has no parent pointers:
//! children are owned by value and the topology is monomorphised. Impedance
//! changes are instead deferred and applied once, by the root, at the start
//! of its next sample cycle. The resulting port resistances and scattering
//! matrices are the same; they are just recomputed once per refresh instead
//! of once per setter call.
//!
//! The protocol is:
//!
//! 1. **Leaf setters** (`set_resistance`, `set_capacitance`, `prepare`, ...)
//!    update the leaf's `Rp` immediately and, only if the value actually
//!    changed, raise the leaf's own pending flag. They return `true` if the
//!    value changed; the return value is `#[must_use]`.
//! 2. **The circuit** marks the root that owns the changed leaf with
//!    [`WdfRoot::request_refresh`]. Input setters (e.g. `set_voltage` of a
//!    source) do not change any impedance and mark nothing.
//! 3. **The root**, in its [`WdfRoot::cycle`], calls [`WdfNode::refresh`] on
//!    its child tree if it has been marked, recomputes its own coefficients
//!    if the child's `Rp` changed, and then runs the usual wave pass, all
//!    within the same sample.
//! 4. [`WdfNode::refresh`] visits the subtree, calls
//!    [`WdfNode::calc_impedance`] only on adaptors with at least one changed
//!    child, clears the leaf flags, and tells the parent whether the port
//!    resistance it sees has changed.
//!
//! [`WdfNode::calc_impedance`] is strictly local: it never recurses. The
//! recursion is performed by [`WdfNode::refresh`] alone.
//!
//! [`WdfNode::reset`] clears wave state only; it does not cancel a pending
//! refresh.
//!
//! Port resistances are valid immediately after construction: constructors
//! compute them eagerly and start with all pending flags cleared.
//!
//! Convention in circuits: first all impedance updates, then the tree ticks.
//!
//! ```ignore
//! if self.root.next.p1.set_resistance(r) {
//!     self.root.request_refresh();
//! }
//! self.root.cycle();
//! ```

// ── Trait ────────────────────────────────────────────────────────────────────

/// A single port in a Wave Digital Filter tree.
///
/// Implementors are either *leaves* (physical elements: resistors, capacitors,
/// sources, …) or *adaptors* (Series, Parallel, R-type, …) that connect
/// subtrees. Roots (ideal sources, diodes, root adaptors) are not
/// `WdfNode`s: they own a child tree and drive the sample cycle.
///
/// The `Send` bound allows a complete circuit to be moved to an audio thread.
///
/// Implementations of the per-sample methods ([`reflected_wave`],
/// [`accept_incident`], [`port_resistance`], [`wave_to_voltage`]) should be
/// marked `#[inline]`. A tree is generic and is compiled in the crate that
/// builds it; without the attribute, an instance of a generic function is
/// emitted in one codegen unit only and called from the others, so the
/// per-sample path of a tree is not inlined under the default release
/// profile (16 codegen units). See `BENCHMARKS.md`.
///
/// [`reflected_wave`]: WdfNode::reflected_wave
/// [`accept_incident`]: WdfNode::accept_incident
/// [`port_resistance`]: WdfNode::port_resistance
/// [`wave_to_voltage`]: WdfNode::wave_to_voltage
pub trait WdfNode: Send {
    // ── Wave operations ──────────────────────────────────────────────────────

    /// Compute and return the *reflected* wave `b` for this port.
    ///
    /// For leaves this reads internal state and produces `b`; for adaptors it
    /// first recursively calls `reflected_wave()` on all children (propagating
    /// upward through the tree) then computes its own `b`.
    ///
    /// Corresponds to pywdf `propagate_reflected_wave()`.
    fn reflected_wave(&mut self) -> f64;

    /// Accept the *incident* wave `a` arriving at this port.
    ///
    /// For stateful elements (Capacitor, Inductor) this updates internal state.
    /// For adaptors it scatters `a` and sends the resulting incident waves down
    /// to all children.
    ///
    /// Corresponds to pywdf `accept_incident_wave()`.
    fn accept_incident(&mut self, wave: f64);

    // ── Impedance ────────────────────────────────────────────────────────────

    /// Port resistance `Rp` (Ω).
    ///
    /// Leaves return their physical resistance; adaptors return the impedance
    /// seen looking *into* the adaptor from the parent.
    fn port_resistance(&self) -> f64;

    /// Recompute this node's `Rp` and derived coefficients from its own
    /// parameters (leaves) or from the children's current
    /// [`port_resistance`](Self::port_resistance) (adaptors).
    ///
    /// **Local only**: it never recurses into the children and never clears
    /// pending flags. Calling it on an adaptor whose children have pending
    /// changes that have not been refreshed yet gives a stale result.
    /// Use [`refresh`](Self::refresh) to bring a whole subtree up to date.
    ///
    /// No default implementation: every node must state what it recomputes,
    /// even when the answer is nothing.
    fn calc_impedance(&mut self);

    /// Bring this subtree's impedances up to date. Rare path, never called in
    /// the per-sample hot path unless the owning root has been marked.
    ///
    /// * **Leaves** return their pending flag and clear it. The leaf's `Rp`
    ///   has already been updated by the setter.
    /// * **Adaptors** call `refresh()` on *every* child (the calls must not
    ///   be short-circuited, so that all leaf flags are cleared). If at least
    ///   one child reported a change, they call
    ///   [`calc_impedance`](Self::calc_impedance) once and return whether
    ///   their own `Rp` changed (exact comparison with the previous value).
    ///   Otherwise they return `false` without recomputing anything.
    ///
    /// The exact comparison is safe: a parent depends on this node only
    /// through `Rp`, so a bit-identical `Rp` leaves the parent bit-identical.
    ///
    /// Returns `true` if the port resistance seen by the parent changed.
    ///
    /// Typical adaptor implementation:
    ///
    /// ```ignore
    /// fn refresh(&mut self) -> bool {
    ///     // `|`, not `||`: both children must be visited.
    ///     let changed = self.p1.refresh() | self.p2.refresh();
    ///     if !changed {
    ///         return false;
    ///     }
    ///     let old_rp = self.rp;
    ///     self.calc_impedance();
    ///     self.rp != old_rp
    /// }
    /// ```
    ///
    /// No default implementation: an adaptor that forgot to forward the
    /// refresh to its children would silently keep stale coefficients.
    #[must_use]
    fn refresh(&mut self) -> bool;

    /// `true` if any leaf in this subtree has a pending impedance change.
    ///
    /// Read-only consistency check: roots use it in a `debug_assert!` to
    /// detect a leaf that was changed without marking its root. Leaves return
    /// their pending flag; adaptors return the logical OR over their children.
    /// Not meant for the hot path.
    #[must_use]
    fn has_pending(&self) -> bool;

    // ── Raw wave accessors (needed for wave_to_voltage default impl) ─────────

    /// Return the last accepted incident wave `a`.
    fn a_wave(&self) -> f64;

    /// Return the last computed reflected wave `b`.
    fn b_wave(&self) -> f64;

    // ── Helpers ──────────────────────────────────────────────────────────────

    /// Reset all internal wave state to zero.
    ///
    /// For stateful elements (Capacitor, Inductor) this also clears the delay
    /// register `z`. It does not touch pending impedance flags: a refresh
    /// requested before `reset()` is still performed by the next root cycle.
    fn reset(&mut self);

    // ── Default-provided convenience ─────────────────────────────────────────

    /// Convert wave variables to port voltage: `V = (a + b) / 2`.
    ///
    /// This is the standard WDF voltage-wave relation; the default
    /// implementation is correct for all elements.
    #[inline]
    fn wave_to_voltage(&self) -> f64 {
        wave_to_voltage(self.a_wave(), self.b_wave())
    }
}

// ── Root trait ───────────────────────────────────────────────────────────────

/// The root of a WDF tree: owns its child tree (or its ports) and drives the
/// sample cycle.
///
/// Implemented by the ideal voltage source, the root switch, the diode roots
/// and the root adaptors. Roots are not [`WdfNode`]s: they have no parent.
///
/// As for [`WdfNode`], implementations of [`cycle`](WdfRoot::cycle) should be
/// marked `#[inline]`, and so should `Circuit::process_sample` in the
/// circuits built on a root.
pub trait WdfRoot: Send {
    /// Mark the root: an impedance in its tree has changed. The change is
    /// applied by the next [`cycle`](Self::cycle).
    ///
    /// Call it when a leaf setter returns `true`. Marking a root whose tree
    /// has no pending change is harmless (one extra visit of the tree).
    fn request_refresh(&mut self);

    /// Execute one sample, in this order:
    ///
    /// 1. if the root is marked: clear the mark, refresh the tree and, if a
    ///    port resistance seen by the root changed, recompute the root's own
    ///    coefficients;
    /// 2. collect the reflected waves;
    /// 3. scatter;
    /// 4. distribute the incident waves.
    ///
    /// In debug builds it asserts that no leaf has a pending change unless
    /// the root is marked (a changed leaf whose root was not marked).
    fn cycle(&mut self);

    /// Reset all wave state, in the root and in its whole tree. A pending
    /// refresh is kept.
    fn reset(&mut self);
}

// ── Free helpers ─────────────────────────────────────────────────────────────

/// Compute port voltage from wave variables: `V = (a + b) / 2`.
#[inline]
pub fn wave_to_voltage(a: f64, b: f64) -> f64 {
    (a + b) * 0.5
}

/// Compute port current from wave variables: `I = (a - b) / (2 * Rp)`.
#[inline]
pub fn wave_to_current(a: f64, b: f64, rp: f64) -> f64 {
    (a - b) / (2.0 * rp)
}
