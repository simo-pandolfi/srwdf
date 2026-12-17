# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::GatedResonator`` with the same circuit built on the pywdf library.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_gated_resonator [--pywdf PATH] [--out DIR]

pywdf has no example with this circuit: the reference is assembled here from
the elements and adaptors of the pywdf library (``core``), which do all the
wave processing. It is the comparison of srwdf ``RootSwitch`` with the pywdf
``Switch``. L and R of the reference are the values read from the srwdf
circuit; the mapping from frequency and Q to L and R is tested in Rust
(``tests/gated_resonator.rs``). Only binary adaptors are involved, so the
original pywdf gives the same result as the corrected one.

The tree and the order of the operations are the same: bit-identical outputs
are expected; tolerance 1e-9 on the maximum absolute error, as for the other
linear circuits.

Comparisons (fs = 48 kHz, 1 s each): impulse response, white noise (fixed
seed) and 1 kHz sine with the gate on, at 200 Hz and Q = 30; white noise with
the gate off; constant input and white noise with the gate toggling every
50 ms; impulse response with the gate on for a sweep of frequency and of Q on
one instance; frequency and Q changed in the middle of a noise signal, with
the gate toggling, without reset; sample rate 44.1 kHz.
"""

import sys

import numpy as np
import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "gated_resonator"
FS = 48000
DURATION_S = 1.0
CAPACITANCE = 100e-9
SOURCE_RESISTANCE = 10e3
FREQUENCY = 200.0
Q = 30.0
FREQUENCIES = [40.0, 440.0, 3000.0, 15000.0]
QS = [0.1, 0.5, 5.0, 200.0]
TOGGLE = 2400
TOL = 1e-9


def make_reference_class(wdf, circuit):
    """Gated resonator assembled from the classes of the pywdf library."""

    class ReferenceGatedResonator(circuit.Circuit):
        def __init__(self, fs, candidate, gate=False):
            self.fs = fs
            self.resistor = wdf.Resistor(candidate.resistance)
            self.inductor = wdf.Inductor(candidate.inductance, fs)
            self.capacitor = wdf.Capacitor(CAPACITANCE, fs)
            source = wdf.ResistiveVoltageSource(SOURCE_RESISTANCE)
            switch = wdf.Switch(wdf.SeriesAdaptor(
                source,
                wdf.ParallelAdaptor(
                    self.resistor, wdf.ParallelAdaptor(self.inductor, self.capacitor))))
            super().__init__(source, switch, self.capacitor)
            self.set_gate(gate)

        def set_gate(self, on):
            self.root.set_closed(on)

        def copy_values(self, candidate):
            self.resistor.set_resistance(candidate.resistance)
            self.inductor.set_inductance(candidate.inductance)

        def process_sample(self, sample):
            return -super().process_sample(sample)

    return ReferenceGatedResonator


def toggled(ref, cand, x, start=0):
    """Outputs of both circuits for ``x``, without reset, with the gate toggling."""
    y_ref, y_cand = [], []
    for k in range(0, len(x), TOGGLE):
        on = ((start + k) // TOGGLE) % 2 == 0
        ref.set_gate(on)
        cand.set_gate(on)
        y_ref.append(ce.process_pywdf(ref, x[k:k + TOGGLE], reset=False))
        y_cand.append(cand.process_block(x[k:k + TOGGLE]))
    return np.concatenate(y_ref), np.concatenate(y_cand)


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    wdf, _, circuit = ce.import_pywdf_core(checkout)
    reference_class = make_reference_class(wdf, circuit)

    def pair(gate):
        cand = srwdf_py.GatedResonator(float(FS), FREQUENCY, Q)
        cand.set_gate(gate)
        return reference_class(FS, cand, gate), cand

    n = int(DURATION_S * FS)
    delta = ce.impulse(n)
    noise = ce.white_noise(n)
    results = []

    for name, x in [("impulse", delta), ("noise", noise), ("1 kHz sine", ce.sine(n, FS))]:
        ref, cand = pair(True)
        results.append(ce.compare(
            f"gate on, {name}", ce.process_pywdf(ref, x), cand.process_signal(x), TOL))

    ref, cand = pair(False)
    results.append(ce.compare(
        "gate off, noise", ce.process_pywdf(ref, noise), cand.process_signal(noise), TOL))

    for name, x in [("constant input", np.ones(n)), ("noise", noise)]:
        ref, cand = pair(True)
        results.append(ce.compare(f"gate toggling, {name}", *toggled(ref, cand, x), TOL))

    for label, values, setter in [("frequency", FREQUENCIES, "set_frequency"), ("Q", QS, "set_q")]:
        ref, cand = pair(True)
        for v in values:
            getattr(cand, setter)(v)
            ref.copy_values(cand)
            results.append(ce.compare(
                f"{label} {v:g}, impulse",
                ce.process_pywdf(ref, delta), cand.process_signal(delta), TOL))

    # The changes fall in the middle of an interval, first with the gate on,
    # then with the gate off.
    ref, cand = pair(True)
    edges = [0, 4 * TOGGLE + TOGGLE // 2, 13 * TOGGLE + TOGGLE // 2, n]
    y_ref, y_cand = [], []
    changes = [None, ("set_frequency", 320.0), ("set_q", 12.0)]
    for change, begin, end in zip(changes, edges, edges[1:]):
        if change:
            getattr(cand, change[0])(change[1])
            ref.copy_values(cand)
        # Up to the next toggle, then whole intervals.
        first = min(end, (begin // TOGGLE + 1) * TOGGLE)
        for start, stop in [(begin, first), (first, end)]:
            r, c = toggled(ref, cand, noise[start:stop], start)
            y_ref.append(r)
            y_cand.append(c)
    results.append(ce.compare(
        "noise, changes with the gate toggling",
        np.concatenate(y_ref), np.concatenate(y_cand), TOL))

    cand = srwdf_py.GatedResonator(float(FS), FREQUENCY, Q)
    cand.set_sample_rate(44100.0)
    ref = reference_class(44100, cand)
    results.append(ce.compare(
        "sample rate 44.1 kHz, noise, gate toggling", *toggled(ref, cand, noise), TOL))

    return ce.write_report(
        EXAMPLE,
        "gated_resonator: srwdf GatedResonator vs the same circuit on the pywdf library",
        results,
        checkout,
        args.out,
        notes=[
            f"reference built on the pywdf library; fs {FS} Hz; gate on, off and toggling every "
            f"{TOGGLE} samples, {len(FREQUENCIES)} frequencies, {len(QS)} values of Q, changes "
            "mid-signal, sample rate 44.1 kHz"
        ],
    )


if __name__ == "__main__":
    sys.exit(main())
