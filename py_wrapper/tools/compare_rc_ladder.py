# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::RcLadder`` with the same circuit built on the pywdf library.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_rc_ladder [--pywdf PATH] [--out DIR]

The reference is assembled here from the elements and adaptors of the pywdf
library (``core``), which do all the wave processing; no pywdf example is
used. Its resistance is the value read from the srwdf ladder; the mapping
from cutoff to resistance is tested in Rust (``tests/rc_ladder.rs``). Only
series and parallel adaptors are involved, so the original pywdf gives the
same result as the corrected one.

The tree and the order of the operations are the same: bit-identical outputs
are expected; tolerance 1e-9 on the maximum absolute error, as for the other
linear circuits.

Comparisons (fs = 48 kHz, 1 s each): impulse response, white noise (fixed
seed) and 1 kHz sine at cutoff 1 kHz; impulse response for a sweep of the
cutoff on one instance; cutoff changed in the middle of a noise signal,
without reset; sample rate 44.1 kHz.
"""

import sys

import numpy as np
import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "rc_ladder"
FS = 48000
DURATION_S = 1.0
CAPACITANCE = 10e-9
CUTOFFS = [20.0, 200.0, 2000.0, 8000.0, 20000.0]
TOL = 1e-9


def make_reference_class(wdf, circuit):
    """Two-section RC ladder assembled from the classes of the pywdf library."""

    class ReferenceRcLadder(circuit.Circuit):
        def __init__(self, fs, candidate):
            self.fs = fs
            self.resistors = [wdf.Resistor(candidate.resistance) for _ in range(2)]
            shunt = wdf.Capacitor(CAPACITANCE, fs)
            last = wdf.Capacitor(CAPACITANCE, fs)
            section = wdf.SeriesAdaptor(self.resistors[1], last)
            tree = wdf.SeriesAdaptor(self.resistors[0], wdf.ParallelAdaptor(shunt, section))
            source = wdf.IdealVoltageSource(tree)
            super().__init__(source, source, last)

        def copy_values(self, candidate):
            for resistor in self.resistors:
                resistor.set_resistance(candidate.resistance)

    return ReferenceRcLadder


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    wdf, _, circuit = ce.import_pywdf_core(checkout)
    reference_class = make_reference_class(wdf, circuit)

    def make_pair():
        cand = srwdf_py.RcLadder(float(FS), 1000.0)
        return reference_class(FS, cand), cand

    n = int(DURATION_S * FS)
    delta = ce.impulse(n)
    noise = ce.white_noise(n)
    results = []

    for name, x in [("impulse", delta), ("noise", noise), ("1 kHz sine", ce.sine(n, FS))]:
        ref, cand = make_pair()
        results.append(ce.compare(name, ce.process_pywdf(ref, x), cand.process_signal(x), TOL))

    ref, cand = make_pair()
    for cutoff in CUTOFFS:
        cand.set_cutoff(cutoff)
        ref.copy_values(cand)
        results.append(ce.compare(
            f"cutoff {cutoff:g} Hz, impulse",
            ce.process_pywdf(ref, delta), cand.process_signal(delta), TOL))

    ref, cand = make_pair()
    first, second = np.array_split(noise, 2)
    y_ref = [ce.process_pywdf(ref, first)]
    y_cand = [cand.process_signal(first)]
    cand.set_cutoff(5000.0)
    ref.copy_values(cand)
    y_ref.append(ce.process_pywdf(ref, second, reset=False))
    y_cand.append(cand.process_block(second))
    results.append(ce.compare(
        "noise, cutoff changed mid-signal", np.concatenate(y_ref), np.concatenate(y_cand), TOL))

    _, cand = make_pair()
    cand.set_sample_rate(44100.0)
    ref = reference_class(44100, cand)
    results.append(ce.compare(
        "sample rate 44.1 kHz, noise",
        ce.process_pywdf(ref, noise), cand.process_signal(noise), TOL))

    return ce.write_report(
        EXAMPLE,
        "rc_ladder: srwdf RcLadder vs the same circuit on the pywdf library",
        results,
        checkout,
        args.out,
        notes=[
            f"reference built on the pywdf library; fs {FS} Hz; impulse/noise/sine at 1 kHz, "
            f"{len(CUTOFFS)} cutoffs, change mid-signal, sample rate 44.1 kHz"
        ],
    )


if __name__ == "__main__":
    sys.exit(main())
