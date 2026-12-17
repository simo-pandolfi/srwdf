# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::DiodeClipper`` with the same circuit built on the pywdf library.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_diode_clipper [--pywdf PATH] [--out DIR]

The reference is assembled here from the elements and adaptors of the pywdf
library (``core``), which do all the wave processing; the pywdf diode clipper
example, a different circuit, is not used. The R-type adaptors are not
involved, so the original pywdf gives the same result as the corrected one.

The tree and the order of the operations are the same, but ``exp`` and
``log`` of NumPy and of the Rust standard library may differ in the last bit:
tolerance 1e-12 on the maximum absolute error. Both sides use the
approximation ``omega4``: its error is measured by ``tools/omega4_accuracy.py``
and by the Rust test ``tests/diode_clipper.rs``.

Comparisons (fs = 48 kHz, 1 s each): impulse response, white noise (fixed
seed) and 1 kHz sine at 0 dB; 1 kHz sine for a sweep of the gain on one
instance; other diodes; gain and diodes changed in the middle of a noise
signal, without reset; sample rate 384 kHz (0.25 s).
"""

import sys

import numpy as np
import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "diode_clipper"
FS = 48000
DURATION_S = 1.0
# Circuit and diodes: D. T. Yeh, Ph.D. dissertation, 2009, section 3.4.1.
RESISTANCE = 2.2e3
CAPACITANCE = 10e-9
N914 = (2.52e-9, 45.3e-3)
OTHER = (1e-12, 60e-3)
GAINS_DB = [-40.0, -10.0, 10.0, 30.0, 50.0]
TOL = 1e-12


def make_reference_class(wdf, circuit):
    """Diode clipper assembled from the classes of the pywdf library."""

    class ReferenceDiodeClipper(circuit.Circuit):
        def __init__(self, fs, gain_db=0.0, diodes=N914):
            self.fs = fs
            self.gain = 10.0 ** (gain_db / 20.0)
            source = wdf.ResistiveVoltageSource(RESISTANCE)
            capacitor = wdf.Capacitor(CAPACITANCE, fs)
            saturation_current, emission_voltage = diodes
            pair = wdf.DiodePair(wdf.ParallelAdaptor(source, capacitor),
                                 saturation_current, emission_voltage, 1)
            super().__init__(source, pair, capacitor)

        def set_gain_db(self, gain_db):
            self.gain = 10.0 ** (gain_db / 20.0)

        def set_diodes(self, saturation_current, emission_voltage):
            self.root.set_diode_params(saturation_current, emission_voltage, 1)

        def process_sample(self, sample):
            return super().process_sample(self.gain * sample)

    return ReferenceDiodeClipper


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    wdf, _, circuit = ce.import_pywdf_core(checkout)
    reference_class = make_reference_class(wdf, circuit)

    def make_pair(fs=FS, diodes=N914):
        return reference_class(fs, 0.0, diodes), srwdf_py.DiodeClipper(float(fs), 0.0, *diodes)

    n = int(DURATION_S * FS)
    noise = ce.white_noise(n, amp=5.0)
    sine = ce.sine(n, FS)
    results = []

    for name, x in [("impulse", ce.impulse(n)), ("noise, amplitude 5", noise), ("1 kHz sine", sine)]:
        ref, cand = make_pair()
        results.append(ce.compare(name, ce.process_pywdf(ref, x), cand.process_signal(x), TOL))

    ref, cand = make_pair()
    for gain_db in GAINS_DB:
        ref.set_gain_db(gain_db)
        cand.set_gain_db(gain_db)
        results.append(ce.compare(
            f"gain {gain_db:g} dB, 1 kHz sine",
            ce.process_pywdf(ref, sine), cand.process_signal(sine), TOL))

    ref, cand = make_pair(diodes=OTHER)
    results.append(ce.compare(
        "other diodes, noise", ce.process_pywdf(ref, noise), cand.process_signal(noise), TOL))

    ref, cand = make_pair()
    segments = np.array_split(noise, 3)
    y_ref = [ce.process_pywdf(ref, segments[0])]
    y_cand = [cand.process_signal(segments[0])]
    for change, segment in zip(
        [lambda c: c.set_gain_db(12.0), lambda c: c.set_diodes(*OTHER)], segments[1:]
    ):
        change(ref)
        change(cand)
        y_ref.append(ce.process_pywdf(ref, segment, reset=False))
        y_cand.append(cand.process_block(segment))
    results.append(ce.compare(
        "noise, gain and diodes changed mid-signal",
        np.concatenate(y_ref), np.concatenate(y_cand), TOL))

    ref = reference_class(8 * FS)
    _, cand = make_pair()
    cand.set_sample_rate(8.0 * FS)
    x = ce.sine(2 * FS, 8 * FS, amp=4.5)
    results.append(ce.compare(
        "sample rate 384 kHz, 1 kHz sine, 4.5 V",
        ce.process_pywdf(ref, x), cand.process_signal(x), TOL))

    return ce.write_report(
        EXAMPLE,
        "diode_clipper: srwdf DiodeClipper vs the same circuit on the pywdf library",
        results,
        checkout,
        args.out,
        notes=[
            f"reference built on the pywdf library; fs {FS} Hz; impulse/noise/sine, "
            f"{len(GAINS_DB)} gains, other diodes, changes mid-signal, sample rate 384 kHz"
        ],
    )


if __name__ == "__main__":
    sys.exit(main())
