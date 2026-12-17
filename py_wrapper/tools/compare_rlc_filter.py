# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::RlcFilter`` with the same circuit built on the pywdf library.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_rlc_filter [--pywdf PATH] [--out DIR]

pywdf has no example with this circuit: the reference is assembled here from
the elements and adaptors of the pywdf library (``core``), which do all the
wave processing. Its L and R are the values read from the srwdf filter; the
mapping from frequency and Q to L and R is tested in Rust
(``tests/rlc_filter.rs``). Only series adaptors are involved, so the original
pywdf gives the same result as the corrected one.

The tree and the order of the operations are the same: bit-identical outputs
are expected; tolerance 1e-9 on the maximum absolute error, as for the other
linear circuits.

Comparisons (fs = 48 kHz, 1 s each): for every output, impulse response,
white noise (fixed seed) and 1 kHz sine at 1 kHz and Q = 5; low-pass impulse
response for a sweep of frequency and of Q on one instance; frequency and Q
changed in the middle of a noise signal, without reset; sample rate 44.1 kHz.
"""

import sys

import numpy as np
import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "rlc_filter"
FS = 48000
DURATION_S = 1.0
CAPACITANCE = 100e-9
FREQUENCIES = [50.0, 440.0, 3000.0, 15000.0]
QS = [0.1, 0.5, 2.0, 50.0]
TOL = 1e-9


def make_reference_class(wdf, circuit):
    """Series RLC circuit assembled from the classes of the pywdf library."""

    class ReferenceRlcFilter(circuit.Circuit):
        def __init__(self, fs, candidate, output="lowpass"):
            self.fs = fs
            self.resistor = wdf.Resistor(candidate.resistance)
            self.inductor = wdf.Inductor(candidate.inductance, fs)
            self.capacitor = wdf.Capacitor(CAPACITANCE, fs)
            tree = wdf.SeriesAdaptor(
                wdf.SeriesAdaptor(self.resistor, self.inductor), self.capacitor)
            source = wdf.IdealVoltageSource(tree)
            super().__init__(source, source, None)
            self.output = output

        def copy_values(self, candidate):
            self.resistor.set_resistance(candidate.resistance)
            self.inductor.set_inductance(candidate.inductance)

        def process_sample(self, sample):
            tree = self.root.next
            self.source.set_voltage(sample)
            self.root.accept_incident_wave(tree.propagate_reflected_wave())
            tree.accept_incident_wave(self.root.propagate_reflected_wave())
            if self.output == "lowpass":
                return -self.capacitor.wave_to_voltage()
            if self.output == "bandpass":
                return self.resistor.wave_to_voltage()
            return self.inductor.wave_to_voltage()

    return ReferenceRlcFilter


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    wdf, _, circuit = ce.import_pywdf_core(checkout)
    reference_class = make_reference_class(wdf, circuit)

    n = int(DURATION_S * FS)
    delta = ce.impulse(n)
    noise = ce.white_noise(n)
    signals = [("impulse", delta), ("noise", noise), ("1 kHz sine", ce.sine(n, FS))]
    results = []

    for output in ("lowpass", "bandpass", "highpass"):
        for name, x in signals:
            cand = srwdf_py.RlcFilter(float(FS), 1000.0, 5.0)
            cand.set_output(output)
            ref = reference_class(FS, cand, output)
            results.append(ce.compare(
                f"{output}, {name}", ce.process_pywdf(ref, x), cand.process_signal(x), TOL))

    for label, values, setter in [("frequency", FREQUENCIES, "set_frequency"), ("Q", QS, "set_q")]:
        cand = srwdf_py.RlcFilter(float(FS), 1000.0, 5.0)
        ref = reference_class(FS, cand)
        for v in values:
            getattr(cand, setter)(v)
            ref.copy_values(cand)
            results.append(ce.compare(
                f"{label} {v:g}, impulse",
                ce.process_pywdf(ref, delta), cand.process_signal(delta), TOL))

    cand = srwdf_py.RlcFilter(float(FS), 1000.0, 5.0)
    ref = reference_class(FS, cand)
    segments = np.array_split(noise, 3)
    y_ref = [ce.process_pywdf(ref, segments[0])]
    y_cand = [cand.process_signal(segments[0])]
    for (setter, v), segment in zip([("set_frequency", 2500.0), ("set_q", 12.0)], segments[1:]):
        getattr(cand, setter)(v)
        ref.copy_values(cand)
        y_ref.append(ce.process_pywdf(ref, segment, reset=False))
        y_cand.append(cand.process_block(segment))
    results.append(ce.compare(
        "noise, frequency and Q changed mid-signal",
        np.concatenate(y_ref), np.concatenate(y_cand), TOL))

    cand = srwdf_py.RlcFilter(float(FS), 1000.0, 5.0)
    cand.set_sample_rate(44100.0)
    ref = reference_class(44100, cand)
    results.append(ce.compare(
        "sample rate 44.1 kHz, noise",
        ce.process_pywdf(ref, noise), cand.process_signal(noise), TOL))

    return ce.write_report(
        EXAMPLE,
        "rlc_filter: srwdf RlcFilter vs the same circuit on the pywdf library",
        results,
        checkout,
        args.out,
        notes=[
            f"reference built on the pywdf library; fs {FS} Hz; impulse/noise/sine for the three "
            f"outputs, {len(FREQUENCIES)} frequencies, {len(QS)} values of Q, changes mid-signal, "
            "sample rate 44.1 kHz"
        ],
    )


if __name__ == "__main__":
    sys.exit(main())
