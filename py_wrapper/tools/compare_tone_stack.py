# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::ToneStack`` with the same circuit built on the pywdf library.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_tone_stack [--pywdf PATH] [--out DIR]

pywdf has no example with this tree: the reference is assembled here from the
elements and adaptors of the pywdf library (``core``), which do all the wave
processing. The library must contain the correction E2 (pywdf-ref branch
``fixes``); without it the comparison fails.

The scattering matrix of the reference does not come from srwdf: it is
computed numerically from the incidence matrix ``A`` of the bridge,
``S = 2 A' (A G A')^-1 A G - I``, so the comparison also checks the closed
form of ``BridgeScatter``. Rounding differs, so the outputs are not
bit-identical; tolerance 1e-9 on the maximum absolute error, as for the other
linear circuits.

Comparisons (fs = 44.1 kHz): impulse response, white noise (fixed seed) and
1 kHz sine, 1 s each, with the controls at 0.5; impulse response at five
positions of every control, on one instance; the three controls changed in the
middle of a noise signal, without reset; sample rate 48 kHz.
"""

import sys

import numpy as np
import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "tone_stack"
FS = 44100
DURATION_S = 1.0
POSITIONS = [0.0, 0.25, 0.5, 0.75, 1.0]
TOL = 1e-9

# Schematic: Yeh & Smith, DAFx-06, figure 1.
C1, C2, C3 = 0.25e-9, 20e-9, 20e-9
R1, R2, R3, R4 = 250e3, 1e6, 25e3, 56e3
MIN_FRACTION = 1e-6

# Incidence matrix of the bridge: nodes i, n, b (reference x), branches
# i-x, i-b, i-n, n-b, n-x, b-x (the port order of the R-type adaptor).
INCIDENCE = np.array([
    [1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -1.0, 1.0, 1.0, 0.0],
    [0.0, -1.0, 0.0, -1.0, 0.0, 1.0],
])


def bridge_scattering(adaptor):
    """Set the scattering matrix of ``adaptor``; return its up-port resistance."""
    g = np.zeros(6)
    g[1:] = 1.0 / np.array(adaptor.get_port_impedances())
    nodal = (INCIDENCE * g) @ INCIDENCE.T
    r_up = np.linalg.inv(nodal)[0, 0]
    g[0] = 1.0 / r_up
    nodal = (INCIDENCE * g) @ INCIDENCE.T
    s = 2.0 * INCIDENCE.T @ np.linalg.solve(nodal, INCIDENCE * g) - np.eye(6)
    s[0, 0] = 0.0
    adaptor.set_S_matrix(s)
    return r_up


def limit(fraction):
    return min(max(fraction, MIN_FRACTION), 1.0 - MIN_FRACTION)


def make_reference_class(wdf, rtype, circuit):
    """Tone stack assembled from the classes of the pywdf library."""

    class ReferenceToneStack(circuit.Circuit):
        def __init__(self, fs, bass, mid, treble):
            self.fs = fs
            self.treble_upper = wdf.Resistor(0.5 * R1)
            self.treble_lower = wdf.Resistor(0.5 * R1)
            self.bass_track = wdf.Resistor(0.5 * R2)
            self.mid_upper = wdf.Resistor(0.5 * R3)
            self.mid_lower = wdf.Resistor(0.5 * R3)
            self.c1 = wdf.Capacitor(C1, fs)
            self.c2 = wdf.Capacitor(C2, fs)
            self.c3 = wdf.Capacitor(C3, fs)
            bridge = rtype.RTypeAdaptor(
                [
                    wdf.SeriesAdaptor(
                        wdf.SeriesAdaptor(self.c1, self.treble_upper), self.treble_lower),
                    wdf.Resistor(R4),
                    self.c2,
                    self.c3,
                    wdf.SeriesAdaptor(self.bass_track, self.mid_upper),
                ],
                bridge_scattering,
                0,
            )
            source = wdf.IdealVoltageSource(wdf.SeriesAdaptor(bridge, self.mid_lower))
            super().__init__(source, source, None)
            self.set_bass(bass)
            self.set_mid(mid)
            self.set_treble(treble)

        def set_bass(self, position):
            self.bass_track.set_resistance(limit(srwdf_py.bass_taper(position)) * R2)

        def set_mid(self, position):
            m = limit(position)
            self.mid_upper.set_resistance((1.0 - m) * R3)
            self.mid_lower.set_resistance(m * R3)

        def set_treble(self, position):
            t = limit(position)
            self.treble_upper.set_resistance((1.0 - t) * R1)
            self.treble_lower.set_resistance(t * R1)

        def process_sample(self, sample):
            tree = self.root.next
            self.source.set_voltage(sample)
            self.root.accept_incident_wave(tree.propagate_reflected_wave())
            tree.accept_incident_wave(self.root.propagate_reflected_wave())
            return (self.treble_lower.wave_to_voltage() + self.bass_track.wave_to_voltage()
                    + self.mid_upper.wave_to_voltage() - self.mid_lower.wave_to_voltage())

    return ReferenceToneStack


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    reference_class = make_reference_class(*ce.import_pywdf_core(checkout))

    def make_pair():
        return (reference_class(FS, 0.5, 0.5, 0.5),
                srwdf_py.ToneStack(float(FS), 0.5, 0.5, 0.5))

    n = int(DURATION_S * FS)
    delta = ce.impulse(n)
    noise = ce.white_noise(n)
    results = []

    signals = [
        ("impulse response (1 s)", delta),
        ("white noise (1 s, seed 0)", noise),
        ("1 kHz sine (1 s)", ce.sine(n, FS)),
    ]
    for name, x in signals:
        ref, cand = make_pair()
        results.append(ce.compare(name, ce.process_pywdf(ref, x), cand.process_signal(x), TOL))

    for control in ("bass", "mid", "treble"):
        ref, cand = make_pair()
        for v in POSITIONS:
            getattr(ref, f"set_{control}")(v)
            getattr(cand, f"set_{control}")(v)
            results.append(ce.compare(
                f"{control} {v:g}, impulse response",
                ce.process_pywdf(ref, delta), cand.process_signal(delta), TOL,
            ))

    ref, cand = make_pair()
    segments = np.array_split(noise, 4)
    y_ref = [ce.process_pywdf(ref, segments[0])]
    y_cand = [cand.process_signal(segments[0])]
    changes = [("bass", 0.1), ("mid", 0.8), ("treble", 0.9)]
    for (control, v), segment in zip(changes, segments[1:]):
        getattr(ref, f"set_{control}")(v)
        getattr(cand, f"set_{control}")(v)
        y_ref.append(ce.process_pywdf(ref, segment, reset=False))
        y_cand.append(cand.process_block(segment))
    results.append(ce.compare(
        "noise, controls changed mid-signal", np.concatenate(y_ref), np.concatenate(y_cand), TOL))

    ref = reference_class(48000, 0.5, 0.5, 0.5)
    _, cand = make_pair()
    cand.set_sample_rate(48000.0)
    results.append(ce.compare(
        "sample rate 48 kHz, noise", ce.process_pywdf(ref, noise), cand.process_signal(noise), TOL))

    return ce.write_report(
        EXAMPLE,
        "tone_stack: srwdf ToneStack vs the same circuit on the pywdf library",
        results,
        checkout,
        args.out,
        notes=[
            f"reference built on the pywdf library, S from the incidence matrix; fs {FS} Hz; "
            f"impulse/noise/sine with controls at 0.5, {len(POSITIONS)} positions of each control, "
            "changes mid-signal, sample rate 48 kHz"
        ],
    )


if __name__ == "__main__":
    sys.exit(main())
