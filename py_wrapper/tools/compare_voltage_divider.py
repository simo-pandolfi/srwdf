# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::VoltageDivider`` with pywdf ``examples/voltagedivider.py``.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_voltage_divider [--pywdf PATH] [--out DIR]

Comparisons (fs = 44.1 kHz, R1 = 100 kOhm, R2 = 10 GOhm, as in the pywdf
example):

* impulse response, 1 s (pywdf ``get_impulse_response`` default);
* white noise (fixed seed) and a 1 kHz sine, 1 s each, through
  ``process_signal``;
* resistance sweep: impulse response for each (R1, R2) pair, on the same
  instance, so that every value goes through the impedance update;
* R1 change in the middle of a noise signal, without reset.

Linear circuit: tolerance 1e-9 on the maximum absolute error. The output is
small with the example values (gain about -1e-5); the sweep includes
balanced pairs with gains of order 1.
"""

import sys

import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "voltage_divider"
FS = 44100
R1 = 1e5
R2 = 1e10
DURATION_S = 1.0
SWEEP = [(1e3, 1e3), (1e3, 3e3), (4.7e3, 1e3), (1e5, 1e5), (10.0, 1e6), (1e6, 10.0), (R1, R2)]
MID_CHANGE_R1 = 2.2e9
TOL = 1e-9


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    voltagedivider = ce.import_pywdf_example(checkout, "voltagedivider")

    def new_pair():
        return (
            voltagedivider.VoltageDivider(FS, R1, R2),
            srwdf_py.VoltageDivider(float(FS), R1, R2),
        )

    n = int(DURATION_S * FS)
    results = []

    # Impulse response.
    ref, cand = new_pair()
    results.append(ce.compare(
        "impulse response (1 s)",
        ref.get_impulse_response(DURATION_S, 1.0),
        cand.get_impulse_response(n, 1.0),
        TOL,
    ))

    # Test signals.
    for name, x in [
        ("white noise (1 s, seed 0)", ce.white_noise(n)),
        ("sine 1 kHz (1 s)", ce.sine(n, FS, 1000.0)),
    ]:
        ref, cand = new_pair()
        results.append(ce.compare(name, ref.process_signal(x), cand.process_signal(x), TOL))

    # Resistance sweep on one instance.
    ref, cand = new_pair()
    x = ce.white_noise(n)
    for r1, r2 in SWEEP:
        ref.set_R1(r1)
        ref.set_R2(r2)
        cand.set_R1(r1)
        cand.set_R2(r2)
        results.append(ce.compare(
            f"sweep: noise, R1 = {r1:g}, R2 = {r2:g}",
            ref.process_signal(x),
            cand.process_signal(x),
            TOL,
        ))

    # R1 change in the middle of a signal, without reset.
    ref, cand = new_pair()
    x = ce.white_noise(n)
    half = n // 2
    y_ref = list(ce.process_pywdf(ref, x[:half], reset=True))
    y_cand = list(cand.process_signal(x[:half]))
    ref.set_R1(MID_CHANGE_R1)
    cand.set_R1(MID_CHANGE_R1)
    y_ref += list(ce.process_pywdf(ref, x[half:], reset=False))
    y_cand += list(cand.process_block(x[half:]))
    results.append(ce.compare(
        f"noise, R1 {R1:g} -> {MID_CHANGE_R1:g} at 0.5 s",
        y_ref, y_cand, TOL,
    ))

    return ce.write_report(
        EXAMPLE,
        "voltage_divider: srwdf circuits::VoltageDivider vs pywdf VoltageDivider",
        results,
        checkout,
        args.out,
        notes=[f"fs {FS} Hz, R1 {R1:g}, R2 {R2:g}, impulse, noise, sine, sweep of {len(SWEEP)} (R1, R2) pairs, R1 change mid-signal"],
    )


if __name__ == "__main__":
    sys.exit(main())
