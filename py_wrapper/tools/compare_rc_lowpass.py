# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::RcLowpass`` with pywdf ``examples/rclowpass.py``.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_rc_lowpass [--pywdf PATH] [--out DIR]

Comparisons (fs = 44.1 kHz and cutoff = 1 kHz, as in the pywdf example):

* impulse response, 1 s (pywdf ``get_impulse_response`` default);
* white noise (fixed seed) and a 1 kHz sine, 1 s each, through
  ``process_signal``;
* cutoff sweep: impulse response at each cutoff, on the same instance, so that
  every value goes through the impedance update;
* cutoff change in the middle of a noise signal, without reset.

Linear circuit: tolerance 1e-9 on the maximum absolute error.
"""

import sys

import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "rc_lowpass"
FS = 44100
CUTOFF = 1000.0
DURATION_S = 1.0
SWEEP_CUTOFFS = [100.0, 250.0, 500.0, 2000.0, 5000.0, 10000.0, 20000.0, 1000.0]
MID_CHANGE_CUTOFF = 5000.0
TOL = 1e-9


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    rclowpass = ce.import_pywdf_example(checkout, "rclowpass")

    def new_pair():
        return rclowpass.RCLowPass(FS, CUTOFF), srwdf_py.RcLowpass(float(FS), CUTOFF)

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

    # Cutoff sweep on one instance.
    ref, cand = new_pair()
    for fc in SWEEP_CUTOFFS:
        ref.set_cutoff(fc)
        cand.set_cutoff(fc)
        results.append(ce.compare(
            f"sweep: impulse response, fc = {fc:g} Hz",
            ref.get_impulse_response(DURATION_S, 1.0),
            cand.get_impulse_response(n, 1.0),
            TOL,
        ))

    # Cutoff change in the middle of a signal, without reset.
    ref, cand = new_pair()
    x = ce.white_noise(n)
    half = n // 2
    y_ref = list(ce.process_pywdf(ref, x[:half], reset=True))
    y_cand = list(cand.process_signal(x[:half]))
    ref.set_cutoff(MID_CHANGE_CUTOFF)
    cand.set_cutoff(MID_CHANGE_CUTOFF)
    y_ref += list(ce.process_pywdf(ref, x[half:], reset=False))
    y_cand += list(cand.process_block(x[half:]))
    results.append(ce.compare(
        f"noise, fc {CUTOFF:g} -> {MID_CHANGE_CUTOFF:g} Hz at 0.5 s",
        y_ref, y_cand, TOL,
    ))

    return ce.write_report(
        EXAMPLE,
        "rc_lowpass: srwdf circuits::RcLowpass vs pywdf RCLowPass",
        results,
        checkout,
        args.out,
        notes=[f"fs {FS} Hz, fc {CUTOFF:g} Hz, impulse, noise, sine, sweep of {len(SWEEP_CUTOFFS)} cutoffs, change mid-signal"],
    )


if __name__ == "__main__":
    sys.exit(main())
