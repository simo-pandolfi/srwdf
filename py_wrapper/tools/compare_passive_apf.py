# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Compare srwdf ``circuits::PassiveApf`` with pywdf ``examples/passive_apf.py`` (E12, E13).

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.compare_passive_apf [--pywdf PATH] [--out DIR]

The reference must contain the corrections E12 and E13 (pywdf-ref branch
``fixes``): ``set_cutoff`` prints nothing, and the constructor computes C1
from ``cutoff``. The script checks both before comparing and stops otherwise.

Comparisons (fs = 48 kHz, as in the pywdf ``main``; ``cutoff`` in rad/s):

* impulse response, white noise (fixed seed) and 1 kHz sine, 1 s each, with
  the default cutoff (1000 rad/s);
* constructor with a non-default cutoff (4000 rad/s), impulse response;
* sweep on one instance, so that every value goes through the update path:
  impulse response at the 7 cutoffs of the pywdf ``main`` (100 to 8000);
* cutoff changed twice in the middle of a noise signal, without reset;
* sample rate changed to 44.1 kHz.

The scattering matrix is generated from the pywdf code with the same order of
operations (``tools/gen_scatter.py``): bit-identical outputs are expected;
tolerance 1e-9 on the maximum absolute error, as for the other linear
circuits.
"""

import contextlib
import io
import sys

import srwdf_py

from tools import compare_engine as ce

EXAMPLE = "passive_apf"
FS = 48000
DURATION_S = 1.0
CUTOFFS = [100, 250, 500, 1000, 2000, 4000, 8000]
TOL = 1e-9


def check_corrections(module):
    """Stop if the pywdf checkout does not contain E12 and E13."""
    problems = []
    apf = module.PassiveAPF(FS)
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        apf.set_cutoff(2000)
    if out.getvalue():
        problems.append(f"E12: set_cutoff printed {out.getvalue().strip()!r}")
    apf = module.PassiveAPF(FS, 4000)
    expected = 1.0 / (10.8e3 * 4000)
    if apf.C1.C != expected:
        problems.append(f"E13: C1 = {apf.C1.C} with cutoff 4000, expected {expected}")
    if problems:
        sys.exit("the pywdf checkout does not contain the corrections: " + "; ".join(problems))


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    module = ce.import_pywdf_example(checkout, "passive_apf")
    check_corrections(module)

    n = int(DURATION_S * FS)
    noise = ce.white_noise(n)
    results = []

    ref, cand = module.PassiveAPF(FS), srwdf_py.PassiveApf(float(FS))
    results.append(ce.compare(
        "impulse response (1 s)",
        ref.get_impulse_response(DURATION_S, 1.0), cand.get_impulse_response(n, 1.0), TOL,
    ))
    for name, x in [("white noise (1 s, seed 0)", noise), ("1 kHz sine (1 s)", ce.sine(n, FS))]:
        ref, cand = module.PassiveAPF(FS), srwdf_py.PassiveApf(float(FS))
        results.append(ce.compare(name, ref.process_signal(x), cand.process_signal(x), TOL))

    ref, cand = module.PassiveAPF(FS, 4000), srwdf_py.PassiveApf(float(FS), 4000.0)
    results.append(ce.compare(
        "constructor cutoff 4000 rad/s, impulse response",
        ref.get_impulse_response(DURATION_S, 1.0), cand.get_impulse_response(n, 1.0), TOL,
    ))

    ref, cand = module.PassiveAPF(FS), srwdf_py.PassiveApf(float(FS))
    for c in CUTOFFS:
        ref.set_cutoff(c)
        cand.set_cutoff(float(c))
        results.append(ce.compare(
            f"cutoff {c} rad/s, impulse response",
            ref.get_impulse_response(DURATION_S, 1.0), cand.get_impulse_response(n, 1.0), TOL,
        ))

    ref, cand = module.PassiveAPF(FS), srwdf_py.PassiveApf(float(FS))
    q = n // 3
    events = [lambda c: c.set_cutoff(250.0), lambda c: c.set_cutoff(6000.0)]
    y_ref = list(ce.process_pywdf(ref, noise[:q], reset=True))
    y_cand = list(cand.process_signal(noise[:q]))
    for k, event in enumerate(events, start=1):
        event(ref)
        event(cand)
        seg = noise[k * q:(k + 1) * q] if k < len(events) else noise[k * q:]
        y_ref += list(ce.process_pywdf(ref, seg, reset=False))
        y_cand += list(cand.process_block(seg))
    results.append(ce.compare("noise, cutoff changed mid-signal", y_ref, y_cand, TOL))

    ref, cand = module.PassiveAPF(FS), srwdf_py.PassiveApf(float(FS))
    ref.set_sample_rate(44100)
    cand.set_sample_rate(44100.0)
    results.append(ce.compare(
        "sample rate 44.1 kHz, noise", ref.process_signal(noise), cand.process_signal(noise), TOL,
    ))

    return ce.write_report(
        EXAMPLE,
        "passive_apf: srwdf PassiveApf vs pywdf PassiveAPF (E12, E13)",
        results,
        checkout,
        args.out,
        notes=[
            f"fs {FS} Hz, cutoff in rad/s; impulse/noise/sine at cutoff 1000, constructor at 4000, "
            f"impulse response at {len(CUTOFFS)} cutoffs, changes mid-signal, sample rate 44.1 kHz"
        ],
    )


if __name__ == "__main__":
    sys.exit(main())
