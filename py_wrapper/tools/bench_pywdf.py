# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Time per sample of pywdf and of srwdf called from Python.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.bench_pywdf [--pywdf PATH] [--seconds S] [--repeat N] [--out DIR]

For every circuit of ``srwdf::circuits``, the same white noise (seed 0,
amplitude 1, ``S`` seconds at 44.1 kHz) goes through:

- the pywdf circuit, an example or the same circuit assembled on the pywdf
  library (``process_signal``, a Python loop over ``process_sample``);
- the ``srwdf_py`` class (``process_signal``: one call, the loop runs in
  Rust).

The time is the minimum over ``N`` repetitions (``time.perf_counter``),
divided by the number of samples. The time of srwdf alone (no Python) comes
from ``cargo bench --features circuits --bench tick``; both go into
``BENCHMARKS.md``. Times depend on the machine: compare only figures measured
on the same one. The report is written to
``results/bench_pywdf/report.txt``; the exit status is always 0 (a
measurement, not a test).
"""

import argparse
import datetime
import pathlib
import platform
import sys
import time

import numpy as np

import srwdf_py
from tools import (
    compare_diode_clipper,
    compare_gated_resonator,
    compare_rc_ladder,
    compare_rlc_filter,
    compare_tone_stack,
)
from tools import compare_engine as ce

FS = 44100


def circuits(checkout):
    """(name, pywdf factory, srwdf_py factory), same parameters for both.

    ``rc_lowpass``, ``voltage_divider`` and ``passive_apf`` are the pywdf
    examples; the other references are the circuits assembled on the pywdf
    library by the comparison scripts.
    """
    ex = lambda module: ce.import_pywdf_example(checkout, module)  # noqa: E731
    rc, vd, apf = ex("rclowpass"), ex("voltagedivider"), ex("passive_apf")
    wdf, rtype, circuit = ce.import_pywdf_core(checkout)
    f = float(FS)
    ladder = srwdf_py.RcLadder(f, 1000.0)
    rlc = srwdf_py.RlcFilter(f, 1000.0, 5.0)
    resonator = srwdf_py.GatedResonator(f, 1000.0, 5.0)
    resonator.set_gate(True)
    ladder_ref = compare_rc_ladder.make_reference_class(wdf, circuit)
    rlc_ref = compare_rlc_filter.make_reference_class(wdf, circuit)
    stack_ref = compare_tone_stack.make_reference_class(wdf, rtype, circuit)
    clipper_ref = compare_diode_clipper.make_reference_class(wdf, circuit)
    resonator_ref = compare_gated_resonator.make_reference_class(wdf, circuit)
    return [
        ("rc_lowpass", lambda: rc.RCLowPass(FS, 1000), lambda: srwdf_py.RcLowpass(f, 1000.0)),
        ("voltage_divider", lambda: vd.VoltageDivider(FS, 1e5, 1e5),
         lambda: srwdf_py.VoltageDivider(f, 1e5, 1e5)),
        ("rc_ladder", lambda: ladder_ref(FS, ladder), lambda: ladder),
        ("rlc_filter", lambda: rlc_ref(FS, rlc), lambda: rlc),
        ("tone_stack", lambda: stack_ref(FS, 0.5, 0.5, 0.5),
         lambda: srwdf_py.ToneStack(f, 0.5, 0.5, 0.5)),
        ("diode_clipper", lambda: clipper_ref(FS, 20.0), lambda: srwdf_py.DiodeClipper(f, 20.0)),
        ("gated_resonator", lambda: resonator_ref(FS, resonator, gate=True), lambda: resonator),
        ("passive_apf", lambda: apf.PassiveAPF(FS, 1000), lambda: srwdf_py.PassiveApf(f, 1000.0)),
    ]


def per_sample(factory, x, repeat):
    """Minimum time per sample (s) of ``process_signal`` over ``repeat`` runs."""
    circuit = factory()
    best = float("inf")
    for _ in range(repeat):
        start = time.perf_counter()
        circuit.process_signal(x)
        best = min(best, time.perf_counter() - start)
    return best / len(x)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pywdf", type=pathlib.Path, default=None,
                        help="pywdf checkout (default: $PYWDF_REF or ../pywdf-ref)")
    parser.add_argument("--seconds", type=float, default=1.0, help="signal length (s)")
    parser.add_argument("--repeat", type=int, default=5, help="repetitions (minimum taken)")
    parser.add_argument("--out", type=pathlib.Path, default=None, help="report directory")
    args = parser.parse_args()
    checkout = ce.resolve_pywdf(args.pywdf)
    x = np.random.default_rng(0).uniform(-1.0, 1.0, int(args.seconds * FS))

    lines = [
        "# Time per sample: pywdf and srwdf from Python",
        "",
        f"date:     {datetime.datetime.now().isoformat(timespec='seconds')}",
        f"command:  {' '.join([pathlib.Path(sys.executable).name, *sys.argv])}",
        f"machine:  {platform.processor() or platform.machine()}, {platform.platform()}",
        f"python:   {platform.python_version()}, numpy {np.__version__}",
        f"pywdf:    {checkout} @ {ce.git_describe(checkout)}",
        f"srwdf:    {ce.SRWDF_DIR} @ {ce.git_describe(ce.SRWDF_DIR)}",
        f"signal:   white noise, {len(x)} samples at {FS} Hz; minimum of {args.repeat} runs",
        "",
        f"{'circuit':<24} {'pywdf (us)':>11} {'srwdf_py (ns)':>14} {'ratio':>9}",
    ]
    for name, ref, cand in circuits(checkout):
        t_ref = per_sample(ref, x, args.repeat)
        t_cand = per_sample(cand, x, args.repeat)
        lines.append(f"{name:<24} {t_ref * 1e6:>11.2f} {t_cand * 1e9:>14.1f} {t_ref / t_cand:>9.0f}")
        print(lines[-1], flush=True)
    text = "\n".join(lines) + "\n"
    out_dir = (args.out or ce.PY_WRAPPER_DIR / "results" / "bench_pywdf").resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    report = out_dir / "report.txt"
    report.write_text(text, encoding="utf-8", newline="\n")
    print(f"\nreport: {report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
