# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Measure the accuracy of ``omega4`` and its effect on the diode clipper.

Run from the ``py_wrapper`` folder, after ``maturin develop --release``::

    python -m tools.omega4_accuracy [--pywdf PATH] [--out DIR]

``omega4`` is the Wright omega approximation used by the diode roots
(D'Angelo, Gabrielli, Turchet, DAFx-19, eq. 12), in srwdf and in pywdf. The
reference is ``scipy.special.wrightomega`` (Lawrence, Corless, Jeffrey,
"Algorithm 917", ACM TOMS 2012).

1. Accuracy of the srwdf ``omega4`` (through ``srwdf_py.omega4``) on a grid
   of 600 001 points over [-10, 50]: maximum relative error against the
   reference and maximum residual ``w + ln w - x``, overall and per branch
   (``x < x1``, cubic polynomial, ``x - ln x``); size of the jumps at the
   branch limits; agreement with the pywdf ``omega4``.
2. Effect on the output: the diode clipper of ``tools/compare_diode_clipper.py``
   (built on the pywdf library) with its ``omega4`` against the same circuit
   with ``omega4`` replaced by the reference. Only that function is replaced.

The report goes to ``results/omega4/report.txt`` (``--out`` overrides the
folder). It is a measurement, not a pass/fail test: the exit status is 0.
"""

import datetime
import pathlib
import sys

import numpy as np
import srwdf_py
import scipy.special

from tools import compare_engine as ce
from tools.compare_diode_clipper import make_reference_class

X1 = -3.341459552768620
X2 = 8.0
GRID = (-10.0, 50.0, 600001)
FS = 44100


def accuracy_lines(wdf):
    x = np.linspace(*GRID)
    w = srwdf_py.omega4(x)
    exact = scipy.special.wrightomega(x).real
    rel = np.abs(w - exact) / exact
    res = w + np.log(w) - x
    lines = [f"1. omega4 of srwdf vs scipy.special.wrightomega, {GRID[2]} points over [{GRID[0]:g}, {GRID[1]:g}]", ""]
    lines.append(f"{'range':<26} {'max rel err':>12} {'at x':>9} {'max |res|':>12} {'at x':>9}")
    for name, mask in [
        ("all", np.ones_like(x, dtype=bool)),
        (f"x < x1 ({X1:.4f})", x < X1),
        ("x1 <= x < 8 (polynomial)", (x >= X1) & (x < X2)),
        ("x >= 8 (x - ln x)", x >= X2),
    ]:
        i = np.flatnonzero(mask)
        j = i[np.argmax(rel[i])]
        k = i[np.argmax(np.abs(res[i]))]
        lines.append(f"{name:<26} {rel[j]:>12.2e} {x[j]:>9.3f} {abs(res[k]):>12.2e} {x[k]:>9.3f}")
    lines.append("")
    for b in (X1, X2):
        lo, hi = srwdf_py.omega4(np.array([np.nextafter(b, -np.inf), b]))
        lines.append(f"jump at x = {b:g}: {hi - lo:.2e} (relative {(hi - lo) / hi:.2e})")
    w0 = srwdf_py.omega4(np.array([0.0]))[0]
    lines.append(f"omega4(0) = {w0:.6f}, reference {scipy.special.wrightomega(0.0).real:.6f}")
    py = np.array([wdf.Diode.omega4(None, v) for v in x])
    lines.append(f"srwdf vs pywdf omega4: max relative difference {np.max(np.abs(w - py) / py):.2e}")
    return lines


def effect_lines(clipper_class, wdf):
    original = wdf.Diode.omega4

    def reference(self, v):
        return float(scipy.special.wrightomega(v).real)

    cases = [
        ("0 dB, 1 kHz sine amp 0.1", 0.0, 1000.0, 0.1),
        ("0 dB, 1 kHz sine amp 1", 0.0, 1000.0, 1.0),
        ("20 dB, 1 kHz sine amp 1", 20.0, 1000.0, 1.0),
        ("0 dB, 110 Hz sine amp 4.5", 0.0, 110.0, 4.5),
    ]
    lines = ["2. Diode clipper output, pywdf library with omega4 vs with the reference", ""]
    lines.append(f"{'case':<44} {'peak':>8} {'max abs diff':>13} {'RMS diff':>10}")
    try:
        for name, gain_db, freq, amp in cases:
            x = ce.sine(FS, FS, freq, amp)
            wdf.Diode.omega4 = original
            y4 = ce.process_pywdf(clipper_class(FS, gain_db), x)
            wdf.Diode.omega4 = reference
            ye = ce.process_pywdf(clipper_class(FS, gain_db), x)
            d = y4 - ye
            lines.append(
                f"{name:<44} {np.max(np.abs(ye)):>8.3f} {np.max(np.abs(d)):>13.2e} "
                f"{np.sqrt(np.mean(d * d)):>10.2e}"
            )
    finally:
        wdf.Diode.omega4 = original
    return lines


def main():
    args = ce.parse_args(__doc__.splitlines()[0])
    checkout = ce.resolve_pywdf(args.pywdf)
    wdf, _, circuit = ce.import_pywdf_core(checkout)
    clipper_class = make_reference_class(wdf, circuit)

    lines = [
        "# omega4: accuracy and effect on the diode clipper",
        "",
        f"date:    {datetime.datetime.now().isoformat(timespec='seconds')}",
        f"command: {' '.join([pathlib.Path(sys.executable).name, *sys.argv])}",
        f"pywdf:   {checkout} @ {ce.git_describe(checkout)}",
        f"srwdf:   {ce.SRWDF_DIR} @ {ce.git_describe(ce.SRWDF_DIR)}",
        f"numpy {np.__version__}, scipy {scipy.__version__}",
        "",
        *accuracy_lines(wdf),
        "",
        *effect_lines(clipper_class, wdf),
    ]
    text = "\n".join(lines) + "\n"
    print(text, end="")
    out_dir = (args.out or ce.PY_WRAPPER_DIR / "results" / "omega4").resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    report = out_dir / "report.txt"
    report.write_text(text, encoding="utf-8", newline="\n")
    print(f"report: {report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
