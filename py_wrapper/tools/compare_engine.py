# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Comparison engine shared by the ``compare_<example>`` scripts.

The scripts compare a pywdf example circuit with the same srwdf circuit,
driven through the ``srwdf_py`` bindings. Nothing of the DSP is
re-implemented here: this module only loads pywdf, builds the test signals,
computes the error metrics and writes the report.

Reference pywdf
    The pywdf checkout is chosen with ``--pywdf PATH``; the default is the
    ``PYWDF_REF`` environment variable, then ``pywdf-ref`` next to the srwdf
    repository. ``PATH/pywdf`` is put at the front of ``sys.path``, because the
    pywdf examples import ``core.wdf`` and ``core.circuit`` directly. The
    commit of the checkout (and whether it has local changes) is written in the
    report header. To measure the original pywdf, use a second checkout, e.g.
    ``git worktree add ../pywdf-orig orig-3a1dac9``.

Report
    ``results/<example>/report.txt`` under ``py_wrapper`` (``--out`` overrides
    it): header (commits, command, date), one row per comparison, and the
    summary row for ``VALIDATION.md``. The exit status is 0 if every
    comparison is within its tolerance, 1 otherwise.
"""

import argparse
import datetime
import importlib
import math
import os
import pathlib
import subprocess
import sys
from dataclasses import dataclass

import numpy as np

PY_WRAPPER_DIR = pathlib.Path(__file__).resolve().parent.parent
SRWDF_DIR = PY_WRAPPER_DIR.parent
DEFAULT_PYWDF = SRWDF_DIR.parent / "pywdf-ref"

# Seed of the noise test signal (fixed, so that runs are reproducible).
NOISE_SEED = 0


# ── Command line and pywdf loading ──────────────────────────────────────────

def parse_args(description):
    """Common options of the comparison scripts."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "--pywdf",
        type=pathlib.Path,
        default=None,
        help="pywdf checkout (default: $PYWDF_REF, then ../pywdf-ref next to srwdf)",
    )
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=None,
        help="report directory (default: py_wrapper/results/<example>)",
    )
    return parser.parse_args()


def resolve_pywdf(path):
    """Checkout directory from ``--pywdf``, ``$PYWDF_REF`` or the default."""
    if path is None:
        env = os.environ.get("PYWDF_REF")
        path = pathlib.Path(env) if env else DEFAULT_PYWDF
    path = path.resolve()
    if not (path / "pywdf" / "core" / "wdf.py").is_file():
        sys.exit(f"not a pywdf checkout: {path}")
    return path


def import_pywdf_example(checkout, module):
    """Import ``examples.<module>`` from the pywdf checkout."""
    sys.path.insert(0, str(checkout / "pywdf"))
    return importlib.import_module(f"examples.{module}")


def import_pywdf_core(checkout):
    """Import ``core.wdf``, ``core.rtype`` and ``core.circuit`` from the pywdf checkout."""
    sys.path.insert(0, str(checkout / "pywdf"))
    return tuple(importlib.import_module(f"core.{name}") for name in ("wdf", "rtype", "circuit"))


def git_describe(directory):
    """``<short commit> [(local changes)]`` of a git checkout, or ``unknown``."""
    def run(*args):
        return subprocess.run(
            ["git", "-C", str(directory), *args],
            capture_output=True, text=True, check=False,
        ).stdout.strip()

    commit = run("rev-parse", "--short", "HEAD")
    if not commit:
        return "unknown (not a git checkout)"
    branch = run("rev-parse", "--abbrev-ref", "HEAD")
    # Content changes to tracked files; line-ending differences alone (e.g. a
    # CRLF checkout on Windows) are not reported.
    changed = subprocess.run(
        ["git", "-C", str(directory), "diff", "--ignore-cr-at-eol", "--quiet", "HEAD"],
        capture_output=True, check=False,
    ).returncode != 0
    dirty = " (local changes)" if changed else ""
    return f"{commit} [{branch}]{dirty}"


# ── Signals ─────────────────────────────────────────────────────────────────

def impulse(n, amp=1.0):
    """Kronecker delta of length ``n`` (as pywdf ``get_impulse_response``)."""
    x = np.zeros(n)
    if n:
        x[0] = amp
    return x


def white_noise(n, amp=0.5, seed=NOISE_SEED):
    """Uniform white noise in ``[-amp, amp]`` with a fixed seed."""
    return np.random.default_rng(seed).uniform(-amp, amp, n)


def sine(n, fs, freq=1000.0, amp=1.0):
    """Sine of frequency ``freq`` (Hz) and amplitude ``amp``."""
    t = np.arange(n) / fs
    return amp * np.sin(2.0 * np.pi * freq * t)


def process_pywdf(circuit, x, reset=True):
    """Run a pywdf circuit sample by sample, optionally resetting first."""
    if reset:
        circuit.reset()
    return np.array([circuit.process_sample(float(s)) for s in x])


# ── Comparison and report ───────────────────────────────────────────────────

@dataclass
class Comparison:
    name: str
    max_abs: float
    rms: float
    peak: float
    tol: float

    @property
    def passed(self):
        return self.max_abs <= self.tol


def compare(name, reference, candidate, tol):
    """Error metrics of ``candidate`` (srwdf) against ``reference`` (pywdf)."""
    reference = np.asarray(reference, dtype=float)
    candidate = np.asarray(candidate, dtype=float)
    if reference.shape != candidate.shape:
        raise ValueError(f"{name}: shapes differ, {reference.shape} vs {candidate.shape}")
    err = candidate - reference
    max_abs = float(np.max(np.abs(err))) if err.size else 0.0
    rms = float(math.sqrt(np.mean(err * err))) if err.size else 0.0
    peak = float(np.max(np.abs(reference))) if reference.size else 0.0
    return Comparison(name, max_abs, rms, peak, tol)


def write_report(example, title, comparisons, pywdf_checkout, out_dir, notes=()):
    """Print and write the report; return the exit status (0 = all passed)."""
    out_dir = (out_dir or PY_WRAPPER_DIR / "results" / example).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    pywdf_commit = git_describe(pywdf_checkout)
    srwdf_commit = git_describe(SRWDF_DIR)

    lines = [
        f"# {title}",
        "",
        f"date:    {datetime.datetime.now().isoformat(timespec='seconds')}",
        f"command: {' '.join([pathlib.Path(sys.executable).name, *sys.argv])}",
        f"pywdf:   {pywdf_checkout} @ {pywdf_commit}",
        f"srwdf:   {SRWDF_DIR} @ {srwdf_commit}",
        "",
        f"{'comparison':<44} {'max abs':>10} {'RMS':>10} {'peak':>10} {'tol':>8}  result",
    ]
    for c in comparisons:
        lines.append(
            f"{c.name:<44} {c.max_abs:>10.2e} {c.rms:>10.2e} {c.peak:>10.3g} {c.tol:>8.0e}  "
            f"{'ok' if c.passed else 'FAIL'}"
        )
    worst_max = max(comparisons, key=lambda c: c.max_abs)
    worst_rms = max(comparisons, key=lambda c: c.rms)
    all_passed = all(c.passed for c in comparisons)
    status = "passed" if all_passed else "FAILED"
    note = "; ".join(notes) if notes else ""
    lines += [
        *([""] + [f"note: {n}" for n in notes] if notes else []),
        "",
        "VALIDATION.md row:",
        f"| {example} | {status} | {worst_max.max_abs:.1e} | {worst_rms.rms:.1e} | "
        f"pywdf {pywdf_commit.split()[0]}; {len(comparisons)} comparisons{'; ' + note if note else ''} |",
    ]
    text = "\n".join(lines) + "\n"
    print(text, end="")
    report = out_dir / "report.txt"
    report.write_text(text, encoding="utf-8", newline="\n")
    print(f"report: {report}")
    return 0 if all_passed else 1
