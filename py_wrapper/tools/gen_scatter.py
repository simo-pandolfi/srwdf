# srwdf - Simple Rusted WDF
# Copyright (c) 2026 Simone Pandolfi
# Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
#
# SPDX-License-Identifier: MIT OR Apache-2.0

"""Generate the R-type scattering functions of srwdf from the pywdf examples.

Run from the ``py_wrapper`` folder::

    python -m tools.gen_scatter [--pywdf PATH] [--check] [EXAMPLE ...]

For every example (all of them if none is given), the impedance function of
the pywdf circuit class (the one that calls ``R.set_S_matrix``) is read as a
Python syntax tree, without running pywdf, and translated into a Rust
function written to ``src/circuits/scatter/<module>.rs`` of srwdf::

    pub fn scatter(rp: &[f64; N], s: &mut [[f64; N]; N]) -> f64

The translation is mechanical: every entry of ``S`` and the returned port
resistance keep the operations of pywdf in the same order (binary operators
fully parenthesised, integer literals written as ``f64``), so that srwdf and
pywdf compute the same bits. Only ``+ - * /``, unary minus, numeric
constants, local constants and the port resistances are accepted; anything
else stops the generator.

Port resistances: pywdf ``R.get_port_impedances()`` lists the child ports in
order; with an up-port at index ``UP`` the child ``i`` is port
``i if i < UP else i + 1`` (pywdf ``get_port_idx``), which is the index in
``rp`` of the srwdf ``Scatter`` trait. ``rp[UP]`` is never read.

The generated file states the source file and function, the SHA-256 of the
function's source text (line endings normalised to LF, so that changes
elsewhere in the file do not matter) and the command. ``--check`` compares the files
instead of writing them and exits with 1 if any differs.
"""

import argparse
import ast
import hashlib
import pathlib
import sys
from dataclasses import dataclass

from tools import compare_engine as ce

OUT_DIR = ce.SRWDF_DIR / "src" / "circuits" / "scatter"


@dataclass(frozen=True)
class Spec:
    """Where to find a scattering function in pywdf and where to write it."""

    module: str  # Rust module name (file name in OUT_DIR)
    source: str  # pywdf example file, relative to <checkout>/pywdf/examples
    cls: str  # class that holds the impedance function
    method: str  # impedance function name, dotted if nested (as written in the source)
    n_ports: int  # N: all ports, the up-port included
    up: int | None  # up-port index, None for a root R-type adaptor
    title: str  # one line for the module documentation


SPECS = {
    "passive_apf": Spec(
        "passive_apf", "passive_apf.py", "PassiveAPF", "impedance_calc", 5, 0,
        "Passive all-pass filter: R-type adaptor, up-port 0 (source), ports (R1, R2, R3, C1).",
    ),
}

HEADER = """\
// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

// GENERATED FILE - do not edit. Regenerate with:
//     python -m tools.gen_scatter {module}          (from py_wrapper/)
// Source: pywdf examples/{source}, {cls}.{method}
// SHA-256 of the function source (LF line endings): {sha}
"""


class GenError(Exception):
    pass


def source_sha256(text, func):
    """SHA-256 of the source text of ``func`` (LF line endings)."""
    segment = ast.get_source_segment(text.replace("\r\n", "\n"), func)
    return hashlib.sha256(segment.encode("utf-8")).hexdigest()


def find_method(tree, cls, method):
    """Function ``method`` of class ``cls``; a dotted ``method`` names a
    function defined inside another one (e.g. ``__init__._impedance_calc``)."""
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == cls:
            scope = node.body
            found = None
            for name in method.split("."):
                found = next((item for item in scope
                              if isinstance(item, ast.FunctionDef) and item.name == name), None)
                if found is None:
                    break
                scope = found.body
            if found is not None:
                return found
    raise GenError(f"{cls}.{method} not found")


def rust_name(name):
    return name.lower()


def float_literal(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise GenError(f"unsupported constant {value!r}")
    text = repr(float(value))
    if "inf" in text or "nan" in text:
        raise GenError(f"unsupported constant {value!r}")
    return text


class Translator:
    """Translate pywdf arithmetic expressions into Rust, keeping the order."""

    OPS = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/"}

    def __init__(self):
        self.known = set()

    def expr(self, node, top=True):
        if isinstance(node, ast.BinOp):
            op = self.OPS.get(type(node.op))
            if op is None:
                raise GenError(f"unsupported operator {ast.dump(node.op)}")
            text = f"{self.expr(node.left, False)} {op} {self.expr(node.right, False)}"
            return text if top else f"({text})"
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            text = f"-{self.expr(node.operand, False)}"
            return text if top else f"({text})"
        if isinstance(node, ast.Constant):
            return float_literal(node.value)
        if isinstance(node, ast.Name):
            if node.id not in self.known:
                raise GenError(f"unknown name {node.id}")
            return rust_name(node.id)
        raise GenError(f"unsupported expression {ast.unparse(node)}")


def is_call(node, attr):
    return (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == attr
    )


def translate(spec, func):
    """Rust body lines of the scattering function."""
    tr = Translator()
    lines = []
    port_index = [i if spec.up is None or i < spec.up else i + 1
                  for i in range(spec.n_ports - (0 if spec.up is None else 1))]
    matrix_done = False
    returned = False
    for stmt in func.body:
        if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Constant):
            continue  # docstring
        if isinstance(stmt, ast.Assign) and len(stmt.targets) == 1:
            target, value = stmt.targets[0], stmt.value
            if isinstance(target, ast.Tuple) and is_call(value, "get_port_impedances"):
                names = [t.id for t in target.elts]
                if len(names) != len(port_index):
                    raise GenError(f"{len(names)} port names, expected {len(port_index)}")
                for name, idx in zip(names, port_index):
                    tr.known.add(name)
                    lines.append(f"let {rust_name(name)} = rp[{idx}];")
                continue
            if isinstance(target, ast.Name):
                text = tr.expr(value)
                tr.known.add(target.id)
                lines.append(f"let {rust_name(target.id)} = {text};")
                continue
        if isinstance(stmt, ast.Expr) and is_call(stmt.value, "set_S_matrix"):
            rows = stmt.value.args[0]
            if not isinstance(rows, ast.List) or len(rows.elts) != spec.n_ports:
                raise GenError("S is not a list of N rows")
            for i, row in enumerate(rows.elts):
                if not isinstance(row, ast.List) or len(row.elts) != spec.n_ports:
                    raise GenError(f"row {i} is not a list of N entries")
                for j, entry in enumerate(row.elts):
                    lines.append(f"s[{i}][{j}] = {tr.expr(entry)};")
            matrix_done = True
            continue
        if isinstance(stmt, ast.Return) and stmt.value is not None:
            lines.append(tr.expr(stmt.value))
            returned = True
            continue
        raise GenError(f"unsupported statement: {ast.unparse(stmt)[:80]}")
    if not matrix_done:
        raise GenError("no set_S_matrix call")
    if spec.up is None:
        if returned:
            raise GenError("a root impedance function returns a value")
        lines.append("0.0")
    elif not returned:
        raise GenError("the up-port resistance is not returned")
    return lines


def generate(spec, checkout):
    path = checkout / "pywdf" / "examples" / spec.source
    text = path.read_text(encoding="utf-8").replace("\r\n", "\n")
    func = find_method(ast.parse(text), spec.cls, spec.method)
    body = translate(spec, func)
    n = spec.n_ports
    up_doc = (
        "Root R-type adaptor: all port resistances are inputs; the return value is 0."
        if spec.up is None
        else f"Up-port {spec.up}: `rp[{spec.up}]` is not read; the up-port resistance is returned."
    )
    out = [
        HEADER.format(module=spec.module, source=spec.source, cls=spec.cls,
                      method=spec.method, sha=source_sha256(text, func)),
        f"//! {spec.title}",
        "//!",
        f"//! {up_doc}",
        "",
        "#![allow(clippy::all, clippy::pedantic)]",
        "",
        f"/// Fill the {n}×{n} scattering matrix `s` from the port resistances `rp`.",
        f"pub fn scatter(rp: &[f64; {n}], s: &mut [[f64; {n}]; {n}]) -> f64 {{",
        *[f"    {line}" for line in body],
        "}",
        "",
    ]
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("examples", nargs="*", help=f"modules to generate (default: all): {', '.join(SPECS)}")
    parser.add_argument("--pywdf", type=pathlib.Path, default=None,
                        help="pywdf checkout (default: $PYWDF_REF, then ../pywdf-ref next to srwdf)")
    parser.add_argument("--check", action="store_true", help="compare instead of writing; exit 1 on differences")
    args = parser.parse_args()
    checkout = ce.resolve_pywdf(args.pywdf)
    names = args.examples or list(SPECS)
    status = 0
    for name in names:
        if name not in SPECS:
            sys.exit(f"unknown example {name}; known: {', '.join(SPECS)}")
        try:
            code = generate(SPECS[name], checkout)
        except GenError as err:
            sys.exit(f"{name}: {err}")
        path = OUT_DIR / f"{name}.rs"
        if args.check:
            same = path.is_file() and path.read_text(encoding="utf-8") == code
            print(f"{path}: {'up to date' if same else 'DIFFERS'}")
            status |= 0 if same else 1
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(code, encoding="utf-8", newline="\n")
            print(f"written {path} ({len(code) / 1e3:.0f} kB)")
    return status


if __name__ == "__main__":
    sys.exit(main())
