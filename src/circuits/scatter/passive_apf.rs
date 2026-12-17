// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

// GENERATED FILE - do not edit. Regenerate with:
//     python -m tools.gen_scatter passive_apf          (from py_wrapper/)
// Source: pywdf examples/passive_apf.py, PassiveAPF.impedance_calc
// SHA-256 of the function source (LF line endings): db3e9c7cfd1a143dde4c14bed9b17d1fa8aebe91234f513724601761ab016fdd

//! Passive all-pass filter: R-type adaptor, up-port 0 (source), ports (R1, R2, R3, C1).
//!
//! Up-port 0: `rp[0]` is not read; the up-port resistance is returned.

#![allow(clippy::all, clippy::pedantic)]

/// Fill the 5×5 scattering matrix `s` from the port resistances `rp`.
pub fn scatter(rp: &[f64; 5], s: &mut [[f64; 5]; 5]) -> f64 {
    let rb = rp[1];
    let rc = rp[2];
    let rd = rp[3];
    let re = rp[4];
    s[0][0] = 0.0;
    s[0][1] = (-rc) / ((rb + rc) + rd);
    s[0][2] = (-(rb + rd)) / ((rb + rc) + rd);
    s[0][3] = (-rc) / ((rb + rc) + rd);
    s[0][4] = -1.0;
    s[1][0] = ((-rb) * rc) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[1][1] = (-(((((rb * rb) * rc) - ((rc * rc) * rd)) - ((rc * rd) * rd)) + (((((rb * rb) - (rc * rc)) - ((2.0 * rc) * rd)) - (rd * rd)) * re))) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[1][2] = ((((rb * rb) * rc) + ((rb * rc) * rd)) + ((2.0 * (((rb * rb) + (rb * rc)) + (rb * rd))) * re)) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[1][3] = (-((((((2.0 * rb) * rb) * rc) + ((rb * rc) * rc)) + (((2.0 * rb) * rc) * rd)) + ((2.0 * (((rb * rb) + (rb * rc)) + (rb * rd))) * re))) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[1][4] = ((-rb) * rc) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[2][0] = (-((rb * rc) + (rc * rd))) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[2][1] = ((((rb * rc) * rc) + ((rc * rc) * rd)) + ((2.0 * (((rb * rc) + (rc * rc)) + (rc * rd))) * re)) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[2][2] = (-((((rb * rc) * rc) + ((rc * rc) * rd)) - (((((rb * rb) - (rc * rc)) + ((2.0 * rb) * rd)) + (rd * rd)) * re))) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[2][3] = ((((rb * rc) * rc) + ((rc * rc) * rd)) + ((2.0 * (((rb * rc) + (rc * rc)) + (rc * rd))) * re)) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[2][4] = (-((rb * rc) + (rc * rd))) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[3][0] = ((-rc) * rd) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[3][1] = (-(((((2.0 * rc) * rd) * rd) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((2.0 * (((rb + rc) * rd) + (rd * rd))) * re))) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[3][2] = ((((rb * rc) * rd) + ((rc * rd) * rd)) + ((2.0 * (((rb + rc) * rd) + (rd * rd))) * re)) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[3][3] = (((((rb * rb) * rc) + ((rb * rc) * rc)) - ((rc * rd) * rd)) + (((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) - (rd * rd)) * re)) / ((((((rb * rb) * rc) + ((rb * rc) * rc)) + ((rc * rd) * rd)) + ((((2.0 * rb) * rc) + (rc * rc)) * rd)) + ((((((rb * rb) + ((2.0 * rb) * rc)) + (rc * rc)) + ((2.0 * (rb + rc)) * rd)) + (rd * rd)) * re));
    s[3][4] = ((-rc) * rd) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[4][0] = ((-((rb + rc) + rd)) * re) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[4][1] = ((-rc) * re) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[4][2] = ((-(rb + rd)) * re) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[4][3] = ((-rc) * re) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    s[4][4] = ((rb * rc) + (rc * rd)) / (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re));
    let ra = (((rb * rc) + (rc * rd)) + (((rb + rc) + rd) * re)) / ((rb + rc) + rd);
    ra
}
