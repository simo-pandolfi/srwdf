// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Shared helpers for the integration tests: reference responses, error
//! metrics, test signals, scattering matrices, and the tools of the analytic
//! circuit models (complex arithmetic, linear solver, nodal analysis,
//! bilinear map, z-transform of a response).

#![allow(dead_code)] // not every test file uses every helper

use srwdf::adaptors::rtype::Scatter;

/// Plain-function scattering provider for N ports.
pub type ScatterFnPtr<const N: usize> = fn(&[f64; N], &mut [[f64; N]; N]) -> f64;

/// Kronecker delta of length `n`.
pub fn impulse(n: usize) -> Vec<f64> {
    let mut x = vec![0.0; n];
    if n > 0 {
        x[0] = 1.0;
    }
    x
}

/// Deterministic test signal: impulse, then a sum of two sines with a step.
pub fn test_signal(n: usize) -> Vec<f64> {
    (0..n)
        .map(|k| {
            let t = k as f64;
            let step = if k >= n / 2 { 0.5 } else { 0.0 };
            let imp = if k == 0 { 1.0 } else { 0.0 };
            imp + 0.3 * (0.013 * t).sin() + 0.2 * (0.271 * t).sin() + step
        })
        .collect()
}

/// RC low-pass `H(s) = 1 / (1 + sRC)` discretised with the bilinear
/// transform (no prewarping), applied to `x`:
/// `y[n] = (x[n] + x[n-1] - (1 - k)·y[n-1]) / (1 + k)`, `k = 2·fs·R·C`.
pub fn rc_lowpass_bilinear(r: f64, c: f64, fs: f64, x: &[f64]) -> Vec<f64> {
    let k = 2.0 * fs * r * c;
    let (mut x1, mut y1) = (0.0, 0.0);
    x.iter()
        .map(|&xn| {
            let y = (xn + x1 - (1.0 - k) * y1) / (1.0 + k);
            x1 = xn;
            y1 = y;
            y
        })
        .collect()
}

/// Maximum absolute error between two sequences of equal length.
pub fn max_abs_err(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

/// RMS error between two sequences of equal length.
pub fn rms_err(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let sum: f64 = a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum();
    (sum / a.len() as f64).sqrt()
}

/// Print the error metrics of a comparison (shown with `--nocapture`) and
/// assert the maximum absolute error is below `tol`.
pub fn check(label: &str, y: &[f64], reference: &[f64], tol: f64) {
    let max = max_abs_err(y, reference);
    let rms = rms_err(y, reference);
    println!("{label}: max abs err = {max:.3e}, rms err = {rms:.3e}");
    assert!(max < tol, "{label}: max abs err {max:e} >= {tol:e}");
}

/// Parallel junction of N ports, root variant:
/// `S[i][j] = 2·G[j]/Gt − δ(i,j)`. The return value is ignored by roots.
// Indices are kept: `i == j` gives the Kronecker delta.
#[allow(clippy::needless_range_loop)]
pub fn parallel_scatter<const N: usize>(rp: &[f64; N], s: &mut [[f64; N]; N]) -> f64 {
    let mut g = [0.0; N];
    let mut gt = 0.0;
    for j in 0..N {
        g[j] = 1.0 / rp[j];
        gt += g[j];
    }
    for i in 0..N {
        for j in 0..N {
            let delta = if i == j { 1.0 } else { 0.0 };
            s[i][j] = 2.0 * g[j] / gt - delta;
        }
    }
    0.0
}

/// Series junction of N ports with the up-port at index `UP`, adapted
/// (`R_up = Σ R_down`): `S = I − 2·r·1ᵀ / Σr`, so `S[UP][UP] = 0`.
pub struct SeriesJunction<const UP: usize>;

impl<const N: usize, const UP: usize> Scatter<N> for SeriesJunction<UP> {
    #[allow(clippy::needless_range_loop)]
    fn scatter(&mut self, rp: &[f64; N], s: &mut [[f64; N]; N]) -> f64 {
        assert!(rp[UP].is_nan(), "rp[UP] must not be an input");
        let mut r = *rp;
        let r_up: f64 = (0..N).filter(|&i| i != UP).map(|i| rp[i]).sum();
        r[UP] = r_up;
        let sum = 2.0 * r_up;
        for i in 0..N {
            for j in 0..N {
                let delta = if i == j { 1.0 } else { 0.0 };
                s[i][j] = delta - 2.0 * r[i] / sum;
            }
        }
        r_up
    }
}

// ── Analytic models of the circuits (complex arithmetic, nodal analysis) ──

/// Complex number for the analytic models (no external dependency).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cx {
    pub re: f64,
    pub im: f64,
}

impl Cx {
    pub const ZERO: Cx = Cx { re: 0.0, im: 0.0 };
    pub const ONE: Cx = Cx { re: 1.0, im: 0.0 };

    pub const fn new(re: f64, im: f64) -> Self {
        Cx { re, im }
    }

    pub const fn real(re: f64) -> Self {
        Cx { re, im: 0.0 }
    }

    /// Modulus.
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    /// Modulus in dB.
    pub fn db(self) -> f64 {
        20.0 * self.abs().log10()
    }

    /// `e^{jθ}`.
    pub fn expj(theta: f64) -> Self {
        let (s, c) = theta.sin_cos();
        Cx { re: c, im: s }
    }
}

impl std::ops::Add for Cx {
    type Output = Cx;
    fn add(self, o: Cx) -> Cx {
        Cx::new(self.re + o.re, self.im + o.im)
    }
}

impl std::ops::Sub for Cx {
    type Output = Cx;
    fn sub(self, o: Cx) -> Cx {
        Cx::new(self.re - o.re, self.im - o.im)
    }
}

impl std::ops::Mul for Cx {
    type Output = Cx;
    fn mul(self, o: Cx) -> Cx {
        Cx::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }
}

impl std::ops::Div for Cx {
    type Output = Cx;
    fn div(self, o: Cx) -> Cx {
        let d = o.re * o.re + o.im * o.im;
        Cx::new(
            (self.re * o.re + self.im * o.im) / d,
            (self.im * o.re - self.re * o.im) / d,
        )
    }
}

impl std::ops::Neg for Cx {
    type Output = Cx;
    fn neg(self) -> Cx {
        Cx::new(-self.re, -self.im)
    }
}

/// Solve the complex linear system `m·x = rhs` (`m` square, `n × n`) by
/// Gaussian elimination with partial pivoting (largest modulus).
pub fn solve_complex(mut m: Vec<Vec<Cx>>, mut rhs: Vec<Cx>) -> Vec<Cx> {
    let n = rhs.len();
    assert!(m.len() == n && m.iter().all(|row| row.len() == n));
    for k in 0..n {
        let p = (k..n)
            .max_by(|&i, &j| m[i][k].abs().total_cmp(&m[j][k].abs()))
            .unwrap();
        assert!(m[p][k].abs() > 0.0, "singular matrix at column {k}");
        m.swap(k, p);
        rhs.swap(k, p);
        let (top, bottom) = m.split_at_mut(k + 1);
        let pivot = &top[k];
        for (i, row) in bottom.iter_mut().enumerate() {
            let f = row[k] / pivot[k];
            for (mij, &mkj) in row[k..].iter_mut().zip(&pivot[k..]) {
                *mij = *mij - f * mkj;
            }
            rhs[k + 1 + i] = rhs[k + 1 + i] - f * rhs[k];
        }
    }
    let mut x = vec![Cx::ZERO; n];
    for k in (0..n).rev() {
        let mut acc = rhs[k];
        for j in k + 1..n {
            acc = acc - m[k][j] * x[j];
        }
        x[k] = acc / m[k][k];
    }
    x
}

/// Ground node of a [`Nodal`] network.
pub const GND: usize = usize::MAX;
/// Input node of a [`Nodal`] network: ideal source of 1 V to ground.
pub const VIN: usize = usize::MAX - 1;

/// Nodal analysis at one complex frequency: `n` unknown node voltages
/// (`0..n`), plus [`GND`] and the 1 V input [`VIN`]. Branches are
/// admittances between two nodes.
pub struct Nodal {
    y: Vec<Vec<Cx>>,
    rhs: Vec<Cx>,
}

impl Nodal {
    pub fn new(n: usize) -> Self {
        Nodal {
            y: vec![vec![Cx::ZERO; n]; n],
            rhs: vec![Cx::ZERO; n],
        }
    }

    /// Admittance `y` between nodes `a` and `b`.
    pub fn branch(&mut self, a: usize, b: usize, y: Cx) -> &mut Self {
        let n = self.rhs.len();
        for (p, q) in [(a, b), (b, a)] {
            if p < n {
                self.y[p][p] = self.y[p][p] + y;
                if q < n {
                    self.y[p][q] = self.y[p][q] - y;
                } else if q == VIN {
                    self.rhs[p] = self.rhs[p] + y;
                }
            }
        }
        self
    }

    /// Node voltages for a 1 V input.
    pub fn solve(self) -> Vec<Cx> {
        solve_complex(self.y, self.rhs)
    }
}

/// Bilinear map `s = 2·fs·(z − 1)/(z + 1)` (the discretisation of the
/// reactive elements, without prewarping).
pub fn bilinear_s(z: Cx, fs: f64) -> Cx {
    Cx::real(2.0 * fs) * (z - Cx::ONE) / (z + Cx::ONE)
}

/// Point `z = ρ·e^{j·2π·f/fs}`.
pub fn z_at(f: f64, fs: f64, rho: f64) -> Cx {
    Cx::real(rho) * Cx::expj(2.0 * std::f64::consts::PI * f / fs)
}

/// Truncated z-transform `Σ x[n]·z⁻ⁿ` at `z = ρ·e^{j·2π·f/fs}`: the DFT at
/// `f` for `ρ = 1`; with `ρ > 1` it converges also for an undamped
/// response, with truncation error of order `ρ^(−len)`.
pub fn z_transform(x: &[f64], f: f64, fs: f64, rho: f64) -> Cx {
    let w = -2.0 * std::f64::consts::PI * f / fs;
    x.iter().enumerate().fold(Cx::ZERO, |acc, (n, &v)| {
        let (s, c) = (w * n as f64).sin_cos();
        let g = v * rho.powi(-(n as i32));
        acc + Cx::new(g * c, g * s)
    })
}

/// DFT of `x` at `f` Hz (sample rate `fs`).
pub fn dft(x: &[f64], f: f64, fs: f64) -> Cx {
    z_transform(x, f, fs, 1.0)
}
