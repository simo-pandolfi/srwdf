// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! High-level circuit abstraction.
//!
//! [`Circuit`] is the trait every concrete WDF circuit implements. It provides
//! batch processing and lifecycle helpers on top of two required methods,
//! `process_sample` and `update_sample_rate`.
//!
//! # Core vs optional
//!
//! Always compiled:
//! * `process_sample` — required, process one sample.
//! * `update_sample_rate` — required, prepare the reactive elements for a new
//!   sample rate (see [`Circuit::set_sample_rate`]).
//! * `reset` — reset all wave state (default: no-op).
//! * `set_sample_rate` — provided, sample-rate change with reset.
//! * `process_signal` — provided, resets, then runs `process_sample` over a
//!   slice.
//! * `get_impulse_response` — provided, resets, then feeds a Kronecker delta.
//!
//! Optional features:
//! * `analysis` (adds `rustfft`, and `plotters` with its SVG backend only):
//!   `analysis::compute_spectrum` and the plots `Circuit::plot_impulse_response`,
//!   `Circuit::plot_freqz`, `Circuit::plot_freqz_list` and
//!   `Circuit::ac_transient_analysis`, written as SVG files.
//! * `wav-io` (adds `hound`): `wav_io::process_wav`.

// ── Core trait ────────────────────────────────────────────────────────────────

/// A complete WDF circuit that can process audio samples.
///
/// Implement `process_sample` and `update_sample_rate` (and `reset` for
/// stateful circuits). All other methods have default implementations.
///
/// # Minimal example
///
/// RC low-pass, as in pywdf `rclowpass.py`: the polarity inverter between the
/// source and the series adaptor makes the capacitor voltage the
/// non-inverted low-pass output.
///
/// ```
/// use srwdf::circuit::Circuit;
/// use srwdf::elements::{Resistor, Capacitor, IdealVoltageSource};
/// use srwdf::adaptors::{PolarityInverter, SeriesAdaptor};
/// use srwdf::node::{WdfNode, WdfRoot};
///
/// struct RcLowpass {
///     root: IdealVoltageSource<PolarityInverter<SeriesAdaptor<Resistor, Capacitor>>>,
/// }
///
/// impl RcLowpass {
///     fn new(r: f64, c: f64, fs: f64) -> Self {
///         Self {
///             root: IdealVoltageSource::new(PolarityInverter::new(
///                 SeriesAdaptor::new(Resistor::new(r), Capacitor::new(c, fs)),
///             )),
///         }
///     }
/// }
///
/// impl Circuit for RcLowpass {
///     #[inline]
///     fn process_sample(&mut self, x: f64) -> f64 {
///         self.root.set_voltage(x);
///         self.root.cycle();
///         self.root.next.inner.p2.wave_to_voltage() // capacitor voltage = low-pass output
///     }
///
///     fn update_sample_rate(&mut self, fs: f64) -> bool {
///         let changed = self.root.next.inner.p2.prepare(fs);
///         if changed {
///             self.root.request_refresh();
///         }
///         changed
///     }
///
///     fn reset(&mut self) { self.root.reset(); }
/// }
///
/// let mut lp = RcLowpass::new(1_000.0, 10e-6, 48_000.0);
/// let y = lp.process_signal(&[1.0, 0.0, 0.0, 0.0]);
/// assert!(y[0] > 0.0);
///
/// lp.set_sample_rate(96_000.0); // prepares C, marks the root, resets
/// ```
pub trait Circuit {
    // ── Required ──────────────────────────────────────────────────────────────

    /// Process a single input sample and return the output sample.
    fn process_sample(&mut self, sample: f64) -> f64;

    /// Prepare the circuit for sample rate `fs` (Hz). Hook called by
    /// [`set_sample_rate`](Self::set_sample_rate); not meant to be called
    /// directly.
    ///
    /// Call `prepare(fs)` on every reactive leaf (Capacitor, Inductor), mark
    /// with [`request_refresh`](crate::node::WdfRoot::request_refresh) each
    /// root whose tree changed, and return `true` if any `prepare` returned
    /// `true`. A circuit without reactive elements returns `false`.
    ///
    /// Required (no default) so that a circuit with reactive elements cannot
    /// silently ignore a sample-rate change.
    fn update_sample_rate(&mut self, fs: f64) -> bool;

    // ── Lifecycle ─────────────────────────────────────────────────────────────

    /// Reset all internal state to zero.
    ///
    /// Default implementation is a no-op; override for stateful circuits.
    fn reset(&mut self) {}

    /// Change the sample rate to `fs` (Hz).
    ///
    /// Calls [`update_sample_rate`](Self::update_sample_rate) and, if it
    /// reports a change, [`reset`](Self::reset): the stored wave state is not
    /// meaningful at the new sample rate. With an unchanged sample rate
    /// nothing happens, as in pywdf.
    ///
    /// The reset also clears the DC operating point (bias voltages), so the
    /// circuit goes through a settling transient afterwards.
    ///
    /// Do not override: implement `update_sample_rate` instead, so that the
    /// reset cannot be forgotten.
    fn set_sample_rate(&mut self, fs: f64) {
        if self.update_sample_rate(fs) {
            self.reset();
        }
    }

    // ── Default-provided batch processing ─────────────────────────────────────

    /// Process a slice of samples, returning a `Vec<f64>`.
    ///
    /// Calls `reset()` before processing (matches pywdf `process_signal`).
    fn process_signal(&mut self, signal: &[f64]) -> Vec<f64> {
        self.reset();
        signal.iter().map(|&s| self.process_sample(s)).collect()
    }

    /// Compute the impulse response of length `n_samples`.
    ///
    /// Calls `reset()`, then feeds a Kronecker delta of amplitude `amp` at
    /// `t = 0`, as pywdf `get_impulse_response` (which takes a duration in
    /// seconds instead of a sample count).
    ///
    /// This is the primary tool for numerical validation against pywdf.
    fn get_impulse_response(&mut self, n_samples: usize, amp: f64) -> Vec<f64> {
        let mut delta = vec![0.0_f64; n_samples];
        if n_samples > 0 {
            delta[0] = amp;
        }
        self.process_signal(&delta)
    }

    /// Plot the response to a sine wave (feature `analysis`).
    ///
    /// Port of pywdf `AC_transient_analysis`: processes 2 s of a sine wave of
    /// frequency `freq` (Hz) and amplitude `amplitude` at sample rate `fs`
    /// (Hz), and writes an SVG file `filename` with the first `t_ms`
    /// milliseconds of input and output (top) and the Hann-windowed output
    /// spectrum from bin 20 up to `fs/2` (bottom).
    #[cfg(feature = "analysis")]
    fn ac_transient_analysis(
        &mut self,
        fs: f64,
        freq: f64,
        amplitude: f64,
        t_ms: f64,
        filename: &str,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        Self: Sized,
    {
        use plotters::prelude::*;
        use rustfft::{FftPlanner, num_complex::Complex};
        use std::f64::consts::PI;

        // 1. Input signal: 2 s sine wave (as in pywdf).
        let total_duration = 2.0;
        let total_samples = (total_duration * fs) as usize;
        let mut x = Vec::with_capacity(total_samples);
        for i in 0..total_samples {
            let t = i as f64 / fs;
            x.push((2.0 * PI * freq * t).sin() * amplitude);
        }

        // 2. Process (process_signal resets the circuit first).
        let y = self.process_signal(&x);

        // 3. Plot setup.
        let root = SVGBackend::new(filename, (1000, 800)).into_drawing_area();
        root.fill(&WHITE)?;
        let (top_area, bottom_area) = root.split_vertically(400);

        // --- Time domain ---
        let n_samples_plot = ((t_ms / 1000.0) * fs) as usize;
        let max_y = amplitude * 1.2;

        let mut chart_top = ChartBuilder::on(&top_area)
            .caption("Output vs Input Waveforms", ("sans-serif", 20))
            .margin(20)
            .x_label_area_size(40)
            .y_label_area_size(40)
            .build_cartesian_2d(0.0..(n_samples_plot as f64 / fs), -max_y..max_y)?;

        chart_top
            .configure_mesh()
            .x_desc("Time (s)")
            .y_desc("Amplitude")
            .draw()?;

        chart_top
            .draw_series(LineSeries::new(
                x.iter()
                    .take(n_samples_plot)
                    .enumerate()
                    .map(|(i, &v)| (i as f64 / fs, v)),
                &BLUE.mix(0.5),
            ))?
            .label("Input")
            .legend(|(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], BLUE.mix(0.5)));

        chart_top
            .draw_series(LineSeries::new(
                y.iter()
                    .take(n_samples_plot)
                    .enumerate()
                    .map(|(i, &v)| (i as f64 / fs, v)),
                &RED,
            ))?
            .label("Output")
            .legend(|(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], RED));
        chart_top
            .configure_series_labels()
            .background_style(WHITE.mix(0.8))
            .draw()?;

        // --- Frequency domain (spectrum) ---
        let n = total_samples;
        let mut planner = FftPlanner::new();
        let fft = planner.plan_fft_forward(n);

        let mut buffer: Vec<Complex<f64>> = y
            .iter()
            .enumerate()
            .map(|(i, &val)| {
                let hann = 0.5 * (1.0 - (2.0 * PI * i as f64 / (n - 1) as f64).cos());
                Complex::new(val * hann, 0.0)
            })
            .collect();

        fft.process(&mut buffer);

        let mut max_mag = 0.0;
        let spectrum: Vec<(f64, f64)> = (20..(n / 2))
            .map(|i| {
                let freq_hz = i as f64 * fs / n as f64;
                let mag = (2.0 / n as f64) * buffer[i].norm();
                if mag > max_mag {
                    max_mag = mag;
                }
                (freq_hz, mag)
            })
            .collect();

        let mut chart_bottom = ChartBuilder::on(&bottom_area)
            .caption("Output Signal Spectrum", ("sans-serif", 20))
            .margin(20)
            .x_label_area_size(40)
            .y_label_area_size(40)
            .build_cartesian_2d(0.0..(fs / 2.0), 0.0..(max_mag * 1.1))?;

        chart_bottom
            .configure_mesh()
            .x_desc("Frequency (Hz)")
            .y_desc("Magnitude")
            .draw()?;
        chart_bottom.draw_series(LineSeries::new(spectrum, &BLUE))?;

        root.present()?;
        Ok(())
    }

    /// Plot the first `n_samples` of the impulse response (feature
    /// `analysis`).
    ///
    /// Port of pywdf `plot_impulse_response`: unit impulse, amplitude
    /// against sample index, written as an SVG file `outpath`. The title
    /// uses the name of the circuit type. `fs` (Hz) is not used by the plot
    /// and is taken for symmetry with the other plotting methods.
    #[cfg(feature = "analysis")]
    fn plot_impulse_response(
        &mut self,
        fs: f64,
        n_samples: usize,
        outpath: &str,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        Self: Sized,
    {
        let _ = fs;
        let ir = self.get_impulse_response(n_samples, 1.0);
        analysis::draw_impulse_response(&ir, &analysis::type_label::<Self>(), outpath)
    }

    /// Plot magnitude (dB) and phase (degrees) of the frequency response
    /// (feature `analysis`).
    ///
    /// Port of pywdf `plot_freqz`: FFT of `fft_size` samples of the impulse
    /// response (pywdf default `2^15`) at sample rate `fs` (Hz), logarithmic
    /// frequency axis from 1 Hz to `fs/2`, magnitude from 70 dB below to
    /// 10 dB above the peak, phase from -180 to 180 degrees. Written as an
    /// SVG file `outpath`.
    #[cfg(feature = "analysis")]
    fn plot_freqz(
        &mut self,
        fs: f64,
        fft_size: usize,
        outpath: &str,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        Self: Sized,
    {
        let curve = analysis::frequency_response(self, fs, fft_size);
        analysis::draw_freqz(
            &[(String::new(), curve)],
            fs,
            &analysis::type_label::<Self>(),
            outpath,
        )
    }

    /// Plot the frequency response for each value of a parameter (feature
    /// `analysis`).
    ///
    /// Port of pywdf `plot_freqz_list`: for each value in `values`, calls
    /// `set(self, value)`, then computes the frequency response as
    /// [`plot_freqz`](Self::plot_freqz) does. All curves go in one SVG file
    /// `outpath`, labelled `"{param_label} : {value}"`. The magnitude range
    /// follows the highest peak among the curves.
    ///
    /// ```no_run
    /// # #[cfg(all(feature = "analysis", feature = "circuits"))]
    /// # {
    /// use srwdf::circuit::Circuit;
    /// use srwdf::circuits::RcLowpass;
    ///
    /// let mut lp = RcLowpass::new(44_100.0, 1_000.0);
    /// let cutoffs: Vec<f64> = (1..10).map(|k| 1_000.0 * k as f64).collect();
    /// lp.plot_freqz_list(44_100.0, 1 << 15, &cutoffs, |c, v| c.set_cutoff(v), "cutoff", "freqz.svg")
    ///     .unwrap();
    /// # }
    /// ```
    #[cfg(feature = "analysis")]
    fn plot_freqz_list<F>(
        &mut self,
        fs: f64,
        fft_size: usize,
        values: &[f64],
        mut set: F,
        param_label: &str,
        outpath: &str,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        Self: Sized,
        F: FnMut(&mut Self, f64),
    {
        let mut curves = Vec::with_capacity(values.len());
        for &value in values {
            set(self, value);
            curves.push((
                format!("{param_label} : {value}"),
                analysis::frequency_response(self, fs, fft_size),
            ));
        }
        analysis::draw_freqz(&curves, fs, &analysis::type_label::<Self>(), outpath)
    }
}

// ── feature = "analysis" ──────────────────────────────────────────────────────

#[cfg(feature = "analysis")]
pub mod analysis {
    //! Spectral analysis helpers (requires feature `analysis`).
    //!
    //! Also holds the drawing code behind the plotting methods of
    //! [`Circuit`]; plots are written as SVG files (`plotters` is built with
    //! its SVG backend only, so no system font or image libraries are
    //! needed).

    use super::Circuit;
    use plotters::prelude::*;
    use rustfft::{FftPlanner, num_complex::Complex};
    use std::f64::consts::PI;

    /// Series colors of the frequency-response plots (matplotlib `tab10`, the
    /// pywdf default cycle).
    const TAB10: [RGBColor; 10] = [
        RGBColor(0x1f, 0x77, 0xb4),
        RGBColor(0xff, 0x7f, 0x0e),
        RGBColor(0x2c, 0xa0, 0x2c),
        RGBColor(0xd6, 0x27, 0x28),
        RGBColor(0x94, 0x67, 0xbd),
        RGBColor(0x8c, 0x56, 0x4b),
        RGBColor(0xe3, 0x77, 0xc2),
        RGBColor(0x7f, 0x7f, 0x7f),
        RGBColor(0xbc, 0xbd, 0x22),
        RGBColor(0x17, 0xbe, 0xcf),
    ];

    /// One frequency-response curve: `(frequency_hz, magnitude_db, phase_deg)`
    /// per FFT bin.
    pub(crate) type Curve = Vec<(f64, f64, f64)>;

    /// Short name of a circuit type for plot titles: the last path segment,
    /// without generic parameters.
    pub(crate) fn type_label<T>() -> String {
        let full = std::any::type_name::<T>();
        let base = full.split('<').next().unwrap_or(full);
        base.rsplit("::").next().unwrap_or(base).to_string()
    }

    /// Frequency response from `fft_size` samples of the impulse response:
    /// bins 1 to `fft_size/2 - 2` (the bins pywdf plots, without 0 Hz, which
    /// a logarithmic axis cannot show), at frequency `k·fs/fft_size`.
    /// Magnitude `20·log10(|H| + ε)` in dB, phase in degrees.
    pub(crate) fn frequency_response(circuit: &mut dyn Circuit, fs: f64, fft_size: usize) -> Curve {
        let ir = circuit.get_impulse_response(fft_size, 1.0);
        let mut planner = FftPlanner::new();
        let fft = planner.plan_fft_forward(fft_size);
        let mut buf: Vec<Complex<f64>> = ir.iter().map(|&x| Complex { re: x, im: 0.0 }).collect();
        fft.process(&mut buf);

        let n2 = (fft_size / 2).saturating_sub(1);
        (1..n2)
            .map(|k| {
                let h = buf[k];
                (
                    k as f64 * fs / fft_size as f64,
                    20.0 * (h.norm() + f64::EPSILON).log10(),
                    h.arg() * 180.0 / PI,
                )
            })
            .collect()
    }

    /// Draw the impulse response (pywdf figure 9 × 5.85 in at 100 dpi).
    pub(crate) fn draw_impulse_response(
        ir: &[f64],
        name: &str,
        outpath: &str,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let root = SVGBackend::new(outpath, (900, 585)).into_drawing_area();
        root.fill(&WHITE)?;
        let (lo, hi) = ir
            .iter()
            .fold((0.0_f64, 0.0_f64), |(lo, hi), &v| (lo.min(v), hi.max(v)));
        let pad = 0.05 * (hi - lo).max(f64::MIN_POSITIVE);
        let mut chart = ChartBuilder::on(&root)
            .caption(format!("{name} impulse response"), ("sans-serif", 20))
            .margin(15)
            .x_label_area_size(40)
            .y_label_area_size(60)
            .build_cartesian_2d(0.0..ir.len().max(1) as f64, (lo - pad)..(hi + pad))?;
        chart
            .configure_mesh()
            .x_desc("Sample [n]")
            .y_desc("Amplitude [V]")
            .draw()?;
        chart.draw_series(LineSeries::new(
            ir.iter().enumerate().map(|(n, &v)| (n as f64, v)),
            &TAB10[0],
        ))?;
        root.present()?;
        Ok(())
    }

    /// Split a curve into the parts inside `lo..=hi` on the y axis, as
    /// matplotlib clips at the axis limits (plotters would draw points
    /// outside the range on the border instead). Where the curve crosses a
    /// limit, the crossing point is interpolated on a logarithmic x axis.
    /// A jump from above `hi` to below `lo` between two consecutive points
    /// is not drawn.
    pub(crate) fn clip_to_range(points: &[(f64, f64)], lo: f64, hi: f64) -> Vec<Vec<(f64, f64)>> {
        let inside = |y: f64| (lo..=hi).contains(&y);
        // Point where the segment from `a` (inside) to `b` (outside), or the
        // reverse, meets the limit on the side of the outside point.
        let crossing = |a: (f64, f64), b: (f64, f64)| {
            let outside_y = if inside(a.1) { b.1 } else { a.1 };
            let bound = if outside_y > hi { hi } else { lo };
            let t = (bound - a.1) / (b.1 - a.1);
            let x = (a.0.ln() + t * (b.0.ln() - a.0.ln())).exp();
            (x, bound)
        };
        let mut segments = Vec::new();
        let mut current: Vec<(f64, f64)> = Vec::new();
        for (i, &p) in points.iter().enumerate() {
            if inside(p.1) {
                if current.is_empty() && i > 0 {
                    current.push(crossing(points[i - 1], p));
                }
                current.push(p);
            } else if !current.is_empty() {
                current.push(crossing(points[i - 1], p));
                segments.push(std::mem::take(&mut current));
            }
        }
        if !current.is_empty() {
            segments.push(current);
        }
        segments
    }

    /// Draw magnitude and phase of one or more curves (pywdf figure 10 × 6.5 in
    /// at 100 dpi). Curves with an empty label get no legend entry.
    pub(crate) fn draw_freqz(
        curves: &[(String, Curve)],
        fs: f64,
        name: &str,
        outpath: &str,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let root = SVGBackend::new(outpath, (1000, 650)).into_drawing_area();
        root.fill(&WHITE)?;
        let (top, bottom) = root.split_vertically(325);
        let x_range = (1.0..fs / 2.0).log_scale();
        let peak = curves
            .iter()
            .flat_map(|(_, c)| c.iter().map(|p| p.1))
            .fold(f64::NEG_INFINITY, f64::max);
        let peak = if peak.is_finite() { peak } else { 0.0 };
        let with_legend = curves.iter().any(|(label, _)| !label.is_empty());
        // Single curve: phase in orange, as pywdf; list: one color per curve.
        let single = curves.len() == 1;

        let mut mag = ChartBuilder::on(&top)
            .caption(format!("{name} magnitude response"), ("sans-serif", 18))
            .margin(10)
            .x_label_area_size(35)
            .y_label_area_size(55)
            .build_cartesian_2d(x_range.clone(), (peak - 70.0)..(peak + 10.0))?;
        mag.configure_mesh()
            .x_desc("Frequency [Hz]")
            .y_desc("Magnitude [dBFs]")
            .draw()?;
        let mut phase = ChartBuilder::on(&bottom)
            .caption(format!("{name} phase response"), ("sans-serif", 18))
            .margin(10)
            .x_label_area_size(35)
            .y_label_area_size(55)
            .build_cartesian_2d(x_range, -180.0..180.0)?;
        phase
            .configure_mesh()
            .x_desc("Frequency [Hz]")
            .y_desc("Phase [degrees]")
            .draw()?;

        for (i, (label, curve)) in curves.iter().enumerate() {
            let color = TAB10[i % TAB10.len()];
            let phase_color = if single { TAB10[1] } else { color };
            let points: Vec<(f64, f64)> = curve.iter().map(|&(f, m, _)| (f, m)).collect();
            for segment in clip_to_range(&points, peak - 70.0, peak + 10.0) {
                mag.draw_series(LineSeries::new(segment, &color))?;
            }
            // Empty series that carries the legend entry.
            let s = mag.draw_series(LineSeries::new(Vec::<(f64, f64)>::new(), &color))?;
            if !label.is_empty() {
                s.label(label.as_str())
                    .legend(move |(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], color));
            }
            let s = phase.draw_series(LineSeries::new(
                curve.iter().map(|&(f, _, p)| (f, p)),
                &phase_color,
            ))?;
            if !label.is_empty() {
                s.label(label.as_str())
                    .legend(move |(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], phase_color));
            }
        }
        if with_legend {
            for chart in [&mut mag, &mut phase] {
                chart
                    .configure_series_labels()
                    .position(SeriesLabelPosition::LowerLeft)
                    .background_style(WHITE.mix(0.8))
                    .border_style(BLACK)
                    .draw()?;
            }
        }
        root.present()?;
        Ok(())
    }

    /// Compute the magnitude spectrum (dB) of the circuit's impulse response.
    ///
    /// Returns `(frequencies_hz, magnitude_db)` as parallel `Vec<f64>`.
    pub fn compute_spectrum(
        circuit: &mut dyn Circuit,
        fs: f64,
        fft_size: usize,
    ) -> (Vec<f64>, Vec<f64>) {
        let ir = circuit.get_impulse_response(fft_size, 1.0);
        let mut planner = FftPlanner::new();
        let fft = planner.plan_fft_forward(fft_size);
        let mut buf: Vec<Complex<f64>> = ir.iter().map(|&x| Complex { re: x, im: 0.0 }).collect();
        fft.process(&mut buf);

        let n2 = fft_size / 2;
        let freq_step = fs / fft_size as f64;
        let frequencies: Vec<f64> = (0..n2).map(|i| i as f64 * freq_step).collect();
        let magnitude: Vec<f64> = buf[..n2]
            .iter()
            .map(|c| 20.0 * (c.norm() + f64::EPSILON).log10())
            .collect();
        (frequencies, magnitude)
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        use crate::adaptors::{PolarityInverter, SeriesAdaptor};
        use crate::elements::{Capacitor, IdealVoltageSource, Resistor};
        use crate::node::{WdfNode, WdfRoot};

        const FS: f64 = 48_000.0;
        const R: f64 = 1_000.0;
        const C: f64 = 1e-6;

        /// RC low-pass with the capacitor voltage as output.
        struct Rc {
            root: IdealVoltageSource<PolarityInverter<SeriesAdaptor<Resistor, Capacitor>>>,
        }

        impl Rc {
            fn new() -> Self {
                Self {
                    root: IdealVoltageSource::new(PolarityInverter::new(SeriesAdaptor::new(
                        Resistor::new(R),
                        Capacitor::new(C, FS),
                    ))),
                }
            }
        }

        impl Circuit for Rc {
            fn process_sample(&mut self, x: f64) -> f64 {
                self.root.set_voltage(x);
                self.root.cycle();
                self.root.next.inner.p2.wave_to_voltage()
            }
            fn update_sample_rate(&mut self, _fs: f64) -> bool {
                false
            }
            fn reset(&mut self) {
                self.root.reset();
            }
        }

        /// Bilinear RC low-pass: H(z) = (1 + z^-1) / ((1 + k) + (1 - k) z^-1),
        /// k = 2·R·C·fs.
        fn bilinear(f: f64) -> Complex<f64> {
            let k = 2.0 * R * C * FS;
            let z1 = Complex::from_polar(1.0, -2.0 * PI * f / FS);
            (Complex::new(1.0, 0.0) + z1) / (Complex::new(1.0 + k, 0.0) + z1 * (1.0 - k))
        }

        #[test]
        fn frequency_response_matches_bilinear_rc() {
            let curve = frequency_response(&mut Rc::new(), FS, 1 << 14);
            assert_eq!(curve.len(), (1 << 13) - 2);
            let (mut err_mag, mut err_phase) = (0.0_f64, 0.0_f64);
            for &(f, mag, phase) in &curve {
                let h = bilinear(f);
                err_mag = err_mag.max((mag - 20.0 * h.norm().log10()).abs());
                err_phase = err_phase.max((phase - h.arg() * 180.0 / PI).abs());
            }
            // The impulse response is truncated after 2^14 samples, where it
            // has decayed far below f64 resolution: the errors are rounding only.
            assert!(err_mag < 1e-9, "magnitude error {err_mag:e} dB");
            assert!(err_phase < 1e-9, "phase error {err_phase:e} degrees");
        }

        #[test]
        fn clip_to_range_splits_and_interpolates() {
            // Inside, out below, back inside, out above.
            let pts = [(1.0, 0.0), (10.0, -20.0), (100.0, 0.0), (1000.0, 20.0)];
            let segs = clip_to_range(&pts, -10.0, 10.0);
            assert_eq!(segs.len(), 2);
            // Down-crossing halfway between 1 and 10 Hz (log axis): sqrt(10).
            assert_eq!(segs[0][0], (1.0, 0.0));
            let (x, y) = segs[0][1];
            assert!((x - 10f64.sqrt()).abs() < 1e-12 && y == -10.0);
            // Up-crossing, back inside at 100 Hz, out above.
            let (x, y) = segs[1][0];
            assert!((x - 10f64.powf(1.5)).abs() < 1e-9 && y == -10.0);
            assert_eq!(segs[1][1], (100.0, 0.0));
            let (x, y) = *segs[1].last().unwrap();
            assert!((x - 10f64.powf(2.5)).abs() < 1e-9 && y == 10.0);
            // All inside: one segment, unchanged.
            assert_eq!(
                clip_to_range(&pts[..1], -10.0, 10.0),
                vec![vec![(1.0, 0.0)]]
            );
            // All outside: nothing.
            assert!(clip_to_range(&[(1.0, 50.0), (2.0, 60.0)], -10.0, 10.0).is_empty());
        }

        #[test]
        fn type_label_is_last_path_segment() {
            assert_eq!(type_label::<Rc>(), "Rc");
            assert_eq!(type_label::<Vec<Rc>>(), "Vec");
        }

        #[test]
        fn plots_write_svg_files() {
            let dir = std::env::temp_dir().join(format!("srwdf-plot-test-{}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
            let mut rc = Rc::new();
            rc.plot_impulse_response(FS, 200, &path("ir.svg")).unwrap();
            rc.plot_freqz(FS, 1 << 12, &path("freqz.svg")).unwrap();
            let mut calls = 0;
            rc.plot_freqz_list(
                FS,
                1 << 12,
                &[1.0, 2.0],
                |_, _| calls += 1,
                "value",
                &path("freqz_list.svg"),
            )
            .unwrap();
            assert_eq!(calls, 2);
            for name in ["ir.svg", "freqz.svg", "freqz_list.svg"] {
                let svg = std::fs::read_to_string(dir.join(name)).unwrap();
                assert!(
                    svg.starts_with("<svg") && svg.trim_end().ends_with("</svg>"),
                    "{name}"
                );
            }
            let list = std::fs::read_to_string(dir.join("freqz_list.svg")).unwrap();
            assert!(list.contains("value : 1") && list.contains("value : 2"));
            std::fs::remove_dir_all(&dir).unwrap();
        }
    }
}

// ── feature = "wav-io" ────────────────────────────────────────────────────────

#[cfg(feature = "wav-io")]
pub mod wav_io {
    //! WAV file I/O helpers (requires feature `wav-io`).

    use super::Circuit;
    use std::path::Path;

    /// Read a WAV file, process it with `circuit`, and optionally write output.
    ///
    /// Returns the processed sample vector.
    ///
    /// # Errors
    /// Returns an error string if the file cannot be read/written or the
    /// sample rate does not match `expected_fs`.
    pub fn process_wav(
        circuit: &mut dyn Circuit,
        input_path: &Path,
        output_path: Option<&Path>,
        expected_fs: u32,
    ) -> Result<Vec<f32>, String> {
        let mut reader = hound::WavReader::open(input_path)
            .map_err(|e| format!("Cannot open {}: {e}", input_path.display()))?;
        let spec = reader.spec();
        if spec.sample_rate != expected_fs {
            return Err(format!(
                "Sample rate mismatch: file={}, expected={}",
                spec.sample_rate, expected_fs
            ));
        }

        let samples: Vec<f64> = reader
            .samples::<i16>()
            .map(|s| s.map(|v| v as f64 / i16::MAX as f64))
            .collect::<Result<_, _>>()
            .map_err(|e| format!("Read error: {e}"))?;

        let output_f64 = circuit.process_signal(&samples);
        let output_f32: Vec<f32> = output_f64.iter().map(|&x| x as f32).collect();

        if let Some(out) = output_path {
            let out_spec = hound::WavSpec {
                channels: 1,
                sample_rate: spec.sample_rate,
                bits_per_sample: 32,
                sample_format: hound::SampleFormat::Float,
            };
            let mut writer = hound::WavWriter::create(out, out_spec)
                .map_err(|e| format!("Cannot create {}: {e}", out.display()))?;
            for &s in &output_f32 {
                writer
                    .write_sample(s)
                    .map_err(|e| format!("Write error: {e}"))?;
            }
            writer
                .finalize()
                .map_err(|e| format!("Finalize error: {e}"))?;
        }

        Ok(output_f32)
    }
}
