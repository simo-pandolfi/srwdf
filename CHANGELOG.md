# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-17

First public release.

### Added

- `WdfNode` and `WdfRoot` traits, with wave/voltage/current conversions.
- Leaves: `Resistor`, `NegativeResistor`, `Capacitor`, `Inductor`,
  `ResistiveVoltageSource`, `ShortCircuit`, `OpenCircuit`, `Switch`. Capacitors
  and inductors can start at rest with a given voltage or current
  (`set_state`, `state`).
- Roots: `IdealVoltageSource`, `RootSwitch`, `Diode`, `DiodePair`
  (Wright omega approximation `omega4`).
- Adaptors: `SeriesAdaptor`, `ParallelAdaptor`, `PolarityInverter`,
  `ParallelNAdaptor` and `RootParallelNAdaptor` (O(N) N-port parallel
  junctions), `RTypeAdaptor` and `RootRTypeAdaptor` (statically typed port
  tuples of up to 16 ports, scattering matrix on the stack).
- Deferred impedance updates: setters report whether the value changed and the
  refresh runs in the `cycle()` of the root, off the per-sample path.
- `Circuit` trait (`process_sample`, `process_signal`, `get_impulse_response`).
- Optional features: `wav-io` (WAV input/output), `analysis` (frequency
  response and plots), `circuits` (`RcLowpass`, `VoltageDivider`, `RcLadder`,
  `RlcFilter`, `ToneStack`, `DiodeClipper`, `GatedResonator`, `PassiveApf`),
  with one example program per circuit.
- Tests: regression tests of the pywdf corrections, tests of every circuit
  against a model independent of pywdf, an allocation check of the per-sample
  path.
- Benchmarks of the per-sample cost, of parameter changes and of the latency
  of single samples (see [BENCHMARKS.md](BENCHMARKS.md)).
- `py_wrapper`: PyO3 bindings of the circuits, used for the numerical
  comparison against pywdf (not part of the published crate).

Numerical validation against pywdf, the differences from pywdf and the
corrections are in [VALIDATION.md](VALIDATION.md).

[0.1.0]: https://github.com/simo-pandolfi/srwdf/releases/tag/v0.1.0
