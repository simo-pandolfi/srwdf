# Attribution

srwdf contains code derived from the works listed in the first three
sections. Their notices must be kept in copies of srwdf, in source or binary
form.

## pywdf — primary source

srwdf is a Rust port of **pywdf** by Gustav Anthon.

- Repository: <https://github.com/gusanthon/pywdf>
- License: MIT
- Paper: G. Anthon, X. Lizarraga-Seijas, F. Font, "pywdf: An Open Source
  Library for Prototyping and Simulating Wave Digital Filter Circuits in
  Python", *Proc. DAFx-23*, Copenhagen, 2023, pp. 335–341.
  <https://repositori.upf.edu/handle/10230/57903>

The following Python modules were translated to Rust (pywdf commit `3a1dac9`):

| Python (pywdf) | Rust (srwdf) |
|---|---|
| `wdf.py` — `baseWDF`, `rootWDF` | `src/node.rs` (`WdfNode`, `WdfRoot`) |
| `wdf.py` — `Resistor`, `Capacitor`, `Inductor` | `src/elements/resistor.rs`, `capacitor.rs`, `inductor.rs` |
| `wdf.py` — `ResistiveVoltageSource`, `IdealVoltageSource` | `src/elements/sources.rs` |
| `wdf.py` — `ShortCircuit`, `OpenCircuit`, `Switch` | `src/elements/terminations.rs` (`Switch` as leaf and `RootSwitch` as root) |
| `wdf.py` — `ParallelAdaptor`, `SeriesAdaptor`, `PolarityInverter` | `src/adaptors/parallel.rs`, `series.rs`, `polarity.rs` |
| `wdf.py` — `Diode`, `DiodePair` (Wright-Omega) | `src/elements/nonlinear.rs` |
| `rtype.py` — `RTypeAdaptor`, `RootRTypeAdaptor` | `src/adaptors/rtype.rs` |
| `circuit.py` — `Circuit` | `src/circuit.rs` |
| `examples/rclowpass.py`, `voltagedivider.py`, `passive_apf.py` | `src/circuits/rc_lowpass.rs`, `voltage_divider.rs`, `passive_apf.rs` and the programs of the same name in `examples/` |

The translation is not literal everywhere: impedance updates, the R-type
adaptors (statically typed port tuples) and a few elements differ from pywdf
by design or as corrections. See [VALIDATION.md](VALIDATION.md).

The following modules have no pywdf counterpart:

| Rust (srwdf) | Contents |
|---|---|
| `src/adaptors/ports.rs` | `PortTuple`: operations on the port tuples of N-port adaptors |
| `src/adaptors/parallel_n.rs` | `ParallelNAdaptor`, `RootParallelNAdaptor`: O(N) N-port parallel junctions |
| `src/circuits/rc_ladder.rs`, `rlc_filter.rs`, `tone_stack.rs`, `diode_clipper.rs`, `gated_resonator.rs` | Circuits built for srwdf, see [Circuits](#circuits) |

The pywdf license, as distributed with pywdf:

```text
MIT License

Copyright (c) 2023 gusanthon

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## chowdsp_wdf — origin of the pywdf library

The pywdf README states that pywdf is based on **chowdsp_wdf**, the C++ WDF
library by Jatin Chowdhury. The elements, adaptors and diode equations that
srwdf ported from pywdf therefore derive from it, although srwdf was not
translated from the C++ code. The design of the N-port R-type adaptors was
also informed by chowdsp_wdf directly.

- Repository: <https://github.com/Chowdhury-DSP/chowdsp_wdf>
- License: BSD 3-Clause

```text
BSD 3-Clause License

Copyright (c) 2022, Chowdhury-DSP
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## Wright omega approximation

`omega4` (`src/elements/nonlinear.rs`) is ported from pywdf, which took it
from chowdsp_wdf (`math/omega.h`), an adaptation by Jatin Chowdhury of code by
Stefano D'Angelo. It is the ω4 approximation (eq. 12) of:

> S. D'Angelo, L. Gabrielli, L. Turchet, "Fast Approximation of the Lambert W
> Function for Virtual Analog Modelling", *Proc. DAFx-19*, Birmingham, 2019.

```text
Copyright (C) 2019 Stefano D'Angelo

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
```

## Diode equations

The wave-domain equations of `Diode` and `DiodePair` are from:

> K. J. Werner, V. Nangia, A. Bernardini, J. O. Smith III, A. Sarti,
> "An Improved and Generalized Diode Clipper Model for Wave Digital
> Filters", *AES 139th Convention*, New York, 2015.

## Circuits

Ported from the pywdf examples: `RcLowpass`, `VoltageDivider`, `PassiveApf`.
The scattering matrix of `PassiveApf` is generated by
`py_wrapper/tools/gen_scatter.py` from the pywdf code. The circuit, as cited
by pywdf, is from N. Herencsar et al., "Voltage-mode all-pass filter passive
scheme based on floating negative resistor and grounded capacitor",
*ECCTD 2015*.

Built for srwdf from the schematics below, without code from other
implementations:

- `ToneStack`: circuit, component values and the transfer function used in
  `tests/tone_stack.rs` from D. T. Yeh, J. O. Smith, "Discretization of the
  '59 Fender Bassman Tone Stack", *Proc. DAFx-06*, Montreal, 2006. Fender and
  Bassman are trademarks of their owner, named here only to identify the
  circuit.
- `DiodeClipper`: circuit, component values and diode parameters from
  D. T. Yeh, "Digital Implementation of Musical Distortion Circuits by
  Analysis and Simulation", Ph.D. dissertation, Stanford University, 2009.
- `RlcFilter`, `RcLadder`, `GatedResonator`: textbook circuits.

## Numerical reference

pywdf-ref (<https://github.com/simo-pandolfi/pywdf-ref>), a fork of pywdf with
corrections (branch `fixes`), is the reference of the numerical validation,
see [VALIDATION.md](VALIDATION.md).

## WDF Theory

The core Wave Digital Filter theory is due to:

> A. Fettweis, "Wave digital filters: Theory and practice",
> *Proc. IEEE*, vol. 74, no. 2, pp. 270–327, Feb. 1986.
> DOI: 10.1109/PROC.1986.13458
