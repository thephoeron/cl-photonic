# Hardware

Package: `cl-photonic/hardware`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md), milestone M7.

**Status: being built (M7).** This page records the model's design and its
sources first; the API is documented here as it lands.

## The model

A processor is a mesh of cells on N modes, at the positions of the
Clements (rectangular) or Reck (triangular) layout, in either cell
convention of the [meshes layer](meshes.md).

- **Elements.** Each cell has two thermo-optic elements: the tunable beam
  splitter's internal phase and the cell's phase shifter, so an N-mode
  processor has N(N-1) elements (380 for N = 20, as QuiX's paper says).
  There is no layer of single-mode phases: phases on a processor's inputs
  or outputs change no photon-counting statistic of Fock-state light and
  no intensity under single-input coherent light, so the model leaves
  them out.
- **Tunable beam splitter.** A Mach-Zehnder interferometer of two
  directional couplers, B(pi/4 + e1) then B(pi/4 + e2) with B(a) =
  [[cos a, i sin a], [i sin a, cos a]], around a push-pull internal phase.
  With both coupler errors zero it is exactly the meshes layer's real
  rotation R(theta) at internal phase pi - 2 theta; coupler errors e1, e2
  (reflectivity errors) leave it short of full bar and cross.
- **Phase response.** Each element's heater phase is gain * drive^exponent
  for a drive of 0 or more, and its phase is offset + its heater phase +
  thermal crosstalk: a matrix X adds X[k, j] times element j's heater phase
  to element k.
- **Loss.** A facet loss in dB at each facet, and per output mode a
  propagation loss (dB/cm times that mode's path length) and an excess
  loss in dB for whatever the figures leave unattributed.  Loss is applied
  as diagonal matrices at the input and the output, which is exact for
  equal path lengths and an approximation otherwise.

## Sources

- Taballione et al., *20-Mode Universal Quantum Photonic Processor*,
  Quantum 7, 1071 (2023), doi:10.22331/q-2023-08-01-1071; arXiv:2203.01801,
  versions v1 (2022-03-03) to v5 (2023-07-26), v5 marked as carrying the
  post-acceptance changes. Read 2026-12-17 from the journal PDF: 20 modes;
  190 cells, each "a tunable beam splitter (TBS) followed by a phase shifter
  (PS)" in "a universal square interferometer" (citing Clements et al.);
  380 elements, each tuning over more than 2 pi; insertion loss
  (2.9 +- 0.2) dB; 0.9 dB per facet; 0.07 dB/cm at 1562 nm; a 22 mm x 30 mm
  chip; amplitude fidelity F = (1/N) Tr(|U+| |U_exp|), with |.| taken
  entry by entry, 99.5 % on 190 permutation matrices and 97.4 % on 1000
  Haar-random ones; HOM visibility 98 %.
  **Not published there:** the waveguide path length, the form of the phase
  response, the crosstalk or its compensation, the couplers' splitting
  errors, whether the TBS is a Mach-Zehnder of two couplers, and how
  U_exp is normalised from the measured intensities.
- QuiX Quantum, Alquor 2.0 product page (read 2026-12-17): 8-, 20- and
  32-mode versions, insertion loss < 4 dB, average amplitude fidelity
  > 90 %, 1,000 phase shifters on its control unit. One figure each, for
  all three sizes; no layout, convention or element parameters.

Every parameter a preset takes from neither source is an assumption, marked
as one in the preset's source list, for the user to set.

See also: [the documentation index](README.md).
