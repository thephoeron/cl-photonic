# Build history

How cl-photonic was built, milestone by milestone, from the
[build plan](BUILD-PLAN.md). The plan came from the approved
[pitch](PITCH.md) and its [novelty survey](SURVEY.md). The README and the
API documentation in [docs/](../docs/README.md) describe the library as
it is; this page keeps the record of which milestone built what.

## Layers and milestones

| Package | Milestone | Features | Version |
|---------|-----------|----------|---------|
| `cl-photonic/conditions` | M1. Skeleton | F1.1 to F1.3 | 0.0.1 |
| `cl-photonic/matrices` | M2. Matrices | F2.1 to F2.3 | 0.0.2 |
| `cl-photonic/meshes` | M3. Meshes | F3.1 to F3.4 | 0.0.3 |
| `cl-photonic/permanents` | M4. Permanents | F4.1 and F4.2 | 0.0.4 |
| `cl-photonic/photons` | M5. Photons | F5.1 to F5.4 | 0.0.5 |
| `cl-photonic/sampling` | M6. Sampling | F6.1 and F6.2 | 0.0.6 |
| `cl-photonic/hardware` | M7. Hardware model | F7.1 to F7.4 | 0.0.7 |
| `cl-photonic/devices` | M8. Device protocol | F8.1 to F8.3 | 0.0.8 |
| `cl-photonic/reports` | M9. Experiments and reports | F9.1 and F9.2 | 0.0.9 |
| (all) | M10. Docs and first release | F10.1 and F10.2 | 0.0.10, then 0.1.0 |

## Features by section of the API documentation

- [Matrices](../docs/matrices.md): the whole page is F2.1 to F2.3.
- [Meshes](../docs/meshes.md): "Cells and their conventions" is F3.1,
  "Decompositions" is F3.2 and F3.3, "Permutations" is F3.4.
- [Permanents](../docs/permanents.md): "The formulas" is F4.1, "The photon
  limit" is F4.2.
- [Photons](../docs/photons.md): "Fock states and detection" is F5.1,
  "Loss" is F5.2, "Partial distinguishability" is F5.3, "Ancillas,
  heralding and postselection" is F5.4.
- [Sampling](../docs/sampling.md): "Exact boson sampling" is F6.1,
  "Partially distinguishable and lossy photons" is F6.2.
- [Hardware](../docs/hardware.md): "Describing a processor" is F7.1,
  "Presets" is F7.2, "Programming" is F7.3, "Characterisation" is F7.4.
- [Devices](../docs/devices.md): "The protocol" is F8.1, "The simulated
  device" is F8.2, "Sample records" is F8.3.
- [Reports](../docs/reports.md): "Ready-made experiments" is F9.1,
  "Reports" is F9.2.

## Decisions as they show in the library

- **D2** (before M2): no foreign libraries, so the matrices layer is pure
  Common Lisp on plain two-dimensional arrays.
- **D3** (before M8): raw sample records are the device protocol's main
  output, and probability tables are computed from them.

## Notes from the build

- **M5 and M6:** the photons layer's `loss-dilation` (M5) is what the
  sampling layer (M6) samples lossy networks on. The build plan asked M6
  to choose its method for partially distinguishable and lossy sampling
  from the literature and to record the source; the method and its
  source are in the sampling page's section on that sampler, with the
  "label sampling" draft the tests rejected.
- **M4 and M6:** the pitch says that past the photon limit the library
  "refuses or samples, and says which". The sampling layer (M6) samples
  exactly up to the same limit and refuses past it.
- **M8:** the photons layer's flushing of loss-dilation parts below 1e-120
  and of amplitude parts below 1e-150 was added in M8, when the device
  layer's tests found the underflows on CLISP and ABCL.
- **M9:** the hardware layer's `cell-transfer-matrix` was added in M9 for
  the reports layer's HOM dip.
- **M10:** the physics and hardware references were checked on
  2026-12-18 (F10.1, issue #96); each page's Sources section says what
  was read. In the same milestone, `tests/tools/examples.lisp` and
  `tests/tools/exports.lisp` were added, and the build-plan text was
  moved out of the README and the API documentation into this page.
- **Package docstrings:** until M10 each layer's package docstring ended
  with its build-plan milestone, such as "(BUILD-PLAN.md, M7)"; the
  table above replaces that.
