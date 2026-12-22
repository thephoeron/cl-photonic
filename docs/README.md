# cl-photonic documentation

cl-photonic has one package per layer, a package for its conditions, and
the top-level package `cl-photonic`, which exports every symbol the others
export. The conformance suite is a system and a package of its own. The
[README](../README.md#stable-surface) lists the symbols that are stable.
Each layer uses only `common-lisp` and `cl-photonic/conditions`. A
layer that builds on another imports just the symbols it needs from it (the
meshes layer imports seven from the matrices layer, the permanents layer
imports one, the photons layer imports seven from the matrices layer
and two from the permanents layer, the sampling layer imports three
from the matrices layer, one from the permanents layer and five from the
photons layer, and the hardware layer imports three from the matrices
layer and eleven from the meshes layer, and the devices layer imports two
from the meshes layer, one from the permanents layer, six from the photons
layer, two from the sampling
layer and ten from the hardware layer, and the reports layer imports
five from the matrices layer, four from the photons layer, nine from the
hardware layer and nine from the devices layer), so each layer is usable
alone or with the layers it builds on.

| Page | Package |
|------|---------|
| [Conditions](conditions.md) | `cl-photonic/conditions` |
| [Matrices](matrices.md) | `cl-photonic/matrices` |
| [Meshes](meshes.md) | `cl-photonic/meshes` |
| [Permanents](permanents.md) | `cl-photonic/permanents` |
| [Hafnians](hafnians.md) | `cl-photonic/hafnians` |
| [Photons](photons.md) | `cl-photonic/photons` |
| [Gaussian states](gaussian.md) | `cl-photonic/gaussian` |
| [Sampling](sampling.md) | `cl-photonic/sampling` |
| [Hardware](hardware.md) | `cl-photonic/hardware` |
| [Devices](devices.md) | `cl-photonic/devices` |
| [Reports](reports.md) | `cl-photonic/reports` |
| [Conformance suite](conformance.md) | `cl-photonic/conformance`, a separate system |

How each layer was planned and built is in [notes/](../notes/).

Every exported symbol is named on its layer's page, either in a heading
of its own or, for readers, predicates and type names, in the section of
the constructor or class it belongs to; `tests/tools/exports.lisp`
checks this. Every example on these pages was run in a fresh SBCL 2.6.11
by `tests/tools/examples.lisp`, which compares each result with the
page. The physics and hardware references were checked on 2026-12-18; each
page's Sources section says what was read.
