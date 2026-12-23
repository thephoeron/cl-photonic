# cl-photonic documentation

cl-photonic has one package per layer, a package for its conditions, and
the top-level package `cl-photonic`, which exports every symbol the others
export. The conformance suite and the [threads](parallel.md) are each a system and a
package of their own. The
[README](../README.md#stable-surface) lists the symbols that are stable.
Each layer uses only `common-lisp` and `cl-photonic/conditions`. A
layer that builds on another imports just the symbols it needs from it, as
the [README](../README.md#packages) counts them, so each layer is usable alone
or with the layers it builds on.

| Page | Package |
|------|---------|
| [Conditions](conditions.md) | `cl-photonic/conditions` |
| [Random streams](streams.md) | `cl-photonic/streams` |
| [Matrices](matrices.md) | `cl-photonic/matrices` |
| [Meshes](meshes.md) | `cl-photonic/meshes` |
| [Permanents](permanents.md) | `cl-photonic/permanents` |
| [Hafnians](hafnians.md) | `cl-photonic/hafnians` |
| [Photons](photons.md) | `cl-photonic/photons` |
| [Gaussian states](gaussian.md) | `cl-photonic/gaussian` |
| [Sampling](sampling.md) | `cl-photonic/sampling` |
| [Photon sources](sources.md) | `cl-photonic/sources` |
| [Hardware](hardware.md) | `cl-photonic/hardware` |
| [Devices](devices.md) | `cl-photonic/devices` |
| [Reports](reports.md) | `cl-photonic/reports` |
| [Conformance suite](conformance.md) | `cl-photonic/conformance`, a separate system |
| [Threads](parallel.md) | `cl-photonic/parallel`, a separate system |

[The model against Ascella's published results](ascella.md) compares the
sources and hardware layers with a real machine, and says where they miss.

How each layer was planned and built is in [notes/](../notes/).

Every exported symbol is named on its layer's page, either in a heading
of its own or, for readers, predicates and type names, in the section of
the constructor or class it belongs to; `tests/tools/exports.lisp`
checks this. Every example on these pages was run in a fresh SBCL 2.6.11
by `tests/tools/examples.lisp`, which compares each result with the
page. The physics and hardware references were checked on 2026-12-18 unless a
page gives another date; each page's Sources section says what was read.
