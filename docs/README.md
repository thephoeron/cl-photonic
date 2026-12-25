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
| [Heralded sources](heralding.md) | `cl-photonic/heralding` |
| [Adaptive networks](adaptive.md) | `cl-photonic/adaptive` |
| [Entangled states](entanglement.md) | `cl-photonic/entanglement` |
| [Hardware](hardware.md) | `cl-photonic/hardware` |
| [Time-bin processors](time-bins.md) | `cl-photonic/time-bins` |
| [Devices](devices.md) | `cl-photonic/devices` |
| [Reports](reports.md) | `cl-photonic/reports` |
| [Conformance suite](conformance.md) | `cl-photonic/conformance`, a separate system |
| [Threads](parallel.md) | `cl-photonic/parallel`, a separate system |

[The model against Ascella's published results](ascella.md) compares the
sources and hardware layers with a real machine, and
[the model against two experiments with heralded light](heralded-experiments.md) does so for
the heralding and entanglement layers. The page on
[time-bin processors](time-bins.md#the-model-against-an-experiment) holds a fibre loop to a third
experiment. All say where the model misses.

## What builds on what

The layers in order, as a Hasse diagram: a layer uses, directly or through
others, exactly the layers that a path leads down to. A line is left out when a longer path says the same. Below all of them is `cl-photonic/conditions`.

```mermaid
graph BT
  streams --> matrices
  matrices --> meshes
  matrices --> permanents
  permanents --> hafnians
  permanents --> photons
  hafnians --> gaussian
  photons --> gaussian
  photons --> sampling
  sampling --> sources
  gaussian --> heralding
  sources --> heralding
  meshes --> adaptive
  gaussian --> adaptive
  sources --> adaptive
  adaptive --> entanglement
  meshes --> hardware
  heralding --> hardware
  hardware --> time-bins
  time-bins --> devices
  adaptive --> devices
  devices --> reports
```

The internal package `cl-photonic/tasks`, which every layer with a long loop uses, is left out.

## About these pages

How each layer was planned and built is in [notes/](../notes/).

Every exported symbol is named on its layer's page, either in a heading
of its own or, for readers, predicates and type names, in the section of
the constructor or class it belongs to; `tests/tools/exports.lisp`
checks this. Every example on these pages was run in a fresh SBCL 2.6.11
by `tests/tools/examples.lisp`, which compares each result with the
page. The physics and hardware references were checked on 2026-12-18 unless a
page gives another date; each page's Sources section says what was read.
