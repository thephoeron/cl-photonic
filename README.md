# cl-photonic

A Common Lisp framework for photonic quantum computing: simulation of
programmable linear-optical processors, hardware models (QuiX Quantum's
published processors first), and a vendor device protocol, meant as a
hardware back end for open-blackfire.

**Status: milestone M9 of [BUILD-PLAN.md](BUILD-PLAN.md), version 0.0.9.**
The system, its packages, its condition hierarchy, the test harness and CI
are in place (M1), and so are the matrices layer (M2): complex matrices,
Householder QR, unitarity checks and Haar-random unitaries; and the meshes
layer (M3): TBS and PS cells in two conventions, the Clements and Reck
decompositions, rebuilding a unitary from a mesh, and permutation
programming; and the permanents layer (M4): exact permanents by Ryser's and
Glynn's formulas in Gray-code order, and a photon limit past which the
library refuses an exact permanent; and the photons layer (M5): Fock
states, output probabilities by permanents, number-resolving and threshold
detection, exact loss by unitary dilation and a uniform-loss shortcut,
partial distinguishability through a Gram matrix, and ancilla modes with
heralding and postselection; and the sampling layer (M6): exact boson
sampling by Clifford and Clifford's algorithm, for indistinguishable,
partially distinguishable and lossy photons, with χ² tests of the
samples against the exact distributions; and the hardware layer (M7):
processor models with phase responses, thermal crosstalk, coupler errors
and loss, programming a processor to a unitary by its mesh and by
Levenberg-Marquardt refinement, characterisation with shot and detector
noise, and presets for QuiX Quantum's published 20-mode processor and
announced Alquor; and the device layer (M8): a protocol of generic
functions every vendor architecture's devices implement, a simulated device
on any processor of the hardware layer (with a QuiX 20-mode preset), and
sample records that keep each run's pattern, detector model, phases,
calibration, timestamp and input; and the reports layer (M9): the
Hong-Ou-Mandel dip on any cell, multi-photon interference across a
unitary programmed on a processor, continuous-time quantum walks, and
every result, sample list and phase setting as a plain s-expression that
can be written, read back without evaluation and compared.

- [PITCH.md](PITCH.md): the approved pitch, with the design decisions,
  layering, limits and implementation plan.
- [SURVEY.md](SURVEY.md): the novelty survey (metadata only) of prior art
  in Common Lisp and other languages.
- [BUILD-PLAN.md](BUILD-PLAN.md): the implementation plan as milestones,
  features and tasks, and the design decisions D1–D4.
- [docs/](docs/README.md): the API documentation, one page per layer.

## Packages

| Package | Layer | Milestone |
|---------|-------|-----------|
| `cl-photonic` | everything below, re-exported | — |
| `cl-photonic/conditions` | the condition hierarchy | M1 |
| `cl-photonic/matrices` | complex matrices, QR, Haar-random unitaries | M2 |
| `cl-photonic/meshes` | Clements and Reck meshes | M3 |
| `cl-photonic/permanents` | exact permanents | M4 |
| `cl-photonic/photons` | Fock states, detection, loss, distinguishability | M5 |
| `cl-photonic/sampling` | boson sampling | M6 |
| `cl-photonic/hardware` | processor models and QuiX presets | M7 |
| `cl-photonic/devices` | the device protocol and sample records | M8 |
| `cl-photonic/reports` | experiments and plain-data reports | M9 |

Each layer uses only `common-lisp` and `cl-photonic/conditions`. A layer
that builds on another imports just the symbols it needs from it (the
meshes layer imports seven from the matrices layer, the permanents layer
imports one, the photons layer imports seven from the matrices layer
and two from the permanents layer, the sampling layer imports three
from the matrices layer, one from the permanents layer and five from the
photons layer, and the hardware layer imports three from the matrices
layer and eleven from the meshes layer, and the devices layer imports two
from the meshes layer, five from the photons layer, two from the sampling
layer and ten from the hardware layer, and the reports layer imports
five from the matrices layer, four from the photons layer, nine from the
hardware layer and nine from the devices layer), so each layer is usable
alone or with the layers it builds on. cl-photonic is pure Common Lisp, with no foreign libraries, and
does not depend on open-blackfire or protocol-phi.

## Loading

cl-photonic has no dependencies. With the repository where ASDF finds it
(for example in `~/quicklisp/local-projects/`):

```lisp
(asdf:load-system "cl-photonic")
```

## Running the Tests

The tests use [cl-falsify][], which is not in Quicklisp yet: clone it into
`~/quicklisp/local-projects/` first, so the test system loads it from
source. Then:

```lisp
(ql:quickload "cl-photonic/tests")
(asdf:test-system "cl-photonic")
```

Each test states the prediction it could falsify and records its seed, so
any failure can be replayed. Passing results mean the predictions survived
the trials run: they are corroborated, not proven.

Three tools in `tests/tools/` run on SBCL from the repository root:

- `sbcl --non-interactive --no-userinit --load tests/tools/coverage.lisp`
  measures coverage with sb-cover and writes an HTML report to `coverage/`.
- `sbcl --non-interactive --no-userinit --load tests/tools/deliberate-breaks.lisp`
  breaks the library on purpose, one way at a time, and checks that the
  tests aimed at each break catch it.
- `sbcl --non-interactive --no-userinit --load tests/tools/timing.lisp`
  times one permanent by each formula for 10 to 28 photons, one
  probability of partially distinguishable photons for 2 to 9 photons, and
  one boson sample for 4 to 20 photons, and prints Markdown tables (see
  [docs/permanents.md](docs/permanents.md), [docs/photons.md](docs/photons.md)
  and [docs/sampling.md](docs/sampling.md)).

[cl-falsify]: https://github.com/thephoeron/cl-falsify

## Platform Support

CI runs the test suite on GitHub Actions for every push and pull request
that changes Lisp code, a system definition or the CI itself, on Ubuntu
24.04 (x86-64), with each Lisp installed from its most recent binary
release. Only SBCL has to pass for a run to pass; every implementation's
result is shown. Results as of the CI run of 2026-12-17:

| Implementation | Version | Result |
|----------------|---------|--------|
| SBCL | 2.6.11 (sbcl.org binary release) | passes: 164 tests, 7673 trials |
| Clozure CL | 1.14 (GitHub binary release) | passes: 164 tests, 7673 trials |
| ECL | 21.2.1 (Ubuntu 24.04 package) | passes: 164 tests, 7673 trials |
| ABCL | 1.9.2 (abcl.org binary release), on the runner's Java | passes: 164 tests, 7673 trials |
| Clasp | 3.0.1-432-g90f0ff882 (Clasp developers' nightly Ubuntu 24.04 package) | passes: 164 tests, 7673 trials |
| CLISP | 2.49.93+ (Ubuntu 24.04 package, Git snapshot of 2021-06-28) | passes: 164 tests, 7673 trials |
| CMUCL | 21f (common-lisp.net binary release) | passes: 164 tests, 7673 trials |

## About this library

cl-photonic, its pitch, survey and build plan were written by Claude
(Anthropic). "the Phoeron" Colin J.E. Lupton <thephoeron@protonmail.com>
chose the idea, made the design decisions recorded in the pitch and the
build plan, and maintains the project.

## License

MIT. See [LICENSE](LICENSE).
