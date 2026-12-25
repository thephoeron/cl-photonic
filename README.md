# cl-photonic

A Common Lisp framework for photonic quantum computing: simulation of
programmable linear-optical processors, of fibre-loop processors and of measurement-based machines' parts, hardware models (QuiX Quantum's
and Quandela's published processors, the shapes of ORCA Computing's, and PsiQuantum's components), and a vendor device protocol, meant as a
hardware back end for open-blackfire.

**Status: version 0.8.0: [time-bin processors](docs/time-bins.md), whose modes are
moments in loops of fibre, as in ORCA's PT Series. Their network, with loss, on one
waveguide or several; the settings that make a given network, exactly where the loops'
lengths divide each other; and exact samples drawn as the light goes through, 48 photons
in 48 bins in about 0.001 seconds each, for photons, photon sources, and squeezed,
displaced or photon-subtracted light in each bin. New presets: the published shapes of
ORCA's PT-1 and PT-2. The model is [held to a published
experiment](docs/time-bins.md#the-model-against-an-experiment), whose photons interfere less well than it
says. Built on 0.7.0's [heralded photons](docs/heralding.md), [feed-forward](docs/adaptive.md)
and [entangled states](docs/entanglement.md), [compared](docs/heralded-experiments.md) with
two experiments; 0.6.0's
[threads](docs/parallel.md), in an optional system; 0.5.0's [photon
sources](docs/sources.md) and Quandela [presets](docs/hardware.md#presets),
[compared](docs/ascella.md) with Ascella's published results; 0.4.0's
[random streams](docs/streams.md) and speed; 0.3.0's [Gaussian
states](docs/gaussian.md); and 0.2.0's [stable surface](#stable-surface) for
open-blackfire and [conformance suite](docs/conformance.md).** Every layer below is
documented page by page in [docs/](docs/README.md), tested with
cl-falsify, and measured for branch coverage on SBCL. What it does, layer by
layer:

- **Random streams**: uniform random numbers with random access, the same on
  every Lisp, with a substream for each part of a computation.
- **Matrices**: complex matrices, Householder QR, unitarity checks
  and Haar-random unitaries.
- **Meshes**: TBS and PS cells in two conventions, the Clements and
  Reck decompositions, rebuilding a unitary from a mesh, and permutation
  programming.
- **Permanents**: exact permanents by Ryser's and Glynn's formulas in
  Gray-code order, with a photon limit past which the library refuses an
  exact permanent.
- **Hafnians**: exact hafnians and loop hafnians, by Björklund's removal
  of pairs, extended here to loops, and by a sum over sign vectors in
  Gray-code order, each checked against exact enumeration of matchings.
- **Photons**: Fock states, output probabilities by permanents,
  number-resolving and threshold detection, exact loss by unitary
  dilation and a uniform-loss shortcut, partial distinguishability
  through a Gram matrix by a double sum over sign vectors, and ancilla modes with heralding and
  postselection.
- **Sampling**: exact boson sampling by Clifford and Clifford's
  algorithm for indistinguishable, partially distinguishable and lossy
  photons, each sample from a substream of its own when a random stream is
  given, with χ² tests of the samples against the exact distributions.
- **Photon sources**: a quantum dot's pulses, whose photons overlap only partly
  and now and then come in twos, with loss and a rule that keeps only the runs
  with enough photons; one outcome's probability by a single sum whose cost
  grows with the photons detected, distributions and samples, each checked
  against sums over every set of photons.
- **Gaussian states**: squeezed, displaced and thermal light through
  lossless and lossy networks; exact photon-count and click probabilities,
  distributions and samples, each probability checked against a sum in the
  Fock basis; quadrature moments for import and export only.
- **Heralded sources**: photon pairs of a given purity whose one photon
  announces the other, what a heralded pulse holds, and the first of many
  tries; as a photon source, or as a Gaussian state that leaves nothing out.
- **Adaptive networks**: feed-forward, where detectors read some modes and
  choose the network the rest goes through; probabilities, tables and samples, all
  exact, for lossy networks and partly distinguishable photons too, each checked
  against taking the steps one by one.
- **Entangled states**: six published generators of heralded Bell and GHZ
  states, type-I and type-II fusion, and the fidelity with a Bell, GHZ or cluster
  state from photon counts alone.
- **Hardware**: processor models with phase responses, thermal
  crosstalk, coupler errors and loss; programming a processor to a
  unitary by its mesh and by Levenberg-Marquardt refinement;
  characterisation with shot and detector noise; presets for QuiX
  Quantum's published 12-mode and 20-mode processors, its announced Alquor 2.0 and its
  control unit, for
  Quandela's Ascella, Altair, Belenos and MosaiQ-24, the first and third with
  their photon sources, and for PsiQuantum's pair source and components.
- **Time-bin processors**: delay loops and networks across waveguides, with
  loss and phases, checked against light followed tick by tick through a model of
  the fibre; settings for a network; samples whose cost grows with the light inside
  the loops and not with the train, each kind of light checked against the exact
  tables; and presets of the shapes of ORCA Computing's PT-1 and PT-2.
- **Devices**: a protocol of generic functions that every vendor
  architecture's devices implement, a simulated device on any processor
  of the hardware layer, with or without feed-forward, one on any machine of
  the time-bins layer, and sample records that keep each run's pattern,
  detector model, phases, calibration, timestamp and input. A device says
  which operations it supports, whether it can be programmed to any
  unitary, its photon and time limits, and whether it takes Gaussian
  states, photon sources and light described bin by bin as well as Fock states.
- **Reports**: the Hong-Ou-Mandel dip on any cell, multi-photon
  interference across a unitary programmed on a processor,
  continuous-time quantum walks, and every result, sample list, phase
  setting, Gaussian state, photon source and light in bins as a plain s-expression that can be
  written, read back without evaluation and compared.
- **Conformance**: a separate system, `cl-photonic/conformance`, that runs
  any device through cl-falsify tests of what the protocol promises.
- **Threads**: a separate system, `cl-photonic/parallel`, that runs sums,
  tables, samples and the programming of a processor on several threads by
  lparallel, with the same results bit for bit.

- [docs/](docs/README.md): the API documentation, one page per layer.
- [ROADMAP.md](ROADMAP.md): the plan from 0.9 on, how each new result will
  be derived and checked by brute force, vendor support, and the decisions
  behind it.
- [notes/](notes/): how the library was planned and built: the approved
  [pitch](notes/PITCH.md), the [novelty survey](notes/SURVEY.md) of prior
  art, the [build plan](notes/BUILD-PLAN.md) with its design decisions,
  and the [build history](notes/build-history.md), which says which
  milestone built each layer.

## Stable surface

Until 1.0.0, Semantic Versioning lets any release change anything
(rule 4 of [SemVer 2.0.0](https://semver.org/)). cl-photonic promises
more for the 17 symbols below, as they are described here: a change that
breaks one of them gets a new minor version, 0.*y*.0, and a line in the
release notes that names the symbol. The first 15 are what
[open-blackfire](https://github.com/thephoeron/open-blackfire)'s photonic
back end calls; the last two are for the author of a device. Each is
exported from `cl-photonic` and from the package named.

| Symbol | Package `cl-photonic/`… | What is stable |
|--------|---------|----------------|
| `make-complex-matrix` *rows* *columns* | `matrices` | A fresh two-dimensional array of complex double-float zeros, which the caller may change |
| `identity-matrix` *n* | `matrices` | A fresh identity matrix, which the caller may change |
| `matrix*` *matrix* `&rest` *more* | `matrices` | The product from left to right, fresh |
| `make-fock-state` *modes* *occupied* | `photons` | A list of photon counts, one photon for each mode number in *occupied* |
| `make-processor` *modes* | `hardware` | A lossless processor without errors, of 2 to 64 modes |
| `make-simulated-device` *processor* `&key` *detection* | `devices` | A simulated device with `:number-resolving` or `:threshold` detectors |
| `device` | `devices` | The class of every device, to subclass; it takes `:name` |
| `device-name` *device* | `devices` | A string |
| `device-modes` *device* | `devices` | The number of modes |
| `device-detection` *device* | `devices` | `:number-resolving` or `:threshold` |
| `program-device` *device* *unitary* | `devices` | Programs the device; returns its drives and its distance from *unitary*, 0 for a perfect match |
| `inject` *device* *input* | `devices` | Sets the Fock state the device takes; returns *input* |
| `detect` *device* *count* `&key` *random-state* *uniform* | `devices` | A list of *count* sample records; a simulated device draws the same ones for the same *uniform* sequence |
| `exact-distribution` *device* | `devices` | A list of (pattern . probability) for every pattern the device can report, probability 0 included |
| `sample-record-pattern` *record* | `devices` | A list of the count or click in each mode |
| `make-sample-record` `&key` *pattern* *detection* *device* *phases* *calibration* *timestamp* *input* *simulated-p* | `devices` | A sample record, for `detect` to return |
| `unsupported-operation` | `conditions` | The error an operation signals on a device that has no method for it |

Every other export is **provisional**: it is documented and tested, but a
minor version may change it. The same goes for the arguments and return
values that the table leaves out. Provisional exports include `device-operations`,
`device-universal-p`, `device-photon-limit` and `device-time-limit`, new in
0.2.0, `device-input-types` and the hafnians and Gaussian layers, new in
0.3.0, the streams layer, new in 0.4.0, the sources layer and the Quandela
presets, new in 0.5.0, the parallel system, new in 0.6.0, `program-feed-forward` and the heralding, adaptive and entanglement layers,
new in 0.7.0, the time-bins layer and `time-bin-device`, new in 0.8.0, and the conformance
suite, until open-blackfire's back end calls them. 0.3.0 widened two stable calls without breaking them: `inject` and
`make-sample-record` also take a Gaussian state as the input, and
`exact-distribution` may return a rounding bound as a second value for one.
0.4.0 widened one more: `detect` also takes a random stream for
*random-state*, whose numbers are the same on every Lisp. 0.5.0 widened two
again: `inject` and `make-sample-record` also take a photon source. 0.8.0 widened the
same two: they also take light described bin by bin, on the devices that list `:bins` among their
input types. The `stable` suite in `tests/stable.lisp` makes each call in the
table and checks what it promises.

## Packages

| Package | Layer |
|---------|-------|
| `cl-photonic` | everything below, re-exported |
| `cl-photonic/conditions` | the condition hierarchy |
| `cl-photonic/streams` | random streams, and the source of uniform numbers |
| `cl-photonic/matrices` | complex matrices, QR, Haar-random unitaries |
| `cl-photonic/meshes` | Clements and Reck meshes |
| `cl-photonic/permanents` | exact permanents |
| `cl-photonic/hafnians` | exact hafnians and loop hafnians |
| `cl-photonic/photons` | Fock states, detection, loss, distinguishability |
| `cl-photonic/gaussian` | squeezed, displaced and thermal light |
| `cl-photonic/sampling` | boson sampling |
| `cl-photonic/sources` | photon sources with their errors |
| `cl-photonic/heralding` | heralded pair sources |
| `cl-photonic/adaptive` | networks with feed-forward |
| `cl-photonic/entanglement` | Bell and GHZ generators, fusion, fidelity |
| `cl-photonic/hardware` | processor models, QuiX, Quandela and PsiQuantum presets |
| `cl-photonic/time-bins` | delay-loop processors, their settings and samples, ORCA presets |
| `cl-photonic/devices` | the device protocol and sample records |
| `cl-photonic/reports` | experiments and plain-data reports |
| `cl-photonic/conformance` | the conformance suite, in its own system and not re-exported |
| `cl-photonic/parallel` | threads, in their own system and not re-exported |

The [documentation index](docs/README.md#what-builds-on-what) draws what builds on
what. Each of the sixteen layers uses only `common-lisp` and
`cl-photonic/conditions`. A layer that builds on another imports just the
exported symbols it needs from it (the meshes layer imports seven from the matrices layer, the permanents layer
imports one, the hafnians layer imports one from the matrices layer, the
photons layer imports seven from the matrices layer
and two from the permanents layer, the Gaussian layer imports two from
the matrices layer, two from the hafnians layer and three from the photons
layer, the sampling layer imports three
from the matrices layer, one from the permanents layer and five from the
photons layer, the sources layer imports seven from the matrices layer, one
from the permanents layer and eight from the photons layer, the heralding layer
imports one from the matrices layer, one from the photons layer, four from the
Gaussian layer and one from the sources layer, the adaptive layer imports eight
from the matrices layer, seven from the meshes layer, one from the permanents layer,
nine from the photons layer, four from the Gaussian layer and five from the
sources layer, the entanglement layer imports eight from the matrices layer, five
from the photons layer, three from the Gaussian layer, two from the sources
layer and one from the adaptive layer, the hardware layer
imports three from the matrices layer, eleven from the meshes layer, six from
the sources layer and one from the heralding layer, the time-bins layer imports two from the
streams layer, nine from the matrices layer, seven from the meshes layer, four from the photons layer and six from the
sources layer, the devices layer imports four from the matrices layer, three
from the meshes layer, one from the permanents layer, six from the photons
layer, two from the sampling
layer, six from the Gaussian layer, five from the sources layer, four from the adaptive layer, nineteen from
the hardware layer and fifteen from the time-bins layer, and the reports layer imports
five from the matrices layer, four from the photons layer, nine from the
hardware layer, nine from the devices layer, six from the Gaussian layer, nine
from the sources layer and four from the time-bins layer), so each layer is usable
alone or with the layers it builds on. Three sets of internal functions are
shared the same way, by name: the kernels' arithmetic, which lives in the
matrices and permanents layers; the source of uniform numbers, which the
matrices, hardware, sampling, sources, Gaussian, adaptive and time-bins layers import from the
streams layer; and the numbered tasks of `cl-photonic/tasks`, an internal package
that every layer with a long loop uses and that `cl-photonic/parallel` runs on
threads. The sources layer also imports three helpers of the photons layer
and, from the sampling layer, Clifford and Clifford's sampler and two estimates of
its work; the Gaussian layer imports two estimates of a hafnian's work; and the
adaptive layer imports 22 helpers of the photons, sampling and sources layers, so that
its probabilities and samples are theirs. The time-bins layer imports one helper of the sampling layer, two of the
sources layer and three of the hardware layer, a least-squares step among them, and the devices layer two of the time-bins layer.
cl-photonic is pure Common Lisp, with no foreign libraries, and
does not depend on open-blackfire or protocol-phi.

## Limits

- **Exact computation only.** Probabilities and samples come from
  permanents, which take about *n*·2ⁿ steps for *n* photons. Past
  `*photon-limit*` photons (25 by default) the library signals
  `photon-limit-exceeded` instead of starting; with partially
  distinguishable photons, which take about *n*·4ⁿ steps, the limit is
  `*distinguishability-limit*` (13 by default). For a
  [photon source](docs/sources.md#limits) that limit is on the photons detected
  in one outcome, or on those the pulses can hold for a whole distribution. Gaussian light needs loop hafnians, which take about
  *n*⁵·2^(*n*/2) steps for *n* indices by the default method: past `*hafnian-limit*` (26 by
  default) indices the library refuses, which is 26 photons from a pure
  state and 13 from a mixed one, such as any state after loss. The timing
  tables in [permanents](docs/permanents.md), [hafnians](docs/hafnians.md),
  [photons](docs/photons.md) and [sampling](docs/sampling.md) show the
  cost.
- **No quadrature measurement.** Gaussian light is only counted, by
  number-resolving or threshold detectors. Homodyne detection and squeezing
  inside a device belong to other libraries or later
  milestones ([ROADMAP.md](ROADMAP.md)). A device with number-resolving
  detectors gives no exact table for Gaussian light, whose patterns never
  end: `gaussian-distribution` gives one up to a photon cap, with the
  probability left out.
- **Clifford and Clifford's sampler** needs photons that share an input
  mode to be identical or fully distinguishable; when two in one mode only
  partly overlap, samples are drawn from the exact distribution, with a
  `method-substituted` warning.
- **Feed-forward** gives no samples of Gaussian light yet, only its probabilities
  and tables. Dark counts, detectors' dead time and phases that drift while the light waits are not
  modelled, and no machine as a whole: there is no preset of QuiX's Carina or PsiQuantum's
  Omega, whose figures aren't published.
- **Time-bin processors** are sampled through a state that holds the light inside their
  loops. Loops that hoard light, and long ones, can need more than
  `*amplitude-limit*` amplitudes (1,000,000 by default), and are then refused with
  `photon-limit-exceeded`. Exact settings need lengths that divide each other, and rest on a [preprint a few
  days old](docs/time-bins.md#how-the-exact-method-works-and-what-was-checked), checked by brute force here. Jitter and dark counts aren't modelled, and
  ORCA publishes one rough loss figure for a whole system and none for a loop.
- **The hardware model is generic.** It is built from the vendors'
  published figures, not from their own calibration or compensation,
  which are not published. Quandela publishes no source figures that were found
  for Altair and MosaiQ-24, so those presets come without a source. The model was compared with
  [Ascella](docs/ascella.md), whose controlled-NOT was measured better than the model gives, and with
  [two experiments](docs/heralded-experiments.md) on heralded light, one of which measured its GHZ
  state far worse. Neither gap is explained. Each figure a preset takes from no source is
  marked as an assumption in the preset's source list.
- **No live device.** The device protocol has a simulated device only;
  a driver for QuiX's Alquor 2.0 waits for documentation of its
  interface, which is not public.
- **Underflow.** CLISP and ABCL trap floating-point underflow where SBCL
  flushes to zero, so the library sets negligible parts of numbers to
  zero before multiplying them; in the Gaussian layer, probabilities below
  about 10⁻²¹⁷ come out as 0 ([Gaussian states](docs/gaussian.md#limits-and-underflow)). Since
  0.4.0 the permanents, hafnians and probabilities scale their input by powers
  of two first, so partly distinguishable photons through the darkest
  processors no longer underflow there
  ([permanents](docs/permanents.md#arithmetic-scaling-and-chunks)).
- **Pure Common Lisp, one thread by default.** No foreign libraries. Threads come
  with the optional [parallel system](docs/parallel.md), where the Lisp has them:
  not on CLISP or CMUCL as CI installs them. They have run on four cores at most.
- **Reproducible on one Lisp.** The same call gives the same bits on the same
  Lisp and machine type, with any number of threads. Between Lisps, a random stream's numbers and the
  kernels' arithmetic are the same in CI, but `log`, `sin` and `cos` may differ
  in the last digit, and so then may a random unitary or a processor's
  transfer matrix. From one version to the next the last digits may change, as
  they did in 0.4.0. In 0.5.0 inputs with two photons in one mode, in identical or
  orthogonal states, give other samples than before for the same seed, since
  they no longer need a table. 0.6.0 gives the bits that 0.5.0 gave, and so does 0.7.0, which
  was compared on SBCL only. 0.8.0 left the code of every
  layer up to the hardware layer as it was.

## Sources

The physics and hardware references were checked against the papers,
their arXiv pages and Crossref on 2026-12-18; each page's Sources section says
what was read and what was not.

- [Photons](docs/photons.md#sources): Scheel (permanent amplitudes),
  Halmos (unitary dilation of a lossy network), Tichy and Shchesnovich
  (partial distinguishability; Tichy's Eqs. 29 and 30, read 2026-12-22, for the
  double sum).
- [Random streams](docs/streams.md#sources): Salmon, Moraes, Dror and Shaw
  (Threefry; the paper was not read), with constants and test vectors from
  their Random123 library, whose BSD licence notice that page credits.
- [Sampling](docs/sampling.md#sources): Clifford and Clifford (exact
  boson sampling); Moylett, García-Patrón, Renema and Turner (a method
  the tests rejected).
- [Hardware](docs/hardware.md#sources): Taballione et al. (QuiX's 20-mode
  processor), QuiX's Alquor 2.0 product page, Hörmann (the Poisson
  sampler; its text was not read), Rahimi-Keshari et al. (characterising
  a network with coherent light).
- [Photon sources](docs/sources.md#sources): Ollivier et al. (visibility,
  overlap and *g*²), read on 2026-12-23 in the arXiv version.
- [Hardware](docs/hardware.md#sources) and
  [the comparison with Ascella](docs/ascella.md#sources): Maring et al.
  (Ascella), and the papers and pages behind Quandela's other presets, read on
  2026-12-23, most of them in their arXiv versions.
- [Entangled states](docs/entanglement.md#sources), [adaptive
  networks](docs/adaptive.md#sources) and [the two
  experiments](docs/heralded-experiments.md#sources): Bartolucci et al. and Gubarev et al. (generators),
  Bravyi, Gosset and Liu (sampling gate by gate), Chen et al. (a heralded GHZ state) and PsiQuantum's *Nature* paper,
  read on 2026-12-23, most of them in their arXiv versions.
- [Time-bin processors](docs/time-bins.md#sources): Motes et al. (the architecture),
  Rytter and Andersen (what loops can make, and their settings), Novák et al. (sampling as the
  light goes through), Dakna et al. (photon subtraction), papers with ORCA's authors for the shapes of its
  machines, and Carosini et al. (the experiment), read on 2026-12-24 in their arXiv versions.
- [Hafnians](docs/hafnians.md#sources): Björklund (counting perfect
  matchings; extended here to loops), read on 2026-12-22.
- [Gaussian states](docs/gaussian.md#sources): Hamilton et al. and Kruse et
  al. (photon-counting probabilities), Ferraro, Olivares and Paris (the
  squeeze and the threshold detector), Adesso, Ragy and Lee (the quadrature
  convention), read on 2026-12-22 in their arXiv versions; the published
  texts were not compared.
- [Reports](docs/reports.md#sources): Hong, Ou and Mandel (the effect).
- The standard methods of the matrices, meshes and permanents layers
  (Householder QR, Mezzadri's Haar sampling, the Clements and Reck
  decompositions, Ryser's and Glynn's formulas) are named on their pages
  and tested against known answers and each other.

## Loading

The system `cl-photonic` has no dependencies. With the repository where
ASDF finds it (for example in `~/quicklisp/local-projects/`):

```lisp
(asdf:load-system "cl-photonic")
```

The conformance suite, `cl-photonic/conformance`, also needs
[cl-falsify][], as the tests do. The parallel system needs lparallel and
bordeaux-threads, which Quicklisp fetches:

```lisp
(ql:quickload "cl-photonic/parallel")
```

## Running the Tests

The tests use [cl-falsify][], which is not in Quicklisp yet: clone it into
`~/quicklisp/local-projects/` first, so the test system loads it from
source. Then:

```lisp
(ql:quickload "cl-photonic/tests")
(asdf:test-system "cl-photonic")
```

The parallel system has a suite of its own:

```lisp
(ql:quickload "cl-photonic/parallel-tests")
(asdf:test-system "cl-photonic/parallel")
```

Each test states the prediction it could falsify and records its seed, so
any failure can be replayed. Passing results mean the predictions survived
the trials run: they are corroborated, not proven.

Seven tools in `tests/tools/` run on SBCL from the repository root, the timing,
workers and threads tools on every other Lisp too:

- `sbcl --non-interactive --no-userinit --load tests/tools/coverage.lisp`
  measures coverage with sb-cover and writes an HTML report to `coverage/`.
- `sbcl --non-interactive --no-userinit --load tests/tools/deliberate-breaks.lisp`
  breaks the library on purpose, one way at a time, and checks that the
  tests aimed at each break catch it.
- `sbcl --non-interactive --no-userinit --load tests/tools/timing.lisp`
  times one permanent by each formula, one probability of partially
  distinguishable photons with and without a lost photon, one boson sample, one
  hafnian by each method, one step of programming a processor, one outcome
  and one sample of a photon source, and one sample through delay loops, each up to
  the size this Lisp can finish, and prints Markdown tables (see
  [docs/permanents.md](docs/permanents.md), [docs/photons.md](docs/photons.md),
  [docs/sampling.md](docs/sampling.md), [docs/hafnians.md](docs/hafnians.md),
  [docs/hardware.md](docs/hardware.md), [docs/sources.md](docs/sources.md) and
  [docs/time-bins.md](docs/time-bins.md)). CI runs it on every Lisp for
  information.
- `sbcl --non-interactive --no-userinit --load tests/tools/workers.lisp`
  times eight long loops with one thread and with several workers, and checks that
  every result has the same bits (see [docs/parallel.md](docs/parallel.md#times)). CI runs it at smaller sizes
  where there are threads, for information.
- `lw81.exe -build tests/tools/threads.lisp` runs both suites on a Lisp that CI
  doesn't cover, here LispWorks, whose multiprocessing it starts, and writes the
  report to `threads.log`.
- `sbcl --script tests/tools/strings.lisp` checks that every string and character
  stream the source makes can hold any character. LispWorks's hold only codes
  below 256 unless told otherwise. CI runs it on every Lisp.
- `sbcl --non-interactive --no-userinit --load tests/tools/examples.lisp`
  runs every example in `docs/`, each page in a fresh SBCL, and prints
  each one whose result differs from what the page shows.
- `sbcl --non-interactive --no-userinit --load tests/tools/exports.lisp`
  checks that every exported symbol is named on its layer's page in
  `docs/`, that `cl-photonic` re-exports exactly the layers' symbols, and
  that the table of the [stable surface](#stable-surface) names the symbols
  the `stable` suite tests.

[cl-falsify]: https://github.com/thephoeron/cl-falsify

## Platform Support

CI runs the test suite on GitHub Actions for every push and pull request
that changes Lisp code, a system definition or the CI itself, on Ubuntu
24.04 (x86-64), with each Lisp installed from its most recent binary
release. Only SBCL has to pass for a run to pass; every implementation's
result is shown. Results as of the CI runs of 2026-12-25 for 0.8.0 (each push
runs twice, once for the push and once for the pull request), with the suite of
the parallel system, which has 13 tests and 57 trials where there are threads
and 4 tests where there are none. LispWorks isn't in CI; its row is a run of 0.7.0 by hand
on Windows on 2026-12-24, and 0.8.0 hasn't been run on it:

| Implementation | Version | Result | Threads |
|----------------|---------|--------|---------|
| SBCL | 2.6.11 (sbcl.org binary release) | passes: 385 tests, 14003 trials | passes |
| Clozure CL | 1.14 (GitHub binary release) | passes: 385 tests, 14003 trials | passes |
| ECL | 21.2.1 (Ubuntu 24.04 package) | passes: 385 tests, 14003 trials | passes |
| ABCL | 1.10.0 (abcl.org binary release), on Java 25 | passes: 385 tests, 14003 trials | passes |
| Clasp | 3.0.1-432-g90f0ff882 (Clasp developers' nightly Ubuntu 24.04 package) | passes: 385 tests, 14003 trials | passes |
| CLISP | 2.49.93+ (Ubuntu 24.04 package, Git snapshot of 2021-06-28) | passes: 385 tests, 14003 trials | no: one thread, passes |
| CMUCL | 21f (common-lisp.net binary release) | passes: 385 tests, 14003 trials | no: one thread, passes |
| LispWorks | 8.1.2, Windows, by hand | 0.7.0 passes: 349 tests, 13151 trials | passes |

## About this library

cl-photonic, its pitch, survey and build plan (in [notes/](notes/)) were written by Claude
(Anthropic). "the Phoeron" Colin J.E. Lupton <thephoeron@protonmail.com>
chose the idea, made the design decisions recorded in the pitch and the
build plan, and maintains the project.

## License

MIT. See [LICENSE](LICENSE).
