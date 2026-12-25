# cl-photonic roadmap

This page plans cl-photonic from version 0.9 onward, and records what 0.2 to
0.8 settled. It covers what the library will compute next, how each new result
will be checked, and which vendors' processors it can model. The decisions
it records are Colin's, made from 2026-12-19 to 2026-12-25. Everything here
that depends on a vendor publishing something, or on a vendor's
permission, is listed under [Desiderata](#desiderata) as a hope, not as a
commitment.

## Where cl-photonic stands

Version 0.8.0 simulates linear optics exactly, with single photons, partly
distinguishable ones up to 13 by default, the light of a quantum-dot source or of heralded pairs, or
Gaussian light (squeezed, displaced and thermal), through networks that detectors
may choose mid-run, and through loops of fibre, where light can also be photon-subtracted. It models QuiX Quantum's and
Quandela's published processors, the shapes of ORCA's and the published components of PsiQuantum's, and has a stable device protocol with a
conformance suite. An optional system runs its long loops on threads. It drives
no real hardware.

- **Hardware:** presets for QuiX's 12-mode and 20-mode processors, the published
  envelope of Alquor 2.0 (8, 20 and 32 modes) and QuiX's control unit, for Quandela's Ascella,
  Altair, Belenos and MosaiQ-24, for PsiQuantum's pair source and components, and for the shapes of
  ORCA's PT-1 and PT-2. No other vendor.
- **Devices:** one protocol of generic functions, through which a device
  also says what it supports, and two implementations of it: the simulated
  device, with or without feed-forward, and the device of delay loops.
- **open-blackfire:** decision D4 puts the adapter on open-blackfire's side,
  so cl-photonic depends on neither open-blackfire nor protocol-phi. The
  adapter is open-blackfire's photonic back end, since its version 0.1.0.

## How every new result is checked

cl-photonic adds no formula on trust. Each new result is **derived** from
independent published work and **checked by brute force** on cases small
enough to compute another way. The derivation is written out on the
result's page in [docs/](docs/README.md), with its sources. This is
already how 0.1.0 works: Ryser's and Glynn's permanents are tested against
a naive permanent that sums over every permutation, on random complex
matrices of up to 8 rows. From 0.3.0 on, the brute-force checks are:

- **Photon-counting probabilities** of Gaussian states, against direct
  computation in the Fock basis, which for a lossless network is a finite
  sum with no truncation error, and for a lossy one is cut with a bound on
  what is left out;
- **threshold-detector (click) probabilities**, computed from vacuum
  probabilities by a finite formula and checked against sums of the
  number-resolving probabilities they stand for, since a click means one
  photon or more;
- **samples**, against the exact distribution by Pearson's χ² test, as the
  sampling layer already does;
- **fast kernels** (0.4.0), against the code they replaced, which the tests
  keep: bit for bit where the order of the sums was kept, and within a stated
  rounding bound where it changed; and **parallel kernels** (0.6.0), against
  the serial run of the same chunks, bit for bit.

The tests that make these comparisons use
[cl-falsify](https://github.com/thephoeron/cl-falsify), which treats each
test as an experiment. That suits a library that trusts a formula only as
far as brute force bears it out:

- **A stated claim.** Each test names, in its `:claim`, the prediction that
  could falsify it, for example that a hafnian-based probability matches the
  truncated-Fock computation within a stated rounding bound.
- **Drawn cases with recorded seeds.** `with-factors` draws the cases, such
  as mode counts, squeezing, displacement and loss. Every trial gets its
  own seed, derived from one run seed, so any trial replays on its own, on
  any implementation.
- **Honest verdicts.** A disagreement that replays the same way from its
  seed is *falsified*; one that doesn't is *flaky*; a test with no failures
  is *corroborated*, never proven. With `:max-failure-rate`, a test stays
  *inconclusive* until enough trials have passed to bound the rate of
  disagreement below the limit, by an exact Clopper–Pearson bound.
- **Cutting a failure down.** `reduce-trial` reduces a failing case by
  delta debugging, and the diagnosis log (`hypothesize`,
  `test-hypothesis`) records a hypothesis about the cause and tests it on
  new trials, so a disagreement between a derivation and the brute force
  gets investigated as data, not by guesswork.
- **Experiments over factors.** `defexperiment` runs a test at every point
  of a design and tests each listed factor, such as squeezing strength or
  mode count, for an effect on the outcome with Fisher's exact test,
  Holm-adjusted across factors. That shows whether a disagreement depends
  on where in the parameter space it is looked for.

cl-falsify has no goodness-of-fit test against a distribution, so
cl-photonic's tests keep their own Pearson χ² and Kolmogorov–Smirnov tests,
each checked against published critical values. cl-photonic's own
`tests/tools/deliberate-breaks.lisp` breaks the library on purpose, one way
at a time, and checks that the tests aimed at each break catch it; every
new check joins it, so it is shown able to fail. CI runs the suite on seven
Common Lisp implementations.

## Milestones

The order puts open-blackfire's adapter first, then squeezed and Gaussian
states, which Colin asked for as early as possible (D9), then serial speed,
then the next vendor, whose largest device needs that speed. Each release
starts with a draft pull request and a plan for Colin's approval, and Colin
merges and tags.

1. **0.2.0, a stable protocol for open-blackfire (built).** The README names
   the [stable surface](README.md#stable-surface): the 15 symbols the
   adapter calls and two that a device's author needs (D5). SemVer promises
   nothing below 1.0.0, so the README makes the promise itself: a change
   that breaks a stable symbol gets a new minor version and a line in the
   release notes. A separate system, `cl-photonic/conformance`, runs any
   `device` subclass through the same cl-falsify tests, so the simulated
   device and anything that implements the protocol later are
   [checked the same way](docs/conformance.md). A device says which
   operations it supports, whether it can be programmed to any unitary, and
   its photon and time limits, instead of only signalling
   `unsupported-operation` after the fact. Gate, met: open-blackfire
   0.1.3's photonic back end passes its own tests against it.
2. **0.3.0, squeezed and Gaussian states (D9) (built).** Two new layers.
   [Hafnians](docs/hafnians.md): hafnians and loop hafnians by Björklund's
   removal of pairs, extended to loops for this library, and by a sum over
   sign vectors. [Gaussian states](docs/gaussian.md): means and normally
   ordered moments, squeezing, displacement, thermal light and loss through
   the existing networks; photon-counting probabilities by loop hafnians;
   threshold-detector probabilities by a finite formula over vacuum
   probabilities; and exact sampling, mode by mode. Quadrature moments
   import and export a state, in the convention (q1, p1, q2, p2, ...),
   ħ = 1, with the vacuum's covariance the identity. A simulated device
   takes a Gaussian input, a new query `device-input-types` says which
   inputs a device takes, and the conformance suite checks devices that
   declare Gaussian input. The 0.2.0 surface is unchanged: `inject` and
   `make-sample-record` accept a Gaussian state as well, and
   `exact-distribution` signals `unsupported-operation` for Gaussian light
   on number-resolving detectors, whose patterns never end, pointing to
   `gaussian-distribution` with a photon cap. The kernels were not split
   into fixed chunks; that moves to 0.4.0 with the rest of the serial
   work. Serafini's book, the planned reference, was not available, so the
   conventions come from the papers in the table below.
3. **0.4.0, serial speed and determinism (built).** The serial half of the
   optimization path below. Partly distinguishable photons no longer cost a
   sum over all *N*! permutations: inclusion and exclusion over both of
   Tichy's permutations makes it a double sum over sign vectors, about
   *N* 4^*N* steps, in which lost photons are only more factors
   ([photons](docs/photons.md#how-it-is-computed)); the default limit went
   from 8 to 13. The sampler and the programming of a processor run on typed
   loops with the same results bit for bit. Every kernel adds its terms in
   fixed chunks along a fixed tree. [Random streams](docs/streams.md) with
   random access, Threefry-4x32-20 of the Random123 family, give each sample a
   substream of its own; `:random-state` accepts one, and CL-ISAAC or any other
   generator still fits `:uniform`. Exact scaling fixed the underflow that
   CLISP met. Incremental transfer matrices and a Cholesky solve were left out:
   they would change the drives' last digits, crosstalk breaks the incremental
   form, and typed loops alone made a step about nine times faster.
4. **0.5.0, Quandela presets and simulated devices (D6) (built).** A new layer,
   [photon sources](docs/sources.md), models a quantum dot's pulses: photons
   that overlap only partly, extra photons, loss, and the rule that keeps only
   the runs with enough photons. A device takes a source through `inject`, as it
   takes a Gaussian state. [Presets](docs/hardware.md#presets) give the chips of
   Ascella, Altair, Belenos and MosaiQ-24, and the sources of Ascella and
   Belenos; no source figures were found for the other two, so they have no
   default source. The figures come from papers more than from Scaleway's page,
   which gives sizes and gate fidelities but no source, loss or chip figure, and
   every unsourced one is marked as an assumption. The model is
   [compared with Ascella's published results](docs/ascella.md): the 4- and
   6-photon indistinguishability agree, the controlled-NOT doesn't quite, and
   the gap isn't explained. Gate, met: for Belenos's figures, extra photons
   included, samples of at least 12 detected photons in 0.02 s each, and any one
   such outcome's probability in 1.2 s, on SBCL. This page used to say that 0.4.0
   met the gate already. It left out the extra photons, which are in most of
   Belenos's 12-photon runs and put two photons in one input mode. The sampler
   now takes such inputs without a table, and one outcome takes a single sum
   that grows with the photons detected, not with those the source might have
   given. A whole table stays out of reach whatever the method: 12 photons in 24
   modes have 834,451,800 outcomes.
5. **0.6.0, structured parallelism (D7) (built).** An optional system,
   [`cl-photonic/parallel`](docs/parallel.md), built on lparallel, runs the
   library's long loops on threads inside `(with-workers (4) ...)`, and only
   there. Results have the same bits as on one thread. The core stays
   dependency-free and starts no thread, but it did change: its loops now hand out
   numbered tasks, through an internal layer, to whatever runner is there. Four
   threads on four cores made them 1.8 to 4 times faster on SBCL. lparallel loads
   on SBCL, Clozure CL, ECL, ABCL and Clasp; CLISP and CMUCL run the same code on
   one thread, with a warning. Approximate sampling past the photon limit, which this page
   had down for 0.6.0, was left out and has no release: it is a different
   kind of result and needs its own derivation and error bound.
6. **0.7.0, heralded sources and feed-forward (built).** Models for the parts of
   measurement-based machines, from the published literature: [pair
   sources](docs/heralding.md) with heralds, [networks](docs/adaptive.md) that change with what was read, six
   published circuits for [Bell and GHZ states and fusion](docs/entanglement.md), and a device with
   [feed-forward](docs/devices.md#feed-forward). Presets of QuiX's 12-mode chip and control unit and of
   PsiQuantum's pair source and components needed no vendor's permission, and two published
   experiments are [compared](docs/heralded-experiments.md) with the model. Colin
   moved it ahead of the time-bin release on 2026-12-23, for more support of
   QuiX and to bring some support of PsiQuantum forward. Presets of whole machines of
   this kind, QuiX's Carina and PsiQuantum's Omega, stay desiderata.
7. **0.8.0, a time-bin architecture (built).** [Processors built from delay
   loops](docs/time-bins.md), as in ORCA's PT Series and, on several waveguides, in TuringQ's chip,
   behind the same protocol. A loop unrolls to a network that the layers already ran, so what is new is the size and
   the settings: samples drawn as the light goes through, whose cost doesn't grow with the train, for photons, photon sources and
   any pure light in each bin, photon-subtracted light too; and the settings that make a given network, found exactly where the
   loops' lengths divide each other. On 2026-12-25 Colin chose to include photon-subtracted light, several waveguides, and presets of the
   published shapes of ORCA's PT-1 and PT-2. The model is [held to a published
   experiment](docs/time-bins.md#the-model-against-an-experiment), and the gap in visibility isn't explained by figures the paper gives.
   Gate, met: exact samples of 48 photons in 48 bins through loops of 1 and 2, with loss, in about 0.001 s each on SBCL, where 0.1 s
   was asked, and the sampler's whole law equal to the exact tables on every small case.
8. **0.9.0, constraint search (D11).** An optional system,
   `cl-photonic/search`, built on Screamer, for the hardware layer's search
   problems: mapping a circuit onto a processor with dead or weak phase
   shifters, choosing ancilla and heralding patterns for postselected gates,
   and assigning modes under connectivity limits. It is not for the numeric
   kernels or for fitting phases, which stay with the optimization path and
   Levenberg–Marquardt. Choice points are tried in a fixed order, so its
   results are deterministic, and the core stays dependency-free. Gate:
   Screamer loads and passes its own tests on the Lisps in CI; where it
   doesn't, the system says so and the core is unaffected.
9. **1.0.0, a frozen protocol.** Once the protocol has carried the
   open-blackfire adapter through the releases above without breaking
   changes.

## Desiderata

These would be welcome, and the plan leaves room for each, but none is
promised: each depends on a vendor publishing something or giving
permission.

- **Live drivers.** A live driver for a vendor's processors, each in its own
  ASDF system with its own HTTP and data-format libraries (D8), so the core
  keeps no dependencies. A QuiX Alquor 2.0 driver needs QuiX to publish its
  programming interface, or to allow an MIT-licensed driver written against
  it. A Quandela driver needs a circuit format that an independent
  MIT-licensed client may write: the cloud's job API is visible in
  Perceval's MIT-licensed source, but its circuits are protocol-buffer
  messages whose schema ships only in exqalibur, which is licensed
  CC BY-NC-ND 4.0. An ORCA driver needs an API description beyond CUDA-Q's.
  Colin decided to ask QuiX and Quandela for what their drivers need (D10).
- **More presets.** A preset for QuiX's Carina once figures are published, loss in
  ORCA's presets for each loop, switch and source once those are, and a preset of TuringQ's
  chip once its loops' lengths, layers and settings are.
- **PsiQuantum, beyond its published figures.** A preset or device for
  PsiQuantum's machines would need figures it hasn't published, or its
  cooperation.
- **A live driver tested by the conformance suite,** before 1.0.0 if one
  exists by then.

## Vendor support

Tiers: **preset** (a hardware model from published figures), **simulated
device** (a preset behind the device protocol) and **live driver** (the
protocol talking to real hardware). Quandela is the only vendor besides
QuiX whose processors cl-photonic models from published figures: papers
give figures per processor, though not for all of them, and it runs a public
cloud. No vendor
publishes a documented interface that a pure Lisp driver could use today.
The list names only vendors whose processors cl-photonic plans to model.
Continuous-variable and optimisation machines will be supported in separate
libraries, not planned yet. Figures were read on 2026-12-19 unless marked.

| Vendor | Hardware and published figures | Public access | Tier in 0.8.0 | Tier in reach without permission |
| --- | --- | --- | --- | --- |
| [QuiX Quantum](https://www.quixquantum.com/product/alquor-2) | Alquor 2.0: 8, 20 or 32 modes, insertion loss under 4 dB, average amplitude fidelity over 90 %, 1,000 phase shifters; the 12-mode and 20-mode papers' figures; a [control unit for feed-forward](docs/hardware.md#control-units) with 32 inputs, 32 outputs and about 150 ns, from a press release of June 2026. [Carina](https://tollbit.nextplatform.com/compute/2026/07/29/with-the-carina-system-quix-pushes-photonic-quantum-computing-forward/5280744), a measurement-based machine for DLR, has no published figures. | No API or SDK published. | Preset and simulated device, with feed-forward | The same. |
| [Quandela](https://www.scaleway.com/en/docs/quantum-computing/additional-content/quandela-qpus.md) | Ascella 6 photons in 12 modes, Altair 10 in 20, Belenos 12 in 24 (dual-rail), each with gate and readout fidelities, which are results of the whole machine, some of them after error mitigation (Scaleway, dated 2025-11-21, read again 2026-12-23). [MosaiQ-24](https://www.quandela.com/qpus/belenos/): 24 qubits, 48 modes. Quantum-dot sources, with figures in [papers](docs/hardware.md#sources) for Ascella and Belenos only. | Quandela Cloud, [Scaleway](https://www.scaleway.com/en/docs/quantum-computing/how-to/use-quandela-qpus/) and [OVHcloud](https://thequantuminsider.com/2026/04/17/ovhcloud-quandela-belenos-quantum-platform/), all through [Perceval](https://pypi.org/project/perceval-quandela/) (MIT, 1.3.2). | Preset and simulated device | The same. |
| [ORCA Computing](https://nvidia.github.io/cuda-quantum/latest/using/backends/hardware/photonic.html) | PT Series time-bin interferometers with fibre delay loops. [PT-1](https://arxiv.org/abs/2508.16297): 8 bins, up to 4 photons, two loops of one length, 14 settings. [PT-2](https://arxiv.org/abs/2611.13671): 48 bins, loops of 1 and 2, and [roughly 70 %](https://arxiv.org/abs/2508.21438) lost in the whole system at 16 bins, with a detector that resolves up to 6 photons. No loss of a loop, a switch or the source was found. Sources disagree on PT-2's light: [one](https://arxiv.org/abs/2605.30935) says photon-subtracted squeezed states, two with ORCA's authors describe single photons. | A REST server per installation, programmed as input state, loop lengths and beam-splitter angles. Systems are on-premises. | Presets of the two [shapes](docs/time-bins.md#orcas-processors) and simulated device, with either light | The same. |
| [Aegiq](https://thequantuminsider.com/2025/09/25/aegiq-commissions-photonic-quantum-computer-at-the-uks-nqcc/) | Artemis at the UK's NQCC, on a processor QuiX built in LioniX silicon nitride, with quantum-dot sources. Modes and qubits not published. | Remote circuits for NQCC users through [Lightworks](https://pypi.org/project/lightworks/) (Apache-2.0, 2.3.6). | None | A simulated device on the QuiX model, with its size as an assumption. |
| [TuringQ](https://finance.sina.com.cn/tech/2026-09-13/doc-inirscya7880220.shtml) (Shanghai) | Gen3, unveiled 2026-09-12: thin-film lithium niobate chips with space-time multiplexing, claimed to scale to 10,000 photons and 1,000,000 modes per chip; waveguide loss 0.03 dB/cm, component insertion loss under 0.1 dB, fibre-to-chip coupling 0.9 dB per facet. Checked by Gaussian boson sampling. Source in Chinese. The team's [preprint](https://arxiv.org/abs/2609.11922) describes four waveguides with two delay loops of different lengths, squeezed light at a 4 GHz clock and up to 11,059 clicks in a sample, but not the loops' lengths, layers or settings. [Gen2](https://eu.36kr.com/en/p/3656992648650888) has no published processor figures. | A "Liangqing" cloud platform is named, with no access details. [DeepQuantum](https://pypi.org/project/deepquantum/) (Apache-2.0, 4.5.0) simulates, with no hardware link named. | A machine of its kind, on several waveguides, behind a simulated device; no preset | The same. Its size is out of reach: four waveguides at 8 ticks took 1.1 s a sample by the Gaussian layer. |
| [PsiQuantum](https://psiquantum.com/omega) | Omega chipset: figures of [components](docs/hardware.md#psiquantum-components) only. Its fusion fidelity, 99.22 %, holds for runs whose photons were detected, so it leaves out loss. Detectors like those of its test chips had a median efficiency of 93.4 % and a mean of 88.9 %; the 98.9 % often quoted is the median of a next generation, whose mean was 96.2 %. | None. | Presets of its pair source and components, its published circuits, and type-II fusion | The same. A model of its whole fusion-based machine needs figures of its state generators and switches that weren't found. |

Startups with nothing on sale were not surveyed.

## Sources for squeezed and Gaussian states (D9)

0.3.0 was built from these sources only. Threshold-detector probabilities,
displaced-state probabilities, the loop extension of Björklund's algorithm
and the exact sampler are derived from them and checked by brute force, as
above. Affiliations are as printed on each work.

| Work | Authors and affiliations | Published | arXiv against published | Used for |
| --- | --- | --- | --- | --- |
| [On quantum field theory I](https://link.springer.com/doi/10.1007/BF02781659) | E. R. Caianiello | Nuovo Cimento 10, 1634–1652 (1953), DOI 10.1007/BF02781659 | No arXiv | Credited with introducing the hafnian (not confirmed from the paper itself) |
| [Counting perfect matchings as fast as Ryser](https://arxiv.org/abs/1107.4466) | Andreas Björklund, Lund University | SODA 2012, pages 914–921, DOI 10.1137/1.9781611973099.73 | v2 of 2011-10-14; not compared with the proceedings | The hafnian in O\*(2^(n/2)) time, by inclusion–exclusion like Ryser's permanent; extended to loop hafnians for this library and checked against exact enumeration |
| [Gaussian boson sampling](https://arxiv.org/abs/1612.01199) | Hamilton and Jex, Czech Technical University in Prague; Kruse, Sansoni, Barkhofen and Silberhorn, Paderborn University | Phys. Rev. Lett. 119, 170501 (2017), DOI 10.1103/PhysRevLett.119.170501 | v2 of 2017-04-20; not compared | Photon-number probabilities of zero-mean Gaussian states as hafnians; the starting point for click probabilities as sums of them |
| [A detailed study of Gaussian boson sampling](https://arxiv.org/abs/1801.07488) | Kruse, Hamilton, Sansoni, Barkhofen, Silberhorn and Jex, as above | Phys. Rev. A 100, 032326 (2019), DOI 10.1103/PhysRevA.100.032326 | Only v1, of 2018-01-23, over a year before publication; differences not checked | The full derivation, and in section III B displaced states, whose means bring in the loops |
| [Gaussian states in continuous variable quantum information](https://arxiv.org/abs/quant-ph/0503237) | Alessandro Ferraro, Stefano Olivares and Matteo G. A. Paris; the arXiv page prints no affiliation, and the abstract says the notes come from lectures at the Universities of Napoli and Milano | Bibliopolis, Naples (2005) | Only v1; the book was not compared | The squeeze's effect on the moments, and the threshold detector as a projection on the vacuum |
| [Continuous variable quantum information: Gaussian states and beyond](https://arxiv.org/abs/1401.4679) | Gerardo Adesso, Sammy Ragy and Antony R. Lee, University of Nottingham | Open Syst. Inf. Dyn. 21, 1440001 (2014), DOI 10.1142/S1230161214400010 | v3 of 2014-03-14; not compared | The quadrature convention |
| [Quantum continuous variables](https://www.routledge.com/Quantum-Continuous-Variables-A-Primer-of-Theoretical-Methods/Serafini/p/book/9781032169170) | Alessio Serafini, University College London | CRC Press, first edition 2017, second edition 2024, ISBN 978-1-032-16917-0 | Book | Planned as the reference (D9), but not available while 0.3.0 was built, so nothing in it was used |

Bulmer et al., "The boundary for quantum advantage in Gaussian boson
sampling" (Science Advances, 2022), was in this table as the source of the
loop-hafnian algorithms. It was dropped while 0.3.0 was planned: every one
of its algorithms starts from a formula it cites to earlier work by a company
this project does not draw on. Björklund's 2012 algorithm, which is
independent and grows as fast, was extended to loops instead.

The derivations each piece needs:

- **Threshold detectors:** a dark detector projects on the vacuum, so each
  click probability is a finite sum, by inclusion and exclusion, of vacuum
  probabilities of marginal states, with a bound on its rounding error. The
  sum of number-resolving probabilities, which never ends for Gaussian
  light, became the check.
- **Displaced states (loop hafnians):** the probability formula of Kruse et
  al., section III B, computed with Björklund's algorithm extended to loops.
- **Exact sampling:** mode by mode from exact marginal probabilities, by the
  chain rule, checked by χ² tests as the sampling layer already is.
- **Photon-subtracted states (as in ORCA's PT-2, by one source):** left out of 0.3.0, and
  built in 0.8.0 from Dakna et al. and Olson et al. ([time-bin processors](docs/time-bins.md#light-bin-by-bin)).

## Optimization path (0.4.0 and 0.6.0)

Threads come in an optional system that follows the patterns of McCool,
Reinders and Robison, [Structured Parallel
Programming](https://www.oreilly.com/library/view/structured-parallel-programming/9780124159938/)
(Morgan Kaufmann, 2012) (D7). The path is serial first: 0.4.0 made each
kernel lean and split its work into fixed chunks, and 0.6.0 runs those
chunks in parallel without changing a single result.
[Threads](docs/parallel.md) has the argument and the times.

- **Work and span first:** for each kernel, state its total work and its
  longest chain of dependent steps before parallelising it. A kernel that is
  one long chain gets no threads.
- **Serial speed first:** remove allocation, boxed complex arithmetic and
  needless copying from the hot loops, and keep the structure-of-arrays
  layout (separate real and imaginary parts) that the permanents layer
  already uses.
- **Fuse map and reduce,** so no intermediate arrays are built between them.
- **Deterministic results:** the chunks are fixed by the problem's size,
  never by the number of threads. Partial results are combined in chunk
  order along a fixed tree, and random numbers come from a counter-based
  stream keyed by the seed and the task's index, so one worker and
  sixty-four give the same bits on one Lisp and machine type. Between Lisps
  the arithmetic of the kernels agrees in CI, but that is not promised: a
  compiler that fuses a multiplication and an addition would break it, and
  `log`, `sin` and `cos` already differ in their last digits.
- **Optional parallelism:** every kernel runs correctly with one worker, so
  the core library is the one-worker case of the parallel system.
- **Grain size:** a chunk must be large enough to repay its scheduling;
  below a measured threshold, kernels stay serial.

| Hot spot | Before 0.4.0, on SBCL | In 0.4.0 | In 0.6.0 |
| --- | --- | --- | --- |
| Permanents (Ryser, Glynn) | About n·2ⁿ steps; about a second for 25 photons by Glynn | Fixed chunks of 2¹² terms, each starting from sums computed directly; exact scaling, at no measurable cost | Map over chunks fused with a reduce of partial sums, in chunk order |
| Partly distinguishable photons | About N!·N·2ᴺ; 1.3 s for 8 photons, 14 s for 9 | About N·4ᴺ, by a double sum over sign vectors: 1.3 ms for 8 photons, 0.07 s for 12 | Map over blocks of sign vectors with a fused reduce |
| Whole output distributions | One permanent, or one Gram-weighted sum, per output pattern | Unchanged. Patterns can share work: N. Heurtel et al., Comput. Phys. Commun. 291, 108848 (2023), build a full table in about N steps a pattern (arXiv v2 read, published text not compared). Left until a vendor's table needs it | Map over patterns, gathered in pattern order |
| Clifford and Clifford sampling | About N·2ᴺ per sample; 2.4 s for 20 photons | Typed loops, bit for bit the same; 0.35 s for 20 photons | Map over samples, each with its own substream; map-reduce over the minors' chunks when the samples are fewer than the workers |
| Programming a processor (Levenberg–Marquardt) | One transfer matrix per element per iteration for a forward-difference Jacobian, then JᵀJ and a damped solve; 2.9 s an iteration for 20 modes | Typed loops, bit for bit the same; 0.33 s | Map over Jacobian columns, and over the rows of JᵀJ. The tiled reduce planned here would have regrouped each entry's sum and changed its last digits. The solve stays serial, which holds the gain on four cores to about 2 |
| Hafnians and loop hafnians (0.3.0) | 0.06 s for 20 indices by pairs | Fixed chunks, one workspace a chunk, exact scaling; 0.03 s | Map-reduce, as for permanents |
| Mesh decomposition | About N³ steps, one chain of nullings | Nothing needed | None: the span is the whole chain |
| Report sweeps | One independent computation per point | Nothing needed | Map over points, kept in point order |

`tests/tools/timing.lisp` times the kernels on every Lisp, from the same random
streams, and CI runs it for information. `tests/tools/workers.lisp` times the
loops with several numbers of workers, checked bit for bit against one thread.

`cl-photonic/parallel` uses [lparallel](https://github.com/sharplispers/lparallel)
(2.8.4, both as in Quicklisp, from 2016, and its later sources; BSD), with cl-photonic itself fixing the chunks and the order of
every reduction, so results never depend on lparallel's scheduling. Neither
lparallel nor bordeaux-threads enters the core.

## README limits as roadmap items

| Limit | Roadmap item | Release |
| --- | --- | --- |
| Exact permanents only; 25 photons at most | Permanents in chunks since 0.4.0, on threads since 0.6.0; the default limit stays. Opt-in approximate sampling past the limit, labelled as such, is an idea without a release | none |
| Partly distinguishable photons: 8 at most | Done: 13 by default, by a faster method, so Belenos's 12 fit | 0.4.0 |
| Clifford and Clifford's sampler needs one photon per input mode | Done: it doesn't. The algorithm holds for photons that share a mode in identical or orthogonal states ([proof](docs/sampling.md#exact-boson-sampling)); only a partly overlapping pair in one mode needs the exact fallback, which stays | 0.5.0 |
| One thread | Done: the optional [parallel system](docs/parallel.md), where the Lisp has threads | 0.6.0 |
| No live device | See [Desiderata](#desiderata) | none promised |
| A loop processor's 48 photons in 48 bins refused, 24 at 8.6 s a sample | Done: sampled as the light goes through, in about a millisecond | 0.8.0 |
| CLISP and ABCL underflow in Gram-weighted permanents | Done: the kernels scale their input exactly, so no product comes near the smallest double-float | 0.4.0 |
| Generic hardware model, not the vendors' own calibration | Stays: vendors don't publish calibration. Presets keep marking each assumption | none |

## Decisions

Numbering continues from the build plan's D1 to D4. Colin made all seven on
2026-12-19, and settled D5's list on 2026-12-22.

| Decision | Options | Decided |
| --- | --- | --- |
| **D5, the stable surface** | The full list the adapter might use, or only what the adapter calls | Trim it to what the adapter calls once it exists, and add the conformance suite either way. The adapter calls 15 symbols; `make-sample-record` and `unsupported-operation` join them for device authors |
| **D6, the next vendor** | Quandela, ORCA, Aegiq or TuringQ | Quandela, the only one with published figures per processor and public access |
| **D7, threads** | An optional system on bordeaux-threads; per-Lisp code behind reader conditionals; or stay single-threaded | An optional system following Structured Parallel Programming's patterns, built on lparallel |
| **D8, drivers' dependencies** | Each driver in its own ASDF system, or everything in the core | One system per driver; the core stays dependency-free, as D2 decided |
| **D9, squeezed and Gaussian states** | Build them, or leave squeezed-light devices out | Build them as early as possible, in 0.3.0, from independent derivations checked by brute force, with Serafini's book as the reference |
| **D10, vendor interfaces** | Wait for publication, or ask | Ask QuiX for the Alquor 2.0 interface and Quandela for a public circuit schema; until an answer allows a driver, drivers stay desiderata |
| **D11, constraint search** | Write search by hand, use Screamer in an optional system, or leave it out | Screamer in an optional system, `cl-photonic/search`, for the hardware layer's search problems only |

## Not verified

- **A real device's time limit:** no simulated device declares one, so
  `device-time-limit` and the conformance test of it have met only test
  devices.
- **Quandela's circuit format:** read in Perceval's source only. Whether the
  cloud accepts anything but protocol-buffer circuits is unknown.
- **Quandela's Canopus:** Quandela's cloud page and 2026 catalogue list it, with
  24 photons in 48 modes, and it isn't out yet: the catalogue says mid-2026 and
  the cloud page, read on 2026-12-23, early 2027. No preset.
- **Scaleway's Quandela figures:** dated 2025-11-21; they may be
  out of date.
- **Belenos's source figures:** from papers by users who quote the platform's
  own readings, in arXiv versions without a journal reference. Whether its
  visibility is raw or corrected isn't said; the preset takes it as raw.
- **Altair's and MosaiQ-24's sources:** no figure was found on Scaleway's
  Quandela pages or on Quandela's site. Some may be published elsewhere.
- **Ascella's controlled-NOT:** measured about three standard errors above the
  model, unexplained.
- **The 0.5.0 papers:** no published text was compared with its arXiv version,
  except for the figures of Maring et al. that [the comparison](docs/ascella.md#sources)
  names. Whether the sampler's proof for several photons in one mode is new wasn't
  looked into.
- **ORCA's PT-2:** which light it samples, on which the sources disagree; whether its switches have
  phases, since the published examples set angles only; and its loss at another size than 16 bins. The papers read
  are preprints without a journal reference on their arXiv pages.
- **The exact settings of delay loops:** the method follows arXiv:2612.35526 v1 of 2026-12-21, which
  hasn't been peer reviewed. [What was checked](docs/time-bins.md#how-the-exact-method-works-and-what-was-checked) by
  brute force is on the page.
- **The 0.8.0 papers:** no published text was compared with its arXiv version. The published page of the one-loop
  experiment didn't open.
- **Aegiq's Artemis:** size not published.
- **PsiQuantum's figures:** from its Nature paper, read on 2026-12-23 and compared with
  arXiv:2404.17570, but without its supplement. That its design is fusion-based is said there and in
  Bartolucci et al., *Nature Communications* 14, 912 (2023).
- **QuiX's control unit:** its figures come from a press release, as a news site
  reproduced it. Its Dedalo and Carina pages give no figures to model; Carina's white paper, behind a contact form, wasn't read.
- **The heralded GHZ state's fidelity:** the model gives 0.68 to 0.83 where 0.573 ± 0.024 was measured,
  unexplained. That the experiment ran on QuiX's 12-mode chip is taken from the paper it cites for its processor.
- **The 0.7.0 papers:** no published text was compared with its arXiv version, except *Nature*'s.
- **QuiX's 20-mode paper:** taken from [docs/hardware.md](docs/hardware.md),
  checked on 2026-12-18.
- **The 0.3.0 sources:** authors, affiliations, venues and versions were read
  on each arXiv page, its ar5iv rendering or the publisher's page. No arXiv
  version was compared with its published text. That Caianiello introduced
  the hafnian is not confirmed from the paper.
- **Serafini's conventions:** the book was not read, so whether it orders the
  quadratures and normalises the covariance as 0.3.0 does is unknown.
- **The loop extension of Björklund's algorithm:** derived for this library
  and checked against exact enumeration of matchings up to 11 indices, with
  and without loops; not proved beyond that.
- **The click-probability rounding bound:** an estimate checked against the
  brute force, not a proof.
- **LispWorks:** not in CI, which covers seven other Lisps. Both suites passed on
  8.1.2 for Windows, run by hand with `tests/tools/threads.lisp` on 2026-12-23 for 0.6.0 and on 2026-12-24 for 0.7.0; not
  on another platform or with the 2016 release of lparallel.
- **ECL's crash:** 8 of 1110 fresh ECLs crashed when their first workers started
  together. Starting one alone first avoids it; the cause isn't known.
- **TuringQ's figures:** from a Chinese-language news report of the Gen3
  launch, not from TuringQ's own pages, and from the team's preprint, which calls the chip Zhiyuan 3.0. That
  the two are the same is an inference from their equal photon count.
- **The vendor survey:** searches were in English, apart from one
  Chinese-language report; vendors known only in other languages may be
  missing.
- **Structured Parallel Programming:** the principles above come from its
  table of contents, not its text.
- **Gains from threads:** measured on virtual cores of shared machines, four at
  most, and lower on GitHub's than here. How they grow with more cores is unknown.
- **Interrupting a parallel computation:** no test does it.
- **Threefry's paper** (Salmon et al., SC11) was not read; its constants and
  test vectors come from the authors' Random123 source.
- **Other machine types:** CI and every measurement ran on x86-64.
- **Screamer on the seven Lisps:** the Quicklisp release of 2026-11-29
  (Screamer 5.1.3, core 5.2.2) was read as text only; it was not loaded or
  tested on any Lisp for this roadmap. Its code transformation has few
  implementation-specific branches, but whether it works on ECL, ABCL,
  Clasp, CLISP and CMUCL is unknown until 0.9.0 tests it.
- **lparallel:** whether `preduce` combines in a fixed order wasn't checked,
  which is why cl-photonic fixes the order itself and doesn't use it. Its GitHub
  repository has changed since the Quicklisp release under the same version number;
  the release and commit 0cb11aa of 2026-04-26 were tested. The latter doesn't load
  on ABCL, and can hang on Clasp, whose compare-and-swap on vectors loses updates.
  Whether bordeaux-threads could be made to load on CMUCL wasn't looked into.

## Sources

Read on 2026-12-19 unless marked. The papers for 0.3.0 are in their own
table above.

- [QuiX Quantum, Alquor 2.0](https://www.quixquantum.com/product/alquor-2)
- [The Next Platform, QuiX's Carina system](https://tollbit.nextplatform.com/compute/2026/07/29/with-the-carina-system-quix-pushes-photonic-quantum-computing-forward/5280744) (2026-07-29)
- [The Quantum Insider, Aegiq at the NQCC](https://thequantuminsider.com/2025/09/25/aegiq-commissions-photonic-quantum-computer-at-the-uks-nqcc/) (2025-09-25)
- [Lightworks on PyPI](https://pypi.org/project/lightworks/)
- [Scaleway, Quandela QPUs](https://www.scaleway.com/en/docs/quantum-computing/additional-content/quandela-qpus.md) and [using Quandela QPUs](https://www.scaleway.com/en/docs/quantum-computing/how-to/use-quandela-qpus/)
- [Quandela, MosaiQ and Belenos](https://www.quandela.com/qpus/belenos/)
- [The Quantum Insider, OVHcloud adds Belenos](https://thequantuminsider.com/2026/04/17/ovhcloud-quandela-belenos-quantum-platform/) (2026-04-17)
- [Perceval on PyPI](https://pypi.org/project/perceval-quandela/) and its source at [github.com/Quandela/Perceval](https://github.com/Quandela/Perceval) (1.3.2)
- [exqalibur on PyPI](https://pypi.org/project/exqalibur/)
- [CUDA-Q, photonic hardware back ends](https://nvidia.github.io/cuda-quantum/latest/using/backends/hardware/photonic.html)
- [Park, Stepney and D'Amico, Benchmarking the ORCA PT-2 Boson Sampler, arXiv:2605.30935 v2](https://arxiv.org/abs/2605.30935)
- [PsiQuantum, Omega](https://psiquantum.com/omega)
- [Sina Finance, TuringQ Gen3](https://finance.sina.com.cn/tech/2026-09-13/doc-inirscya7880220.shtml) (2026-09-13, in Chinese) and [36Kr, TuringQ](https://eu.36kr.com/en/p/3656992648650888) (2026-01-27)
- [DeepQuantum on PyPI](https://pypi.org/project/deepquantum/)
- [McCool, Reinders and Robison, Structured Parallel Programming](https://www.oreilly.com/library/view/structured-parallel-programming/9780124159938/) (Morgan Kaufmann, 2012, ISBN 978-0-12-415993-8; table of contents only)
- [lparallel Reference Manual on Quickref](https://quickref.common-lisp.net/lparallel.html) and [lparallel on GitHub](https://github.com/sharplispers/lparallel)
- [cl-falsify's README](https://github.com/thephoeron/cl-falsify) (at commit 760210f, 2026-12-15)
- Screamer's Quicklisp release of 2026-11-29 (`screamer-20261129-git`): its
  `screamer.asd`, README, CHANGELOG and LICENSE (MIT, one-clause, from Siskind
  and McAllester; maintained by Swapneil Singh; depends on alexandria,
  serapeum, trivia and iterate)
- cl-photonic's own `src/` and `tests/`, and the timing tables in [docs/](docs/README.md)
- The papers of 0.7.0 are listed with [entangled states](docs/entanglement.md#sources),
  [adaptive networks](docs/adaptive.md#sources) and [the two experiments](docs/heralded-experiments.md#sources)
- The papers of 0.8.0, ORCA's and TuringQ's among them, are listed with
  [time-bin processors](docs/time-bins.md#sources)
- The papers behind the Quandela presets are listed with the
  [hardware layer](docs/hardware.md#sources), and those behind the source model
  with the [sources layer](docs/sources.md#sources)

## About this roadmap

This roadmap was written by Claude (Anthropic), from a plan Colin approved.
"the Phoeron" Colin J.E. Lupton made the decisions D5 to D11 and maintains
cl-photonic.
