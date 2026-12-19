# cl-photonic roadmap

This page plans cl-photonic from version 0.2 onward. It covers what the
library will compute next, how each new result will be checked, and which
vendors' processors it can model. The decisions it records are Colin's,
made on 2026-12-19. Everything here that depends on a vendor publishing
something, or on a vendor's permission, is listed under
[Desiderata](#desiderata) as a hope, not as a commitment.

## Where cl-photonic stands

Version 0.1.0, released on 2026-12-18, simulates linear optics exactly and
models QuiX Quantum's published processors. It drives no real hardware.

- **Hardware:** presets for QuiX's 20-mode processor and for the published
  envelope of Alquor 2.0 (8, 20 and 32 modes). No other vendor.
- **Devices:** one protocol of generic functions and one implementation of
  it, the simulated device.
- **open-blackfire:** decision D4 puts the adapter on open-blackfire's side,
  so cl-photonic depends on neither open-blackfire nor protocol-phi.

## How every new result is checked

cl-photonic adds no formula on trust. Each new result is **derived** from
independent published work and **checked by brute force** on cases small
enough to compute another way. The derivation is written out on the
result's page in [docs/](docs/README.md), with its sources. This is
already how 0.1.0 works: Ryser's and Glynn's permanents are tested against
a naive permanent that sums over every permutation, on random complex
matrices of up to 8 rows. From 0.3.0 on, the brute-force checks are:

- **Photon-counting probabilities** of Gaussian states, against direct
  computation in a truncated Fock basis;
- **threshold-detector (click) probabilities**, against sums of the
  number-resolving probabilities they stand for, since a click means one
  photon or more;
- **samples**, against the exact distribution by Pearson's χ² test, as the
  sampling layer already does;
- **fast kernels** (0.4.0) and **parallel kernels** (0.6.0), against the
  serial code they replace, bit for bit.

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

1. **0.2.0, a stable protocol for open-blackfire.** Name the stable surface
   in the README, trimmed to what the adapter calls (D5), so a change to it
   is a breaking change by SemVer. Export a protocol conformance suite:
   cl-falsify tests that any `device` subclass can be run through, so the
   simulated device and anything that implements the protocol later are
   checked the same way. Give the protocol a way to say what a device
   supports (modes, detection, whether it can program a full unitary, its
   photon and time limits) instead of only signalling
   `unsupported-operation` after the fact. Gate: the adapter in
   open-blackfire runs against it.
2. **0.3.0, squeezed and Gaussian states (D9).** A new layer of Gaussian
   states: covariance matrices and means, squeezing, displacement, and
   thermal noise and loss as Gaussian channels, through the existing
   interferometers. Photon-counting probabilities by hafnians and loop
   hafnians, written in fixed chunks from the start; probabilities for
   threshold detectors; exact sampling; and homodyne measurement. The device
   protocol gains a Gaussian input without changing the 0.2.0 surface.
   Threshold-detector probabilities, displaced-state probabilities and the
   exact sampler are derived from the independent sources below, and each
   gets the brute-force checks above. Serafini's book is the reference for
   Gaussian states.
3. **0.4.0, serial speed and determinism.** The serial half of the
   optimization path below: measure first, remove allocation and generic
   arithmetic from the hot loops, look for a faster method for partly
   distinguishable photons, split each kernel into fixed chunks, add
   counter-based random streams, and fix the CLISP and ABCL underflow.
   Results stay reproducible bit for bit, and every faster kernel is checked
   against the one it replaces.
4. **0.5.0, Quandela presets and simulated devices (D6).** Ascella, Altair
   and Belenos from Scaleway's published figures, MosaiQ-24 from Quandela's,
   and a quantum-dot source model (imperfect indistinguishability and
   multi-photon emission). Every unsourced figure is marked as an
   assumption, as the QuiX presets do. Gate: Belenos's 12 photons exceed the
   distinguishability limit of 8, which is why this follows 0.4.0.
5. **0.6.0, structured parallelism (D7).** An optional system,
   `cl-photonic/parallel`, built on lparallel, that runs the chunked kernels
   of 0.3.0 and 0.4.0 where the Lisp has threads. The core stays
   dependency-free and single-threaded, and gives the same results with or
   without it.
6. **0.7.0, a time-bin architecture.** Processors built from fibre delay
   loops, as in ORCA's PT Series, behind the same protocol. With 0.3.0's
   states this covers squeezed as well as single-photon input. It ships as a
   generic model; a vendor preset is a desideratum.
7. **0.8.0, heralded sources and feed-forward.** Models for
   measurement-based machines, and, with 0.3.0's homodyne measurement, for
   continuous-variable machines with time-domain multiplexing, built from
   the published literature. Vendor presets for such machines are
   desiderata.
8. **1.0.0, a frozen protocol.** Once the protocol has carried the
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
- **More presets.** A preset for QuiX's Carina once figures are published,
  for ORCA's loops once enough loop figures are, and for continuous-variable
  machines once theirs are.
- **A live driver tested by the conformance suite,** before 1.0.0 if one
  exists by then.

## Vendor support

Tiers: **preset** (a hardware model from published figures), **simulated
device** (a preset behind the device protocol) and **live driver** (the
protocol talking to real hardware). Quandela is the only vendor besides
QuiX whose processors cl-photonic can model from published figures next:
it publishes figures per processor and runs a public cloud. No vendor
publishes a documented interface that a pure Lisp driver could use today.
Figures were read on 2026-12-19 unless marked.

| Vendor | Hardware and published figures | Public access | Tier in 0.1.0 | Tier in reach without permission |
| --- | --- | --- | --- | --- |
| [QuiX Quantum](https://www.quixquantum.com/product/alquor-2) | Alquor 2.0: 8, 20 or 32 modes, insertion loss under 4 dB, average amplitude fidelity over 90 %, 1,000 phase shifters; the 20-mode paper's figures. [Carina](https://tollbit.nextplatform.com/compute/2026/07/29/with-the-carina-system-quix-pushes-photonic-quantum-computing-forward/5280744), a measurement-based machine for DLR, has no published figures. | No API or SDK published. | Preset and simulated device | The same. |
| [Quandela](https://www.scaleway.com/en/docs/quantum-computing/additional-content/quandela-qpus.md) | Ascella 6 photons in 12 modes, Altair 10 in 20, Belenos 12 in 24 (dual-rail), each with gate and readout fidelities (Scaleway, validated 2025-11-21). [MosaiQ-24](https://www.quandela.com/qpus/belenos/): 24 qubits, 48 modes. Quantum-dot sources. | Quandela Cloud, [Scaleway](https://www.scaleway.com/en/docs/quantum-computing/how-to/use-quandela-qpus/) and [OVHcloud](https://thequantuminsider.com/2026/04/17/ovhcloud-quandela-belenos-quantum-platform/), all through [Perceval](https://pypi.org/project/perceval-quandela/) (MIT, 1.3.2). | None | Preset and simulated device (0.5.0). |
| [ORCA Computing](https://nvidia.github.io/cuda-quantum/latest/using/backends/hardware/photonic.html) | PT Series time-bin interferometers with one or two fibre delay loops. [PT-2](https://arxiv.org/abs/2605.30935) samples photon-subtracted squeezed states with a photon-number-resolving detector. | A REST server per installation, programmed as input state, loop lengths and beam-splitter angles. Systems are on-premises. | None | A generic time-bin model (0.7.0) with 0.3.0's states. |
| [Aegiq](https://thequantuminsider.com/2025/09/25/aegiq-commissions-photonic-quantum-computer-at-the-uks-nqcc/) | Artemis at the UK's NQCC, on a processor QuiX built in LioniX silicon nitride, with quantum-dot sources. Modes and qubits not published. | Remote circuits for NQCC users through [Lightworks](https://pypi.org/project/lightworks/) (Apache-2.0, 2.3.6). | None | A simulated device on the QuiX model, with its size as an assumption. |
| [PsiQuantum](https://psiquantum.com/omega) | Omega chipset: component figures only (fusion fidelity 99.22 %, detector efficiency about 99 %, and others). | None. | None | Component figures at most, as a reference for loss and fidelity settings. |
| Quantum Computing Inc | Dirac-3, a photonic optimisation machine. | Its own cloud. | None | Out of scope: not a programmable linear-optical interferometer. |

Startups with nothing on sale were not surveyed.

### Vendors in Asia

None of the Asian vendors found publishes per-processor figures for a
programmable single-photon interferometer. Four of the five build
continuous-variable or optimisation machines, outside cl-photonic's current
model, and TuringQ checks its newest machine by Gaussian boson sampling.

| Vendor | Hardware and published figures | Public access | Tier in 0.1.0 | Tier in reach without permission |
| --- | --- | --- | --- | --- |
| [TuringQ](https://finance.sina.com.cn/tech/2026-09-13/doc-inirscya7880220.shtml) (Shanghai) | Gen3, unveiled 2026-09-12: thin-film lithium niobate chips with space-time multiplexing, claimed to scale to 10,000 photons and 1,000,000 modes per chip; waveguide loss 0.03 dB/cm, component insertion loss under 0.1 dB, fibre-to-chip coupling 0.9 dB per facet. Checked by Gaussian boson sampling. Source in Chinese. [Gen2](https://eu.36kr.com/en/p/3656992648650888) has no published processor figures. | A "Liangqing" cloud platform is named, with no access details. [DeepQuantum](https://pypi.org/project/deepquantum/) (Apache-2.0, 4.5.0) simulates, with no hardware link named. | None | Its loss figures could inform a generic preset; its Gaussian boson sampling needs 0.3.0. |
| [OptQC](https://www.aist.go.jp/aist_e/news/au20260722.html) (Tokyo) | MoQuren, a room-temperature optical machine at AIST's G-QuAT since July 2026. No figures published. | Part of AIST's ABCI-Q; a developer SDK is planned. | None | Outside the current model (continuous-variable, by secondary sources). |
| [RIKEN and NTT](https://thequantuminsider.com/2024/11/11/riken-ntt-and-amplify-inc-introduce-general-purpose-quantum-computer/) | A continuous-variable, measurement-based machine with time-domain multiplexing: about 8 dB of squeezing, a 100 MHz clock, about 100 inputs (November 2024). | For joint-research partners. [MQC3](https://github.com/genphys/mqc3) (MIT) is an SDK for such machines. | None | 0.3.0's squeezed states and homodyne measurement, with 0.8.0's feed-forward. |
| [QBoson](https://www.tmtpost.com/7566253.html) (Beijing) | Coherent photonic machines of 100 and 550 qubits (May 2025). | The Wuyue cloud platform and the Kaiwu SDK. | None | Out of scope: an optimisation machine. |
| [Quanfluence](https://thequantuminsider.com/2026/10/07/quanfluence-10-million-photonic-quantum-computer/) (India) | A photonic Ising machine on sale; quantum processors targeted for 2027. | None described. | None | Out of scope for now. |

No photonic computer maker turned up in Korea, Singapore or Taiwan, in
English-language searches only.

## Sources for squeezed and Gaussian states (D9)

0.3.0 is built from these sources only. Threshold-detector probabilities,
displaced-state probabilities and the exact sampler are derived from them
and checked by brute force, as above. Affiliations are as printed on each
work.

| Work | Authors and affiliations | Published | arXiv against published | Used for |
| --- | --- | --- | --- | --- |
| [On quantum field theory I](https://link.springer.com/doi/10.1007/BF02781659) | E. R. Caianiello | Nuovo Cimento 10, 1634–1652 (1953), DOI 10.1007/BF02781659 | No arXiv | Credited with introducing the hafnian (not confirmed from the paper itself) |
| [Counting perfect matchings as fast as Ryser](https://arxiv.org/abs/1107.4466) | Andreas Björklund, Lund University | SODA 2012, pages 914–921, DOI 10.1137/1.9781611973099.73 | v2 of 2011-10-14; not compared with the proceedings | The hafnian in O\*(2^(n/2)) time, by inclusion–exclusion like Ryser's permanent |
| [Gaussian boson sampling](https://arxiv.org/abs/1612.01199) | Hamilton and Jex, Czech Technical University in Prague; Kruse, Sansoni, Barkhofen and Silberhorn, Paderborn University | Phys. Rev. Lett. 119, 170501 (2017), DOI 10.1103/PhysRevLett.119.170501 | v2 of 2017-04-20; not compared | Photon-number probabilities of zero-mean Gaussian states as hafnians; the starting point for click probabilities as sums of them |
| [A detailed study of Gaussian boson sampling](https://arxiv.org/abs/1801.07488) | Kruse, Hamilton, Sansoni, Barkhofen, Silberhorn and Jex, as above | Phys. Rev. A 100, 032326 (2019), DOI 10.1103/PhysRevA.100.032326 | Only v1, of 2018-01-23, over a year before publication; differences not checked | The full derivation |
| [The boundary for quantum advantage in Gaussian boson sampling](https://arxiv.org/abs/2108.01622) | Bulmer, Chadwick, Jones and Laing, Bristol; Bell, Patel and Walmsley, Imperial College; Moise, Rigazzi, Thorbecke, Haus and Van Vaerenbergh, Hewlett Packard Enterprise | Science Advances (2022), DOI 10.1126/sciadv.abl9236 | Only v1, of 2021-08-03; not compared | Its loop-hafnian algorithms only |
| [Quantum continuous variables](https://www.routledge.com/Quantum-Continuous-Variables-A-Primer-of-Theoretical-Methods/Serafini/p/book/9781032169170) | Alessio Serafini, University College London | CRC Press, first edition 2017, second edition 2024, ISBN 978-1-032-16917-0 | Book | The reference for Gaussian states, symplectic methods, displacement and measurement |

The derivations each piece needs:

- **Threshold detectors:** a click means one photon or more, so each click
  probability is a sum of number-resolving probabilities, derived from
  Hamilton et al.
- **Displaced states (loop hafnians):** the probability formula derived from
  Serafini's methods, computed with Bulmer et al.'s loop-hafnian algorithms.
- **Exact sampling:** mode by mode from exact marginal probabilities, by the
  chain rule, checked by χ² tests as the sampling layer already is.
- **Photon-subtracted states (as in ORCA's PT-2):** no source chosen yet.

## Optimization path (0.4.0 and 0.6.0)

Threads come in an optional system that follows the patterns of McCool,
Reinders and Robison, [Structured Parallel
Programming](https://www.oreilly.com/library/view/structured-parallel-programming/9780124159938/)
(Morgan Kaufmann, 2012) (D7). The path is serial first: 0.4.0 makes each
kernel lean and splits its work into fixed chunks, and 0.6.0 runs those
chunks in parallel without changing a single result.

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
  sixty-four give the same bits. This is also what lets the bit-for-bit
  checks above hold on every Lisp.
- **Optional parallelism:** every kernel runs correctly with one worker, so
  the core library is the one-worker case of the parallel system.
- **Grain size:** a chunk must be large enough to repay its scheduling;
  below a measured threshold, kernels stay serial.

| Hot spot | Work in 0.1.0 | Serial first (0.4.0) | Pattern (0.6.0) |
| --- | --- | --- | --- |
| Permanents (Ryser, Glynn) | About n·2ⁿ steps; 1.5 s for 25 photons by Glynn on SBCL | Split the Gray-code range into fixed chunks, each starting from sums computed directly | Map over chunks fused with a reduce of partial sums, in chunk order |
| Partly distinguishable photons | About N!·N·2ᴺ; 1.3 s for 8 photons, 14 s for 9 | Generate permutations in place, use double-float parts, reuse buffers; look for a method below the full N! sum | Map over blocks of permutations with a fused reduce |
| Whole output distributions | One permanent, or one Gram-weighted sum, per output pattern | Check whether sub-permanents can be shared between patterns | Map over patterns, gathered in pattern order |
| Clifford and Clifford sampling | About N·2ᴺ per sample; 2.4 s for 20 photons | Each sample is a chain of photon steps; the minors within one step are independent | Map over samples, each with its own random stream; fork-join over the minors |
| Programming a processor (Levenberg–Marquardt) | One transfer matrix per element per iteration for a forward-difference Jacobian, then JᵀJ and a damped solve | Incremental transfer matrices where the mesh allows; tiled JᵀJ; Cholesky | Map over Jacobian columns; a tiled reduce for JᵀJ |
| Hafnians and loop hafnians (0.3.0) | New | Fixed chunks from the start | Map-reduce, as for permanents |
| Mesh decomposition | About N³ steps, one chain of nullings | Nothing needed | None: the span is the whole chain |
| Report sweeps | One independent computation per point | Nothing needed | Map over points, kept in point order |

Every row is timed by `tests/tools/timing.lisp`, with a column per worker
count, and checked bit for bit against one worker. The timing tool runs on
SBCL only today, since it seeds with `seed-random-state`; 0.4.0's
counter-based streams would let it run on every Lisp in CI.

`cl-photonic/parallel` uses [lparallel](https://github.com/sharplispers/lparallel)
(2.8.4, BSD), with cl-photonic itself fixing the chunks and the order of
every reduction, so results never depend on lparallel's scheduling. Neither
lparallel nor bordeaux-threads enters the core.

## README limits as roadmap items

| Limit in 0.1.0 | Roadmap item | Release |
| --- | --- | --- |
| Exact permanents only; 25 photons at most | Chunked permanents, run in parallel by the optional system; opt-in approximate sampling past the limit, labelled as such | 0.4.0 and 0.6.0 |
| Partly distinguishable photons: 8 at most | A faster method for partly distinguishable photons, so Belenos's 12 fit | 0.4.0 |
| Clifford and Clifford's sampler needs one photon per input mode | Unchanged unless a vendor's inputs need it; the exact fallback stays | none planned |
| One thread | The optional parallel system where the Lisp has threads | 0.6.0 |
| No live device | See [Desiderata](#desiderata) | none promised |
| CLISP and ABCL underflow in Gram-weighted permanents | Flush negligible products inside the Gram-weighted permanent too | 0.4.0 |
| Generic hardware model, not QuiX's own calibration | Stays: vendors don't publish calibration. Presets keep marking each assumption | none |

## Decisions

Numbering continues from the build plan's D1 to D4. Colin made all six on
2026-12-19.

| Decision | Options | Decided |
| --- | --- | --- |
| **D5, the stable surface** | The full list the adapter might use, or only what the adapter calls | Trim it to what the adapter calls once it exists, and add the conformance suite either way |
| **D6, the next vendor** | Quandela, ORCA, Aegiq or TuringQ | Quandela, the only one with published figures per processor and public access |
| **D7, threads** | An optional system on bordeaux-threads; per-Lisp code behind reader conditionals; or stay single-threaded | An optional system following Structured Parallel Programming's patterns, built on lparallel |
| **D8, drivers' dependencies** | Each driver in its own ASDF system, or everything in the core | One system per driver; the core stays dependency-free, as D2 decided |
| **D9, squeezed and Gaussian states** | Build them, or leave squeezed-light devices out | Build them as early as possible, in 0.3.0, from independent derivations checked by brute force, with Serafini's book as the reference |
| **D10, vendor interfaces** | Wait for publication, or ask | Ask QuiX for the Alquor 2.0 interface and Quandela for a public circuit schema; until an answer allows a driver, drivers stay desiderata |

## Not verified

- **open-blackfire's real needs:** the stable surface is to be trimmed to
  the adapter's calls once the adapter exists (D5).
- **Quandela's circuit format:** read in Perceval's source only. Whether the
  cloud accepts anything but protocol-buffer circuits is unknown.
- **Quandela's Canopus:** none of the pages read lists it.
- **Scaleway's Quandela figures:** last validated 2025-11-21; they may be
  out of date.
- **ORCA's PT-2:** the only paper read is arXiv:2605.30935 v2 (2026-06-01),
  with no journal reference or DOI, so there is no published version to
  compare. It gives no mode or photon counts.
- **Aegiq's Artemis:** size not published.
- **PsiQuantum's Omega:** figures from PsiQuantum's page; its Nature paper
  was not read or compared with arXiv.
- **QuiX's 20-mode paper:** taken from [docs/hardware.md](docs/hardware.md),
  checked on 2026-12-18.
- **The 0.3.0 sources:** authors, affiliations, venues and versions were read
  on each arXiv page, its ar5iv rendering or the publisher's page. No arXiv
  version was compared with its published text. That Caianiello introduced
  the hafnian is not confirmed from the paper.
- **TuringQ's figures:** from a Chinese-language news report of the Gen3
  launch, not from TuringQ's own pages.
- **OptQC's architecture:** AIST's page gives no figures;
  "continuous-variable with time-domain multiplexing" is from secondary
  sources.
- **MQC3's publisher:** the GitHub page read names no organisation, so tying
  it to RIKEN is an inference.
- **QBoson's figures:** from a May 2025 article.
- **Korea, Singapore and Taiwan:** no Korean- or Japanese-language sources
  were searched.
- **Structured Parallel Programming:** the principles above come from its
  table of contents, not its text.
- **Expected gains:** none measured; grain-size thresholds are unknown until
  0.4.0's measurements.
- **A method below N! for partly distinguishable photons:** none confirmed;
  0.4.0 searches for one.
- **lparallel:** whether `preduce` combines in a fixed order wasn't checked,
  which is why cl-photonic fixes the order itself. Not confirmed on ECL,
  Clasp, CLISP or CMUCL.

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
- [AIST, OptQC's MoQuren at G-QuAT](https://www.aist.go.jp/aist_e/news/au20260722.html) (2026-07-22)
- [The Quantum Insider, RIKEN and NTT's optical quantum computer](https://thequantuminsider.com/2024/11/11/riken-ntt-and-amplify-inc-introduce-general-purpose-quantum-computer/) (2024-11-11)
- [MQC3 on GitHub](https://github.com/genphys/mqc3)
- [TMTPost, QBoson](https://www.tmtpost.com/7566253.html) (2025-05-15)
- [The Quantum Insider, Quanfluence](https://thequantuminsider.com/2026/10/07/quanfluence-10-million-photonic-quantum-computer/) (2026-10-07)
- [McCool, Reinders and Robison, Structured Parallel Programming](https://www.oreilly.com/library/view/structured-parallel-programming/9780124159938/) (Morgan Kaufmann, 2012, ISBN 978-0-12-415993-8; table of contents only)
- [lparallel Reference Manual on Quickref](https://quickref.common-lisp.net/lparallel.html) and [lparallel on GitHub](https://github.com/sharplispers/lparallel)
- [cl-falsify's README](https://github.com/thephoeron/cl-falsify) (at commit 760210f, 2026-12-15)
- cl-photonic's own `src/` and `tests/`, and the timing tables in [docs/](docs/README.md), at version 0.1.0

## About this roadmap

This roadmap was written by Claude (Anthropic), from a plan Colin approved.
"the Phoeron" Colin J.E. Lupton made the decisions D5 to D10 and maintains
cl-photonic.
