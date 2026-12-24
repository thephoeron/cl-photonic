# The model against Ascella's published results

Ascella is the one Quandela processor whose source, chip and results are all
published, so it is the place where the [source model](sources.md) and the
[processor model](hardware.md) can be held to a real machine. This page puts the
published source and chip figures in, and compares what comes out with results
that the figures don't already contain. `tests/quandela.lisp` runs the same
comparison, with the tolerances below, so a change to the model that moves any
of it fails a test.

**The short of it:** the model gives Ascella's 4- and 6-photon
indistinguishability within the measurements' errors. It gives its
controlled-NOT a fidelity of 0.920 where 0.938 ± 0.006 was measured, and this
library doesn't explain that gap. No other Quandela machine has been compared;
two experiments with heralded light, on a chip of QuiX's and on PsiQuantum's, have a
[page of their own](heralded-experiments.md).

## What goes in

All from N. Maring et al. (2024); the [sources](#sources) say which figure was
read where.

| Figure | Value |
|---|---|
| *g*²(0) | 0.00732 |
| Overlap of two photons, corrected for *g*² | 0.9438 |
| Extra photons | unlike every other, as the paper's own correction assumes |
| Whole transmission, source to detected photon | 8.4 % |
| Of that, the chip | 45 % |
| Couplers' average reflectivity | 56.7 % |

## What comes out

| Result | Model | Measured | Test's tolerance |
|---|---|---|---|
| Raw Hong–Ou–Mandel visibility | 0.9296 | 0.9296 ± 0.0003 | 10⁻⁴ |
| 4-photon indistinguishability | 0.845 | 0.85 ± 0.02 | 0.02 |
| 6-photon indistinguishability | 0.748 | 0.76 ± 0.02 | 0.02 |
| Controlled-NOT, average gate fidelity | 0.920 | 0.938 ± 0.006 | not met; held to the model's own 0.920 ± 0.001 |
| The same, with the extra photons left out | 0.936 | 0.938 ± 0.006 | 0.006 |
| Haar-random unitaries on the chip, amplitude fidelity | 0.999 or more | 0.997 | above 0.998 after 6 steps |

- **The visibility is not a test of the model.** The authors derived the
  overlap from it, so the row checks only that this library's formula undoes
  theirs.
- **The indistinguishabilities are.** They come from the cyclic interferometer
  that the paper takes from Pont et al.: 2*n* modes, a layer of balanced beam
  splitters and a second layer shifted by one mode round. Over the outcomes
  with one photon in each output pair, it is the difference between even and
  odd parity over their sum. The model uses the source's overlap, 0.9438. The
  mean of the overlaps that the paper measured on the chip, 0.928, would give
  0.82 and 0.71, the second more than two errors too low.
- **The controlled-NOT is computed as a controlled sign,** in the network of
  Ralph et al. (2002) with 1/3 splitters, from the process fidelity over every
  product of Pauli operators; the two differ by single-qubit rotations, taken as
  perfect. The network's own couplers are taken as perfect too.

## The gap in the controlled-NOT

For two photons of overlap *M* and no extra ones, the gate's direct paths have
the amplitude 1/3 on all four basis states and the exchange has −2/3 on |11⟩,
with the photons' internal states exchanged. That gives

    F_process = (1 + M) / (4 − 2M),   F_average = (4 F_process + 1) / 5,

which is 0.936 for Ascella's *M*, inside the measured error. The library's
model agrees with this formula within 10⁻¹². Nakav and Firstenberg (2026) reach the
same formula on their own.

Extra photons are part of the source, though, and they lower it: a run with one
photon lost and one extra photon passes the postselection. With them the model
gives 0.920, and Nakav and Firstenberg's formula, to first order in *g*², gives
0.918. The measurement is 0.938 ± 0.006, about three of its errors above.

So either the machine's extra photons do less harm here than the model says, or
something in how the fidelity was measured or processed raises it. Nothing read
for this page settles which. Dropping the extra photons would make the row
agree, but would take out something that was measured, so the preset keeps them.

## The chip

Every coupler of the model reflects 56.7 %, the published average, which is a
coupler error of 0.067 rad each. The paper gives the average only, so the
spread between couplers is unknown, and which way round the 56.7 % is meant,
the share that crosses or the share that stays, is this library's reading.

- **Haar-random unitaries** program well: after 20 steps of refinement the
  distance left was 1.4 to 6 % and the amplitude fidelity at least 0.9990, over
  twelve of them. That is better than the 0.997 measured, as it should be: the
  model has no crosstalk, drift or measurement error.
- **Permutations** don't. A cell whose two couplers both err the same way can't
  be fully closed, so 20 random permutations of the 12 modes were left at
  distances of 0.16 to 0.30. A device with these couplers fails the
  [conformance suite](conformance.md) at its usual tolerance for that reason, so
  the tests run Altair's device through the suite instead.

`(quandela-processor :ascella :coupler-errors nil)` gives the chip with perfect
couplers.

## Not compared

- **Scaleway's gate fidelities.** Scaleway's page gives Ascella 99 % for a
  two-qubit gate. By the formula above a post-selected controlled-NOT needs an
  overlap of at least 0.992 for that, against a published 0.944. Quandela's
  announcement of Altair credits that machine's fidelities to error mitigation and
  transpilation; that Ascella's came about the same way is an inference.
  They are listed in the presets' sources as results, and nothing in the model
  uses them.
- **Sampling distances** and the chemistry and classification results of the
  paper.
- **Belenos.** Its source figures come from papers by users quoting the
  platform's readings, and no result was found to compare with them. Altair and
  MosaiQ-24 have no published source figures.

## Sources

- N. Maring et al., "A versatile single-photon-based quantum computing
  platform", *Nature Photonics* 18, 603–609 (2024),
  doi:10.1038/s41566-024-01403-4; arXiv:2306.00874, whose only version, v1, has
  another title. The gate fidelities, the 56.7 %, and the counts of
  couplers and phase shifters were read in both and match. The loss budget, *g*², the
  overlaps and the indistinguishabilities were read in the arXiv version's
  supplement only; the published supplement was not compared.
- H. Nakav and O. Firstenberg, arXiv:2609.25861 v1 (2026), Eqs. 14 and 26; no
  journal reference.
- T. C. Ralph, N. K. Langford, T. B. Bell and A. G. White, "Linear optical
  controlled-NOT gate in the coincidence basis", *Phys. Rev. A* 65, 062324
  (2002): the network, rebuilt from its splitters; the text was not read.
- M. Pont et al., *Phys. Rev. X* 12, 031033 (2022): the cyclic interferometer,
  rebuilt from Maring et al.'s description; the text was not read.
- Scaleway's Quandela page, dated 2025-11-21, and Quandela's announcement of
  Altair, read on 2026-12-23.

See also: [the documentation index](README.md), [photon sources](sources.md) and
[hardware](hardware.md).
