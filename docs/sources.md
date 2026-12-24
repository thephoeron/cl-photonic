# Photon sources

Package: `cl-photonic/sources`, also exported from `cl-photonic`. Added in
0.5.0.

The layer describes a pulsed single-photon source, such as a quantum dot
behind a demultiplexer: pulses that hold a photon only sometimes, now and then
hold two, and whose photons are not quite alike. It gives what detectors
behind a network report for such light: the probability of one outcome, whole
distributions and samples, with the rule that keeps only the runs with enough
photons. It uses `common-lisp` and `cl-photonic/conditions`, and imports
seven symbols from [`cl-photonic/matrices`](matrices.md) (`complex-matrix-p`,
`identity-matrix`, `matrix*`, `adjoint`, `copy-matrix`,
`unitarity-deviation`, `*unitarity-tolerance*`), `*photon-limit*` from
[`cl-photonic/permanents`](permanents.md), and eight from
[`cl-photonic/photons`](photons.md) (`fock-state-p`, `output-patterns`,
`detection-types`, `detect-pattern`, `detect-distribution`, `gram-matrix`,
`loss-dilation`, `*distinguishability-limit*`). Eighteen internal helpers come
from those layers, [streams](streams.md) and [sampling](sampling.md): the
kernels' [arithmetic](permanents.md#arithmetic-scaling-and-chunks), Clifford
and Clifford's sampler with two estimates of its work, and the source of uniform
numbers. Sums, tables and samples can use several [threads](parallel.md), with
the same results.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them. They use a balanced beam splitter and a
source of two pulses:

```lisp
(defparameter *bs*
  (let ((h (sqrt 0.5d0)))
    (make-complex-matrix 2 2 :initial-contents (list (list h h) (list h (- h))))))

(defparameter *dot* (make-photon-source 2 '(0 1) :mean-photons 1/2 :g2 1/50 :overlap 9/10))
```

## The model

Each pulse holds its **main photon** with probability *a* and, independently,
one **extra photon** with probability *b*. With *r* = *b*/*a*, its mean photon
number is *m* = *a* + *b*, and since it holds two photons with probability
*ab*,

    g²(0) = 2ab / (a + b)² = 2r / (1 + r)²,
    r = (1 − g² − √(1 − 2g²)) / g²,

so *g*² is at most 1/2, and *r* is about *g*²/2 when it is small.

- **Loss.** Losing each photon with probability 1 − *t* turns (*a*, *b*) into
  (*ta*, *tb*), so *r* and *g*² stay as they are. A loss that is the same for
  every mode commutes with the network, so it can be moved into the source
  wherever it happens: *mean-photons* may hold the loss of the source, the
  fibres and the detectors as well. A model that emits an extra photon only
  together with a main one is not closed in this way.
- **Main photons.** Each is in a state all pulses share with probability
  *x*, and otherwise in a state of its own, orthogonal to every other. Two
  pulses' photons then overlap by *M* = *x*². In a probability, a permutation
  that moves *n* photons has the weight *x*ⁿ, exactly as for pure states with
  every overlap *x*, so for main photons this is the photons layer's
  [`uniform-gram-matrix`](photons.md#uniform-gram-matrix-photons-overlap)
  with the overlap √*M*.
- **Extra photons.** `:distinguishable`, the default: in a state orthogonal to
  every other photon's, like stray laser light. `:identical`: in the state of
  the pulse's own main photon, like a second emission.
- **The fewest photons.** An experiment keeps only the runs whose detectors
  report enough photons. With *fewest-photons*, every probability and sample is
  one of the runs kept.

### Visibility and overlap

Two such pulses on a balanced beam splitter give the raw Hong–Ou–Mandel
visibility, with *n*₁ and *n*₂ the photon numbers at the two outputs,

    V = 1 − 2⟨n₁n₂⟩/m² = M / (1 + r)² − g²   (:distinguishable extra photons)
    V = M − g²                              (:identical ones).

*Derivation.* The coincidences are ⟨*n*₁*n*₂⟩ = (*m*²/2)(1 + *g*² − *J*), where
the *g*² comes from the pairs within one pulse, and *J* is the share of pairs
from two pulses that interfere: *a*²*M*/*m*² when only main photons do, and *M*
when all do. To first order in *g*² the first form is *M* − (1 + *M*) *g*²,
the form that Ollivier et al. (2021) give in their Eq. 1 for noise photons unlike
the signal. A published visibility
may be raw or already corrected for *g*²; the overlap this layer takes is the
corrected one, and [`overlap-from-visibility`](#overlap-from-visibility-visibility-g2-key-extra-photon)
gives it from a raw visibility.

### One outcome in a single sum

A run of *N* pulses can hold up to 2*N* photons in 4^*N* combinations, but one
outcome of *n* detected photons needs one sum. Let the photons be detected in
the modes *t*₁ … *t*ₙ behind the unitary *U*, let pulse *i* enter mode *c*ᵢ,
and let the uniform loss be in *a* and *b* already. For sign vectors *u* and *v*
of length *n* put

    Aᵢ = Σⱼ uⱼ U[tⱼ, cᵢ],   Bᵢ = Σⱼ vⱼ conj(U[tⱼ, cᵢ]),
    Dᵢ = Σⱼ uⱼvⱼ |U[tⱼ, cᵢ]|²,   Hᵢ = x AᵢBᵢ + (1 − x) Dᵢ.

Then, for `:distinguishable` extra photons,

    P = 4^−n / ∏ₘ tₘ!  Σ_u Σ_v (∏ⱼ uⱼvⱼ) [zⁿ] ∏ᵢ (1 − a + a z Hᵢ)(1 − b + b z Dᵢ),

where *t*ₘ! belongs to the photons detected in mode *m* and [*z*ⁿ] takes the
coefficient of *z*ⁿ. For `:identical` ones *D*ᵢ becomes *H*ᵢ in the second
factor, except that the term with both photons is
*ab* *z*² (*x* (*A*ᵢ*B*ᵢ)²/2 + (1 − *x*) *D*ᵢ²).

*Proof.* Choose which photons are there and which of them are in the shared
state. A photon in the shared state takes its place in the amplitude and its
place in the conjugate independently, which gives *A*ᵢ*B*ᵢ; one in a state of
its own must take the same place in both, which gives *D*ᵢ. Averaging over the
signs keeps only the products in which every detected place occurs exactly
once on each side: that is the double sum over permutations of the
[photons layer](photons.md#partial-distinguishability), and it holds because
the coefficient of *z*ⁿ has *n* photons for *n* places. Two photons in one
state have the squared norm 2, hence the 1/2 for a shared pair; for a private
pair the two orders cancel it. Summed over the choices with their
probabilities, the whole factorises over the pulses. ∎

Turning the signs of a whole vector changes nothing, and exchanging *u* and *v*
gives the complex conjugate, so about 4ⁿ/8 terms are left, each a product of
one polynomial a pulse. **The cost grows with the photons detected, not with
those the pulses might have held.**

The sum needs a loss that is the same for every mode, because otherwise a
lost photon in the shared state links the pulses. For any other loss the
largest uniform part of it, the largest eigenvalue of *T*†*T*, still goes into
the source, and the outcome is summed over every set of photons the pulses
can hold.

### Samples

Each sample first draws which photons survive the uniform loss, and for each
whether its state is the shared one. Photons in orthogonal states don't
interfere, so the shared ones are sampled together by Clifford and Clifford's
algorithm, every other photon alone, or as a pair with the other one of its
pulse when both are in one private state, and their counts add up.

A rule of at least *f* photons can make a run rare: with Belenos's figures, 12
pulses give 12 detected photons or more about four times in 10¹⁶ runs. So the
photons are drawn given that at least *f* survive. Let *R*ⱼ(*k*) be the probability
that the draws from number *j* on give at least *k* photons, over that of at
least *k* − 1. With *p* the probability of draw *j* and *R*′ standing for
*R*ⱼ₊₁,

    Rⱼ(k) = R′(k−1) (p + (1−p) R′(k)) / (p + (1−p) R′(k−1)),   R(0) = 1,

and while *k* more photons are needed, draw *j* succeeds with probability
*p* / (*p* + (1−*p*) *R*′(*k*)). Nothing in that is as small as the
probability of the whole run, so nothing can underflow. What the detectors
report is then held to the rule again, since they may lose photons to a loss
that differs between modes, or not tell two photons from one, and a run that
fails is drawn again.

## The source

### class `photon-source`

A pulsed source feeding some of a network's input modes, one pulse each. It
never changes. `photon-source-p` is its predicate, and its figures are read by
`photon-source-modes`, `photon-source-inputs` (a fresh list, in increasing
order), `photon-source-mean-photons`, `photon-source-g2`,
`photon-source-overlap`, `photon-source-extra-photon` and
`photon-source-fewest-photons`.

```lisp
(photon-source-p *dot*)
;; => T
(list (photon-source-inputs *dot*) (photon-source-mean-photons *dot*) (photon-source-g2 *dot*))
;; => ((0 1) 0.5d0 0.02d0)
```

### `make-photon-source` *modes* *inputs* `&key` *mean-photons* *g2* *overlap* *extra-photon* *fewest-photons*

A source of one pulse into each of the distinct input modes *inputs* of a
network of *modes* modes. The defaults are ideal: exactly one photon a pulse,
all alike.

- *mean-photons* (1): the mean photon number of a pulse as it enters the
  network, 1 at most when *g2* is 0, and otherwise at most 1 + *r*, which makes
  the main photon certain.
- *g2* (0): *g*²(0), from 0 to 1/2.
- *overlap* (1): the mean wave-packet overlap *M* of two pulses' main photons,
  from 0 to 1, corrected for *g*².
- *extra-photon*: `:distinguishable` (default) or `:identical`.
- *fewest-photons* (0): the fewest photons, or clicks for threshold detectors,
  that a run must report to count.

A figure out of its range signals `argument-error`:

```lisp
(make-photon-source 2 '(0 1) :g2 1/50 :mean-photons 3/2)
;; signals ARGUMENT-ERROR: MAKE-PHOTON-SOURCE: the argument MEAN-PHOTONS should be a real from 0 to 1.010205144336438, for a main photon at most once a pulse, but it is 3/2.
```

### `source-visibility` *source*

The raw Hong–Ou–Mandel visibility of two pulses of *source* on a balanced beam
splitter, by the formula above. Loss doesn't change it.

```lisp
(source-visibility *dot*)
;; => 0.8619081537009722d0
```

### `overlap-from-visibility` *visibility* *g2* `&key` *extra-photon*

The overlap *M* of a source with the raw visibility *visibility* and the
second-order correlation *g2*, the inverse of `source-visibility`. A
visibility that no overlap from 0 to 1 gives signals `argument-error`.
Quandela's Ascella has a published raw visibility of 0.9296 and a *g*² of
0.00732, and its authors' own corrected overlap is 0.9438:

```lisp
(overlap-from-visibility 0.9296d0 0.00732d0)
;; => 0.9438416576641517d0
```

## Probabilities, distributions and samples

*transmission* is a square complex matrix of the source's modes with singular
values at most 1: a unitary, or a lossy network such as a processor's
`transfer-matrix`.

### `source-probability` *transmission* *source* *output*

The probability that number-resolving detectors report *output*, a list of
photon counts; with *fewest-photons*, among the runs kept. Behind a unitary, or
a unitary with the same loss for every mode, it is the single sum above, for
at most `*distinguishability-limit*` photons in *output*. Behind another loss it
is a sum over every set of photons, and the limit is on the photons the pulses
can hold.

```lisp
(source-probability *bs* (make-photon-source 2 '(0 1)) '(1 1))
;; => 0.0d0
(source-probability *bs* *dot* '(1 1))
;; => 0.014641053479504725d0
```

### `source-distribution` *transmission* *source* `&key` *detection*

The distribution of what detectors of the type *detection* report, as a fresh
list of (pattern . probability) in pattern order. With *fewest-photons* it lists
only the patterns with enough photons, or clicks. The pulses can hold twice as
many photons as there are pulses when *g*² isn't 0, and past
`*distinguishability-limit*` the function signals `photon-limit-exceeded`. When
no run can be kept it signals `argument-error`.

```lisp
(source-distribution *bs* (make-photon-source 2 '(0 1) :mean-photons 1/2 :overlap 9/10 :fewest-photons 2))
;; => (((2 0) . 0.4750000000000002d0) ((1 1) . 0.05000000000000006d0)
;;     ((0 2) . 0.4750000000000002d0))
```

### `source-samples` *transmission* *source* *count* `&key` *detection* *random-state* *uniform*

*count* samples of what detectors of the type *detection* report, as a fresh
list of patterns, drawn as described above. Uniform numbers come from
*uniform*, a function of no arguments returning reals in [0, 1), when given,
and otherwise from *random-state*, a random state or a [random
stream](streams.md), which gives each sample a substream of its own.

```lisp
(source-samples *bs* *dot* 6 :random-state (make-random-stream 1))
;; => ((0 0) (0 0) (0 2) (0 0) (0 0) (1 0))
```

From two pulses of a thousandth of a photon, three photons arrive about twice
in 10¹¹ runs, and samples of such runs take no longer:

```lisp
(source-samples *bs* (make-photon-source 2 '(0 1) :mean-photons 1/1000 :g2 1/50 :overlap 9/10 :fewest-photons 3)
                4 :random-state (make-random-stream 1))
;; => ((1 2) (0 3) (0 3) (3 0))
```

## Limits

- **One outcome** takes about 4ⁿ/8 terms for *n* detected photons, and stops at
  `*distinguishability-limit*`, 13 by default. **Whole distributions** and
  networks whose loss differs between modes count the photons the pulses can
  hold, so 12 pulses with extra photons are out of reach there; one outcome
  behind a uniform loss, or samples, are not.
- **Samples** stop at `*photon-limit*`, 25 by default, photons in the shared
  state, whatever the number of photons in states of their own. A run past it
  signals `photon-limit-exceeded`; none is left out silently, which would bias
  the rest.
- **A rule that threshold detectors or a differing loss seldom meet** costs
  draws. After a million draws without a run to keep, `source-samples` signals
  `argument-error`.
- **One kind of detector for every mode**, without dark counts.
- **Not modelled:** photons of one pulse that partly overlap, drift, and
  pulses whose figures differ from each other.
- As everywhere in the library, a part of a number so small that it would
  underflow counts as 0.

## Timing

Pulses with Belenos's published figures, *N* of them into every other mode of a
Haar-random unitary of 2*N* modes, only runs with at least *N* photons kept: the
probability of one photon in each of the first *N* modes, and one sample. In
seconds of wall-clock time, single runs on SBCL 2.6.11 on an Intel Xeon at
2.10 GHz in a shared cloud workspace, so read them to one digit.
`tests/tools/timing.lisp` remakes the table on any Lisp.

| Photons | One outcome (s) | One sample (s) |
|---|---|---|
| 2 | 0.00007 | 0.00007 |
| 4 | 0.00055 | 0.00055 |
| 6 | 0.0022 | 0.0021 |
| 8 | 0.0082 | 0.0055 |
| 10 | 0.068 | 0.011 |
| 11 | 0.29 | 0.015 |
| 12 | 1.2 | 0.019 |
| 13 | 5.5 | 0.026 |
| 16 | - | 0.050 |
| 20 | - | 0.24 |

Version 0.5.0 was held to one line of that table: 12 detected photons, extra
photons included. Extra photons matter there. With Belenos's figures, only 37 %
of the runs that keep 12 photons of 12 pulses have no extra photon among them,
by the counting of photons below; most of the others start with two photons in
one mode.

With *N* pulses, the runs that keep *n* photons, *j* of them extra, have the
weight C(*N*, *j*) *b*ʲ (1−*b*)^(*N*−*j*) C(*N*, *n*−*j*) *a*^(*n*−*j*)
(1−*a*)^(*N*−*n*+*j*). For *n* = *N* = 12, one extra photon against none has
the ratio 144 *r* (1 − *a*), with 1 − *b* taken as 1: each of 12 pulses can
give the extra photon, and each of 12 can lose its main one.

## How the layer is tested

The cl-falsify suite `sources` has 19 tests. The references are sums over
every set of photons the pulses can hold and every choice of a shared or a
private state, each set taken through the network by a Fock-space expansion or
by the photons layer; they share no formula with the single sum. Both kinds of
extra photon are checked, within 10⁻¹², for up to 4 pulses and 6 detected
photons. Other tests check the visibility formula against the distribution
behind a beam splitter; sources without errors against the photons layer; that
a loss gives the same wherever it happens; the rule of fewest photons against
the whole distribution; the rare runs of pulses of 10⁻²⁸ photons; the
ratios behind the draw in exact rational arithmetic; the chunks of the sum, bit
for bit in any order; samples against the exact distribution by Pearson's χ²
test, in eight cases of 4000; limits, argument errors and hostile arguments; and
that every export is tested. Measured apart from the tests, the sum for 12
detected photons agreed with 0.4.0's functions within a relative 10⁻¹³ for
ideal and for distinguishable photons, the two cases those functions can
compute. Under sb-cover every branch of `src/sources.lisp` is taken. Each of the deliberate breaks of the layer in
`tests/tools/deliberate-breaks.lisp` is caught.

How well the model describes a real machine is a question of its own:
[Ascella's published results](ascella.md) are one comparison, and two
[experiments with heralded light](heralded-experiments.md) another.

## Sources

- H. Ollivier et al., "Hong-Ou-Mandel interference with imperfect single photon
  sources", *Phys. Rev. Lett.* 126, 063602 (2021), read on 2026-12-23 in
  arXiv:2005.01743 v1, the only version; the published text was not compared.
  Its relation between visibility, overlap and *g*² was derived again for this
  layer, and the two agree to first order in *g*². At least one of its authors
  was with Quandela.
- The single sum, the conditional draw and the visibility's closed form are
  derived on this page and checked by the tests.

See also: [the documentation index](README.md), [devices](devices.md) and
[hardware](hardware.md).
