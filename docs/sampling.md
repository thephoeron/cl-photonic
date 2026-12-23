# Sampling

Package: `cl-photonic/sampling`, also exported from `cl-photonic`.

The physics references on this page (Clifford and Clifford; Moylett,
García-Patrón, Renema and Turner; Halmos) were checked on 2026-12-18;
what was read for each is under [Sources](#sources).

The layer draws samples of what number-resolving detectors would report
when photons go through a linear-optical network: exactly, by Clifford
and Clifford's algorithm, for indistinguishable, partially
distinguishable and lossy photons, or from the exact output distribution
when two photons in one input mode partly overlap. It is pure Common Lisp. It
uses `common-lisp` and `cl-photonic/conditions`, and imports three
symbols from [`cl-photonic/matrices`](matrices.md) (`complex-matrix-p`,
`ensure-unitary`, `*unitarity-tolerance*`), one from
[`cl-photonic/permanents`](permanents.md) (`*photon-limit*`) and five
from [`cl-photonic/photons`](photons.md) (`fock-state-p`,
`output-distribution`, `lossy-output-distribution`, `loss-dilation`,
`*distinguishability-limit*`). Five internal helpers come from those
layers, and the source of uniform numbers from
[`cl-photonic/streams`](streams.md). Many samples from a random stream, and the
sums inside a large one, can use several [threads](parallel.md), with the same
results.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them. Most examples seed SBCL's random state
with `sb-ext:seed-random-state`, so their samples are SBCL's: `cl:random`
sequences differ between implementations, where a [random
stream](streams.md)'s don't. They use a balanced beam splitter:

```lisp
(defparameter *bs*
  (let ((h (sqrt 0.5d0)))
    (make-complex-matrix 2 2 :initial-contents (list (list h h) (list h (- h))))))
```

## Conventions

- Networks, Fock states, Gram matrices and distributions are as in the
  [photons layer](photons.md#conventions): a network on *M* modes is an
  *M*×*M* unitary *U* with *U*[*o*, *i*] the amplitude from input mode
  *i* to output mode *o*, and a state is a list of *M* photon counts.
- A **sample** is the output pattern that number-resolving detectors
  report, a fresh list of *M* counts. A sampler returns a fresh list of
  samples.
- Uniform numbers come from *uniform*, a function of no arguments that
  returns reals in [0, 1), when it is given, and otherwise from
  *random-state* (default `*random-state*`), a random state or a [random
  stream](streams.md). With a stream, each sample draws from a substream of
  its own, so sample *i* depends on the stream and on *i* alone. A value of
  *uniform* outside [0, 1) signals `argument-error` when it is drawn.
- Arguments are checked before any work is done, with the conditions of
  the photons layer: [`argument-error`](conditions.md),
  [`dimension-mismatch`](conditions.md), [`not-unitary`](conditions.md)
  and [`photon-limit-exceeded`](conditions.md). A sampler that can't use
  the method asked for warns with
  [`method-substituted`](conditions.md) and says which it used.

## Exact boson sampling

For *N* photons, Clifford and Clifford's
algorithm B (P. Clifford and R. Clifford, "The classical complexity of
boson sampling", arXiv:1706.01260, v1 2017-06-05, v2 2017-10-17;
*Proc. SODA 2018*, 146–155) draws a sample in about *N* · 2^*N* steps, against a permanent for
every output pattern for the exact distribution. Let *A* be the *M*×*N*
matrix of *U*'s columns for the occupied input modes, in a uniformly
random order. The output modes *r*₁ … *r*_*N* are drawn one at a time:
*r*_*k* from the weights

  *w*ᵢ = |perm *A*[(*r*₁ … *r*_*k*−1, *i*), (1 … *k*)]|²
      = |Σ_*l* *A*[*i*, *l*] *c*_*l*|²,

where *c*_*l* is the permanent of the rows already drawn and the first
*k* columns without column *l*. Ryser's formula for the permanent of a
matrix with a last row *x* is linear in *x*, so all *k* minors come from
one pass over the subsets *S* of the *k* columns:

  *c*_*l* = (−1)^*k* Σ_{*S* ∋ *l*} (−1)^|*S*| ∏ᵢ Σ_{*j* ∈ *S*} *B*[*i*, *j*],

with *B* the rows already drawn. With a Gray code that is *O*(*k* · 2^*k*)
for step *k*, and *O*(*N* · 2^*N* + *M* · *N*²) for a sample. The random
column order is part of the algorithm, not a convenience: without it the
samples are wrong, and a deliberate-break check in
`tests/tools/deliberate-breaks.lisp` shows the tests catch that. The pass
over the subsets adds its terms in fixed chunks of 2¹², along a fixed tree, as
[permanents](permanents.md#arithmetic-scaling-and-chunks) do.

**Several photons in one mode.** The paper takes at most one photon in each
input mode. Since 0.5.0 the library also samples the others this way: *A* then
has equal columns, and nothing else changes. The reason is short. Take the
input as occupations *q* of orthonormal modes, *k* photons in all, and let

  *F*(*r* | *q*) = |perm *A*[*r*, columns of *q*]|² / (*k*! ∏ᵢ *q*ᵢ!)

be the probability that the photons, one after another, are found in the
modes *r* = (*r*₁ … *r*_*k*). Taking one photon out of that state leaves
*q* − *e*ᵢ with probability *q*ᵢ / *k*, so

  Σ_{*r*_*k*} *F*(*r*₁ … *r*_*k* | *q*) = Σᵢ (*q*ᵢ / *k*) *F*(*r*₁ … *r*_*k*−1 | *q* − *e*ᵢ).

A uniformly random order of the columns puts one of mode *i*'s last with that
same probability, so if the first *k* − 1 steps draw from *F*, averaged over the
last column they draw from the right side. Step *k* then multiplies by
*F*(*r* | *q*) over the left side, whose constant 1 / (*k*! ∏ *q*ᵢ!) is the
same for every *r*_*k*, and the first *k* steps draw from *F* too. The tests
check this without drawing: the algorithm's own distribution, summed over
every order and every sequence of modes, is the exact one within 10⁻¹³ for up
to 4 photons. Clifford and Clifford's later papers were not searched for this
case, so it isn't claimed to be new.

Photons in one mode whose internal states are orthogonal sit in orthonormal
modes of the larger space [below](#partially-distinguishable-and-lossy-photons),
so they are covered too. Two in one mode that only partly overlap (by more than
10⁻¹² and less than 1 − 10⁻¹²) are not: the samplers then draw from the exact
output distribution instead (the `:table` method) and signal
`method-substituted`.

### `sampling-methods`

The methods the samplers offer, as a fresh list: `:clifford-clifford`,
the default, and `:table`, which computes the exact output distribution
once and draws from it.

```lisp
(sampling-methods)  ; => (:CLIFFORD-CLIFFORD :TABLE)
```

### `boson-samples` *unitary* *input* *count* `&key` *gram* *method* *random-state* *uniform*

*count* samples of the Fock state *input* through the network
*unitary*, as a fresh list of output patterns. *method* is one of
`sampling-methods`, `:clifford-clifford` by default; when two photons in
one input mode partly overlap, `:clifford-clifford` signals
`method-substituted` and uses `:table`. *gram*, the Gram matrix of the
photons' internal states as for
[`output-probability`](photons.md#output-probability-unitary-input-output-key-gram),
makes the photons partially distinguishable (see below). *count* must
be a non-negative integer below `array-dimension-limit`; past
`*photon-limit*` photons the sampler signals `photon-limit-exceeded`.

Two photons through a balanced beam splitter always leave together (the
Hong–Ou–Mandel effect):

```lisp
(boson-samples *bs* '(1 1) 6 :random-state (sb-ext:seed-random-state 1))
; => ((2 0) (2 0) (0 2) (0 2) (0 2) (0 2))
(sample-distribution
 (boson-samples *bs* '(1 1) 10000 :random-state (sb-ext:seed-random-state 2)))
; => (((2 0) . 0.5001d0) ((0 2) . 0.4999d0))
```

An input mode can hold several photons, and only a pair in one mode that
partly overlaps goes to `:table`:

```lisp
(boson-samples *bs* '(2 0) 4 :random-state (sb-ext:seed-random-state 4))
; => ((1 1) (2 0) (1 1) (1 1))
(handler-bind ((method-substituted
                 (lambda (c) (format t "~&warning: ~A~%" c) (muffle-warning c))))
  (boson-samples *bs* '(2 0) 4 :gram (uniform-gram-matrix 2 1/2) :random-state (sb-ext:seed-random-state 4)))
; warning: BOSON-SAMPLES: used TABLE instead of CLIFFORD-CLIFFORD: Clifford-Clifford sampling needs photons that share an input mode to have identical or orthogonal internal states.
; => ((0 2) (2 0) (0 2) (1 1))
```

A function for *uniform* fixes the draws exactly, on any
implementation:

```lisp
(boson-samples *bs* '(1 0) 3 :uniform (let ((xs (list 0 0.5 0.99))) (lambda () (pop xs))))
; => ((1 0) (0 1) (0 1))
```

Wrong arguments:

```lisp
(boson-samples *bs* '(1 1) 3 :method :exact)
; signals ARGUMENT-ERROR:
;   BOSON-SAMPLES: the argument METHOD should be one of :CLIFFORD-CLIFFORD or :TABLE, but it is :EXACT.
(boson-samples *bs* '(1 1 0) 3)
; signals DIMENSION-MISMATCH:
;   BOSON-SAMPLES: expected dimensions (2), but got (3).
(let ((*photon-limit* 1)) (boson-samples *bs* '(1 1) 3))
; signals PHOTON-LIMIT-EXCEEDED:
;   BOSON-SAMPLES: 2 photons exceed the limit of 1 for exact computation.
```

## Partially distinguishable and lossy photons

The method for partially distinguishable and lossy sampling was chosen
from the literature, and its source is recorded here. It needs no approximation, so it is recorded here with its
derivation, and the tests check it against the exact distributions of
the photons layer.

**Partial distinguishability.** A photon *k* in input mode *i*_*k* with
the internal state ψ_*k* is one photon in the mode *e*_{*i*_*k*} ⊗ ψ_*k*
of the larger space of *M* spatial modes times the internal states, and
the network acts there as *U* ⊗ *I*. With one photon in each input mode, or
several in identical or orthogonal internal states,
these modes are orthonormal, whatever the rest of the Gram matrix *S*[*j*, *k*] =
⟨ψ_*j*|ψ_*k*⟩, so the input is *N* photons in orthonormal modes, and
Clifford–Clifford samples it exactly from the *N* columns

  *A*[(*j*, *l*), *k*] = *U*[*j*, *i*_*k*] ψ_*k*[*l*]

of a unitary on *M* · *r* modes; the detectors see only the spatial mode
*j* of each row (*j*, *l*) drawn. Internal states with the Gram matrix
*S* come from a pivoted Cholesky factorisation *S* = *L* *L*† of rank
*r*: ψ_*k*[*l*] = conj(*L*[*k*, *l*]). A *gram* that isn't Hermitian
with a unit diagonal and positive semidefinite, within
`*unitarity-tolerance*`, signals `argument-error`. Treating internal
states as further modes is the usual device for partial
distinguishability; the library states and tests it rather than citing
it.

A sample costs what one of *N* identical photons costs, with *M* · *r*
rows in place of *M*, so sampling with a *gram* is not bound by
[`*distinguishability-limit*`](photons.md#variable-distinguishability-limit),
which applies only to the `:table` method (where computing the
distribution needs it).

```lisp
(sample-distribution
 (boson-samples *bs* '(1 1) 10000 :gram (uniform-gram-matrix 2 0)
                :random-state (sb-ext:seed-random-state 3)))
; => (((2 0) . 0.2482d0) ((1 1) . 0.5031d0) ((0 2) . 0.2487d0))
(sample-distribution
 (boson-samples *bs* '(1 1) 10000 :gram (uniform-gram-matrix 2 1/2)
                :random-state (sb-ext:seed-random-state 3)))
; => (((2 0) . 0.3148d0) ((1 1) . 0.3731d0) ((0 2) . 0.3121d0))
(output-distribution *bs* '(1 1) :gram (uniform-gram-matrix 2 1/2))
; => (((2 0) . 0.31250000000000017d0) ((1 1) . 0.3750000000000002d0) ((0 2) . 0.31250000000000017d0))
(let ((*distinguishability-limit* 2))
  (length (boson-samples (identity-matrix 3) '(1 1 1) 3 :gram (uniform-gram-matrix 3 1/2))))
; => 3
(let ((*distinguishability-limit* 2))
  (boson-samples (identity-matrix 3) '(1 1 1) 3 :gram (uniform-gram-matrix 3 1/2) :method :table))
; signals PHOTON-LIMIT-EXCEEDED:
;   BOSON-SAMPLES: 3 photons exceed the limit of 2 for exact computation.
```

**A method the tests rejected.** The first draft of this sampler used "label
sampling": measure each photon's internal state in a basis, then sample
each group of photons with one label on its own. That is how A. E.
Moylett, R. García-Patrón, J. J. Renema and P. S. Turner treat the
one-parameter model *S*[*j*, *k*] = *x* + (1 − *x*) δ_*jk*
("Classically simulating near-term partially-distinguishable and lossy
boson sampling", Quantum Sci. Technol. 5, 015001, 2020; arXiv:1907.00022,
v1 only, so the arXiv text has no later version to compare with the
journal's), where each photon's private state makes every assignment of
labels distinguishable from every other. The draft generalised it with
the shared labels of a Cholesky basis. There, two assignments that
differ by a swap give the same output states and interfere, so the
groups are not independent, and the χ² tests below rejected the draft
for three or more photons with a random Gram matrix (p-values from
10⁻¹⁸ to 10⁻⁵⁹). The internal-states-as-modes method above replaced it.

**Loss.** A transmission matrix *T*, with singular values at most 1, is
sampled exactly on its Halmos dilation
([`loss-dilation`](photons.md#loss-dilation-transmission)), a
unitary on 2*M* modes, with the *M* loss modes dropped. Loss and a
*gram* combine, since the dilation is just another unitary.

### `lossy-boson-samples` *transmission* *input* *count* `&key` *gram* *method* *random-state* *uniform*

*count* samples of *input* through the lossy network *transmission*, a
square matrix with singular values at most 1 (within
`*unitarity-tolerance*`), as a fresh list of output patterns of *M*
modes, each with at most as many photons as *input*. The keywords are as
for `boson-samples`; `:table` draws from
[`lossy-output-distribution`](photons.md#lossy-output-distribution-transmission-input-key-gram).
A *transmission* with a singular value above 1 signals `argument-error`.

```lisp
(defparameter *lossy*                   ; *bs* with 64% transmission
  (let ((s (* 0.8d0 (sqrt 0.5d0))))
    (make-complex-matrix 2 2 :initial-contents (list (list s s) (list s (- s))))))
(sample-distribution
 (lossy-boson-samples *lossy* '(1 1) 10000 :random-state (sb-ext:seed-random-state 5)))
; => (((0 0) . 0.1326d0) ((1 0) . 0.233d0) ((0 1) . 0.2325d0) ((2 0) . 0.2017d0) ((0 2) . 0.2002d0))
(lossy-output-distribution *lossy* '(1 1))
; => (((0 0) . 0.1295999999999998d0) ((1 0) . 0.23039999999999994d0) ((0 1) . 0.23039999999999994d0)
;     ((2 0) . 0.2048000000000001d0) ((1 1) . 0.0d0) ((0 2) . 0.2048000000000001d0))
```

## Frequencies

### `sample-distribution` *samples*

The empirical distribution of *samples*, a list of output patterns of
one length: each pattern that occurs, with the fraction of the samples
that are that pattern as a double-float, in pattern order, as a fresh
list. `nil` for no samples. Anything else signals `argument-error`.

```lisp
(sample-distribution '((1 0) (0 1) (1 0) (0 2)))
; => (((1 0) . 0.5d0) ((0 1) . 0.25d0) ((0 2) . 0.25d0))
(sample-distribution '())  ; => NIL
(sample-distribution '((1 0) (1 0 0)))
; signals ARGUMENT-ERROR:
;   SAMPLE-DISTRIBUTION: the argument SAMPLES should be a list of output patterns (Fock states) of one length, but it is ((1 0) (1 0 0)).
```

## How the samplers are tested

A sampler can't be checked against one right answer, so
`tests/sampling.lisp` checks its samples against the exact distributions
of the photons layer with Pearson's χ² goodness-of-fit test (expected
counts below 5 pooled; the χ² tail by the regularised incomplete gamma
function, in `tests/statistics.lisp`). Six tests are statistical: exact
sampling, several photons in one mode, `:table`, partial distinguishability
and loss, each on 6 to 8 cases with 4000 samples, and two-mode marginals of 7 to 9 photons
(beyond the distinguishability limit) with 2000 samples, checked against
marginals computed exactly by other means. Each test rejects a correct
sampler with probability at most 10⁻⁶, by a Bonferroni split of that
across its checks. Six more tests use the same level: the Haar test of the
matrices layer, the noise test of the hardware layer, the sampling tests of the
Gaussian and sources layers and two of the streams layer. The whole suite fails
by chance at most about once in 80,000 runs. Each runs one
trial, because cl-falsify replays a failing trial from its seed, and a
failure is a falsification. Other tests check
properties that hold for every sample: only possible patterns, the
Hong–Ou–Mandel effect, reproducibility from a seed, the conditions and
the limits.

The first draft of these tests used a z-test on the mean of
*n*_*j* *n*_*k* for the many-photon case. That statistic is skewed
enough that it rejected the correct sampler about once in 20 runs (an
exact mean of 0.38499 against 0.3855 over 20000 samples; χ² on the same
data, p = 0.059), so it was replaced by χ² on the exact joint marginals
of (*n*_*j*, *n*_*k*), which failed in none of 40 repeated runs.

## Underflow

CLISP has no subnormal doubles and signals `floating-point-underflow`,
as ABCL does, where SBCL returns zero (the photons layer met this in
CI). So every real part below 10⁻¹²⁰ is set to zero before it is
multiplied: a product of two such parts is then zero or at least
10⁻²⁴⁰, and no sum of them reaches the subnormal range. Terms that small
change no weight a sample is drawn by. Weights are divided by the
largest before a uniform number is compared with them; if rounding ever
left every weight zero, the mode would be drawn uniformly.

## Timing

One sample by `boson-samples`, in seconds of wall-clock time, on SBCL
2.6.11 on an Intel Xeon in a shared cloud workspace, so the times wander
by tens of per cent from run to run. Each row is one run of *N* photons
in the first *N* modes of a 2*N*-mode Haar-random unitary, identical or
with every pair overlapping by 1/2 (a Gram matrix of full rank, so *N*
internal states). `tests/tools/timing.lisp` remakes the table on any Lisp:

```
sbcl --non-interactive --no-userinit --load tests/tools/timing.lisp
```

| Photons | Identical (s) | Overlap 1/2 (s) |
|---|---|---|
| 4 | 0.00010 | 0.00011 |
| 8 | 0.00066 | 0.00077 |
| 12 | 0.0029 | 0.0033 |
| 14 | 0.0073 | 0.0078 |
| 16 | 0.023 | 0.025 |
| 18 | 0.091 | 0.089 |
| 20 | 0.35 | 0.36 |
| 22 | 1.46 | 1.42 |

Two photons more multiply the time by about four, as *N* · 2^*N*
predicts, and partial distinguishability costs almost nothing more: the
2^*N* sums don't grow with the extra rows. That is why sampling has no
distinguishability limit: a sample of 20 such photons takes less time than one
exact probability of 14 (see [photons](photons.md#timing)).

## Sources

Checked on 2026-12-18. Publication details are from the
arXiv abstract pages, Crossref and the University of Bristol's research
portal.

- P. Clifford and R. Clifford, "The classical complexity of boson
  sampling", *Proceedings of the 2018 ACM-SIAM Symposium on Discrete
  Algorithms (SODA)*, 146–155 (SIAM, 2018); arXiv:1706.01260, v1
  2017-06-05, v2 2017-10-17. Read: algorithm B, as above (a random
  permutation of the columns, the output modes drawn one at a time from
  |Σₗ *A*[*i*, *l*] perm *B*ₖ,ₗ|², the minors together by Laplace
  expansion, then the modes sorted), and its time O(*n* 2^*n* +
  poly(*m*, *n*)) with O(*m*) extra space. The paper takes *A* as the
  first *n* columns of the unitary; "photons in distinct input modes" is
  this page's way of saying which columns those are.
- A. E. Moylett, R. García-Patrón, J. J. Renema and P. S. Turner,
  "Classically simulating near-term partially-distinguishable and lossy
  boson sampling", *Quantum Sci. Technol.* 5(1), 015001 (online
  2019-11-26), doi:10.1088/2058-9565/ab5555; arXiv:1907.00022, v1 only
  (2019-06-28). Section III was read as far as Eq. 26 on 2026-12-17; the
  mixture weights of Eq. 26 were not checked, since the method that
  used them was rejected (above).
- P. R. Halmos, 1950: see [photons](photons.md#sources).

See also: [the documentation index](README.md), [photons](photons.md),
[permanents](permanents.md), [matrices](matrices.md),
[conditions](conditions.md).
