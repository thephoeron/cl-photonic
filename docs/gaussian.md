# Gaussian states

Package: `cl-photonic/gaussian`, also exported from `cl-photonic`. Added in
0.3.0.

The layer prepares squeezed, displaced and thermal light, sends it through
the same lossless and lossy networks as the [photons layer](photons.md), and
computes what photon counters and threshold detectors report: exact
probabilities, distributions and samples. It uses `common-lisp` and
`cl-photonic/conditions`, and imports `complex-matrix-p` and
`*unitarity-tolerance*` from [`cl-photonic/matrices`](matrices.md),
`loop-hafnian` and `*hafnian-limit*` from [`cl-photonic/hafnians`](hafnians.md),
and `fock-state-p`, `detection-types` and `output-patterns` from
[`cl-photonic/photons`](photons.md). One internal function, the source of
uniform numbers, comes from [`cl-photonic/streams`](streams.md), and two that
estimate a hafnian's work from the hafnians layer. Tables and samples can use
several [threads](parallel.md), with the same results.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them.

## What this layer covers, and what it leaves out

A Gaussian state goes in, a passive network acts on it, and photons are
counted, by number-resolving or threshold detectors. No quadrature is ever
measured, nothing squeezes inside a device, and no outcome conditions what
happens next. Continuous-variable machines, which measure quadratures by
homodyne detection, are planned as a separate library. Quadrature moments
appear here only to import and export a state.

## How a state is kept

A state of *M* modes is kept as three things, none of which holds ħ:

- the means *α*ᵢ = ⟨*a*ᵢ⟩;
- *N*ᵢⱼ = ⟨δ*a*ᵢ† δ*a*ⱼ⟩, Hermitian;
- *K*ᵢⱼ = ⟨δ*a*ᵢ δ*a*ⱼ⟩, symmetric;

with δ*a* = *a* − *α*. The vacuum is all zeros, and *N*ᵢᵢ + |*α*ᵢ|² is mode
*i*'s mean photon number. The three describe a state exactly when the matrix
*G* = [[*I* + *N*ᵀ, *K*], [*K̄*, *N*]] is positive semidefinite: *G* is the Gram
matrix of the operators (δ*a*, δ*a*†), and this is the uncertainty principle.

How each operation changes them, with *c* = cosh *r* and *s* = e^(*iφ*) sinh *r*
for the squeezed mode (1 and 0 for the others):

| Operation | Mean | *N* | *K* |
|---|---|---|---|
| Network *T*, with *T*[*o*, *i*] the amplitude from input *i* to output *o* | *T α* | *T̄ N T*ᵀ | *T K T*ᵀ |
| Displace by *β* | *α* + *β* | *N* | *K* |
| Squeeze, *a* → *c a* + *s a*† | *c α* + *s ᾱ* | *c*ᵢ*c*ⱼ*N*ᵢⱼ + *s̄*ᵢ*s*ⱼ(δᵢⱼ + *N*ⱼᵢ) + *c*ᵢ*s*ⱼ*K̄*ᵢⱼ + *s̄*ᵢ*c*ⱼ*K*ᵢⱼ | *c*ᵢ*c*ⱼ*K*ᵢⱼ + *s*ᵢ*s*ⱼ*K̄*ᵢⱼ + *c*ᵢ*s*ⱼ(δᵢⱼ + *N*ⱼᵢ) + *s*ᵢ*c*ⱼ*N*ᵢⱼ |
| Thermal light of mean *n* in a fresh mode | 0 | *n* | 0 |

Each row follows from substituting the new operators into the definitions:
for the squeeze, δ*a*ᵢ† δ*a*ⱼ becomes (*c*ᵢ δ*a*ᵢ† + *s̄*ᵢ δ*a*ᵢ)(*c*ⱼ δ*a*ⱼ +
*s*ⱼ δ*a*ⱼ†), and ⟨δ*a*ᵢ δ*a*ⱼ†⟩ = δᵢⱼ + *N*ⱼᵢ. Loss needs no extra modes: a
lossy network is a contraction *T*, and the vacuum it lets in at its loss
ports has no normally ordered moments, so the network row holds for it too.
The squeeze is the one of A. Ferraro, S. Olivares and M. G. A. Paris,
*Gaussian states in continuous variable quantum information*
(arXiv:quant-ph/0503237 v1, the only version; Bibliopolis, Naples, 2005),
Eqs. 1.72 and 1.73, read for this page.

### Quadratures

The quadratures are *q* = (*a* + *a*†)/√2 and *p* = (*a* − *a*†)/(*i*√2), so
[*q*, *p*] = *i*: ħ = 1. They are ordered (*q*₀, *p*₀, *q*₁, *p*₁, …), and the
covariance matrix is *σ*ᵢⱼ = ⟨{δ*R*ᵢ, δ*R*ⱼ}⟩, so that **the vacuum's is the
identity**. That makes *σ* twice the statistical covariance ⟨δ*R*ᵢ δ*R*ⱼ +
δ*R*ⱼ δ*R*ᵢ⟩/2 that some references use. In terms of *N* and *K*:

- *σ*(*q*ᵢ, *q*ⱼ) = δᵢⱼ + 2 Re *N*ᵢⱼ + 2 Re *K*ᵢⱼ
- *σ*(*p*ᵢ, *p*ⱼ) = δᵢⱼ + 2 Re *N*ᵢⱼ − 2 Re *K*ᵢⱼ
- *σ*(*q*ᵢ, *p*ⱼ) = 2 Im *N*ᵢⱼ + 2 Im *K*ᵢⱼ
- the means are √2 Re *α*ᵢ and √2 Im *α*ᵢ.

This is the convention of G. Adesso, S. Ragy and A. R. Lee, "Continuous
variable quantum information: Gaussian states and beyond", *Open Syst. Inf.
Dyn.* 21, 1440001 (2014), read in arXiv:1401.4679 v3 (2014-03-14), Eqs. 2 to
26; the published text was not compared with it. Its authors' affiliation is
the University of Nottingham. Whether A. Serafini's *Quantum Continuous
Variables* uses the same convention was not checked: the book was not read.
With *φ* = 0 and *r* > 0, a squeeze spreads *q* by e^*r* and narrows *p* by it.

## Photon counting

With *Q* = *I* + [[*N*ᵀ, *K*], [*K̄*, *N*]], *d* = (*α*, *ᾱ*) and *X* the
matrix that swaps the two halves of a vector of length 2*M*,

> *P*(*n*) = exp(−½ *d*† *Q*⁻¹ *d*) / √det *Q* · lhaf(*A*ₙ) / ∏ *n*ᵢ!,
> with *A* = *X* (*Q* − *I*) *Q*⁻¹ and the loops *F* = *d*† *Q*⁻¹.

*A*ₙ repeats rows and columns *i* and *i* + *M* *n*ᵢ times each, and takes its
diagonal from the matching entries of *F*; lhaf is the
[loop hafnian](hafnians.md). The formula is that of C. S. Hamilton,
R. Kruse, L. Sansoni, S. Barkhofen, C. Silberhorn and I. Jex, "Gaussian boson
sampling", *Phys. Rev. Lett.* 119, 170501 (2017), read in arXiv:1612.01199 v2
(2017-04-20), Eqs. 3 to 6, for states without a mean; the mean, which brings
in the loops, is from R. Kruse et al., "A detailed study of Gaussian boson
sampling", *Phys. Rev. A* 100, 032326 (2019), read in arXiv:1801.07488 v1
(2018-01-23, the only version), section III, Eqs. 2 to 22. Neither published
text was compared with its arXiv version. Their authors' affiliations are
the Czech Technical University in Prague and Paderborn University.

The library computes *Q* − *I* from *N* and *K* directly and *A* as
*X* (*Q* − *I*) *Q*⁻¹, which equals *X* (*I* − *Q*⁻¹) but loses no digits to
a subtraction when the light is weak. *Q* is inverted through its Cholesky
factor, which also gives det *Q*.

For a pure state the blocks of *A* that pair a mode's *a* with another
mode's *a*† vanish, *A* = *B* ⊕ *B̄*, and lhaf(*A*ₙ) = |lhaf(*B*ₙ)|², a loop
hafnian of half the size. The library treats a state as pure when those
blocks are below 10⁻¹² of *A*'s largest entry; the tests check that both
routes give the same probabilities on pure states.

So a probability of *N* photons needs a loop hafnian of *N* indices from a
pure state and 2*N* from a mixed one, and the layer signals
`photon-limit-exceeded` past `*hafnian-limit*` photons from a pure state or
half as many from a mixed one.

### Checked by brute force

The tests compute each probability a second way, in the Fock basis, with
code that shares nothing with the hafnians:

- One squeezed and displaced mode, *D*(*β*) *S*(*ξ*)|0⟩, has amplitudes *ψ*ₙ
  from (*c a* − *s a*†)|*ψ*⟩ = (*c β* − *s β̄*)|*ψ*⟩, which gives
  *c* √(*n*+1) *ψ*ₙ₊₁ = (*c β* − *s β̄*) *ψ*ₙ + *s* √*n* *ψ*ₙ₋₁.
- A lossless network keeps the photon number, so the amplitude of an output
  pattern is a finite sum over the input patterns of as many photons, through
  the photons layer's `transition-amplitude`, by permanents. **These checks
  have no truncation error.**
- Thermal modes are mixtures of Fock states, so their checks are finite sums
  too.
- Loss and threshold detectors do need a cut. Every term left out is
  non-negative, so the true value lies between the partial sum and the
  partial sum plus the probability that more photons entered; the tests check
  that the library's value lies in that interval.

Closed forms are checked as well: 1/cosh *r* and tanh² *r*/(2 cosh *r*) for
squeezed vacuum, Poisson for coherent light, geometric for thermal light, and
(1 + *η*(2 − *η*) sinh² *r*)^−½ for the vacuum probability of squeezed light
through transmission *η*.

## Threshold detectors

A dark detector projects on the vacuum, and a click is everything else
(Ferraro, Olivares and Paris, section 5.3.2). So with *q*(*T*) the
probability that every mode in the set *T* is dark,

> *P*(the modes of *S* click, those of *R* are dark) =
> Σ over *Z* ⊆ *S* of (−1)^|*Z*| *q*(*Z* ∪ *R*),

and *q*(*T*) is the vacuum probability of the marginal state on *T*:
exp(−½ *d*_T† *Q*_T⁻¹ *d*_T) / √det *Q*_T. That takes 2^|*S*| determinants,
and no sum over photon numbers, which for squeezed, displaced or thermal light
would never end. The tests check it against those sums, cut with a bounded
tail, and against the layer's own photon-counting probabilities.

The terms cancel, so a very unlikely click pattern loses relative accuracy.
`gaussian-probability` returns, with each click probability, a bound on its
rounding error: 2.2·10⁻¹⁶ times the sum of the terms, times 10 + |*S*| +
10*M*. The bound is an estimate, checked against the brute force in the tests,
not a proof. The layer signals `photon-limit-exceeded` past `*hafnian-limit*`
clicks.

## Sampling

Samples are drawn exactly, mode by mode, from the exact marginal
probabilities. For photon counts, with *p* the probability of the counts
already drawn in modes 0 … *k*−1, one uniform number *u* is drawn and the
probabilities of *n* = 0, 1, 2, … photons in mode *k*, together with the
earlier counts, are added up until they pass *u p*. No cutoff is needed,
because *p* is known exactly; a count is taken early only once what is left of
*p* falls below 10⁻¹² of it, so that rounding can't keep a sample drawing. A
sample that needs more photons than the probabilities allow signals
`photon-limit-exceeded` rather than being cut short, which would bias the
samples. For clicks, the probability that mode *k* is dark comes from the
formula above, and a click is everything else.

Each sample takes one uniform number a mode, so the same uniform sequence
gives the same samples. Samples of clicks draw all their numbers first, sample
after sample, and then go through the modes together, so that each probability
that a set of modes is dark is computed once for all of them. When one of them
passes the limit on clicks, all the numbers have been drawn by then. The marginal states are mixed in general, so each
probability needs a loop hafnian of twice the photon count.

The tests compare 4000 samples of each kind with the exact distribution by
Pearson's χ² test, as the [sampling layer](sampling.md) does.

## The state

### Class `gaussian-state`

A Gaussian state: its mean and its normally ordered moments. It never
changes; every operation returns a new state. `gaussian-state-p` is its
predicate, and `gaussian-modes` its number of modes.

```lisp
(gaussian-state-p (vacuum-state 2))
;; => T
(gaussian-modes (gaussian-marginal (thermal-state '(1 2 3)) '(2 0)))
;; => 2
```

### `make-gaussian-state` *modes* `&key` *mean* *number-matrix* *pair-matrix*

A state of *modes* modes from its moments: *mean*, a sequence of *modes*
numbers ⟨*a*ᵢ⟩; *number-matrix*, the Hermitian complex matrix *N*; and
*pair-matrix*, the symmetric complex matrix *K*. Each defaults to zeros. Each
check is made within `*unitarity-tolerance*` times one plus the largest
entry. Moments that describe no state signal `argument-error`, reported
against *number-matrix*, which sets the bound on |*K*|:

```lisp
(make-gaussian-state 1 :pair-matrix (make-complex-matrix 1 1 :initial-element 0.5d0))
;; signals ARGUMENT-ERROR: MAKE-GAUSSIAN-STATE: the argument NUMBER-MATRIX should be moments of a state: [[I + N^T, K], [conj K, N]] positive semidefinite, but it is #2A((#C(0.0d0 0.0d0))).
```

### `gaussian-mean` *state*, `gaussian-number-matrix` *state*, `gaussian-pair-matrix` *state*

Fresh copies of the means (a vector of complex double-floats), *N* and *K*
(complex matrices).

```lisp
(gaussian-number-matrix (thermal-state '(0.25d0)))
;; => #2A((#C(0.25d0 0.0d0)))
(gaussian-pair-matrix (squeezed-vacuum '(0.5d0)))
;; => #2A((#C(0.5876005968219007d0 0.0d0)))
```

### `vacuum-state` *modes*

The vacuum of *modes* modes.

### `thermal-state` *photons*

Thermal light of mean (elt *photons* *i*) photons in mode *i*.

### `squeezed-vacuum` *squeezings* `&key` *phases*

The vacuum of as many modes as *squeezings*, with mode *i* squeezed by
(elt *squeezings* *i*) at the phase (elt *phases* *i*), 0 by default.

### `squeeze` *state* *mode* *squeezing* `&key` *phase*

A new state: *state* with mode *mode* squeezed by *r* = *squeezing* at the
phase *φ*, *a* → cosh *r* *a* + e^(*iφ*) sinh *r* *a*†.

### `displace` *state* *mode* *amount*

A new state: *state* with the mean of mode *mode* moved by *amount*.

### `apply-network` *state* *transmission*

A new state: *state* through *transmission*, a square complex matrix of its
modes with singular values at most 1, within `*unitarity-tolerance*`: a
unitary, or a lossy network whose lost light leaves the modes, such as a
processor's `transfer-matrix`. Anything else signals `argument-error`.

### `gaussian-marginal` *state* *modes*

The state of the modes *modes* of *state*, a list of distinct mode numbers,
in the order *modes* lists them.

### `mean-photon-number` *state*

The mean number of photons, a double-float.

```lisp
(mean-photon-number (squeezed-vacuum '(0.5d0)))
;; => 0.2715403174076219d0
```

### `gaussian-pure-p` *state*

True when *state* is pure, by the test above.

```lisp
(gaussian-pure-p (apply-network (squeezed-vacuum '(0.5d0)) (make-complex-matrix 1 1 :initial-element 0.5d0)))
;; => NIL
```

### `quadrature-means` *state*, `quadrature-covariance` *state*

The quadratures' means, a vector of 2*M* double-floats, and their covariance
matrix, a 2*M*×2*M* array of double-floats, in the convention above: the
vacuum's covariance is the identity, which makes it twice the statistical
covariance.

```lisp
(quadrature-covariance (squeezed-vacuum '(0.5d0)))
;; => #2A((2.718281828459045d0 0.0d0) (0.0d0 0.36787944117144233d0))
(quadrature-means (displace (vacuum-state 1) 0 #C(1d0 -1d0)))
;; => #(1.4142135623730951d0 -1.4142135623730951d0)
```

### `gaussian-from-quadratures` *means* *covariance*

The state with the quadrature means *means* (2*M* reals) and covariance
*covariance* (a symmetric 2*M*×2*M* array of reals), in the same convention. A
covariance that breaks the uncertainty principle signals `argument-error`.

```lisp
(gaussian-mean (gaussian-from-quadratures '(1 0) (make-array '(2 2) :initial-contents '((1 0) (0 1)))))
;; => #(#C(0.7071067811865475d0 0.0d0))
```

## Probabilities, distributions and samples

### `gaussian-probability` *state* *pattern* `&key` *detection*

The probability, a double-float, that detectors of the type *detection*
report *pattern*. For `:number-resolving` (the default) *pattern* lists the
photon count of each mode; for `:threshold` it lists 1 for each mode that
clicks and 0 for each that is dark, and the second value is the bound on the
rounding error.

```lisp
(gaussian-probability (squeezed-vacuum '(0.5d0)) '(2))
;; => 0.09469109156021775d0
(gaussian-probability (displace (vacuum-state 1) 0 1) '(1))
;; => 0.36787944117144233d0
(gaussian-probability (thermal-state '(1)) '(0))
;; => 0.49999999999999994d0
```

Two equally squeezed modes through a balanced beam splitter never put one
photon in each output, the counterpart of the Hong–Ou–Mandel effect:

```lisp
(let ((state (apply-network (squeezed-vacuum '(0.5d0 0.5d0))
                            (make-complex-matrix 2 2 :initial-contents
                                                 (list (list (sqrt 0.5d0) (sqrt 0.5d0))
                                                       (list (sqrt 0.5d0) (- (sqrt 0.5d0))))))))
  (list (gaussian-probability state '(1 1)) (gaussian-probability state '(2 0))))
;; => (0.0d0 0.08397384813934047d0)
```

### `gaussian-distribution` *state* `&key` *detection* *photons*

The distribution of what detectors of the type *detection* report, as a fresh
list of (pattern . probability) in pattern order. For `:threshold`, every one
of the 2^*M* click patterns, and as the second value the sum of their
rounding bounds. For `:number-resolving` the patterns never end, so *photons*
is required: every pattern of at most *photons* photons, and as the second
value the probability left out.

```lisp
(gaussian-distribution (squeezed-vacuum '(0.5d0)) :photons 4)
;; => (((0) . 0.886818883970074d0) ((1) . 0.0d0) ((2) . 0.09469109156021775d0) ((3) . 0.0d0) ((4) . 0.015166122952961582d0)), 0.0033239015167466635d0
```

### `gaussian-samples` *state* *count* `&key` *detection* *random-state* *uniform*

*count* samples of what detectors of the type *detection* report, as a fresh
list of patterns, drawn as described above. Uniform numbers come from
*uniform*, a function of no arguments returning reals in [0, 1), when given,
and otherwise from *random-state*, a random state or a [random
stream](streams.md), which gives each sample a substream of its own.

## Limits and underflow

The photon limits are those above: `*hafnian-limit*` photons from a pure
state and half as many from a mixed one, and as many clicks for threshold
detectors.

CLISP and ABCL trap floating-point underflow where SBCL flushes to zero. So
that very weak light doesn't stop the layer there, every part of a moment, a
network's entry or a parameter whose magnitude is below 10⁻¹²⁰ is taken as
zero, products are flushed as they are formed, and an exponential of a
number below −500 is taken as zero, so probabilities below about 10⁻²¹⁷ come
out as 0. A test runs the layer with underflow trapped on SBCL, on light
through attenuators of amplitude 10⁻¹⁰⁰, 10⁻¹⁶⁰ and 10⁻²⁰⁰, on modes squeezed
by *r* = 3 and displaced by 5, and on photon counts far in the tail of slight
squeezing. CI on ABCL found the tests' own Fock-basis references underflowing
before this was added; their amplitudes are now flushed below 10⁻¹⁰⁰.

## How the layer is tested

The cl-falsify suite `gaussian` has 17 tests: known values, closed forms
and the beam-splitter zero; photon-count probabilities of pure states against
the Fock-basis sum with no truncation, by the pure and the mixed formula;
lossy states and threshold detectors within the bounds of the cut Fock sums;
thermal light against its finite sums; click tables against sums of
photon-count probabilities; the operations against their effect on the
moments; the physicality check; quadratures, known and round trips; samples
of both detector types against the exact tables by Pearson's χ² test, and
their replay from the same uniform numbers; photon limits; argument errors;
hostile arguments; strict float traps; and a check that every export is
tested. Under sb-cover 148 of the 150 branches of `src/gaussian.lisp` are
taken. The two left are a Cholesky pivot that isn't positive, which no
state gives, since *Q* = *G* + [[0, 0], [0, *I*]] is positive definite
whenever *G* is positive semidefinite, and the
semidefiniteness check finding a residual entry too large where every
diagonal entry passed, which no test reaches. Each of the deliberate
breaks of the layer in `tests/tools/deliberate-breaks.lisp` is caught.

## Sources

- C. S. Hamilton et al. (2017) and R. Kruse et al. (2019), as above: the
  photon-counting probabilities.
- A. Ferraro, S. Olivares and M. G. A. Paris (2005), as above: the squeeze
  and the threshold detector.
- G. Adesso, S. Ragy and A. R. Lee (2014), as above: the quadrature
  convention.
- The click formula, the moments' changes, the loss rule and the sampler are
  derived on this page and checked by the tests.
