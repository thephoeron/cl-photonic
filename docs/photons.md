# Photons

Package: `cl-photonic/photons`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md),
milestone M5 (features F5.1 to F5.4).

The physics references on this page (Scheel; Halmos; Tichy;
Shchesnovich) were checked in M10 (F10.1); what was read for each is
under [Sources](#sources).

The layer sends photons through a linear-optical network: Fock-state
inputs and output patterns, exact output probabilities by permanents,
number-resolving and threshold detection, exact loss by unitary dilation
and a shortcut for uniform loss, partial distinguishability through a
Gram matrix of the photons' internal states, and ancilla modes with
heralding and postselection. It is pure Common Lisp. It uses
`common-lisp` and `cl-photonic/conditions`, and imports seven symbols
from [`cl-photonic/matrices`](matrices.md) (`complex-matrix-p`,
`make-complex-matrix`, `identity-matrix`, `matrix*`, `adjoint`,
`ensure-unitary`, `*unitarity-tolerance*`) and two from
[`cl-photonic/permanents`](permanents.md) (`permanent`,
`*photon-limit*`).

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them. The examples use a balanced beam
splitter:

```lisp
(defparameter *bs*
  (let ((h (sqrt 0.5d0)))
    (make-complex-matrix 2 2 :initial-contents (list (list h h) (list h (- h))))))
```

## Conventions

- A network on *M* modes is an *M*×*M* unitary *U*, with *U*[*o*, *i*]
  the amplitude for a photon in input mode *i* to leave by output mode
  *o*. This is the matrices layer's convention:
  [`permutation-matrix`](matrices.md) puts a 1 at [*p*(*j*), *j*].
- A **Fock state**, whether an input or an output pattern, is a list of
  *M* non-negative integers: the number of photons in each mode.
- The photons of a state are numbered in the order of `occupied-modes`,
  by mode, so the photons of mode 0 come first. A Gram matrix's row and
  column *k* belong to photon *k* in this order.
- A **distribution** is a list of `(pattern . probability)` entries, the
  probabilities double-floats, in **pattern order**: fewer photons
  first, then the larger count in the earlier mode first, so `(2 0)`,
  `(1 1)`, `(0 2)`. Every function that returns a distribution returns a
  fresh list.
- Arguments are checked before any work is done. A value of the wrong
  kind signals [`argument-error`](conditions.md); a state or matrix of
  the wrong size signals [`dimension-mismatch`](conditions.md); a matrix
  that should be unitary and isn't, within `*unitarity-tolerance*`,
  signals [`not-unitary`](conditions.md); too many photons signal
  [`photon-limit-exceeded`](conditions.md).

## Fock states and detection (F5.1)

The amplitude for an input *s* to leave as an output *t*, both with *N*
photons, is perm(*U*[*t*, *s*]) / √(∏ *s*ᵢ! ∏ *t*ⱼ!), where *U*[*t*, *s*]
is the *N*×*N* matrix whose rows are *U*'s rows for the output modes,
each repeated *t*ⱼ times, and whose columns are *U*'s columns for the
input modes, each repeated *s*ᵢ times (S. Scheel, "Permanents in linear
optical networks", arXiv:quant-ph/0406127, 2004). The permanent is
computed by [`permanent`](permanents.md), Glynn's formula, so the
amplitude and every probability below signal `photon-limit-exceeded`
past `*photon-limit*` photons (25 by default).

### `fock-state-p` *object*

True when *object* is a Fock state: a proper list of non-negative
integers.

### `make-fock-state` *modes* `&optional` *occupied*

The Fock state on *modes* modes with one photon in each mode listed in
*occupied*; a mode listed *k* times holds *k* photons.

```lisp
(make-fock-state 4 '(0 0 2))  ; => (2 0 1 0)
```

### `occupied-modes` *state*

The occupied modes of *state*, each as many times as it has photons, in
increasing order: the order in which its photons are numbered.

```lisp
(occupied-modes '(2 0 1 0))  ; => (0 0 2)
```

### `photon-count` *state*

The number of photons in *state*.

```lisp
(photon-count '(2 0 1 0))  ; => 3
```

### `output-patterns` *modes* *photons* `&key` *at-most*

Every pattern of exactly *photons* photons in *modes* modes, as a fresh
list in pattern order; with *at-most* true, every pattern of 0 to
*photons* photons, which is what a lossy network can put out.

```lisp
(output-patterns 3 2)
; => ((2 0 0) (1 1 0) (1 0 1) (0 2 0) (0 1 1) (0 0 2))
(output-patterns 2 1 :at-most t)
; => ((0 0) (1 0) (0 1))
```

### `transition-amplitude` *unitary* *input* *output*

The amplitude, a complex double-float, for *input* to leave *unitary*
as *output*, with indistinguishable photons. Zero when the two hold
different numbers of photons. The Hong-Ou-Mandel effect:

```lisp
(transition-amplitude *bs* '(1 1) '(2 0))  ; => #C(0.7071067811865477d0 0.0d0)
(transition-amplitude *bs* '(1 1) '(1 1))  ; => #C(0.0d0 0.0d0)
```

### `output-probability` *unitary* *input* *output* `&key` *gram*

The probability of detecting *output*, by number-resolving detection,
when *input* enters *unitary*: |perm *U*[*t*, *s*]|² / (∏ *s*ᵢ! ∏ *t*ⱼ!)
for indistinguishable photons, or, with *gram*, the probability for
partially distinguishable photons (F5.3). Zero when the photon counts
differ.

```lisp
(output-probability *bs* '(2 0) '(1 1))  ; => 0.5000000000000002d0
```

### `output-distribution` *unitary* *input* `&key` *gram*

Every output pattern of *input* through *unitary*, with its probability,
as a distribution. *gram* is as for `output-probability`.

```lisp
(output-distribution *bs* '(1 1))
; => (((2 0) . 0.5000000000000002d0) ((1 1) . 0.0d0) ((0 2) . 0.5000000000000002d0))
```

### `detection-types`

The detection types, as a fresh list: `:number-resolving`, which
reports the number of photons in each mode, and `:threshold`, which
reports only whether each mode's detector clicked.

```lisp
(detection-types)  ; => (:NUMBER-RESOLVING :THRESHOLD)
```

### `detect-pattern` *pattern* *detection*

What detectors of the type *detection* report for *pattern*, as a fresh
list: the pattern itself for `:number-resolving`, and 1 for each mode
with a photon and 0 for each without for `:threshold`.

```lisp
(detect-pattern '(2 0 1) :threshold)  ; => (1 0 1)
```

### `detect-distribution` *distribution* *detection*

The distribution of what detectors of the type *detection* report:
patterns that detect alike are merged, adding their probabilities.

```lisp
(detect-distribution (output-distribution *bs* '(1 1)) :threshold)
; => (((1 0) . 0.5000000000000002d0) ((0 1) . 0.5000000000000002d0) ((1 1) . 0.0d0))
```

### `pattern-probability` *distribution* *pattern*

The probability *distribution* gives *pattern*, a double-float: zero
when it isn't there.

```lisp
(pattern-probability (output-distribution *bs* '(1 1)) '(0 2))  ; => 0.5000000000000002d0
```

## Loss (F5.2)

A lossy network is a **transmission matrix** *T*: an *M*×*M* complex
matrix whose singular values are at most 1 (within
`*unitarity-tolerance*`). Loss is handled exactly: *T* is the top-left
block of Halmos's unitary dilation on 2*M* modes (P. R. Halmos, "Normal
dilations and extensions of operators", *Summa Brasil. Math.* 2,
125–134, 1950),

    W = [ T                sqrt(I - T T†) ]
        [ sqrt(I - T† T)   -T†            ],

the lost photons leave by the *M* extra modes, and the output
distribution is the marginal of *W*'s on the first *M* modes.

Both square roots come from one eigensystem of *T*†*T*:
√(*I* − *T*†*T*) = *g*(*T*†*T*) with *g*(*x*) = √(1 − *x*), and
√(*I* − *TT*†) = *I* − *T k*(*T*†*T*) *T*† with *k*(*x*) = 1 / (1 + *g*(*x*)),
which needs no division by a singular value. So the intertwining
√(*I* − *TT*†) *T* = *T* √(*I* − *T*†*T*), which makes *W* unitary, holds
to rounding. Two separate eigensystems put errors of about 10⁻⁸ into
*W* wherever a singular value is 0 or 1, and *W* then fails the
unitarity check. The eigensystem is computed by the cyclic Jacobi method
with complex rotations: each pivot is made real by a phase, then zeroed
by a real rotation. A pivot negligible beside its two diagonal entries,
at most 10⁻¹⁷ of their sum, is set to zero instead, so that no rotation
squares a huge angle or multiplies two tiny numbers.

CLISP and ABCL signal `floating-point-underflow` when a product leaves
the normal range of double-floats, where SBCL by default rounds it
quietly. The layer keeps its own arithmetic in range for transmission
matrices whose entries are 0 or at least about 10⁻¹⁵², but on those
Lisps a matrix with smaller entries can still signal from the matrix
products themselves.

### `loss-dilation` *transmission*

The 2*M*×2*M* unitary dilation *W* of *transmission*. A transmission
matrix with a singular value above 1 signals `argument-error`.

```lisp
(loss-dilation (make-complex-matrix 1 1 :initial-element (sqrt 0.36d0)))
; => #2A((#C(0.6d0 0.0d0) #C(0.8d0 0.0d0)) (#C(0.8d0 0.0d0) #C(-0.6d0 0.0d0)))
```

### `lossy-output-probability` *transmission* *input* *output* `&key` *gram*

The exact probability of detecting *output* when *input* enters the
lossy network *transmission*: the sum, over the patterns of the lost
photons, of the probability through `loss-dilation`. *output* holds at
most as many photons as *input*. *gram* is as for `output-probability`.

```lisp
(lossy-output-probability (make-complex-matrix 1 1 :initial-element (sqrt 0.3d0)) '(1) '(1))
; => 0.29999999999999993d0
```

### `lossy-output-distribution` *transmission* *input* `&key` *gram*

Every output pattern of *input* through *transmission*, with 0 to as
many photons as *input*, with its exact probability, as a distribution.
A beam splitter that transmits half the light in each mode:

```lisp
(lossy-output-distribution
 (let ((h (sqrt 0.25d0)))
   (make-complex-matrix 2 2 :initial-contents (list (list h h) (list h (- h)))))
 '(1 1))
; => (((0 0) . 0.2500000000000001d0) ((1 0) . 0.25000000000000006d0)
;     ((0 1) . 0.25d0) ((2 0) . 0.12499999999999997d0) ((1 1) . 0.0d0)
;     ((0 2) . 0.12499999999999997d0))
```

### The uniform-loss shortcut

When every mode transmits each photon with the same probability η, *T*
= √η *U*, loss commutes with the network, and each photon survives
independently with probability η before the lossless network. The
shortcut then sums, over the sets of surviving photons, η^*k* (1 −
η)^(*N*−*k*) times the probability of the output from those photons
alone, which needs no dilation at all.

With a Gram matrix that independence fails. Two photons that share an
input mode and are neither identical nor orthogonal leave one lost
photon in a superposition of their two internal states, so the sets of
survivors interfere and the plain sum gives the wrong answer. The
library found this in its own tests, which compare the shortcut with an
independent Fock-space model. With *gram*, the shortcut sums instead
over the patterns *L* ≤ *s* of photons lost from each input mode, on the
dilation of √η *U* whose extra mode *i* holds only photons lost from
input mode *i*. Loss at the outputs (thinning each output mode
binomially) is not affected, and stays binomial with partial
distinguishability.

### `uniform-loss-output-probability` *unitary* *input* *output* *transmission* `&key` *gram*

The probability of detecting *output* when *input* enters the network
*unitary* and every mode transmits each photon with the probability
*transmission*, a real from 0 to 1. It agrees with
`lossy-output-probability` on √*transmission* *U*, and is faster.

```lisp
(uniform-loss-output-probability *bs* '(1 1) '(1 0) 1/2)  ; => 0.25000000000000006d0
```

### `uniform-loss-output-distribution` *unitary* *input* *transmission* `&key` *gram*

Every output pattern, with 0 to as many photons as *input*, with its
probability under uniform loss, as a distribution. The same network as
the `lossy-output-distribution` example above:

```lisp
(uniform-loss-output-distribution *bs* '(1 1) 1/2)
; => (((0 0) . 0.25d0) ((1 0) . 0.25000000000000006d0)
;     ((0 1) . 0.25000000000000006d0) ((2 0) . 0.12500000000000006d0)
;     ((1 1) . 0.0d0) ((0 2) . 0.12500000000000006d0))
```

## Partial distinguishability (F5.3)

The photons' internal states ψₖ (polarisation, time, frequency) enter
only through their **Gram matrix** *S*[*j*, *k*] = ⟨ψⱼ|ψₖ⟩. The
probability below is M. C. Tichy's Eq. 22 ("Sampling of partially
distinguishable bosons and the relation to the multidimensional
permanent", *Phys. Rev. A* 91, 022316, 2015), in this page's notation;
V. S. Shchesnovich ("Partial indistinguishability theory for multiphoton
experiments in multiport devices", *Phys. Rev. A* 91, 013844, 2015)
gives the same theory in a more general form. With *M* = *U*[*t*, *s*],

    P(t) = Σ_σ (∏ₖ S[σ(k), k]) perm(M ∘ conj(M_σ)) / μ,

over the permutations σ of the *N* photons, where (*M*_σ)[*l*, *k*] =
*M*[*l*, σ(*k*)], ∘ is the entrywise product and μ is ∏ *t*ⱼ! times the
input state's squared norm: the same sum of ∏ₖ *S*[σ(*k*), *k*] over the
σ that keep each photon in its own input mode (∏ *s*ᵢ! when the photons
sharing a mode are identical). A Gram matrix of all ones gives the
indistinguishable probability, and the identity gives the classical one,
perm(|*M*|²) / ∏ *t*ⱼ!.

The sum has *N*! terms, so partial distinguishability has a photon
limit of its own, `*distinguishability-limit*`.

A *gram* argument must be a square complex matrix of the input's photon
count, Hermitian, with ones on its diagonal, and positive semidefinite,
each within `*unitarity-tolerance*`; otherwise the function signals
`argument-error`, or `dimension-mismatch` for the wrong size. `nil`
means indistinguishable photons.

### `gram-matrix` *states*

The Gram matrix of the internal states *states*, a list of *N* vectors
(sequences of numbers) of the same length, each normalised first.
Photon *k* is the *k*-th photon of the input in the order of
`occupied-modes`.

```lisp
(gram-matrix '((1 0) (3 4)))
; => #2A((#C(1.0d0 0.0d0) #C(0.6d0 0.0d0)) (#C(0.6d0 0.0d0) #C(1.0d0 0.0d0)))
```

### `uniform-gram-matrix` *photons* *overlap*

The Gram matrix of *photons* photons whose internal states all overlap
pairwise by *overlap*, a real from 0 (distinguishable) to 1
(indistinguishable): ones on the diagonal and *overlap* elsewhere.

```lisp
(uniform-gram-matrix 3 1/2)
; => #2A((#C(1.0d0 0.0d0) #C(0.5d0 0.0d0) #C(0.5d0 0.0d0))
;        (#C(0.5d0 0.0d0) #C(1.0d0 0.0d0) #C(0.5d0 0.0d0))
;        (#C(0.5d0 0.0d0) #C(0.5d0 0.0d0) #C(1.0d0 0.0d0)))
```

A Hong-Ou-Mandel dip made with two photons of overlap *x* has the
coincidence probability (1 − *x*²) / 2, so its visibility is *x*².
Indistinguishable photons never leave by different modes (above);
distinguishable ones do half the time, and photons of overlap 1/2 do
3/8 of the time:

```lisp
(output-probability *bs* '(1 1) '(1 1) :gram (uniform-gram-matrix 2 0))
; => 0.5000000000000002d0
(output-distribution *bs* '(1 1) :gram (uniform-gram-matrix 2 0.5))
; => (((2 0) . 0.3125000000000001d0) ((1 1) . 0.37500000000000017d0)
;     ((0 2) . 0.3125000000000001d0))
```

### Variable `*distinguishability-limit*`

The largest number of partially distinguishable photons for which the
library computes a probability, an integer from 0 to 20; 8 by default.
Past it, every function given a *gram* signals `photon-limit-exceeded`
before doing any work. A limit outside 0 to 20 signals `argument-error`.

```lisp
(let ((*distinguishability-limit* 2))
  (output-probability (identity-matrix 3) '(1 1 1) '(1 1 1)
                      :gram (uniform-gram-matrix 3 0)))
; signals PHOTON-LIMIT-EXCEEDED:
;   OUTPUT-PROBABILITY: 3 photons exceed the limit of 2 for exact computation.
```

### Timing

One `output-probability` with a Gram matrix, in seconds of wall-clock
time, on SBCL 2.6.11 on an Intel Xeon at 2.30 GHz in a shared cloud
workspace, so the times wander by tens of per cent from run to run. Each
row is one run, on a 2*N*-mode Haar-random unitary, from the pattern of
one photon in each of the first *N* modes to itself, with every pair of
photons overlapping by 1/2, so that no term of the sum vanishes.
`tests/tools/timing.lisp` remakes the table for 2 to 9 photons after the
permanent table (it uses SBCL's `seed-random-state`, so it runs on SBCL
only); the 10-photon row was run once by hand, since it takes minutes:

```
sbcl --non-interactive --no-userinit --load tests/tools/timing.lisp
```

| Photons | Partially distinguishable (s) |
|---------|-------------------------------|
| 2 | 0.00005 |
| 3 | 0.00014 |
| 4 | 0.00052 |
| 5 | 0.0020 |
| 6 | 0.013 |
| 7 | 0.13 |
| 8 | 1.3 |
| 9 | 14 |
| 10 | 187 |

Each photon more multiplies the time by about ten, as *N*! · *N* · 2^*N*
predicts. The default limit, 8, is where one probability takes about a
second on SBCL. A whole distribution costs this for every output
pattern. Indistinguishable photons (no *gram*) need one permanent per
pattern and go up to `*photon-limit*`.

## Ancillas, heralding and postselection (F5.4)

Ancilla modes are ordinary modes of the network. `embed-unitary` places
a network on some modes of a larger one; `herald`, `postselect` and
`marginal-distribution` condition a distribution on chosen modes, or
restrict it to them, and return the success probability where there is
one. To herald on threshold detectors, apply `detect-distribution`
first.

### `embed-unitary` *unitary* *modes* *total-modes*

The *total-modes*×*total-modes* unitary that acts as the *K*×*K*
*unitary* on the *K* modes *modes* (a list of distinct mode numbers
below *total-modes*, with the *a*-th of *modes* playing *unitary*'s mode
*a*), and as the identity on the other modes. A *unitary* that isn't
unitary signals `not-unitary`; *modes* of the wrong length signal
`dimension-mismatch`.

```lisp
(embed-unitary *bs* '(2 0) 3)
; => #2A((#C(-0.7071067811865476d0 0.0d0) #C(0.0d0 0.0d0) #C(0.7071067811865476d0 0.0d0))
;        (#C(0.0d0 0.0d0) #C(1.0d0 0.0d0) #C(0.0d0 0.0d0))
;        (#C(0.7071067811865476d0 0.0d0) #C(0.0d0 0.0d0) #C(0.7071067811865476d0 0.0d0)))
```

### `marginal-distribution` *distribution* *modes*

*distribution* restricted to *modes*, a list of distinct mode numbers:
each pattern keeps only the counts of *modes*, in the order *modes*
lists them, and patterns that become equal are merged.

```lisp
(marginal-distribution (output-distribution *bs* '(1 1)) '(1))
; => (((0) . 0.5000000000000002d0) ((1) . 0.0d0) ((2) . 0.5000000000000002d0))
```

### `herald` *distribution* *modes* *pattern*

Condition *distribution* on the herald: the modes *modes* reporting
*pattern*, a list of counts in the order of *modes*. Returns two values:
the conditional distribution of the other modes, in increasing order,
and the success probability, the probability of the herald. When that
is zero, the distribution is `nil`. A *pattern* of a length other than
*modes*' signals `dimension-mismatch`.

```lisp
(herald (output-distribution *bs* '(1 1)) '(1) '(0))
; => (((2) . 1.0d0)), 0.5000000000000002d0
(herald (output-distribution *bs* '(1 1)) '(1) '(1))
; => NIL, 0.0d0
```

### `postselect` *distribution* *predicate*

Condition *distribution* on the patterns for which *predicate*, a
function of one pattern, returns true. Returns the conditional
distribution and the success probability; when that is zero, the
distribution is `nil`. *predicate* receives a copy of each pattern, so
it can't change the distribution.

```lisp
(postselect (output-distribution *bs* '(1 1)) (lambda (p) (= (first p) 2)))
; => (((2 0) . 1.0d0)), 0.5000000000000002d0
```

## Sources

Checked on 2026-12-18 (M10, F10.1). Publication details are from the
arXiv abstract pages and Crossref.

- S. Scheel, "Permanents in linear optical networks",
  arXiv:quant-ph/0406127 (v1 only, 2004-06-18; arXiv lists no journal
  version). Its Eq. 10 (Sec. III) is the amplitude above: the permanent
  of the matrix with rows and columns repeated, over the square roots of
  the factorials.
- P. R. Halmos, "Normal dilations and extensions of operators", *Summa
  Brasil. Math.* 2, 125–134 (1950). The details were confirmed through
  O. M. Shalit's survey (arXiv:0902.3989, its reference [Hal50]), which
  credits Halmos with showing that every contraction has a unitary
  dilation. Halmos's paper itself was not read, so the explicit block
  form W is the standard one rather than a quotation; the tests check
  that W is unitary and that its top-left block is *T*.
- M. C. Tichy, "Sampling of partially distinguishable bosons and the
  relation to the multidimensional permanent", *Phys. Rev. A* 91, 022316
  (2015-02-17), doi:10.1103/PhysRevA.91.022316; arXiv:1410.7687, v1
  2014-10-28 to v3 2015-02-18. Eq. 22 is the probability above: a sum
  over permutations of products of Gram-matrix entries times the
  permanent of an entrywise product, normalised by ∏ *s*ᵢ! *t*ⱼ!. This
  page sums over σ where Tichy sums over ρ = σ⁻¹, which gives the same
  terms.
- V. S. Shchesnovich, "Partial indistinguishability theory for
  multiphoton experiments in multiport devices", *Phys. Rev. A* 91,
  013844 (2015-01-29), doi:10.1103/PhysRevA.91.013844; arXiv:1410.1506
  (as "multi-photon"), v1 2014-10-06 to v7 2015-01-29. Its general form
  (Eq. 9) and its forms with an entrywise product (Eqs. 66 and 69) cover
  the formula above, which is not written there in this form.

See also: [the documentation index](README.md), [matrices](matrices.md),
[permanents](permanents.md), [conditions](conditions.md).
