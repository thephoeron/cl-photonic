# Hafnians

Package: `cl-photonic/hafnians`, also exported from `cl-photonic`. Added in
0.3.0.

The layer computes exact hafnians and loop hafnians, by two methods, and sets
the matrix size past which the library refuses them. The
[Gaussian layer](gaussian.md) uses them for photon-counting probabilities. It
is pure Common Lisp. It uses `common-lisp` and `cl-photonic/conditions`, and
imports `complex-matrix-p` from [`cl-photonic/matrices`](matrices.md), with
nine internal helpers of the matrices and permanents layers for the
[arithmetic](permanents.md#arithmetic-scaling-and-chunks) that the kernels
share. Its sums can use several [threads](parallel.md), with the same results.

## What is computed

Split the indices 0 … *M*−1 of a symmetric *M*×*M* matrix *A* into pairs
{*i*, *j*} and single indices {*i*}. The **loop hafnian** is the sum, over all
such splittings, of the product of *a*ᵢⱼ over the pairs and of *a*ᵢᵢ over the
single indices, the loops. The **hafnian** is the same sum over the splittings
into pairs alone: it ignores the diagonal, and it is 0 when *M* is odd. Both
read only the diagonal and the entries above it, so a matrix is taken to be
symmetric whatever lies below its diagonal.

The hafnian generalises the permanent: for an *n*×*n* matrix *G*, the hafnian
of the 2*n*×2*n* matrix [[0, *G*], [*G*ᵀ, 0]] is the permanent of *G*, because
each perfect matching of that matrix pairs every row index with one column
index. The tests check this against [`permanent`](permanents.md).

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them.

## The two methods

### `:pairs`, Björklund's removal of pairs, extended to loops

A. Björklund, "Counting perfect matchings as fast as Ryser", SODA 2012,
pages 914–921, DOI 10.1137/1.9781611973099.73; read in arXiv:1107.4466 v2
(2011-10-14), sections 3.2 to 3.5. The proceedings were not compared with it.
Its author's affiliation is Lund University.

Björklund removes the indices two at a time, *p* and *q*, and records each way
a matching can pass through them as a label *r* on what remains: the pair
{*p*, *q*} itself, with weight *a*ₚ_q, or a path *j* – *p* … *q* – *k*, which
acts as a new pair {*j*, *k*}:

- factor: 1 + *r* *a*ₚ_q
- pairs: *a*ⱼₖ ← *a*ⱼₖ + *r* (*a*ₚⱼ *a*_qₖ + *a*ₚₖ *a*_qⱼ)

In its polynomial-space form, each of the *M*/2 removals is either counted,
with *r* as a polynomial variable, or skipped, and the result is the sum, over
the 2^(*M*/2) subsets *X* of removals, of (−1)^(*M*/2 − |*X*|) times the
coefficient of *r*^(*M*/2) in the product of the factors.

**The extension to loops is this library's own.** With a loop weight *g*ᵢ on
each index, the matching can also use a loop at *p* or *q*. Both looped adds
*g*ₚ *g*_q to the factor. One looped and the other joined to *j* leaves *j*
needing a partner, which is exactly a loop at *j*:

- factor: 1 + *r* (*a*ₚ_q + *g*ₚ *g*_q)
- loops: *g*ⱼ ← *g*ⱼ + *r* (*g*ₚ *a*_qⱼ + *g*_q *a*ₚⱼ)

An odd *M* gets one more index, with a loop of weight 1 and no pairs, which
changes nothing. The tests check the extension against an enumeration of every
matching, in exact rational arithmetic, on random matrices of up to 10
indices; on four indices, the ten matchings with loops were also checked by
hand.

### `:signs`, a sum over sign vectors

The loop hafnian is the coefficient of *z*₀ ⋯ *z*ₘ₋₁ in
exp(Σᵢ<ⱼ *a*ᵢⱼ *z*ᵢ *z*ⱼ + Σᵢ *a*ᵢᵢ *z*ᵢ): each monomial of that coefficient
picks every index once, as one end of a pair or as a loop. That coefficient
belongs to the polynomial's part of degree *M*, and for a homogeneous
polynomial *P* of degree *M*, the sum of (∏ *d*ᵢ) *P*(*d*) over the sign
vectors *d* ∈ {−1, 1}^*M* is 2^*M* times that coefficient, since every other
monomial cancels. So

> lhaf(*A*) = 2^−*M* Σ_*d* (∏ *d*ᵢ) Σₖ *q*ᵏ/*k*! *l*^(*M*−2*k*)/(*M*−2*k*)!,

with *q* = Σᵢ<ⱼ *a*ᵢⱼ *d*ᵢ *d*ⱼ and *l* = Σᵢ *a*ᵢᵢ *d*ᵢ; the hafnian keeps only
the term *k* = *M*/2. This is the same device as Glynn's formula for the
permanent. The sign vectors are visited in Gray-code order, so the row sums
behind *q* change by one column a step, and *d* and −*d* give the same term:
2^(*M*−1) terms.

### Accuracy and the choice of default

Both methods first scale the matrix by powers of two, the pairs by 4^−*e* and
the loops by 2^−*e*, with *e* the smallest integer that leaves every part
below 1, and multiply the result by 2^(*e* *M*): every term has *M*/2 factors
of 4^*e*. That scaling is exact, where 0.3.0 divided by the largest entry and
so rounded each one. Parts below 2⁻³⁹⁹, about 10⁻¹²⁰, are set to zero before
they are multiplied, as in the [sampling layer](sampling.md), so that CLISP
and ABCL don't trap underflow; a test runs both methods with underflow
trapped, on entries of 10⁻¹⁰⁰ and a pair of 10⁻²⁰⁰ among ones. The terms are
added in fixed chunks along a fixed tree, 8 subsets a chunk for `:pairs` and
2¹² sign vectors for `:signs`, as
[permanents](permanents.md#arithmetic-scaling-and-chunks) are, so the order in
which chunks are computed, by one [thread](parallel.md) or several, changes no
bit. Under sb-cover 48 of the 54 branches
of `src/hafnians.lisp` are taken. The six left belong to two inline
functions, `flush` and `add-shifted-product`: sb-cover counts the separate
copy of each that nothing calls, and not the copies inlined where they are
used. Each of the deliberate breaks of the layer in
`tests/tools/deliberate-breaks.lisp` is caught.

The tests measure each method's error against the exact enumeration, relative
to a bound on the terms it adds up. Over 1500 random matrices of 0 to 11
indices on SBCL, `:pairs` stayed within its bound with the sum of the
matchings' sizes as the scale. `:signs` went up to 9.3 times past that same
bound: like Glynn's formula, its terms follow a product of row sums, which can
be far larger than the hafnian. Against that larger scale it stayed within
0.2 of its bound.

`:pairs` is the default: it is the more accurate, and from about 20 indices
the faster (see the timing table).

### `loop-hafnian` *matrix* `&key` *method limit*

The loop hafnian of the square complex matrix *matrix* (as
[`complex-matrix-p`](matrices.md) defines it), as a complex double-float.
*method* is `:pairs` (the default) or `:signs`. The loop hafnian of the 0×0
matrix is 1.

When *matrix* has more rows than *limit* (an integer from 0 to 62, by default
`*hafnian-limit*`), it signals [`photon-limit-exceeded`](conditions.md) with
the size as its photon count, before doing any of the work. Anything that
isn't a square complex matrix, an unknown method or a limit outside 0 to 62
signals `argument-error`.

```lisp
(loop-hafnian (make-complex-matrix 2 2 :initial-contents '((2 7) (7 5))))
;; => #C(17.0d0 0.0d0)
```

That is the pair, 7, plus the two loops, 2 × 5.

### `hafnian` *matrix* `&key` *method limit*

The hafnian of *matrix*: as `loop-hafnian`, with no loops. It is 0 for a
matrix of odd size and 1 for the 0×0 matrix.

```lisp
(hafnian (make-complex-matrix 2 2 :initial-contents '((2 7) (7 5))))
;; => #C(7.0d0 0.0d0)
(hafnian (make-complex-matrix 4 4 :initial-element 1))
;; => #C(3.0d0 0.0d0)
```

### `hafnian-methods`

The methods `hafnian` and `loop-hafnian` offer, as a fresh list of keywords,
the default first.

```lisp
(hafnian-methods)   ; => (:PAIRS :SIGNS)
```

### Variable `*hafnian-limit*`

The largest matrix size for which `hafnian` and `loop-hafnian` compute: 26
unless rebound, about a second by `:pairs` on SBCL (see the timing table).
Bind it, or pass `:limit`, to go further. It must be an integer from 0 to 62.
A pure Gaussian state's probability of *N* photons needs a loop hafnian of
size *N*, and a mixed state's one of size 2*N*, so the Gaussian layer refuses
past 26 photons from a pure state and past 13 from a mixed one.

## Timing

One loop hafnian of a random symmetric complex matrix with entries in the unit
square, in seconds of wall-clock time, on SBCL 2.6.11 on one core of an
Intel Xeon at 2.10 GHz in a shared cloud workspace, so the
times wander by tens of per cent. `tests/tools/timing.lisp` remakes the table.

| Indices | Pairs (s) | Signs (s) |
|---|---|---|
| 8 | 0.00003 | 0.00002 |
| 12 | 0.00026 | 0.00051 |
| 16 | 0.0028 | 0.01 |
| 20 | 0.03 | 0.20 |
| 22 | 0.095 | 0.89 |
| 24 | 0.30 | 3.94 |
| 26 | 0.90 | 17 |
| 28 | 2.58 | – |

`:pairs` takes about *M*⁵ 2^(*M*/2) operations, `:signs` about *M* 2^*M*. Both
work on typed vectors of real and imaginary parts, and `:pairs` reuses one
workspace for each chunk.

## Sources

- Björklund, as above: the algorithm without loops. The extension to loops,
  and the sum over sign vectors, are derived above and checked by the tests.
- E. R. Caianiello, "On quantum field theory I", *Nuovo Cimento* 10,
  1634–1652 (1953), DOI 10.1007/BF02781659, is credited with introducing the
  hafnian; the paper itself was not read.
