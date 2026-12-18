# Permanents

Package: `cl-photonic/permanents`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md),
milestone M4 (features F4.1 and F4.2).

The layer computes exact matrix permanents by Ryser's and Glynn's
formulas, both in Gray-code order, and sets the photon count past which
the library refuses an exact permanent. It is pure Common Lisp. It uses
`common-lisp` and `cl-photonic/conditions`, and imports one symbol,
`complex-matrix-p`, from [`cl-photonic/matrices`](matrices.md).

The permanent of an *n*×*n* matrix *A* is the sum, over the permutations
σ of 0 … *n*−1, of the products *a*₀,σ(0) *a*₁,σ(1) ⋯ *a*ₙ₋₁,σ(n−1): the
determinant without its signs. The amplitude for *n* photons to go from
*n* input modes to *n* output modes of a linear-optical network is the
permanent of the *n*×*n* submatrix of its unitary on those modes, which
is what the photons and sampling layers (M5, M6) will use it for.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them.

## The formulas (F4.1)

- **Ryser** (H. J. Ryser, *Combinatorial Mathematics*, 1963; the book
  was not checked, and the formula is tested against the definition):
  perm *A* = (−1)ⁿ Σ_S (−1)^|S| ∏ᵢ Σ_{j∈S} *a*ᵢⱼ, over the non-empty
  subsets *S* of the columns: 2ⁿ − 1 terms.
- **Glynn** (D. G. Glynn, "The permanent of a square matrix",
  *European J. Combin.* 31(7), 1887–1891, 2010,
  doi:10.1016/j.ejc.2010.01.010, checked on Crossref 2026-12-18):
  perm *A* = 2^−(n−1) Σ_δ (∏ₖ δₖ) ∏ⱼ Σᵢ δᵢ *a*ᵢⱼ, over the sign vectors
  δ ∈ {±1}ⁿ with δ₀ = +1: 2ⁿ⁻¹ terms.

Both visit their subsets or sign vectors in Gray-code order, so that one
column (Ryser) or one sign (Glynn) changes per step and each term costs
*O*(*n*) rather than *O*(*n*²): about *n*·2ⁿ operations for Ryser and
*n*·2ⁿ⁻¹ for Glynn. Glynn's formula is the default: it has half the
terms, and on SBCL it takes about half the time (see the timing table).

The arithmetic is in double-floats throughout. On random complex
matrices of up to 8 rows, both formulas agree with the exact permanent
to within 10⁻¹⁶ of the size of the largest product they add up (the
largest product of row and column sums of absolute values); on
Haar-random unitaries of up to 14 modes the two formulas agree with each
other to within 10⁻¹⁵.

The naive permanent, the sum over all *n*! permutations, lives only in
the tests (`tests/permanents.lisp`). There it is computed exactly, in
rational arithmetic, as the reference both formulas are checked against.
The library doesn't export it.

### `permanent` *matrix* `&key` *method limit*

The permanent of the square complex matrix *matrix* (as
[`complex-matrix-p`](matrices.md) defines it), as a complex double-float.
*method* is `:glynn` (the default) or `:ryser`. The permanent of the 0×0
matrix is 1.

When *matrix* is *n*×*n* with *n* greater than *limit* (an integer from
0 to 62, by default `*photon-limit*`), `permanent` signals
[`photon-limit-exceeded`](conditions.md) with *n* as its photon count,
before doing any of the work. Anything that isn't a square complex
matrix, a method other than those two, or a limit outside 0 to 62
signals `argument-error`, naming `permanent` and the argument.

```lisp
(permanent (make-complex-matrix 2 2 :initial-contents '((1 2) (3 4))))
;; => #C(10.0d0 0.0d0)
(permanent (make-complex-matrix 3 3 :initial-element 1) :method :ryser)
;; => #C(6.0d0 0.0d0)
(permanent (make-complex-matrix 0 0))
;; => #C(1.0d0 0.0d0)
```

The balanced beam splitter's permanent is 0: two identical photons that
enter its two inputs never leave by different outputs (the Hong–Ou–Mandel
effect).

```lisp
(let ((h (sqrt 0.5d0)))
  (permanent (make-complex-matrix 2 2 :initial-contents
                                  (list (list h h) (list h (- h))))))
;; => #C(0.0d0 0.0d0)
```

On a matrix that isn't exactly representable, the two formulas round
differently in the last places:

```lisp
(let ((u (random-unitary 4 :random-state (sb-ext:seed-random-state 7))))
  (list (permanent u) (permanent u :method :ryser)))
;; => (#C(0.1218202494487359d0 0.009911226633780912d0)
;;     #C(0.12182024944873598d0 0.009911226633780953d0))
```

### `permanent-methods`

The methods `permanent` offers, as a fresh list of keywords, the default
first.

```lisp
(permanent-methods)   ; => (:GLYNN :RYSER)
```

## The photon limit (F4.2)

### Variable `*photon-limit*`

The largest number of photons, that is the largest matrix size, for
which the library computes a permanent exactly: 25 unless rebound. Past
it, `permanent` signals `photon-limit-exceeded` rather than start a
computation of about *n*·2ⁿ⁻¹ steps. Bind it, or pass `:limit`, to go
further. It must be an integer from 0 to 62: the Gray-code counters are
declared as 62-bit unsigned integers, and a permanent of 62 photons
would take far longer than anyone would wait.

```lisp
*photon-limit*   ; => 25
(handler-case (permanent (make-complex-matrix 30 30))
  (photon-limit-exceeded (c) (princ-to-string c)))
;; => "PERMANENT: 30 photons exceed the limit of 25 for exact computation."
```

The pitch says that past the limit the library "refuses or samples, and
says which". The [sampling layer](sampling.md) (M6) samples exactly up
to the same limit and refuses past it too; it signals
[`method-substituted`](conditions.md) when it uses a method other than
the one asked for.

### Timing

One permanent of a Haar-random unitary, in seconds of wall-clock time,
on SBCL 2.6.11 on one core of an Intel Xeon at 2.10 GHz in a shared
cloud workspace, so the times wander by tens of per cent from run to
run. Below 20 photons each time is the fastest of three batches of at
least 0.2 s; from 20 photons on, it is one run.
`tests/tools/timing.lisp` remakes the table on any machine (it uses
SBCL's `seed-random-state`, so it runs on SBCL only):

```
sbcl --non-interactive --no-userinit --load tests/tools/timing.lisp
```

| Photons | Glynn (s) | Ryser (s) |
|---------|-----------|-----------|
| 10 | 0.00002 | 0.00003 |
| 12 | 0.00008 | 0.00018 |
| 14 | 0.00034 | 0.00059 |
| 16 | 0.0022 | 0.0026 |
| 18 | 0.0069 | 0.016 |
| 20 | 0.044 | 0.072 |
| 21 | 0.062 | 0.18 |
| 22 | 0.25 | 0.34 |
| 23 | 0.26 | 0.59 |
| 24 | 0.76 | 1.5 |
| 25 | 1.5 | 3.1 |
| 26 | 4.2 | 6.5 |
| 27 | 7.0 | 12 |
| 28 | 14 | 23 |

Each photon more roughly doubles the time. The default limit, 25, is
where one permanent by Glynn's formula takes a second or two on SBCL.
The other Lisps in CI run the tests but aren't timed, and are likely to
be slower.

See also: [the documentation index](README.md), [matrices](matrices.md),
[conditions](conditions.md).
