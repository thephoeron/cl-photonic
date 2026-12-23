# Matrices

Package: `cl-photonic/matrices`, also exported from `cl-photonic`.

A small, self-contained complex linear-algebra core for the layers above
it: complex double-float matrices, products, adjoints, identity and
permutation matrices, Householder QR, unitarity checks with a stated
tolerance, and Haar-random unitaries by Mezzadri's method. It is pure
Common Lisp, with no foreign libraries, uses `common-lisp` and
`cl-photonic/conditions`, and imports one internal function, the source of
uniform numbers, from [`cl-photonic/streams`](streams.md). It also holds the
internal [arithmetic](permanents.md#arithmetic-scaling-and-chunks) that the
kernels of the layers above share. Matrices are plain two-dimensional arrays, so
a foreign library such as magicl could be added later if it is ever
needed.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them.

## Matrices

A matrix is a plain two-dimensional Lisp array whose elements are
`(complex double-float)`. Functions here make arrays specialised to that
element type where the implementation offers one, and accept any
two-dimensional array whose elements are all complex double-floats.
Results are always fresh arrays; no function modifies its arguments.

Bad arguments signal `cl-photonic/conditions:argument-error`, naming the
operator and the argument. Matrices of the wrong shape for an operation
signal `cl-photonic/conditions:dimension-mismatch`.

### Type `complex-matrix`, function `complex-matrix-p` *object*

`complex-matrix-p` is true when *object* is a two-dimensional array whose
elements are all complex double-floats, whatever its declared element
type; `complex-matrix` is the type of such objects.

```lisp
(typep (identity-matrix 2) 'complex-matrix)                 ; => T
(complex-matrix-p (make-array '(2 2) :initial-element 0))   ; => NIL
```

### `make-complex-matrix` *rows columns* `&key` *initial-element initial-contents*

A *rows* × *columns* matrix. Every entry is *initial-element* (a number,
default 0), unless *initial-contents* is given: a two-dimensional array,
or a sequence of *rows* sequences of *columns* numbers each. Real and
rational numbers become complex double-floats. Contents of the wrong
dimensions signal `dimension-mismatch`; a negative size, a non-number or a
number too large for a double-float signals `argument-error`.

```lisp
(make-complex-matrix 2 2 :initial-contents '((1 #C(0 1)) (0 2)))
;; => #2A((#C(1.0d0 0.0d0) #C(0.0d0 1.0d0)) (#C(0.0d0 0.0d0) #C(2.0d0 0.0d0)))
```

### `matrix-rows` *matrix*, `matrix-columns` *matrix*

The number of rows and of columns of *matrix*.

```lisp
(matrix-rows (make-complex-matrix 2 3))   ; => 2
```

### `copy-matrix` *matrix*

A fresh matrix with the same entries as *matrix*.

### `identity-matrix` *n*

The *n* × *n* identity.

```lisp
(identity-matrix 2)
;; => #2A((#C(1.0d0 0.0d0) #C(0.0d0 0.0d0)) (#C(0.0d0 0.0d0) #C(1.0d0 0.0d0)))
```

### `permutation-matrix` *permutation*

The permutation matrix *P* of *permutation*, a sequence holding each of
0, …, *n* − 1 once. *P* sends mode *j* to mode `(elt permutation j)`:
*P*[*p*(*j*), *j*] = 1, so *P* *e*ⱼ = *e*ₚ₍ⱼ₎, and
*P*(*q*)·*P*(*p*) = *P*(*q* ∘ *p*). A sequence that is not a permutation
signals `argument-error`.

```lisp
(permutation-matrix '(1 2 0))
;; => #2A((#C(0.0d0 0.0d0) #C(0.0d0 0.0d0) #C(1.0d0 0.0d0))
;;        (#C(1.0d0 0.0d0) #C(0.0d0 0.0d0) #C(0.0d0 0.0d0))
;;        (#C(0.0d0 0.0d0) #C(1.0d0 0.0d0) #C(0.0d0 0.0d0)))
```

### `matrix*` *matrix* `&rest` *more*

The product *matrix* · *more*₁ · … · *more*ₖ, left to right. With one
argument, a copy of it. A factor whose rows don't match the columns of the
product so far signals `dimension-mismatch`, with the expected and actual
dimensions of that factor.

```lisp
(matrix* (permutation-matrix '(1 0))
         (make-complex-matrix 2 2 :initial-contents '((1 2) (3 4))))
;; => #2A((#C(3.0d0 0.0d0) #C(4.0d0 0.0d0)) (#C(1.0d0 0.0d0) #C(2.0d0 0.0d0)))

(handler-case (matrix* (identity-matrix 2) (identity-matrix 3))
  (cl-photonic/conditions:dimension-mismatch (c) (format nil "~A" c)))
;; => "MATRIX*: expected dimensions (2 3), but got (3 3)."
```

### `adjoint` *matrix*

The conjugate transpose *M*\*.

```lisp
(adjoint (make-complex-matrix 1 2 :initial-contents '((#C(1 2) 3))))
;; => #2A((#C(1.0d0 -2.0d0)) (#C(3.0d0 -0.0d0)))
```

### `frobenius-norm` *matrix*, `frobenius-distance` *matrix other*

‖*M*‖ = (Σ |*m*ᵢⱼ|²)^½, and ‖*M* − *N*‖ for two matrices of the same
dimensions (else `dimension-mismatch`). Both are double-floats. The
entries are divided by the largest of their parts before they are
squared, so no square overflows or leaves the normal range: CLISP and
ABCL signal `floating-point-underflow` when a product does.

```lisp
(frobenius-norm (make-complex-matrix 2 2 :initial-contents '((3 0) (0 #C(0 4)))))
;; => 5.0d0
(frobenius-distance (identity-matrix 2) (make-complex-matrix 2 2))
;; => 1.4142135623730951d0
```

## Householder QR

### `qr-decomposition` *matrix*

Returns two values *Q* and *R* with *matrix* = *QR*: *Q* is an *m* × *m*
unitary and *R* is *m* × *n* upper triangular, with exact zeros below its
diagonal. It is the full QR by complex Householder reflections: at column
*k*, the reflection sends the column's part *x* from row *k* down to
α*e*₁ with α = −(*x*₁/|*x*₁|)‖*x*‖ (α = −‖*x*‖ when *x*₁ = 0), the sign
that avoids cancellation. So the diagonal of *R* is not made real or
positive; `random-unitary` corrects for that. A zero column is left as it
is. *Matrix* may have any dimensions, including zero.

```lisp
(qr-decomposition (make-complex-matrix 2 2 :initial-contents '((3 1) (4 2))))
;; => #2A((#C(-0.6000000000000001d0 0.0d0) #C(-0.8d0 0.0d0))
;;        (#C(-0.8d0 0.0d0) #C(0.6d0 0.0d0))),
;;    #2A((#C(-5.0d0 -0.0d0) #C(-2.2d0 0.0d0))
;;        (#C(0.0d0 0.0d0) #C(0.3999999999999999d0 0.0d0)))
```

## Unitarity checks

The deviation of a square matrix *U* from unitarity is the Frobenius
distance ‖*U*\**U* − *I*‖. A matrix passes a check when its deviation is
at most the tolerance.

### Variable `*unitarity-tolerance*`

The default tolerance of the checks below: `1d-10`. A product of a few
dozen exact unitaries in double precision has a deviation near 1e-15, so
the default leaves a wide margin for rounding while catching any real
error.

### `unitarity-deviation` *matrix*

‖*U*\**U* − *I*‖ as a double-float. A matrix that isn't square signals
`dimension-mismatch`.

```lisp
(unitarity-deviation (make-complex-matrix 1 1 :initial-element 2))   ; => 3.0d0
```

### `unitaryp` *matrix* `&key` *tolerance*

Two values: true when the deviation of *matrix* is at most *tolerance*
(default `*unitarity-tolerance*`, a non-negative real), and the deviation.

```lisp
(unitaryp (identity-matrix 3))                                           ; => T, 0.0d0
(unitaryp (make-complex-matrix 2 2 :initial-contents '((1 1) (0 1))))  ; => NIL, 1.7320508075688772d0
```

### `ensure-unitary` *matrix* `&key` *tolerance operator*

Returns *matrix* when it passes the check, and otherwise signals
`cl-photonic/conditions:not-unitary` with its deviation and the
tolerance. *Operator* (default `ensure-unitary`) names the caller in the
condition, so a layer above can check its input and report its own name.

```lisp
(handler-case (ensure-unitary (make-complex-matrix 1 1 :initial-element 2))
  (cl-photonic/conditions:not-unitary (c) (format nil "~A" c)))
;; => "ENSURE-UNITARY: the matrix is not unitary: its deviation 3.0d0 exceeds the tolerance 1.0d-10."
```

## Haar-random unitaries

### `random-unitary` *n* `&key` *random-state uniform*

A random *n* × *n* unitary distributed by Haar measure on U(*n*), by
Mezzadri's method (F. Mezzadri, "How to generate random matrices from the
classical compact groups", *Notices of the AMS* 54, 2007;
arXiv:math-ph/0609050, v1 2006-09-18, v2 2007-02-27, checked 2026-12-18;
the journal's pages were not checked): fill *Z* with
independent standard complex Gaussians (by Box–Muller), factor
*Z* = *QR*, and return *Q* · diag(*r*ⱼⱼ/|*r*ⱼⱼ|). Without the last step
*Q* would depend on the QR's phase convention and would not be
Haar-distributed.

Uniform numbers come from *uniform*, a function of no arguments returning
reals in [0, 1), when it is given; otherwise from *random-state* (default
`*random-state*`), a random state or a [random stream](streams.md).
`cl:random` sequences differ between implementations, so pass a stream to draw
from the same numbers on every implementation; the matrix can still differ in
its last digits, since `log`, `sin` and `cos` may.

```lisp
(unitaryp (random-unitary 4 :random-state (sb-ext:seed-random-state 7)))
;; => T, 6.926566416855939d-16
(unitaryp (random-unitary 4 :random-state (make-random-stream 7)))
;; => T, 8.485901285110424d-16
```

The test suite checks the distribution: for *n* = 2, 3 and 5, with 2000
matrices each, Kolmogorov–Smirnov tests that |*U*ᵢⱼ|² is Beta(1, *n* − 1)
and arg *U*ᵢⱼ uniform, and a z-test that the mean of |tr *U*|² is 1
(Diaconis and Shahshahani), at a family-wise significance level of
10⁻⁶ (Bonferroni over the nine tests).

See also: [the documentation index](README.md), [conditions](conditions.md).
