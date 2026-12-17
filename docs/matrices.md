# Matrices

Package: `cl-photonic.matrices`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md), milestone M2.

**Status: stub.** This layer exports nothing yet. Its API is documented
here as it is built.

The layer will hold complex double-float matrices with a small,
self-contained linear-algebra core: products, adjoints, identity and
permutation matrices, Householder QR, unitarity checks with a stated
tolerance, and Haar-random unitaries by Mezzadri's method.  Matrices are
plain two-dimensional arrays of complex double-floats at the API, in pure
Common Lisp, with no foreign libraries (decision D2).

See also: [the documentation index](README.md).
