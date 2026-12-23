# Random streams

Package: `cl-photonic/streams`, also exported from `cl-photonic`. Added in
0.4.0.

A **random stream** gives uniform random numbers that are the same on every
Lisp, and that can be reached in any order. Number *n* of a stream is a
function of the stream's key and *n* alone, and a stream has 2⁶⁴ substreams,
one for each index, so each part of a computation can have its own numbers
whatever the others do. Every function of the library that takes
*random-state* accepts a stream there. The layer is pure Common Lisp and
uses only `common-lisp` and `cl-photonic/conditions`. It also holds the one
source of uniform numbers that the layers above share.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them.

## Streams and substreams

### `make-random-stream` *seed*

A random stream, at its start. *seed* is its key, an integer from 0 below
2¹²⁸; anything else signals [`argument-error`](conditions.md). Different
seeds give unrelated streams, consecutive ones included.

### `stream-uniform` *stream*

The next number of *stream*, a double-float in [0, 1) that is a multiple of
2⁻⁵³. The stream moves on by one.

```lisp
(defparameter *stream* (make-random-stream 1))
(list (stream-uniform *stream*) (stream-uniform *stream*))
; => (0.722370505832397d0 0.12676330631444088d0)
```

### `substream` *stream* *index*

Substream *index* of *stream*, an integer from 0 below 2⁶⁴, as a new stream
at its start. It depends on *stream*'s key and on *index*, not on how much
was drawn from *stream*, which it leaves alone.

```lisp
(stream-uniform (substream *stream* 5))  ; => 0.36202837697297163d0
(stream-uniform (substream (make-random-stream 1) 5))  ; => 0.36202837697297163d0
```

A stream isn't meant to be drawn from by two threads at once. Give each its
own substream, as the samplers do when they use [threads](parallel.md).

### `random-stream-p` *object*

True when *object* is a stream, an instance of the class `random-stream`.

## Drawing samples from a stream

Pass a stream for *random-state*:

```lisp
(defparameter *u*
  (random-unitary 4 :random-state (make-random-stream 7)))
(boson-samples *u* '(1 1 1 0) 4 :random-state (make-random-stream 2026))
; => ((0 3 0 0) (1 1 0 1) (0 1 1 1) (0 0 0 3))
```

The three samplers, `boson-samples`, `lossy-boson-samples` and
`gaussian-samples`, and `detect` through them, give **each sample a substream
of its own**. So sample *i* depends on the stream and on *i*, not on the
samples before it, and asking for more samples keeps the ones already drawn:

```lisp
(boson-samples *u* '(1 1 1 0) 2 :random-state (make-random-stream 2026))
; => ((0 3 0 0) (1 1 0 1))
```

A sampler's call moves the stream on, so a second call with the same stream
draws other samples. `random-unitary`, `random-coupler-errors`,
`characterise`, `reconstruct-transfer-matrix` and `characterise-device` draw
from the stream one number after another. When *uniform* is given, it is used
and the stream is left alone.

The numbers of a stream are the same on every Lisp, and the tests check that
on fixed cases. A matrix or a probability computed from them can still differ
between Lisps in its last digits, because `log`, `sin` and `cos` may, so a
sample drawn at the very edge between two outcomes could too.

### Another generator

*uniform* takes any function of no arguments that returns reals in [0, 1), so
any generator fits there with no change to the library. With
[CL-ISAAC](https://github.com/thephoeron/cl-isaac), a cryptographic
generator:

```
(ql:quickload "cl-isaac")
(let ((context (cl-isaac:init-self-seed :is64 t)))
  (boson-samples *u* '(1 1 1 0) 4
                 :uniform (lambda () (* (cl-isaac:rand-bits-64 context 53)
                                        (scale-float 1d0 -53)))))
```

That gives one sequence, without substreams: the samples then depend on their
order.

## The generator

The generator is Threefry-4x32 with 20 rounds, of the Random123 family (J. K.
Salmon, M. A. Moraes, R. O. Dror and D. E. Shaw, "Parallel random numbers: as
easy as 1, 2, 3", SC11, 2011). It maps a key of four 32-bit words and a
counter of four 32-bit words to four 32-bit words, by additions modulo 2³²,
rotations and exclusive ors, so a Lisp without fast 64-bit integers can run it
too. For one key it is a bijection of the counter.

The key is the seed, its low word first. The counter's last word says what a
block is for, so the uses never share one:

| Counter | The block is |
|---------|--------------|
| (*n*₀, *n*₁, 0, 0) | numbers 2*n* and 2*n* + 1 of the stream, *n* = *n*₀ + 2³² *n*₁ |
| (*i*₀, *i*₁, 0, 1) | the key of substream *i* |
| (*n*₀, *n*₁, 0, 2) | the key of the stream a sampler's call takes at position *n* |

A number is made from two words *a* and *b*, as
(⌊*a*/2⁵⌋ · 2²⁶ + ⌊*b*/2⁶⌋) / 2⁵³.

Used this way it is a generator for simulation, not for secrets: a seed is no
password.

## How the layer is tested

The cl-falsify suite `streams` checks the generator against Random123's three
published vectors for 20 rounds; streams, substreams and a sampler's stream
against numbers computed with Random123's own C code; that substreams don't
depend on position; Pearson's χ² test on 64 bins for one stream, neighbours in
it, the first numbers of consecutive substreams, and those of consecutive
seeds; the same test for samples drawn one substream each against the exact
distributions, with and without loss, with partial distinguishability and for
Gaussian light; each function that takes a stream; fixed samples that every
Lisp must reproduce; wrong arguments; and a check that every export is tested.

## Sources

- Random123 (<https://github.com/DEShawResearch/random123>, Copyright
  2010–2012, D. E. Shaw Research, under a three-clause BSD licence), read
  2026-12-22: the rotation and key-schedule constants
  (`include/Random123/threefry.h`) and the test vectors
  (`tests/kat_vectors`). The Lisp code is this library's own.
- The paper above was not read: the copy its authors host could not be
  reached. That Threefry passes the usual batteries of statistical tests is
  its authors' claim, and was not checked here beyond the tests above.

See also: [the documentation index](README.md), [sampling](sampling.md),
[matrices](matrices.md), [conditions](conditions.md).
