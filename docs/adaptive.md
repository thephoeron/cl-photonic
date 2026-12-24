# Adaptive networks

Package: `cl-photonic/adaptive`, also exported from `cl-photonic`. Added in
0.7.0.

In a machine with **feed-forward**, detectors read some of the modes while the
rest of the light waits, and what they report chooses the network the rest goes
through next. The layer describes such a program, and gives the probability
of one record, the whole distribution, and samples, all exact. A
[device](devices.md#feed-forward) can run one.

It uses `common-lisp` and `cl-photonic/conditions`, and imports the symbols it needs
from the [matrices](matrices.md), [meshes](meshes.md), [permanents](permanents.md),
[photons](photons.md), [Gaussian](gaussian.md) and [sources](sources.md) layers,
as the [README](../README.md#packages) counts them, with internal helpers
of theirs and of the [streams](streams.md) and [sampling](sampling.md) layers.
Tables and samples can use several [threads](parallel.md), with the same results.

Every example below was run against the library on SBCL 2.6.11; printed results
are as SBCL prints them. They use this program: two photons meet on a
balanced beam splitter, a detector reads the first mode, and if it saw nothing the
second and a third mode go through another one.

```lisp
(defparameter *bs*
  (let ((h (sqrt 0.5d0)))
    (make-complex-matrix 2 2 :initial-contents (list (list h h) (list h (- h))))))

(defparameter *program*
  (make-adaptive-program (embed-unitary *bs* '(0 1) 3)
                         (list (list :read '(0) :to '(1 2)
                                     :network (lambda (record) (if (equal record '(0)) *bs* nil))))))
```

## Every run is one fixed network

A program sends light through *U* and reads the modes *S*₁, seeing *r*₁. It then
applies *V*(*r*₁) to modes not read yet, reads *S*₂, and so on. For a whole record *r* let

    W(r) = … (1 ⊕ V(r₁)) U,

the network made of the choices that *r* itself makes.

**Theorem.** The program reports *r* with the probability with which the one fixed network
*W*(*r*) does.

*Proof.* With *E*(*r*₁) the projector on "*S*₁ shows *r*₁", the run's
amplitude is ⟨*r*₂| *V*(*r*₁) *E*(*r*₁) *U* |in⟩. *V*(*r*₁) acts on other modes than
*E*(*r*₁), so the two commute, and the amplitude is
⟨*r*₁, *r*₂| (1 ⊕ *V*(*r*₁)) *U* |in⟩. Repeat for each step. ∎

The proof asks nothing of the input, so it holds for any light:

- **Loss** is a beam splitter to a mode nobody reads. A detector that misses
  photons is loss in front of a perfect one.
- **Internal states** are further modes that every *V* treats alike, while
  detectors see totals.
- **Clicks** stand for all the counts they could be, and those all follow the same path.

*W*(*r*) differs from record to record, so the table over all *r* belongs to no single
network. It still sums to 1: each *V* keeps the photons it is given, so summing over
the later readings leaves the chance of the earlier ones. For the same reason no later
choice changes the chances of an earlier reading.

## Programs

### `make-adaptive-program` *network* *steps* `&key` *detection*

A program: light goes through *network*, a square complex matrix with
singular values at most 1, and then through each of *steps*, a list of
property lists

    (:read modes :transmission share :to modes :network function).

A step's detectors read the modes `:read`, which nothing touches again. The light in
every other mode not read yet waits, and each photon outlives that with the
probability `:transmission`, 1 by default. Then the modes `:to` go through the network that the function returns:
a matrix whose entry [*a*, *b*] is the amplitude from the *b*-th of `:to` to the *a*-th, or `nil`
for no change. A step without `:to` and `:network` only reads and waits. After the last step every mode left is read. *detection* is
what every detector reports, `:number-resolving`, the default, or `:threshold`.

The function is called with the record so far, a fresh list of what was reported
for every mode read, in the order the steps list them. It is called from the
caller's thread only, once for each record met in a call, and must always
return the same network for the same record. Signals `argument-error` for steps
or networks it can't use.

`adaptive-program-modes`, `adaptive-program-network`, `adaptive-program-steps` and
`adaptive-program-detection` read an `adaptive-program`, and
`adaptive-program-p` recognises one.

### `adaptive-network` *program* *pattern*

The one network *W*(*r*) that acts as *program* does on the runs that report
*pattern*, a fresh matrix. Only the modes the steps read decide which it is.

```lisp
(unitarity-deviation (adaptive-network *program* '(0 1 1)))
;; => 6.843874359417885d-16
(aref (adaptive-network *program* '(2 0 0)) 2 2)
;; => #C(1.0d0 0.0d0)
```

## Probabilities

### `adaptive-probability` *program* *light* *pattern* `&key` *gram*

The probability of *pattern* when *light* enters: a Fock state, whose photons can
have the Gram matrix *gram*, a [photon source](sources.md) or a [Gaussian
state](gaussian.md). It costs what one outcome of a fixed network does, except for a
source that keeps only the runs with enough photons: which runs those are depends on
every path, so its whole table is computed.

```lisp
(adaptive-probability *program* '(1 1 0) '(0 2 0))
;; => 0.12500000000000008d0
(adaptive-probability *program* '(1 1 0) '(1 1 0))
;; => 0.0d0
```

The two photons never part at the first beam splitter, so the detector sees both or none.

### `adaptive-distribution` *program* *light* `&key` *gram* *photons*

Every pattern with its probability, over all the paths, a fresh list in pattern
order. Photon counts of a Gaussian state never end, so *photons*, the most to
list, is required for them and for nothing else; the second value, for a Gaussian state only, is the
probability left out, or for clicks a bound on the rounding error.

```lisp
(remove 0 (adaptive-distribution *program* '(1 1 0)) :key #'cdr :test (lambda (zero p) (< (- p zero) 1d-12)))
;; => (((2 0 0) . 0.5000000000000002d0) ((0 2 0) . 0.12500000000000008d0)
;;     ((0 1 1) . 0.2500000000000002d0) ((0 0 2) . 0.12500000000000008d0))
```

## Samples

### `adaptive-samples` *program* *light* *count* `&key` *gram* *random-state* *uniform*

*count* runs, a fresh list of patterns, for a Fock state or a photon source.
Numbers are drawn as for [`boson-samples`](sampling.md): with a random stream, each run has a
substream of its own. Gaussian states can't be sampled through a program yet, and
signal `argument-error`.

```lisp
(adaptive-samples *program* '(1 1 0) 5 :random-state (make-random-stream 1))
;; => ((0 1 1) (0 2 0) (2 0 0) (0 1 1) (0 2 0))
```

### How they are drawn

The first network is sampled by [Clifford and Clifford's algorithm](sampling.md#exact-boson-sampling),
and each later one is taken **one beam splitter at a time**.

**Theorem.** Let *x* be a sample of the network *W*, and let *W*′ be *W* and then a beam splitter
on the modes *a* and *b*. Keep every count of *x* but those of *a* and *b*, whose sum is
*n*, and draw (*k*, *n* − *k*) afresh with chances proportional to
*P*_*W*′(*x* with (*k*, *n* − *k*)). The result is a sample of *W*′.

*Proof.* The splitter changes neither the other counts nor the sum, so these have
the same joint law under *W* and *W*′. The new pair is drawn from its law under *W*′
given them. ∎

Reading a mode fixes a count that no later splitter touches, so nothing is ever
rejected, whatever the number of steps. A splitter that meets *n* photons takes *n* + 1
permanents of the size of the whole run; a phase or a swap takes none, and neither does losing photons, since the
lost light's row is a multiple of the mode's own. A lossy network is taken apart into
splitters, losses and splitters. Photons whose internal states are orthogonal don't
interfere, so each such group is redrawn by itself while the step's function sees the total.

A source's rule of fewest photons is met by drawing the whole run again; after a
million runs without one to keep, `adaptive-samples` signals `argument-error`.

This is the idea of Bravyi, Gosset and Liu for qubit circuits, applied to photon
counts. Senellart et al. name the same adaptation in a preprint of November 2026,
so no novelty is claimed.

## Limits

- **Size.** Limits are those of the layer of each kind of light: `*photon-limit*`,
  `*distinguishability-limit*` for sources, Gram matrices and a Fock state through a
  lossy program, and `*hafnian-limit*`. Whole tables cost what they cost without
  feed-forward, or more, since each path has a network of its own.
- **Not modelled:** dark counts, dead time, and phases that drift while the light waits.

On SBCL 2.6.11 on an Intel Xeon at 2.10 GHz in a shared cloud workspace, one
sample of 6 photons in 12 modes with four steps took about 0.01 seconds, and one of 10
photons in 20 modes with four steps about 0.1.

## How the layer is tested

The cl-falsify suite `adaptive` has 12 tests. The reference takes the steps one after
another, as the machine does: the state is a polynomial in the creation
operators of every mode, internal states and lost light included, a network
replaces each operator by a sum, and a detector keeps the terms that agree with what it
reports. It never forms the network of a whole path. Random programs of up to
three steps agree with it within 10⁻¹², with loss, internal states, sources and
Gaussian light. The sampler's whole law is carried through its splitters, losses and
swaps without drawing, and equals the exact table, also behind networks that only swap modes
or let no light through on some of their ways; its samples pass Pearson's χ² test.
Other tests check that later choices change no earlier reading, what a step's function is asked, limits
and hostile arguments. Under sb-cover 148 of the 154 branches of `src/adaptive.lisp` are taken. Four of
the others are type checks of slots that only the layer fills, one is for an outcome of a splitter that
is practically impossible, and one is for a source whose rule no run has met after a million draws. Each of the
deliberate breaks of the layer in `tests/tools/deliberate-breaks.lisp` is caught.

## Sources

- S. Bravyi, D. Gosset and Y. Liu, "How to simulate quantum measurement without
  computing marginals", *Phys. Rev. Lett.* 128, 220503 (2022),
  doi:10.1103/PhysRevLett.128.220503; read in arXiv:2112.08499 v2, not compared with the
  published text.
- J. Senellart et al., arXiv:2611.11044 v2 (2026); no journal reference.
- U. Chabaud et al., *Quantum* 5, 496 (2021), arXiv:2102.04579: adaptive linear optics;
  its abstract only was read.
- The proofs are this page's own.

See also: [the documentation index](README.md), [devices](devices.md#feed-forward),
[entangled states](entanglement.md) and [heralded experiments](heralded-experiments.md).
