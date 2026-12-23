# Entangled states

Package: `cl-photonic/entanglement`, also exported from `cl-photonic`. Added in
0.7.0.

Measurement-based photonic machines make small entangled states, join them, and
compute by reading them. The layer has published networks that **herald** Bell
and Greenberger–Horne–Zeilinger (GHZ) states of dual-rail qubits, the two types of **fusion** that
join such states, and the **fidelity** with a Bell, GHZ or cluster state, from photon
counts alone and for any light the library takes.

It uses `common-lisp` and `cl-photonic/conditions`, and imports the symbols it needs from the
[matrices](matrices.md), [photons](photons.md), [Gaussian](gaussian.md) and
[sources](sources.md) layers, as the [README](../README.md#packages) counts
them, and `make-adaptive-program` from [`cl-photonic/adaptive`](adaptive.md).

Every example below was run against the library on SBCL 2.6.11; printed results
are as SBCL prints them.

## Qubits, stabilizers and fidelity

A **dual-rail qubit** is one photon in a pair of modes: 0 in the first, 1 in the
second. A list of such pairs says where the qubits are.

A state of *q* qubits is described by *q* independent commuting products of Pauli operators that leave
it as it is, its **stabilizers**, each written as a string with a letter for each qubit and
perhaps a sign: `"XX"` and `"ZZ"` for |00⟩ + |11⟩.

**Fidelity from counts.** The projector on the state is the mean of all 2^*q*
products *s* of its stabilizers, so

    F = 2^−q Σ_s ⟨s⟩.

Each ⟨*s*⟩ is an average of signs over photon counts: a beam splitter on each qubit turns
its Pauli operator into "which mode", and an outcome with one photon a qubit counts with
the parity of the qubits *s* acts on. That needs no density matrix and holds for
mixed light, photons that differ, and loss. It is what experiments do.

### `ghz-stabilizers` *qubits*

### `bell-stabilizers` `&optional` *state*

### `cluster-stabilizers` *qubits* *edges*

The stabilizers of the GHZ state |0…0⟩ + |1…1⟩ of 2 to 12 qubits; of the Bell state `:phi+`
(the default), `:phi-`, `:psi+` or `:psi-`; and of the cluster state of a graph, whose
*edges* are pairs of qubits.

```lisp
(ghz-stabilizers 3)
;; => ("XXX" "ZZI" "IZZ")
(bell-stabilizers :psi-)
;; => ("-XX" "-ZZ")
(cluster-stabilizers 3 '((0 1) (1 2)))
;; => ("XZI" "ZXZ" "IZX")
```

### `measurement-network` *axis*

The 2 × 2 network that lets detectors measure a qubit along *axis*, `:x`, `:y`, `:z` or an
angle *A* for cos *A* X + sin *A* Y: outcome +1 comes out in the first mode, −1 in the second.

### `stabilizer-fidelity` *network* *light* *qubits* *stabilizers* `&key` *herald* *gram*

The fidelity with the state of *stabilizers* when *light* has gone through *network*, in the runs
with exactly one photon in each qubit, and the probability of such a run. *herald* is
what the modes of no qubit must report, a list in their order; it can be left out only when there are none.

```lisp
(stabilizer-fidelity (identity-matrix 2) '(1 0) '((0 1)) '("Z"))
;; => 1.0d0, 1.0d0
(stabilizer-fidelity (identity-matrix 2) '(1 0) '((0 1)) '("X"))
;; => 0.5d0, 1.0000000000000002d0
```

## Generators

### `find-state-generator` *name*

### `state-generator-names`

A published generator, and the names of all of them, in this order:

| Name | State | Photons | Modes | Chance | Published in |
|---|---|---|---|---|---|
| `:bell-four-photon` | Bell | 4 | 8 | 3/16 | Bartolucci et al. (2021) |
| `:bell-fourier-5` | Bell | 5 | 5 | 12/125 | Bartolucci et al. (2026) |
| `:bell-fourier-3` | Bell | 6 | 6 | 4/27 | Bartolucci et al. (2026) |
| `:bell-six-mode` | Bell | 6 | 6 | 1/18 | Bartolucci et al. (2026) |
| `:ghz-hadamard-4` | GHZ, 3 qubits | 8 | 8 | 3/64 | Bartolucci et al. (2026) |
| `:ghz-ten-mode` | GHZ, 3 qubits | 6 | 10 | 1/54 | Gubarev et al. (2020) |

The chances are those of identical single photons, detectors that count, and no loss. The
library computes each, and none is stored:

```lisp
(defparameter *ghz* (find-state-generator :ghz-ten-mode))

(state-generator-input *ghz*)
;; => (1 1 1 1 1 1 0 0 0 0)
(mapcar #'first (state-generator-heralds *ghz*))
;; => ((1 1 1 0) (1 1 0 1))
(generator-fidelity *ghz* (state-generator-input *ghz*))
;; => 1.0d0, 0.018518518518518524d0
```

1/54 is 0.0185.

### `make-state-generator` *network* *input* *qubits* *stabilizers* *heralds*

A generator of your own, a `state-generator`: the Fock state *input* goes through the unitary *network*, and when
the modes of no qubit report one of the patterns of *heralds*, *qubits* are in the state of
*stabilizers*, once corrected. *heralds* is a list of (pattern) or (pattern . correction), a correction being
a unitary on the qubits' modes in order. Whether the state is the one named is not checked here;
`generator-fidelity` tells.

`state-generator-network`, `state-generator-input`, `state-generator-qubits`,
`state-generator-stabilizers` and `state-generator-heralds` read a generator, and
`state-generator-p` recognises one.

### `generator-fidelity` *generator* *light* `&key` *network* *gram*

The fidelity of what *generator* heralds from *light*, over all its heralds, corrected, in the
runs with one photon in each qubit; and the probability of such a run. *network* takes the place of the
generator's, such as a real chip's transfer matrix.

```lisp
(generator-fidelity *ghz* (make-photon-source 10 '(0 1 2 3 4 5) :overlap 9/10))
;; => 0.8617892424879859d0, 0.017375266279453003d0
```

### `generator-program` *generator*

The [adaptive program](adaptive.md#programs) that runs *generator*: its network, detectors on the modes of no
qubit, and the correction that belongs to what they report.

```lisp
(adaptive-probability (generator-program *ghz*) (state-generator-input *ghz*) '(1 0 1 0 1 0 1 1 0 1))
;; => 0.004629629629629631d0
```

That is one outcome of two, for one herald of two: 1/216.

## Fusion

### `fusion-types`

### `fusion-network` *type*

### `fusion-result` *type* *pattern*

`fusion-types` lists `:type-i`, which joins two qubits into one, and `:type-ii`, which reads both.
`fusion-network` is the 4 × 4 network of a fusion on the qubits *A*, in modes 0 and 1, and *B*, in modes 2 and 3. Detectors
then read modes 1 and 2 for type I, and all four for type II. `fusion-result` says what
their counts mean: the Pauli products measured, with a minus sign for the outcome −1,
or `nil` for counts that two qubits can't give. For type I the second value is the sign that the
qubit left carries.

- **Type II.** The second rails of *A* and *B* change places, and each new pair meets on a balanced
  beam splitter. One photon in each pair came from |00⟩ or |11⟩, and which detectors saw them tells the sign,
  which measures ZZ = 1 and XX. Two photons in one pair measure each Z instead.
- **Type I.** Only *A*'s second rail and *B*'s first meet, and are read. One photon there came from |00⟩ or
  |11⟩, and the two rails left hold one qubit.

```lisp
(fusion-result :type-ii '(1 0 1 0))
;; => ("ZZ" "XX")
(fusion-result :type-ii '(2 0 0 0))
;; => ("ZI" "-IZ")
(fusion-result :type-i '(1 0))
;; => ("ZZ"), 1
```

## Limits

- **Twelve qubits** at most in a fidelity, whose cost grows as 2^*q* outcomes for each of up to 2^*q* settings, each
  with the photon limits of the [photons](photons.md) or [sources](sources.md) layer.
- **Heralds are counts.** A generator run with threshold detectors would take two photons for
  one; give its program to [adaptive](adaptive.md) with `:threshold` detection to see what that costs.
- **Loss that leaves a qubit empty** is counted in the probability of a run, not in the fidelity.
- **Other circuits** of Bartolucci et al. (2026), among them a Bell generator of 8 photons, are not here.

## How the layer is tested

The cl-falsify suite `entanglement` has 12 tests. Fidelities are checked against the overlap of the
qubits' own state, worked out from amplitudes; every generator against its published chance and against the
state itself, amplitude by amplitude, with every other outcome beside a herald below 10⁻¹⁵; outcomes that the
papers say never occur; fusion against projections of random two-qubit states;
limits, argument errors and hostile arguments. Under sb-cover 152 of the 154 branches of
`src/entanglement.lisp` are taken; the two left are the type check of a slot that only the layer fills. Each of
the deliberate breaks of the layer in `tests/tools/deliberate-breaks.lisp` is caught.

Two published experiments are [compared](heralded-experiments.md) with the layer.

## Sources

- D. E. Browne and T. Rudolph, *Phys. Rev. Lett.* 95, 010501 (2005), arXiv:quant-ph/0405157: the two
  fusions, rebuilt from their description in the papers below; the text was not read.
- S. Bartolucci et al., "Creation of entangled photonic states using linear optics", arXiv:2106.13825 v1
  (2021); no journal reference.
- S. Bartolucci et al., "Beyond fidelity: resolving errors in photonic seed state generation",
  arXiv:2610.26603 v1 (2026), Table III; no journal reference.
- F. V. Gubarev et al., *Phys. Rev. A* 102, 012604 (2020), doi:10.1103/PhysRevA.102.012604; read in
  arXiv:2004.02691 v2, Eq. 10, not compared with the published text. Its 1/108 is for one herald of the two.
- The fidelity formula and the phases of the heralds are derived on this page and in `src/entanglement.lisp`.

See also: [the documentation index](README.md), [adaptive networks](adaptive.md) and
[photon sources](sources.md).
