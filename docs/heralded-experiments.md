# The model against two experiments with heralded light

0.7.0 models heralded photons, circuits that herald entangled states, and
feed-forward. This page holds the first two to published experiments, from the
figures of their sources alone. Then it does what neither experiment did, and
rotates a qubit by measurement, with feed-forward. `tests/comparisons.lisp` runs the
same comparisons, so a change to the model that moves them fails a test.

**The short of it:** PsiQuantum's fusion comes out at 0.9949 or 0.9935, depending on what its extra
photons are like, where 0.9922 ± 0.0012 was measured. A heralded GHZ state on
a 12-mode chip, QuiX's by the paper it cites, comes out at 0.68 to 0.83 where 0.573 ± 0.024 was
measured, and this library doesn't explain that gap. Nothing was fitted.

## PsiQuantum: interference and fusion

What goes in, from the [preset](hardware.md#psiquantum-pair-source-key-pairs-purity-herald-efficiency-signal-efficiency-herald-detection):

| Figure | Value |
|---|---|
| Purity of a heralded photon | 0.995 |
| Heralded *g*²(0) | 0.00358, which with a herald efficiency of 26 % means 1.03 pairs in 1000 pulses |

What comes out:

| Result | Model | Measured |
|---|---|---|
| Hong–Ou–Mandel visibility | 0.9914 | 0.9950 ± 0.0025 |
| Fidelity of the fused Bell state, extra photons like the main one | 0.9949 | 0.9922 ± 0.0012 |
| The same, extra photons unlike it | 0.9935 | 0.9922 ± 0.0012 |
| The same, no extra photons | 0.9975 | 0.9922 ± 0.0012 |

- **The fusion test** starts from two photons that make |+⟩ and |−⟩. The second rails of the qubits change
  places, and the runs with one photon in each new qubit are kept. The two ways to get there, 00 and
  11, differ by exchanging the photons, so their coherence is the overlap *M*, and
  without extra photons *F* = (1 + *M*)/2.
- **The model is 1.1 to 2.3 measurement errors above** the fusion's fidelity. It takes the circuit as perfect, so
  a little should be missing.
- **The visibility is 1.4 errors below** the measured one. The paper doesn't say here whether its visibility is corrected for
  *g*²; a corrected one would be 0.995, the purity.

```lisp
(defparameter *h* (measurement-network :x))

(defparameter *fused*
  (matrix* (permutation-matrix '(0 3 2 1))
           (embed-unitary (matrix* (make-complex-matrix 2 2 :initial-contents '((-1 0) (0 1))) *h*) '(2 3) 4)
           (embed-unitary *h* '(0 1) 4)))

(defparameter *light* (heralded-source 4 '(0 2) (psiquantum-pair-source)))

(source-visibility *light*)
;; => 0.9914266868807802d0
(stabilizer-fidelity *fused* *light* '((0 1) (2 3)) (bell-stabilizers :phi-))
;; => 0.9948640845314134d0, 0.033947969201573856d0
```

The second value is the chance of a run with one photon in each qubit, detectors included.

## QuiX: a heralded GHZ state

S. Chen et al. sent six photons of a quantum dot through a 12-mode chip, for which they cite the paper on QuiX's [12-mode chip](hardware.md#quix-12-mode-processor-key-coupler-errors-crosstalk-phase-responses), set to the
circuit that the library calls [`:ghz-ten-mode`](entanglement.md#find-state-generator-name). They give *g*² = 0.026 and indistinguishabilities of 0.86 to 0.883 between the
first photon and the others, 0.871 on average.

| Fidelity of the heralded state | Value |
|---|---|
| Measured | 0.573 ± 0.024 |
| Model, 0.871 taken as the photons' overlap, dim light | 0.69 |
| Model, over 0.86 to 0.883 and dim to half-filled pulses | 0.68 to 0.76 |
| Model, 0.871 taken as a raw visibility, dim light | 0.75 |
| Model, over the same ranges | 0.74 to 0.83 |

```lisp
(defun dot (overlap)
  (make-photon-source 10 '(0 1 2 3 4 5) :mean-photons 1/20 :g2 26/1000 :overlap overlap))

(generator-fidelity (find-state-generator :ghz-ten-mode) (dot 871/1000))
;; => 0.6928851932145392d0, 3.1379584366360627d-10
(generator-fidelity (find-state-generator :ghz-ten-mode) (dot (overlap-from-visibility 0.871d0 0.026d0)))
;; => 0.7545757202301314d0, 3.1963139907409724d-10
```

**The gap is not explained.** The source's published errors take the fidelity from 1 to about 0.7, not to 0.57. The model takes the
chip's settings as perfect. Followed by a random unitary near the identity, a chip of amplitude fidelity
0.98 would give about 0.56, over 12 such chips 0.51 to 0.60. The chip's own paper gives 0.904 for Haar-random
settings and 0.985 for simple switching, so 0.98 is possible for a circuit as sparse as this
one, but the experiment doesn't say. That is a guess at a cause, and not
part of any preset.

## A qubit rotated by measurement

A GHZ state of three qubits is a **line of three qubits**, a cluster state, but for a Hadamard gate *H* on each end.
Reading the first qubit along the angle *a* and the second along *b* leaves the third rotated by both:
measurement does the gate. Six photons, four detectors for the herald, and three
readings that each set the next network do it on [a device with
feed-forward](devices.md#feed-forward).

**What each reading decides.** Write *J*(*x*) for a phase shift *x* and then *H*, so
*J*(*x*) = *H* diag(1, e^(i*x*)). Reading a qubit of the line along *a*, with the outcome *s*, leaves the next one in
X^*s* *J*(−*a*) of what the first held. Two such steps from |+⟩ give

    X^s₂ J(−b′) X^s₁ J(−a) |+⟩.

Since *J*(*y*) X = e^(i*y*) Z *J*(−*y*), reading the second qubit along *b*′ = (−1)^*s*₁ *b* makes that

    X^s₂ Z^s₁ J(−b) J(−a) |+⟩

up to a phase. So **the first outcome sets the sign of the second angle**, and the last network undoes X^*s*₂ Z^*s*₁. The herald
decides too: the pattern (1 1 0 1) leaves |000⟩ − |111⟩, which is a Z on the first qubit.
Without feed-forward none of the three can be done.

```lisp
(defun shifted (angle)
  (make-complex-matrix 2 2 :initial-contents (list '(1 0) (list 0 (cis (coerce angle 'double-float))))))

(defparameter *x* (make-complex-matrix 2 2 :initial-contents '((0 1) (1 0))))

(defun rotation (a b)
  "Steps that rotate a qubit by A and B, and then turn it back, so that it reads 0."
  (flet ((one-p (record mode) (plusp (nth mode record))))
    (list (list :read '(6 7 8 9) :to '(0 1)
                :network (lambda (r)
                           (matrix* (measurement-network a) *h* (shifted (if (equal r '(1 1 0 1)) pi 0)))))
          (list :read '(0 1) :to '(2 3)
                :network (lambda (r) (measurement-network (if (one-p r 5) (- b) b))))
          (list :read '(2 3) :to '(4 5)
                :network (lambda (r)
                           (matrix* (adjoint (matrix* *h* (shifted (- b)) *h* (shifted (- a)) *h*))
                                    (shifted (if (one-p r 5) pi 0))
                                    (if (one-p r 7) *x* (identity-matrix 2))
                                    *h*))))))

(defparameter *machine*
  (make-feed-forward-device (make-processor 10) :control (quix-control-unit :line-loss 0)))

(program-device *machine* (state-generator-network (find-state-generator :ghz-ten-mode)) :iterations 0)
(length (program-feed-forward *machine* (rotation 0.7d0 1.9d0)))
;; => 3
(inject *machine* '(1 1 1 1 1 1 0 0 0 0))
;; => (1 1 1 1 1 1 0 0 0 0)
(let ((kept (loop for record in (detect *machine* 1000 :random-state (make-random-stream 1))
                  for (a b c d e f . herald) = (sample-record-pattern record)
                  when (and (member herald '((1 1 1 0) (1 1 0 1)) :test #'equal) (= 1 (+ a b) (+ c d) (+ e f)))
                    collect e)))
  (list (reduce #'+ kept) (length kept)))
;; => (17 17)
```

Every heralded run reads 0, as the first of the two numbers says. Exactly, over 16 pairs of angles:

| Light | With feed-forward | Without |
|---|---|---|
| Ideal photons | 1.0000 | 0.5000 |
| The GHZ experiment's source, 0.871 as the overlap, pulses of 0.3 photons | 0.8321 | 0.5006 |

The three steps need 8 inputs and 6 outputs of the control unit's 32 and 32. The published experiment had no feed-forward, so
there is nothing measured to compare these with.

## Not compared

- **QuiX's Carina** and **PsiQuantum's Omega** as machines: no results of theirs with figures to put in were found.
- **PsiQuantum's state preparation and chip-to-chip fidelities,** 99.98 % and 99.72 %: the paper gives no figures of the parts
  that would predict them.
- **Rates.** The model gives the chance of a herald, but the experiments' losses were not put together to compare it.

## Sources

- PsiQuantum team, "A manufacturable platform for photonic quantum computing", *Nature* 641, 876–883 (2025),
  doi:10.1038/s41586-025-08820-7, read on 2026-12-23. arXiv:2404.17570 has v1 only and differs in some figures, among them
  the waveguide losses, the spread of the detectors and the next generation's purity; those used on this page are
  the same in both. Its supplement was not read.
- S. Chen et al., "Heralded three-photon entanglement from a single-photon source on a photonic chip",
  *Phys. Rev. Lett.* 132, 130603 (2024), read in arXiv:2307.02189 v1, not compared with the published text.
- C. Taballione et al., *Mater. Quantum Technol.* 1, 035002 (2021), doi:10.1088/2633-4356/ac168c, read in
  arXiv:2012.05673 v1, not compared with the published text.
- The circuit's paper is on the page of [entangled states](entanglement.md#sources).
- R. Raussendorf and H. J. Briegel, *Phys. Rev. Lett.* 86, 5188 (2001): computing by measurement; the text was not read. The
  signs are derived above, and checked by the tests.

See also: [the documentation index](README.md), [heralded sources](heralding.md),
[adaptive networks](adaptive.md) and [the comparison with Ascella](ascella.md).
