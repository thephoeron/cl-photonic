# Hardware

Package: `cl-photonic/hardware`, also exported from `cl-photonic`.

The layer models a programmable photonic processor: a mesh of
thermo-optically tuned cells, with the imperfections a real chip has
(phase responses, thermal crosstalk, couplers that aren't 50:50, loss),
programs it to realise a unitary, and simulates how such a chip is
characterised with coherent light. It has presets for QuiX Quantum's
published 12-mode and 20-mode processors, the published envelope of its Alquor
2.0 product and its control unit for feed-forward, for four of Quandela's processors, two of them with their
photon sources, and for PsiQuantum's pair source and components. It is pure Common Lisp. It uses `common-lisp` and
`cl-photonic/conditions`, and imports three symbols from
[`cl-photonic/matrices`](matrices.md) (`complex-matrix-p`,
`make-complex-matrix`, `ensure-unitary`), six from
[`cl-photonic/sources`](sources.md) (`make-photon-source`,
`overlap-from-visibility`, `photon-source-inputs`,
`photon-source-mean-photons`, `photon-source-g2`, `photon-source-overlap`),
`make-pair-source` from [`cl-photonic/heralding`](heralding.md)
and eleven from
[`cl-photonic/meshes`](meshes.md) (`cell-conventions`, `mesh-p`,
`mesh-modes`, `mesh-cells`, `mesh-convention`, `mesh-cell-mode`,
`mesh-cell-theta`, `mesh-cell-phi`, `layout-modes`,
`clements-decomposition`, `reck-decomposition`).

The model is a generic one built from the published figures, not the
vendors' own: their calibration and compensation methods are not published.
Every figure a preset takes from no source is marked as an assumption in the
preset's source list, for the user to set. The references were checked
on 2026-12-18, and Quandela's, PsiQuantum's and those of QuiX's 12-mode chip and control unit on 2026-12-23; what was read for each is under
[Sources](#sources).

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them. The examples use a 3-mode processor with
loss and the 3-mode discrete Fourier transform:

```lisp
(defparameter *p*
  (make-processor 3 :facet-loss 1 :propagation-loss 1/10 :path-lengths 2 :excess-loss 3/10))

(defparameter *u*
  (let ((w (cis (/ (* 2 pi) 3))) (s (sqrt (/ 1d0 3))))
    (make-complex-matrix 3 3 :initial-contents
      (loop for a below 3 collect (loop for b below 3 collect (* s (expt w (* a b))))))))
```

## The model

A processor is a mesh of cells on N modes, at the positions of the
Clements (rectangular) or Reck (triangular) layout, in either cell
convention of the [meshes layer](meshes.md).

- **Elements.** Each cell has two thermo-optic elements: element 2k is
  cell k's tunable beam splitter (its internal phase ψ) and element 2k+1
  its phase shifter (φ), so an N-mode processor has N(N−1) elements (380
  for N = 20, as QuiX's paper says). There is no layer of single-mode
  phases: phases on a processor's free side change no photon-counting
  statistic of Fock-state light and no intensity under single-input
  coherent light, so the model leaves them out.
- **Tunable beam splitter.** A Mach-Zehnder interferometer: a directional
  coupler B(π/4 + e1), a heater on the upper arm giving diag(e^(iψ), 1),
  and a second coupler B(π/4 + e2), with B(a) = [[cos a, i sin a],
  [i sin a, cos a]], with fixed phases that make the whole (−i) B2
  diag(e^(iψ), 1) B1 diag(1, −1). With both coupler errors zero it is
  e^(iψ/2) R(θ) at ψ = π − 2θ: the meshes layer's real rotation R(θ) =
  [[cos θ, −sin θ], [sin θ, cos θ]] times a common phase. Coupler errors
  e1, e2 (in radians, up to ±π/4) leave it short of full bar and cross.
- **Common phases.** [`mesh-drives`](#mesh-drives-processor-mesh) carries
  each beam splitter's common phase e^(iψ/2) through the mesh onto the
  phase shifters it meets, from the side whose phases matter to the free
  side, so that a processor realises a mesh exactly, up to phases on its
  free side (its inputs for `:tbs-then-ps`, its outputs for
  `:ps-then-tbs`).
- **Phase response.** Each element's heater phase is gain × drive^exponent
  for a drive from 0 to 1000, and its phase is its offset plus its heater
  phase plus thermal crosstalk: a matrix X adds X[k, j] times element j's
  heater phase to element k.
- **Loss.** A facet loss in dB at each facet, and per output mode a
  propagation loss (dB/cm times that mode's path length) and an excess
  loss in dB for whatever the other figures leave unattributed. Loss is
  applied as diagonal matrices at the input and the output, which is
  exact for equal path lengths and an approximation otherwise.

## Conventions

- A **transfer matrix** T is N×N, with T[i, j] the amplitude from input
  fibre j to output fibre i. It is a unitary times the loss, so a
  contraction.
- **Drives** are a sequence of one real from 0 to 1000 per element, in
  element order. A drive below 1e-30 counts as 0.
- Uniform numbers come from *uniform*, a function of no arguments that
  returns reals in [0, 1), when it is given, and otherwise from
  *random-state* (default `*random-state*`), a random state or a
  [random stream](streams.md). A value of *uniform* outside [0, 1) signals `argument-error` when it is drawn.
- Arguments are checked before any work is done: a wrong kind or range
  signals [`argument-error`](conditions.md) naming the argument and the
  operator, and a target that isn't unitary signals
  [`not-unitary`](conditions.md).
- Reals given as single-floats are coerced to double-floats, so `0.8`
  becomes `0.800000011920929d0`; the examples use rationals.

## Describing a processor

### `make-phase-response` `&key` *offset* *gain* *exponent*

A phase response: an element driven at *d* has heater phase *gain* ×
*d*^*exponent* and phase *offset* plus its heater phase. *offset* is a
real from −1000 to 1000 radians (default 0), *gain* a real from 1e-6 to
1000 (default 1), *exponent* a real from 1/2 to 4 (default 1; 2 for a
heater driven by a voltage). The default is the identity: the drive is
the phase, in radians. `phase-response-p`, `phase-response-offset`,
`phase-response-gain` and `phase-response-exponent` read it, and
`phase-response` is its type.

```lisp
(make-phase-response :offset 1/4 :gain 4/5 :exponent 2)
;; => #S(PHASE-RESPONSE :OFFSET 0.25d0 :GAIN 0.8d0 :EXPONENT 2.0d0)
```

### `make-processor` *modes* `&key` *name* *layout* *convention* *phase-responses* *coupler-errors* *crosstalk* *facet-loss* *propagation-loss* *path-lengths* *excess-loss* *sources*

A processor of *modes* modes, an integer from 2 to 64.

- *layout*: `:clements` (default) or `:reck`; *convention*:
  `:tbs-then-ps` (default) or `:ps-then-tbs`, as the meshes layer's
  `cell-conventions`.
- *phase-responses*: one phase response for every element, or a sequence
  of one per element (default the identity).
- *coupler-errors*: `nil` (default, none) or a sequence of N(N−1) reals
  from −π/4 to π/4, (e1 e2) for each cell in turn.
- *crosstalk*: `nil` (default) or an E×E array of reals from −1 to 1 with
  a zero diagonal, E the number of elements; entries below 1e-30 count
  as 0.
- *facet-loss*: dB at each facet, 0 to 100; *propagation-loss*: dB/cm, 0
  to 10; *path-lengths*: cm, 0 to 100, and *excess-loss*: dB, 0 to 100,
  each a real for every mode or a sequence of one per mode. So a mode
  loses at most 1300 dB.
- *name*: a string; *sources*: a proper list, where each figure comes from.

The readers are `processor-p`, `processor-name`, `processor-modes`,
`processor-layout`, `processor-convention`, `processor-cell-modes` (the
lower mode of each cell, input to output), `processor-phase-responses`,
`processor-coupler-errors`, `processor-crosstalk`, `processor-facet-loss`,
`processor-propagation-loss`, `processor-path-lengths`,
`processor-excess-loss` and `processor-sources`, and `processor` is its
type.

### `processor-element-count` *processor*

```lisp
(processor-element-count *p*)  ;; => 6
(processor-cell-modes *p*)     ;; => #(0 1 0)
```

### `element-phases` *processor* *drives*

Each element's phase at *drives*: offset + heater phase + crosstalk, a
fresh vector of double-floats.

```lisp
(element-phases *p* '(1 2 0 0 3 1/2))
;; => #(1.0d0 2.0d0 0.0d0 0.0d0 3.0d0 0.5d0)
```

### `transfer-matrix` *processor* *drives*

The transfer matrix at *drives*: the input facet's loss, the cells from
input to output (each its Mach-Zehnder with the processor's coupler
errors and its phase shifter), then each output's facet, propagation and
excess loss. Amplitudes below 1e-120 count as 0: such a path is dark.

### `cell-transfer-matrix` *processor* *cell* *drives*

The 2 x 2 matrix of cell *cell* (a cell number from 0, in the order of
`processor-cell-modes`) at *drives*: its tunable beam splitter with the
processor's coupler errors, and its phase shifter, at their element
phases (crosstalk included), acting on modes m and m + 1, m the cell's
entry of `processor-cell-modes`. It leaves out the processor's loss, so it
is unitary; `transfer-matrix` is the product of the cells between the
loss. Entries with parts below 1e-120 count as 0. The
[reports layer](reports.md) runs its HOM dip on such a cell.

```lisp
(cell-transfer-matrix (make-processor 2) 0 (list (/ pi 2) 0))
;; => #2A((#C(0.5000000000000001d0 0.49999999999999983d0) #C(-0.5d0 -0.5d0))
;;        (#C(0.5d0 0.5d0) #C(0.4999999999999999d0 0.5000000000000001d0)))
```

### `insertion-loss` *processor* `&optional` *drives*

The insertion loss in dB averaged over the inputs, and the list of each
input's loss. With *drives*, input j's loss is −10 log10 of the power that
reaches the outputs from column j of the transfer matrix; without, it is
mode j's own path: twice the facet loss plus its propagation and excess
loss.

```lisp
(insertion-loss *p*)
;; => 2.5d0
;;    (2.5d0 2.5d0 2.5d0)
```

## Programming

### `mesh-drives` *processor* *mesh*

Drives that set the processor's elements to a mesh of as many modes with
its cells at the processor's positions and in its convention, as the
meshes layer's decompositions give: each beam splitter to internal phase
π − 2θ, each phase shifter to φ plus the common phases carried onto it,
modulo 2π, with the phase responses and the crosstalk inverted exactly.
Every element is asked for a heater phase of at least 0.5 rad (an
element whose phase would need less gets 2π more), so that
[`program-unitary`](#program-unitary-processor-target-key-iterations) can
move it both ways. Without coupler errors the processor then realises
the mesh's unitary times its loss, up to phases on its free side. The
mesh's layer of single-mode phases is not realised. Coupler errors are
not compensated. Signals `argument-error` when the crosstalk leaves the
elements dependent or needs more than N + 4 rounds of 2π wraps, or when a
phase response can't reach the phase within drive 1000.

```lisp
(defparameter *d* (mesh-drives *p* (clements-decomposition *u*)))
*d*
;; => #(1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
;;      4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
(programming-distance *p* *d* *u*)
;; => 7.474853584046014d-16
```

### `programming-distance` *processor* *drives* *target*

How far the processor at *drives* is from realising the unitary
*target*: the Frobenius distance from its transfer matrix to *target*
with the processor's loss applied and the phases it can't set chosen
best, relative to that matrix's norm. 0 for a perfect match; loss
leaves it unchanged.

### `program-unitary` *processor* *target* `&key` *iterations*

Drives whose transfer matrix best matches *target*: start from
`mesh-drives` of *target*'s decomposition in the processor's layout and
convention, then take up to *iterations* (default 20, an integer from 0
to 10000) Levenberg-Marquardt steps on the programming distance, with a
forward-difference Jacobian, whose columns several [threads](parallel.md) can
share; a drive that would leave [0, 1000] stops
at the bound. Returns the drives, their distance and the starting
distance. The final distance is never above the starting one. This is a
generic local method, not QuiX's. With coupler errors some targets can't
be reached exactly (a Mach-Zehnder whose couplers aren't 50:50 can't
fully extinguish a mode), and the search may stop in a local optimum: in
200 test runs on 3 to 5 modes with coupler errors of spread 0.02 rad,
about 1 in 60 stayed above 1e-8. Each step costs one transfer matrix per
element, so a 20-mode processor takes about 0.3 s a step on SBCL.

```lisp
(defparameter *q*
  (make-processor 3 :coupler-errors (random-coupler-errors 3 1/20 :random-state (sb-ext:seed-random-state 1))
                    :phase-responses (make-phase-response :gain 9/10 :exponent 3/2)))
(programming-distance *q* (mesh-drives *q* (clements-decomposition *u*)) *u*)
;; => 0.1241287051295067d0
(program-unitary *q* *u*)
;; => #(1.4494258528357913d0 3.8973893968790314d0 1.2327088960946138d0
;;      2.8936120668131324d0 1.462416650669838d0 3.1692023635367734d0)
;;    2.6501488124626014d-15
;;    0.1241287051295067d0
```

### `random-coupler-errors` *modes* *spread* `&key` *random-state* *uniform*

Coupler errors for a processor of *modes* modes: two per cell, each
normal with mean 0 and standard deviation *spread* radians (a real from
0 to 0.2), clipped to ±π/4, as a fresh vector for `:coupler-errors`.

## Presets

### `quix-20-mode-processor` `&key` *path-length* *excess-loss* *coupler-errors* *crosstalk* *phase-responses*

A model of QuiX's 20-mode Si3N4 processor (Taballione et al. 2023, below):
20 modes, 190 cells in a Clements mesh of `:tbs-then-ps` cells, 380
elements, 0.9 dB per facet, 0.07 dB/cm, and the published average
insertion loss of 2.9 dB. Unpublished, so assumptions: *path-length*, cm
from 0 to 100 (default 3, the chip's longer side); *excess-loss* (default
derived so the total is 2.9 dB: 2.9 − 2 × 0.9 − 0.07 × *path-length*,
which must not be negative); *coupler-errors*, *crosstalk* (default none)
and *phase-responses* (default the identity). The published amplitude
fidelities (97.4 % Haar-random, 99.5 % permutations) and HOM visibility
(98 %) are in its sources but not modelled.

```lisp
(defparameter *quix* (quix-20-mode-processor))
(multiple-value-bind (mean losses) (insertion-loss *quix*)
  (list mean (length losses) (remove-duplicates losses)))
;; => (2.899999999999999d0 20 (2.9d0))
(processor-element-count *quix*)      ;; => 380
(first (processor-sources *quix*))
;; => (:MODES 20 :PUBLISHED "Taballione et al., Quantum 7, 1071 (2023), arXiv:2203.01801 v5")
(find :path-length-cm (processor-sources *quix*) :key #'first)
;; => (:PATH-LENGTH-CM 3.0d0 :ASSUMPTION "not published; default 3 cm, the chip's longer side (30 mm)")
```

### `quix-12-mode-processor` `&key` *coupler-errors* *crosstalk* *phase-responses*

A model of QuiX's 12-mode Si3N4 processor (Taballione et al. 2021, below), added in 0.7.0:
12 modes, 66 cells in a Clements mesh of `:tbs-then-ps` cells, 132 elements, and an
insertion loss of about 5 dB: 4.2 dB of coupling, taken as 2.1 dB at each facet,
and 0.8 dB of propagation at 0.1 dB/cm, which makes 8 cm a mode. The published
amplitude fidelities (0.904 ± 0.024 over Haar-random matrices, 0.930 ± 0.013 over permutations, 0.985 ±
0.006 over switches) are in its sources but not modelled. The keywords are assumptions, as for
the 20-mode chip.

```lisp
(defparameter *twelve* (quix-12-mode-processor))
(list (processor-modes *twelve*) (processor-element-count *twelve*))
;; => (12 132)
(values (insertion-loss *twelve*))
;; => 5.0d0
```

### `alquor-processor` *modes* `&key` *insertion-loss* *path-length* *coupler-errors* *crosstalk* *phase-responses*

A model inside the published envelope of QuiX's Alquor 2.0 of *modes*
modes, 8, 20 or 32: insertion loss below 4 dB and average amplitude
fidelity above 90 %, one figure for all three sizes. The layout,
convention and element figures are assumed to be the 20-mode paper's.
*insertion-loss* (dB, default 4, at most 4) sets the excess loss so that
each mode's total is that.

```lisp
(multiple-value-bind (mean losses) (insertion-loss (alquor-processor 32))
  (list mean (length losses) (remove-duplicates losses)))
;; => (4.000000000000001d0 32 (4.000000000000001d0))
```

### `quandela-processor` *name* `&key` *coupler-errors* *crosstalk* *phase-responses*

A model of the chip of one of Quandela's processors, each a Clements mesh of
`:ps-then-tbs` cells. *name* is one of these; photons are the most the machine
is offered with:

| Name | Modes | Photons | What the model holds |
|---|---|---|---|
| `:ascella` | 12 | 6 | The chip's published 45 % transmission as excess loss, and its couplers' published average reflectivity, 56.7 %, as every coupler's error |
| `:altair` | 20 | 10 | The size alone |
| `:belenos` | 24 | 12 | The size alone; its whole loss is in its source |
| `:mosaiq-24` | 48 | 24 | The size alone |

`processor-sources` lists every figure with where it comes from, or marks it as
an assumption. The published layout is only a count of parts: Ascella's 132
couplers are those of a 12-mode square mesh, and its 126 phase shifters are the
model's 132 elements less the six that sit straight after an input, where they
change no photon count. Belenos's 552 couplers fit a 24-mode square mesh too, but
its 676 phase shifters are 124 more than the model's, and where they sit is not
published. Published gate fidelities are results of whole machines, so they
are listed and not modelled.

*coupler-errors* replaces Ascella's couplers, or gives the others some; `nil`
means none. With its published couplers Ascella's model can't realise a
permutation well ([comparison](ascella.md#the-chip)). *crosstalk* and
*phase-responses* are as for `make-processor`.

```lisp
(defparameter *ascella* (quandela-processor :ascella))
(list (processor-modes *ascella*) (processor-element-count *ascella*) (elt (processor-coupler-errors *ascella*) 0))
;; => (12 132 0.06720214634755772d0)
(values (insertion-loss *ascella*))
;; => 3.4678748622465627d0
(find :coupler-errors (processor-sources (quandela-processor :altair)) :key #'first)
;; => (:COUPLER-ERRORS :NONE :ASSUMPTION "not published")
```

### `quandela-source` *name* `&key` *inputs* *mean-photons* *g2* *overlap* *extra-photon* *fewest-photons*

The [photon source](sources.md) of one of the two processors with published
source figures, and as the second value a fresh list of those figures in the
form of `processor-sources`:

| Name | Pulses | Mean photons | *g*²(0) | Overlap |
|---|---|---|---|---|
| `:ascella` | 6 | 0.084/0.45, the whole transmission over the chip's | 0.00732 | 0.9438 |
| `:belenos` | 12 | 0.0484, the whole transmission | 0.019 | 0.9603, from a visibility of 0.923 |

The mean photon number holds every loss that `quandela-processor`'s model
leaves out, the detectors' included, so the two together lose what the machine
does. Every keyword replaces the preset's figure, and the list then says so.
Pulses enter every other mode by default. They are figures of one time each, and
the machines drift: for Ascella a paper of 2025, revised in 2026, gives a *g*² of
0.0195 and an indistinguishability of 0.864, and both machines' later figures
are in the list, unused.

Belenos's overlap rests on an assumption: the visibility was published without
saying whether it is raw or corrected, and the preset takes it as raw. Its
figures come from papers of users who quote the platform's readings, not from
Quandela.

No source figures were found for Altair and MosaiQ-24, so for them the function
signals `argument-error`. They take ideal photons, or a source of your own
figures.

```lisp
(defparameter *source* (quandela-source :belenos :fewest-photons 12))
(list (photon-source-modes *source*) (photon-source-mean-photons *source*) (photon-source-overlap *source*))
;; => (24 0.0484d0 0.9603347167410393d0)
(find :overlap (nth-value 1 (quandela-source :belenos)) :key #'first)
;; => (:OVERLAP 0.9603347167410393d0 :ASSUMPTION "from the visibility, taken as raw")
(quandela-source :altair)
;; signals ARGUMENT-ERROR: QUANDELA-SOURCE: the argument NAME should be :ASCELLA or :BELENOS, whose source figures are published; for the others use MAKE-PHOTON-SOURCE, but it is :ALTAIR.
```

### `psiquantum-pair-source` `&key` *pairs* *purity* *herald-efficiency* *signal-efficiency* *herald-detection*

The [pair source](heralding.md) of the interference and fusion experiments that
PsiQuantum published in 2025, and as the second value a fresh list of its figures in the form of
`processor-sources`. Its purity, 0.995, is published, and so is the *g*² of its heralded photons, 0.00358, from which the
pairs a pulse, 0.00103, are worked out. Both efficiencies are the best that was published, about 26 %, which
hold every loss up to the detectors' clicks; that both arms have it is an assumption. A figure you set is marked so.

```lisp
(heralded-g2 (psiquantum-pair-source))
;; => 0.0035798905513165584d0
(find :signal-efficiency (nth-value 1 (psiquantum-pair-source)) :key #'first)
;; => (:SIGNAL-EFFICIENCY 0.26d0 :ASSUMPTION "the herald's")
```

[Two of its published results](heralded-experiments.md#psiquantum-interference-and-fusion) are compared with the model.

### `psiquantum-components`

The figures PsiQuantum has published for the parts of its platform, a fresh list in the
form of `processor-sources`: detector efficiencies, the losses of waveguides, splitters, crossings, fibre couplers and
switches, and results to compare with. They are of separate parts, some the best of their kind. **No machine made of all of them
has been published, so there is no preset of one.**

```lisp
(mapcar (lambda (figure) (list (first figure) (second figure))) (subseq (psiquantum-components) 0 6))
;; => ((:DETECTOR-EFFICIENCY 0.934d0) (:COUNTING-DETECTOR-EFFICIENCY 0.989d0)
;;     (:WAVEGUIDE-LOSS-DB-PER-M 0.5d0) (:SPLITTER-LOSS-DB 5.0d-4) (:CROSSING-LOSS-DB 0.0012d0) (:FIBRE-COUPLING-LOSS-DB 0.052d0))
```

## Control units

A device with [feed-forward](devices.md#feed-forward) has electronics that read detectors and set phase
shifters while the light waits. Added in 0.7.0.

### `make-control-unit` `&key` *name* *inputs* *outputs* *delay* *line-loss* *line-index* *sources*

A `control-unit` that reads up to *inputs* detectors and sets up to *outputs* phase shifters, each a non-negative integer or `nil`,
the default, for any number, *delay* ns after the detectors fire, 0 by default. The light spends the delay in a line of *line-loss* dB per km and
the group index *line-index*. Their defaults, 0.2 and 1.468, are typical of telecom fibre, and assumptions. Phase noise in the line is not modelled.

`control-unit-name`, `control-unit-inputs`, `control-unit-outputs`, `control-unit-delay`, `control-unit-line-loss`,
`control-unit-line-index` and `control-unit-sources` read a control unit, and `control-unit-p` recognises one.

### `control-unit-transmission` *control*

The probability that a photon outlives waiting once. Light covers *ct*/*n* in the time *t*, so 150 ns are 30.6 m of fibre and cost
0.006 dB. On a chip at 0.1 dB/cm they would cost some 300 dB, so the light has to wait in fibre.

### `quix-control-unit` `&key` *line-loss* *line-index*

QuiX's control unit for feed-forward, as the company announced it in 2026: 32 inputs, 32 outputs and
about 150 ns from a detector's signal to a settled phase. Those figures come from a press release, not
a paper, and what the light waits in isn't said.

```lisp
(defparameter *unit* (quix-control-unit))
(list (control-unit-inputs *unit*) (control-unit-outputs *unit*) (control-unit-delay *unit*))
;; => (32 32 150.0d0)
(control-unit-transmission *unit*)
;; => 0.9985903045456529d0
(third (find :line-loss-db-per-km (control-unit-sources *unit*) :key #'first))
;; => :ASSUMPTION
```

## Characterisation

### `characterise` *processor* *drives* `&key` *photons* *detector-noise* *random-state* *uniform*

|T| estimated as QuiX characterises a processor: coherent light into each
input in turn and the intensity at each output measured, |T[i, j]| the
square root of the intensity (0 if noise makes it negative). *photons*,
when given (a real from 1e-6 to 1e9), is the mean number of photons each
injection would put through a lossless path, so each intensity is a
Poisson count; *detector-noise* (a real from 0 to 1e9, in counts, or in
units of full power without *photons*) adds Gaussian noise. With neither,
the estimate is exact. Returns a complex matrix with real non-negative
entries. Poisson counts of mean below 10 come from Knuth's product of
uniforms, larger ones from Hörmann's transformed rejection with squeeze
(PTRS), which draws about two uniforms a count whatever the mean.

### `amplitude-fidelity` *target* *measured* `&key` *normalise*

QuiX's amplitude fidelity F = (1/N) Tr(|*target*†| |*measured*|), with
|.| taken entry by entry: (1/N) times the sum of |*target*[i, j]|
|*measured*[i, j]|. The paper does not say how the measured matrix is
normalised; *normalise* `:columns` (the default, an assumption) scales
each column of |*measured*| to unit norm, `:rows` each row, and `nil`
none. `normalisations` lists the three. F is 1 when the moduli match and
at most 1 when they are normalised. Entries with parts below 1e-120
count as 0.

```lisp
(amplitude-fidelity *u* (characterise *p* *d*))
;; => 0.9999999999999997d0
(amplitude-fidelity *u* (characterise *p* *d* :photons 1000 :random-state (sb-ext:seed-random-state 2)))
;; => 0.999510417077358d0
```

### `reconstruct-transfer-matrix` *processor* *drives* `&key` *photons* *detector-noise* *random-state* *uniform*

The complex transfer matrix reconstructed from simulated coherent-light
measurements, up to a phase on each output: |T| from each input alone,
then, for each pair of inputs k < j, light of power 1/2 into both with
relative phase 0 and then π/2, whose output intensities give the real and
imaginary parts of conj(T[i, k]) T[i, j]. Row i is fixed by making its
entry of largest measured modulus real and positive. Without noise the
result is D T for a diagonal D of unit phases. Measured intensities below
1e-120 count as 0. The idea of reading the phases from two inputs lit
at once is that of Rahimi-Keshari et al. (see [Sources](#sources)), who
scan the relative phase and pair input 1 with each other input; this
function instead sets the relative phase to 0 and π/2, which gives the
real and imaginary parts directly, and uses every pair.

## Limits and underflow

On CLISP and ABCL floating-point underflow signals an error where SBCL
flushes to zero, so the layer sets parts of numbers below 1e-120 to zero
before they are multiplied (no product of two such numbers reaches the
subnormal range), bounds every figure (a mode loses at most 1300 dB, a
gain is at least 1e-6, a drive at most 1000), and treats drives and
crosstalk below 1e-30 as 0. The tests run the layer on the largest
losses, drives and photon numbers with underflow, overflow, invalid
operations and division by zero all trapped.

## Timing

One `program-unitary` with one refinement step, for a Haar-random unitary on a
processor with coupler errors of spread 1/20, in seconds of wall-clock time,
on SBCL 2.6.11 on an Intel Xeon at 2.10 GHz in a shared cloud workspace, so the
times wander by tens of per cent. `tests/tools/timing.lisp` remakes the table on
any Lisp.

| Modes | Program (s) |
|---|---|
| 4 | 0.00031 |
| 8 | 0.0048 |
| 12 | 0.029 |
| 16 | 0.10 |
| 20 | 0.33 |

A step costs one transfer matrix for each of the *N*(*N* − 1) drives, then a
linear solve in as many unknowns. 0.3.0 took 2.9 s for 20 modes, with the same
drives to the last bit.

## How the layer is tested

The cl-falsify suite `hardware` has 31 tests: known answers for a cell
and for `cell-transfer-matrix`,
coupler errors, loss and element phases; unitarity without loss; every
layout and convention realising the meshes layer's meshes, with phase
responses, crosstalk and 2π wraps; programming under coupler errors, and its typed loops
against the ones of 0.3.0, bit for bit; the
presets against the published figures; what waiting for a control unit costs; characterisation and
reconstruction, exact and with noise; chi-squared tests of the Poisson
and Gaussian samplers; every argument error; hostile arguments; strict
float traps; and a check that every export is tested. The Quandela presets have
a suite of their own, `quandela`, of 7 tests: every figure with its source, the
devices, and the [comparison](ascella.md) with Ascella's published results.
Under sb-cover 210 of the 216 branches of `src/hardware.lisp` are taken; four of those left are in
the separate copy of the inline function `flush`, which nothing calls, and two are the type check of
a control unit's slot, whose maker checks it first. Each of
the deliberate breaks of the layer in
`tests/tools/deliberate-breaks.lisp` is caught.

## Sources

- Taballione et al., *20-Mode Universal Quantum Photonic Processor*,
  Quantum 7, 1071 (2023), doi:10.22331/q-2023-08-01-1071; arXiv:2203.01801,
  versions v1 (2022-03-03) to v5 (2023-07-26), v5 marked as carrying the
  post-acceptance changes. Read 2026-12-17 from the journal PDF: 20 modes;
  190 cells, each "a tunable beam splitter (TBS) followed by a phase shifter
  (PS)" in "a universal square interferometer" (citing Clements et al.);
  380 elements, each tuning over more than 2π; insertion loss
  (2.9 ± 0.2) dB; 0.9 dB per facet; 0.07 dB/cm at 1562 nm; a 22 mm × 30 mm
  chip; amplitude fidelity F = (1/N) Tr(|U†| |U_exp|), with |.| taken
  entry by entry, 99.5 % on 190 permutation matrices and 97.4 % on 1000
  Haar-random ones; HOM visibility 98 %.
  **Not published there:** the waveguide path length, the form of the phase
  response, the crosstalk or its compensation, the couplers' splitting
  errors, whether the TBS is a Mach-Zehnder of two couplers, and how
  U_exp is normalised from the measured intensities.
- C. Taballione et al., "A 12-mode universal photonic processor for quantum information
  processing", *Mater. Quantum Technol.* 1, 035002 (2021), doi:10.1088/2633-4356/ac168c; read 2026-12-23 in
  arXiv:2012.05673, v1 only, not compared with the published text.
- **QuiX's control unit:** the company's press release of June 2026, read on 2026-12-23 as The Quantum
  Insider reproduced it on 2026-06-03.
- **PsiQuantum:** "A manufacturable platform for photonic quantum computing", *Nature* 641, 876–883 (2025),
  doi:10.1038/s41586-025-08820-7, read on 2026-12-23, without its supplement. arXiv:2404.17570, v1 only, gives other values for some figures, among them
  the waveguide losses and the spread of the detectors; *Nature*'s are used.
- QuiX Quantum, Alquor 2.0 product page (read 2026-12-17): 8-, 20- and
  32-mode versions, insertion loss < 4 dB, average amplitude fidelity
  > 90 %, 1,000 phase shifters on its control unit. One figure each, for
  all three sizes; no layout, convention or element parameters.
- W. Hörmann, *The transformed rejection method for generating Poisson
  random variables*, Insurance: Mathematics and Economics 12(1), 39–45
  (1993), doi:10.1016/0167-6687(93)90997-4 (Crossref, checked
  2026-12-18). Used for the shot noise of `characterise`. The paper is
  behind a paywall and its preprint is a compressed PostScript file this
  check could not read, so its text was **not read**. The sampler's
  constants (b = 0.931 + 2.53√μ, a = −0.059 + 0.02483 b,
  1/α = 1.1239 + 1.1328/(b − 3.4), v_r = 0.9277 − 3.6224/(b − 2), the
  offset 0.43 and the thresholds 0.07 and 0.013) agree with an
  independent implementation that cites the paper, gonum's
  `stat/distuv/poisson.go`; the tests check the samples' mean and
  variance. That implementation rejects k ≤ 0 where this one rejects
  only k < 0; for a mean of 10 or more, k = 0 has probability below
  e⁻¹⁰.
- S. Rahimi-Keshari, M. A. Broome, R. Fickler, A. Fedrizzi, T. C. Ralph
  and A. G. White, "Direct characterization of linear-optical
  networks", *Optics Express* 21(11), 13450 (2013),
  doi:10.1364/OE.21.013450; arXiv:1210.6463, v3 2013-05-31. Read
  2026-12-18: laser light into one input at a time gives the moduli
  (their Eq. 3), and light into input 1 and input *j* together, with a
  scanned relative phase, gives the phases (Eqs. 4 to 7), with the first
  row and column made real: 2*N* − 1 settings in all. The method of
  `reconstruct-transfer-matrix` is a variant, as described there.
- **Quandela's Ascella:** N. Maring et al., *Nature Photonics* 18, 603–609 (2024),
  doi:10.1038/s41566-024-01403-4; arXiv:2306.00874, v1 only. What was read in
  which version is on the [comparison page](ascella.md#sources). Later figures:
  M. Rambach et al., arXiv:2512.08318 v2, no journal reference.
- **Quandela's Belenos:** H. Thomas et al., arXiv:2510.07240 v3 (2026-11-25),
  doi:10.1103/d6k4-4xrz, for the chip and the detectors; that passage isn't in
  v1, and the published text was not compared. The source:
  J. C. López Carreño et al., arXiv:2605.10471 v1; E. Tully et al.,
  arXiv:2606.18408 v2 and arXiv:2608.18153 v1, none with a journal reference.
- **Sizes and gate fidelities:** Scaleway's Quandela page, dated 2025-11-21,
  and Quandela's MosaiQ page, both read on 2026-12-23.

See also: [the documentation index](README.md).
