# Experiments and reports

Package: `cl-photonic/reports`, also exported from `cl-photonic`.

The layer runs three ready-made experiments, the Hong-Ou-Mandel (HOM) dip
on any 2 x 2 cell, multi-photon interference across a unitary programmed
on a processor, and continuous-time quantum walks, and returns every
result as a report: a plain s-expression of lists, reals, strings,
keywords, `t` and `nil`, with no arrays, structures or complex numbers,
so that it can be printed, saved, read back by any Lisp and compared with
`equal`. It also turns probability tables, sample lists, sample records
and fidelities into reports, and exports a processor's phase setting, a
Gaussian state, a photon source and light described bin by bin as plain data and reads them back.

It is pure Common Lisp. It uses `common-lisp` and
`cl-photonic/conditions`, and imports five symbols from
[`cl-photonic/matrices`](matrices.md) (`*unitarity-tolerance*`,
`complex-matrix-p`, `make-complex-matrix`, `identity-matrix`,
`ensure-unitary`), four from [`cl-photonic/photons`](photons.md)
(`fock-state-p`, `photon-count`, `output-distribution`,
`lossy-output-distribution`), nine from
[`cl-photonic/hardware`](hardware.md) (`processor-p`, `processor-name`,
`processor-modes`, `processor-layout`, `processor-convention`,
`element-phases`, `transfer-matrix`, `program-unitary`,
`amplitude-fidelity`), nine from [`cl-photonic/devices`](devices.md)
(`sample-record-p` and the eight `sample-record-` readers), four from
[`cl-photonic/time-bins`](time-bins.md) (`bin-light-p`, `bin-light-descriptions`,
`bin-light-cut`, `make-bin-light`), nine from
[`cl-photonic/sources`](sources.md) (`photon-source-p`, the seven readers of its
figures and `make-photon-source`) and six from
[`cl-photonic/gaussian`](gaussian.md) (`gaussian-state-p`,
`gaussian-modes`, `gaussian-mean`, `gaussian-number-matrix`,
`gaussian-pair-matrix`, `make-gaussian-state`).

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them. The examples use the devices page's
3-mode processor with loss, the 3-mode discrete Fourier transform, and one
balanced cell of a 2-mode processor without coupler errors:

```lisp
(defparameter *p*
  (make-processor 3 :facet-loss 1 :propagation-loss 1/10 :path-lengths 2 :excess-loss 3/10))

(defparameter *u*
  (let ((w (cis (/ (* 2 pi) 3))) (s (sqrt (/ 1d0 3))))
    (make-complex-matrix 3 3 :initial-contents
      (loop for a below 3 collect (loop for b below 3 collect (* s (expt w (* a b))))))))

(defparameter *cell* (cell-transfer-matrix (make-processor 2) 0 (list (/ pi 2) 0)))
;; *cell* => #2A((#C(0.5000000000000001d0 0.49999999999999983d0) #C(-0.5d0 -0.5d0))
;;               (#C(0.5d0 0.5d0) #C(0.4999999999999999d0 0.5000000000000001d0)))
```

`cell-transfer-matrix` is the hardware layer's (see
[hardware](hardware.md)); a mesh cell's `cell-matrix` from the
[meshes layer](meshes.md) serves as well.

## Ready-made experiments

### `hom-dip` *matrix* `&key` *delays* *coherence-time* *overlap*

The HOM dip of *matrix*, a 2 x 2 complex matrix that is unitary or a lossy
contraction (largest singular value at most 1 within
`*unitarity-tolerance*`): one photon enters each input, and the report
gives the probability of one photon at each output at each delay of
*delays*, a list of reals of magnitude at most 1e100 (by default 25
delays from −3 to 3 coherence times in steps of a quarter).

The photons' internal states overlap by *overlap* (a real from 0 to 1, in
the photons layer's sense: the off-diagonal entry of their Gram matrix) at
zero delay, and by *overlap* exp(−(τ / τc)² / 2) at delay τ, τc the
*coherence-time* (a positive real below 1e100; by default 1). The
Gaussian is a model choice, the one for photons with Gaussian spectra; it
is not taken from a source. An overlap below 1e-60, or any delay past 16
coherence times, counts as 0.

With a = M00 M11 and b = M01 M10, the coincidence probability at overlap g
is |a|² + |b|² + 2 Re(a b̄) g², the permanent of the 2 x 2 matrix weighted
by the Gram matrix (see [photons](photons.md)); it is computed in closed
form, with parts below 1e-75 set to 0 (changing it by less than 1e-70),
so no step underflows when underflow is trapped. The tests check it
against the photons layer's `lossy-output-distribution`.

The visibility is (P_d − P_0) / P_d, P_d the coincidence of
distinguishable photons and P_0 that at zero delay, or `nil` when P_d is
0. On a balanced lossless cell it is *overlap*², so the 98 % visibility
QuiX report for their processor (see [hardware](hardware.md), Sources)
corresponds to an overlap of about 0.99:

```lisp
(hom-dip *cell* :delays '(-2 -1 0 1 2) :overlap 0.99d0)
;; => (:HOM-DIP :MATRIX
;;     (((0.5000000000000001d0 0.49999999999999983d0) (-0.5d0 -0.5d0))
;;      ((0.5d0 0.5d0) (0.4999999999999999d0 0.5000000000000001d0)))
;;     :COHERENCE-TIME 1 :OVERLAP 0.99d0 :DISTINGUISHABLE-COINCIDENCE 0.5d0
;;     :COINCIDENCE 0.009950000000000014d0 :VISIBILITY 0.9801d0 :POINTS
;;     ((-2 0.49102442116257583d0) (-1 0.3197206798539347d0)
;;      (0 0.009950000000000014d0) (1 0.3197206798539347d0)
;;      (2 0.49102442116257583d0)))
```

A cell with coupler errors is no longer balanced, and the dip is shallower:

```lisp
(getf (rest (hom-dip (cell-transfer-matrix (make-processor 2 :coupler-errors '(0.1 -0.05))
                                           0 (list (/ pi 2) 0))
                     :delays '(0) :overlap 0.99d0))
      :visibility)
;; => 0.9793291974770302d0
```

Loss of the same amplitude η on both paths scales every coincidence by
η⁴ and leaves the visibility as it is.

### `interference-experiment` *processor* *target* *input* `&key` *gram* *iterations*

Multi-photon interference of the Fock state *input* across the unitary
*target*, programmed on *processor* by `program-unitary` with *iterations*
steps (by default 20). *gram*, the Gram matrix of the photons' internal
states, applies to the ideal and the programmed runs. The programmed
distribution is the processor's, loss included, postselected on every
photon arriving, as a coincidence measurement keeps; its survival is the
probability of that.

The report holds the drives, the programming distance, the survival, the
total variation distance of the programmed distribution from the ideal
one (`nil` when nothing survives), that of distinguishable photons through
*target* (the size of the interference), and for each pattern its ideal,
programmed (`nil` when nothing survives) and distinguishable probability:

```lisp
(interference-experiment *p* *u* '(1 1 0))
;; => (:INTERFERENCE :INPUT (1 1 0) :MODES 3 :DRIVES
;;     (1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
;;      4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
;;     :PROGRAMMING-DISTANCE 7.474853584046014d-16 :SURVIVAL 0.31622776601683794d0
;;     :TOTAL-VARIATION 3.0531133177191805d-16 :DISTINGUISHABLE-TOTAL-VARIATION
;;     0.33333333333333315d0 :PATTERNS
;;     (((2 0 0) 0.22222222222222215d0 0.22222222222222218d0 0.1111111111111111d0)
;;      ((1 1 0) 0.11111111111111109d0 0.11111111111111112d0 0.22222222222222215d0)
;;      ((1 0 1) 0.11111111111111097d0 0.11111111111111105d0 0.22222222222222213d0)
;;      ((0 2 0) 0.22222222222222204d0 0.22222222222222224d0 0.11111111111111102d0)
;;      ((0 1 1) 0.1111111111111111d0 0.11111111111111124d0 0.22222222222222202d0)
;;      ((0 0 2) 0.22222222222222204d0 0.22222222222222218d0
;;       0.111111111111111d0)))
```

Two photons through the 3-mode Fourier transform bunch: each doubly
occupied pattern has twice the probability it would have for
distinguishable photons.

### `line-graph` *modes*

The adjacency matrix of the line of *modes* sites (an integer from 2 to
1000), as a list of rows:

```lisp
(line-graph 3)
;; => ((0 1 0) (1 0 1) (0 1 0))
```

### `cycle-graph` *modes*

The adjacency matrix of the cycle of *modes* sites (an integer from 3 to
1000), the last site neighbouring the first:

```lisp
(cycle-graph 4)
;; => ((0 1 0 1) (1 0 1 0) (0 1 0 1) (1 0 1 0))
```

### `walk-unitary` *graph* *time* `&key` *coupling*

The unitary exp(−i c t A) of the continuous-time quantum walk on *graph*,
whose adjacency matrix A is a list of rows or a two-dimensional array of
reals from −1000 to 1000, square and symmetric: the evolution of one
photon hopping between waveguides coupled as A says, at coupling rate c
(*coupling*, a real from −1000 to 1000; by default 1) for t (*time*, a
real from −1e6 to 1e6). A weighted graph's entries are the couplings
between its sites; diagonal entries detune them. Entries below 1e-150
count as 0.

It is computed from A's eigenvectors by the cyclic Jacobi method, so it
is unitary to rounding at any time; a phase c t λ, λ an eigenvalue of A,
loses as many of its 16 digits as it has digits before the point. On two
coupled sites it is the balanced beam splitter at c t = π/4:

```lisp
(walk-unitary (line-graph 2) (/ pi 4))
;; => #2A((#C(0.7071067811865476d0 0.0d0) #C(0.0d0 -0.7071067811865472d0))
;;        (#C(0.0d0 -0.7071067811865472d0) #C(0.7071067811865476d0 0.0d0)))
```

### `quantum-walk` *graph* *input* *times* `&key` *coupling* *gram* *processor* *iterations*

The walk of the Fock state *input* (one mode per site) on *graph* at each
time of *times* (a list of reals from −1e6 to 1e6), with *gram* the Gram
matrix of the photons' internal states. Each point gives the time and the
distribution through `walk-unitary`. A photon starting in the middle of
three sites is shared equally between the ends at c t = π/(2√2):

```lisp
(quantum-walk (line-graph 3) '(0 1 0) (list 0 (/ pi (* 2 (sqrt 2)))))
;; => (:QUANTUM-WALK :GRAPH
;;     ((0.0d0 1.0d0 0.0d0) (1.0d0 0.0d0 1.0d0) (0.0d0 1.0d0 0.0d0)) :COUPLING 1
;;     :INPUT (0 1 0) :POINTS
;;     ((:TIME 0 :DISTRIBUTION
;;       (((1 0 0) 3.434846367142729d-33) ((0 1 0) 0.9999999999999996d0)
;;        ((0 0 1) 2.7473049787966804d-33)))
;;      (:TIME 1.1107207535487675d0 :DISTRIBUTION
;;       (((1 0 0) 0.4999999999999993d0) ((0 1 0) 7.226975029487611d-16)
;;        ((0 0 1) 0.4999999999999996d0)))))
```

With *processor*, which must have as many modes as *graph* has sites
(`dimension-mismatch` otherwise), each time's unitary is also programmed
on it with *iterations* steps and run with its loss, postselected on every
photon arriving, and the point adds the programming distance, the
survival, the total variation distance from the ideal walk (`nil` when
nothing survives) and the programmed distribution:

```lisp
(quantum-walk (line-graph 2) '(1 0) '(1/2) :processor (make-processor 2 :facet-loss 1))
;; => (:QUANTUM-WALK :GRAPH ((0.0d0 1.0d0) (1.0d0 0.0d0)) :COUPLING 1 :INPUT (1 0)
;;     :POINTS
;;     ((:TIME 0.5d0 :DISTRIBUTION
;;       (((1 0) 0.7701511529340695d0) ((0 1) 0.22984884706592992d0))
;;       :PROGRAMMING-DISTANCE 2.806274150128986d-16 :SURVIVAL 0.6309573444801932d0
;;       :TOTAL-VARIATION 1.942890293094024d-16 :PROGRAMMED
;;       (((1 0) 0.7701511529340697d0) ((0 1) 0.2298488470659302d0)))))
```

## Reports

A report is a proper list that starts with a keyword and holds only plain
data: reals, strings, keywords, `t`, `nil` and proper lists of these, no
deeper than 100 lists. Integers stay integers and every other real is a
double-float; a complex matrix entry is the list (real imaginary). Each
report's first element says what it is: `:hom-dip`, `:interference`,
`:quantum-walk`, `:probability-table`, `:sample-list`, `:fidelity`,
`:phase-setting`, `:gaussian-state`, `:photon-source` or `:bin-light`.

### `report-p` *object*

True when *object* is a report:

```lisp
(report-p '(:note "plain" 1 2.5d0 (:nested t)))
;; => T

(report-p (list :matrix *u*))
;; => NIL
```

### `probability-report` *distribution*

The probability table *distribution*, a non-empty list of (pattern .
probability) as the photons, sampling and devices layers give it, its
patterns Fock states of one length and its probabilities non-negative
reals, as a report with its modes, total and entries in order:

```lisp
(probability-report (output-distribution *u* '(1 1 0)))
;; => (:PROBABILITY-TABLE :MODES 3 :TOTAL 0.9999999999999996d0 :ENTRIES
;;     (((2 0 0) 0.22222222222222215d0) ((1 1 0) 0.11111111111111109d0)
;;      ((1 0 1) 0.11111111111111097d0) ((0 2 0) 0.22222222222222204d0)
;;      ((0 1 1) 0.1111111111111111d0) ((0 0 2) 0.22222222222222204d0)))
```

### `sample-report` *samples*

A list of samples as a report: patterns of one length (as the
[sampling layer](sampling.md) gives them) as `:samples`, or sample records
of the [devices layer](devices.md) as `:records`, each a property list of
its pattern, detection, device, phases, calibration, timestamp, input and
simulated flag. Records whose calibration is not plain data are refused.
An empty list gives `(:sample-list :count 0 :samples ())`. A record's
Gaussian input is written as `export-gaussian-state` writes it, and
`import-gaussian-state` reads it back; a photon source is written and read back
by `export-photon-source` and `import-photon-source`, and light described bin by bin by
`export-bin-light` and `import-bin-light`.

```lisp
(sample-report '((1 1 0) (0 2 0)))
;; => (:SAMPLE-LIST :COUNT 2 :SAMPLES ((1 1 0) (0 2 0)))

(defparameter *device* (make-simulated-device *p* :clock (constantly 3975000000)))
(program-device *device* *u*)
(inject *device* '(1 1 0))
(sample-report (detect *device* 1 :uniform (let ((k 0)) (lambda () (/ (mod (incf k 7) 10) 10d0)))))
;; => (:SAMPLE-LIST :COUNT 1 :RECORDS
;;     ((:PATTERN (0 1 1) :DETECTION :NUMBER-RESOLVING :DEVICE "Simulated device"
;;       :PHASES
;;       (1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
;;        4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
;;       :CALIBRATION (:ID 0 :METHOD :MODEL :PROCESSOR "") :TIMESTAMP 3975000000
;;       :INPUT (1 1 0) :SIMULATED-P T)))
```

### `fidelity-report` *target* *measured* `&key` *normalise*

QuiX's amplitude fidelity of *measured* against the unitary *target*, as
the hardware layer's `amplitude-fidelity` computes it with *normalise*
(`:columns`, the default, or `:rows`), with the moduli of both matrices as
they are, before normalisation (an entry whose parts are both below
1e-120 has modulus 0):

```lisp
(fidelity-report *u* (transfer-matrix *p* (program-unitary *p* *u*)))
;; => (:FIDELITY :FIDELITY 0.9999999999999997d0 :NORMALISE :COLUMNS :MODES 3
;;     :TARGET-MODULI
;;     ((0.5773502691896257d0 0.5773502691896257d0 0.5773502691896257d0)
;;      (0.5773502691896257d0 0.5773502691896256d0 0.5773502691896255d0)
;;      (0.5773502691896257d0 0.5773502691896255d0 0.5773502691896256d0))
;;     :MEASURED-MODULI
;;     ((0.4329516236218348d0 0.43295162362183515d0 0.4329516236218349d0)
;;      (0.43295162362183504d0 0.4329516236218349d0 0.43295162362183504d0)
;;      (0.4329516236218351d0 0.4329516236218348d0 0.432951623621835d0)))
```

### `export-phase-setting` *processor* *drives*

The phase setting *drives* of *processor* (one drive per element) as a
report with the processor's name, modes, layout and convention, the
drives, and the element phases in radians as `element-phases` gives them:

```lisp
(defparameter *setting* (export-phase-setting *p* (program-unitary *p* *u*)))
;; *setting* => (:PHASE-SETTING :PROCESSOR "" :MODES 3 :LAYOUT :CLEMENTS :CONVENTION
;;     :TBS-THEN-PS :DRIVES
;;     (1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
;;      4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
;;     :ELEMENT-PHASES
;;     (1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
;;      4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0))
```

### `import-phase-setting` *setting* *processor*

The drives of *setting*, a report `export-phase-setting` made, as a fresh
vector of double-floats for *processor*, which must have the setting's
modes, layout and convention; the drives are checked as `element-phases`
checks them. The processor's name may differ, and its own phase
responses and crosstalk decide the phases the drives give:

```lisp
(import-phase-setting *setting* (make-processor 3 :name "Bench copy"))
;; => #(1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
;;      4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
```

### `export-gaussian-state` *state*

The Gaussian state *state* of the [gaussian layer](gaussian.md) as a
report of the moments that layer keeps: the means ⟨*a*ᵢ⟩, *N*ᵢⱼ =
⟨δ*a*ᵢ† δ*a*ⱼ⟩ and *K*ᵢⱼ = ⟨δ*a*ᵢ δ*a*ⱼ⟩, each complex number the list
(real imaginary). These are normally ordered moments, with no ħ in them;
the gaussian layer's `quadrature-means` and `quadrature-covariance` give
the quadrature form.

```lisp
(export-gaussian-state (squeezed-vacuum '(0.5d0)))
;; => (:GAUSSIAN-STATE :MODES 1 :MEAN ((0.0d0 0.0d0)) :NUMBER-MATRIX
;;     (((0.2715403174076219d0 0.0d0))) :PAIR-MATRIX (((0.5876005968219007d0 0.0d0))))
```

### `import-gaussian-state` *report*

The Gaussian state that *report*, as `export-gaussian-state` writes it,
describes, made by the gaussian layer's `make-gaussian-state`, which checks
that the moments describe a state. A report written and read back gives
the same moments, every digit on SBCL; CI showed ECL reading some of them
back not quite exactly, within 1e-15. Signals `argument-error` naming *report* for
anything else, and the gaussian layer's `argument-error`, from
`import-gaussian-state`, for moments that describe no state.

```lisp
(mean-photon-number (import-gaussian-state (export-gaussian-state (squeezed-vacuum '(0.5d0)))))
;; => 0.2715403174076219d0
```

### `export-photon-source` *source*

The photon source *source* of the [sources layer](sources.md) as a report of
its figures.

```lisp
(export-photon-source (make-photon-source 2 '(0 1) :mean-photons 1/2 :g2 1/50 :overlap 9/10))
;; => (:PHOTON-SOURCE :MODES 2 :INPUTS (0 1) :MEAN-PHOTONS 0.5d0 :G2 0.02d0
;;     :OVERLAP 0.9d0 :EXTRA-PHOTON :DISTINGUISHABLE :FEWEST-PHOTONS 0)
```

### `import-photon-source` *report*

The photon source that *report*, as `export-photon-source` writes it,
describes, made by `make-photon-source`, which checks its figures. Signals
`argument-error` naming *report* for anything else, and naming the figure for
one that no source has.

```lisp
(photon-source-g2 (import-photon-source (export-photon-source (quandela-source :belenos))))
;; => 0.019d0
```

### `export-bin-light` *light*

The light *light* described [bin by bin](time-bins.md#light-bin-by-bin) as a report of what it was made
from: its cut and the description of each bin, with a complex number as a list of its real and imaginary
parts. Added in 0.8.0.

```lisp
(export-bin-light (make-bin-light '(1 (:squeezing 1/5 :subtracted 1))))
;; => (:BIN-LIGHT :CUT 1.0d-10 :BINS (1 (:SQUEEZING 0.2d0 :PHASE 0.0d0 :DISPLACEMENT (0.0d0 0.0d0) :SUBTRACTED 1)))
```

### `import-bin-light` *report*

The light that *report*, as `export-bin-light` writes it, describes, made by `make-bin-light`, which works its
amplitudes out again and checks its figures. Signals `argument-error` naming *report* for anything else, and
naming the argument for a figure that no light has. Added in 0.8.0.

```lisp
(bin-light-modes (import-bin-light (export-bin-light (make-bin-light '(1 0 (:displacement 1/2))))))
;; => 3
```

### `write-report` *report* `&optional` *stream*

Writes *report* to *stream* (by default `*standard-output*`) as one
s-expression and a newline, in the standard syntax with double-floats as
the default float format, so that `read-report`, or another reader with
that format, reads it back as it was. Returns *report*. The text is what
the Lisp prints under `with-standard-io-syntax`, so it differs a little
between Lisps: where SBCL writes `(:REPORT 0.5 (1 2) "x")`, CI showed
ABCL writing `0.5d0` for `0.5`, and CLISP writing
`(:|REPORT| 0.5d0 (1. 2.) "x")`. Each is standard syntax and reads back
as the same report.

```lisp
(with-output-to-string (s) (write-report (sample-report '((1 1 0) (0 2 0))) s))
;; => "(:SAMPLE-LIST :COUNT 2 :SAMPLES ((1 1 0) (0 2 0)))
;; "
```

### `read-report` `&optional` *stream*

Reads one report from *stream* (by default `*standard-input*`) without
evaluating anything: `*read-eval*` is false, and a symbol read without a
package prefix goes to a temporary package that is deleted afterwards. A
symbol written with a package prefix is interned in that package as the
reader always does, and the text is then refused, since a report holds
only keywords, `t` and `nil`. Signals `argument-error` naming *stream*
when it holds no report: end of file, a reader error, `#.`, or anything
that is not a report.

```lisp
(with-input-from-string (s "(:sample-list :count 2 :samples ((1 1 0) (0 2 0)))")
  (read-report s))
;; => (:SAMPLE-LIST :COUNT 2 :SAMPLES ((1 1 0) (0 2 0)))
```

## Errors

Every function signals `argument-error` naming the argument for a value of
the wrong kind or range. Errors from the layers below (`argument-error`,
`dimension-mismatch`, `not-unitary`, `photon-limit-exceeded`) are signalled
again with the reports function as their operator and the same details,
so a target that is not unitary reaches the caller as `not-unitary` from
`interference-experiment`.

## Limits and underflow

The photon limits are those of the photons layer. With underflow trapped
(CLISP and ABCL trap it where SBCL flushes to zero), the HOM dip at any
delay, coherence time, overlap or matrix the arguments allow, walks on
graphs of any weights at any time the arguments allow, and the
interference experiment on the darkest processor the hardware layer
allows all finish: the HOM dip and the walk unitary set negligible parts
to 0 as described above. A quantum walk or interference experiment with
a Gram matrix whose overlaps are far below 1e-50 can still underflow on
those Lisps inside the photons layer, which does not flush the products
inside a Gram-weighted permanent (the same limit as [devices](devices.md)
notes).

## How the layer is tested

The cl-falsify suite `reports` has 22 tests: the HOM dip on balanced
cells against (1 − s² exp(−(τ/τc)²))/2, on Haar-random and uniformly lossy
2 x 2 matrices against the closed form and the photons layer, and its
known reports; the interference experiment against the photons layer's
ideal and distinguishable distributions, with uniform loss, partial
distinguishability and a processor that loses everything; walks on
cycles against their Fourier form (the cycle's eigenvectors are the
discrete Fourier modes, with eigenvalues 2 cos(2πm/n)), two coupled
sites, weighted graphs and arrays; quantum-walk reports against the
photons layer, with and without a processor; probability, sample,
fidelity and phase-setting reports, and every report written and read
back; Gaussian states and the records of a device with a Gaussian input
written, read back and imported with the same moments within 1e-15, photon
sources likewise with the same figures, light described bin by bin with the same amplitudes, and
imports that are refused; `read-report` refusing `#.`, stray symbols, unfinished and
non-report text; every argument error; hostile arguments; strict float
traps; and a check that every export is tested and every import used.
Under sb-cover every branch of `src/reports.lisp` is taken, and each of
the deliberate breaks of the layer in
`tests/tools/deliberate-breaks.lisp` is caught.

## Sources

The HOM coincidence formula and the walk unitary follow from the
permanent and Gram-matrix model of the [photons layer](photons.md) and
from the matrix exponential; the layer adds no other physics. The
Gaussian fall of the overlap with delay is a model choice, stated above.
The effect itself is Hong, Ou and Mandel, *Measurement of subpicosecond
time intervals between two photons by interference*, Phys. Rev. Lett.
59(18), 2044–2046 (1987-11-02), doi:10.1103/PhysRevLett.59.2044. The
publication details were checked on 2026-12-18 against the APS abstract
page and Crossref; the paper itself was not read, since the layer takes
nothing from it but the name of the effect.

See also: [the documentation index](README.md).
