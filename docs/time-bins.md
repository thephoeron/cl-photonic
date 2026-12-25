# Time-bin processors

Package: `cl-photonic/time-bins`, also exported from `cl-photonic`. Added in
0.8.0.

A **time-bin processor** has one fibre instead of a chip full of waveguides. Its modes are
moments: a train of pulses, one a **bin**, goes through loops of fibre, and in each loop a
switch lets a bin interfere with one that came some bins before. ORCA Computing's PT Series
works this way, and TuringQ describes a chip that does so on several waveguides, or **rails**,
at once. This layer models such a machine, finds the settings that make it a given
network, and samples from it as the light goes through, so the cost of a sample doesn't
grow with the length of the train. A [device](devices.md#delay-loops) runs one.

It uses `common-lisp` and `cl-photonic/conditions`, and imports the symbols it needs from the
[matrices](matrices.md), [meshes](meshes.md), [photons](photons.md) and
[sources](sources.md) layers, as the [README](../README.md#packages) counts them, with
internal helpers of theirs and of the [streams](streams.md), [sampling](sampling.md) and
[hardware](hardware.md) layers. Samples can be drawn on several [threads](parallel.md), with
the same results.

Every example below was run against the library on SBCL 2.6.11; printed results are as SBCL
prints them. They use this machine, two loops with balanced switches on four bins:

```lisp
(defparameter *half* (/ (coerce pi 'double-float) 4))

(defparameter *machine*
  (make-time-bin-machine 4 (list (make-delay-loop 1 (list *half* *half* *half*))
                                 (make-delay-loop 2 (list *half* *half*)))
                         :name "Two loops"))
```

## A loop is a network on bins

A **delay loop** of length ℓ is a switch, one of whose outputs is led back to one of its
inputs through ℓ bins of fibre. The first ℓ bins are sent straight in, and after the last bin
the loop is emptied. In between, the switch mixes each new bin with the light that comes back.

**Claim.** On *m* bins, numbered from 1, the loop is the product of two-mode networks on the pairs (1, 1+ℓ), (2, 2+ℓ), …,
(*m*−ℓ, *m*), in that order. Loops in a row multiply.

*Proof.* Give the light in the loop the number of the bin that was sent in last. At tick *t* the
switch meets the light numbered *t*−ℓ and the new bin *t*. What leaves is the output bin
*t*−ℓ, and what stays takes the number *t*. That is a two-mode network on (*t*−ℓ, *t*). A later
loop sees the same bins, ℓ ticks later. ∎

So a machine is an ordinary linear network, which K. R. Motes and others proposed for boson
sampling, and every layer of this library runs it through its transfer matrix. With several
rails a mode is one rail at one bin: rail *r* at bin *b* is mode *r* + *R b* of *R* rails, all counted from 0 as in the
library. A network across the rails acts on one bin's modes at a time, and a loop delays
the light of its own rail.

**What loops can't make.** A photon can gain at most ℓ bins on the train in each loop, so the
amplitude from bin *j* to bin *i* is 0 when *j* > *i* + *S*, *S* being the sum of the lengths. It is also 0 unless *i* − *j* is a multiple of
the lengths' greatest common divisor. A network that brings the last bin to the front needs *S* ≥ *m* − 1, so
shorter rows aren't universal. *m* − 1 loops of length 1 are, since they contain Reck's triangle.

**An open loop** (`:ends :open`) has no such care at its ends: the first ℓ bins meet a dark loop, and what is inside after the last bin
is lost.

## Machines

### `make-delay-loop` *length* *settings* `&key` *rail* *ends* *switch-transmission* *trip-transmission* *phase*

A loop of *length* bins on *rail*, 0 by default. *settings* is a sequence with one entry for each time the switch
mixes: the angle θ, or a list (θ φ). The switch sends the light that comes back, *x*, and the new light, *y*, to

    out:   cos θ x − e^(−iφ) sin θ y
    stays: e^(iφ) sin θ x + cos θ y

A loop that is `:emptied`, the default, needs *m* − ℓ settings in a machine of *m* bins, and one that is
`:open` needs *m*. *switch-transmission* is the share of the light that outlives one pass through the
switch, *trip-transmission* one trip through the fibre, both 1 by default, and *phase* what a trip adds to the light's phase.

`delay-loop-length`, `delay-loop-settings`, `delay-loop-rail`, `delay-loop-ends`,
`delay-loop-switch-transmission`, `delay-loop-trip-transmission` and `delay-loop-phase` read a
`delay-loop`, and `delay-loop-p` recognises one.

### `make-rail-network` *network* `&key` *transmission*

A network across all rails: a unitary for every bin, or a list with one unitary for each. *transmission*,
a real or a list with one for each rail, is lost behind it.
`rail-network-networks` and `rail-network-transmission` read a `rail-network`, and
`rail-network-p` recognises one.

### `make-time-bin-machine` *bins* *stages* `&key` *rails* *name* *transmission* *sources*

A machine: *stages* is the list of loops and rail networks in the order in which light meets them.
*transmission* is one loss that every mode shares, as of the light's source and the detector together, and *sources* a list that says where its
figures come from. `time-bin-machine-name`, `time-bin-machine-bins`,
`time-bin-machine-rails`, `time-bin-machine-stages`, `time-bin-machine-transmission` and
`time-bin-machine-sources` read a `time-bin-machine`, and `time-bin-machine-p` recognises one.

Signals `argument-error` for a loop that is no shorter than the train, that has another number
of settings than it needs, or that is on a rail the machine hasn't got, and for a network of
other rails or bins.

### `time-bin-machine-modes` *machine*

The number of modes: bins times rails.

### `time-bin-matrix` *machine*

The transfer matrix, loss included, a fresh complex matrix. The other layers take it as they take
any other.

```lisp
(time-bin-machine-modes *machine*)
;; => 4
(< (unitarity-deviation (time-bin-matrix *machine*)) 1d-15)
;; => T
(output-probability (time-bin-matrix *machine*) '(1 0 1 0) '(0 1 0 1))
;; => 0.28124999999999994d0
```

### `time-bin-machine-phases` *machine*

Every setting of the machine's loops in one vector, θ and then φ, loop by loop.

### `time-bin-machine-at` *machine* *phases*

A machine like *machine* whose loops have the settings *phases*, a sequence as
`time-bin-machine-phases` gives it.

## Loss and phases

**Loss depends on the path.** A photon that makes *n* trips round a loop passes its switch *n* + 1
times. With the shares *s* kept by a pass and *d* by a trip, that path's amplitude is multiplied by √(*dⁿ s*ⁿ⁺¹).

- **One loop:** from bin *j* to bin *i* there are always *n* = (*i* − *j*)/ℓ + 1 trips, so the loss
  is a factor on each entry. Late bins aren't dimmer than early ones. Long delays are dimmer than short ones.
- **Several loops:** paths with different numbers of trips interfere, so loss isn't a factor on the entries,
  unless each loop's loss grows with its length alone.

So loss can't be put in front of a lossless network or behind it, as it can for a chip whose paths are alike.

**Which phases matter.** Photons that enter in Fock states and are counted see no phases on inputs or outputs.

- **One loop needs no phase lock at all.** A switch's φ acts as a phase on a bin that has met nothing yet and on
  the light that stays, and the second is a phase common to the next switch's two inputs and −φ on its fresh one. Repeat to the
  end, and only input and output phases are left.
- **Λ loops need Λ − 1 of their own phases held.** Let loop *h* add φ_*h* a trip. The trips *n*_*h* of any path from *j* to *i*
  satisfy Σ *n*_*h* ℓ_*h* = *i* − *j* + *S*. So phases φ_*h* = *x* ℓ_*h* turn every such path by *x*(*i* − *j* + *S*), an input and an output phase.
  With *x* = φ₁/ℓ₁ the first loop's phase is gone, and the others keep φ_*h* − (ℓ_*h*/ℓ₁) φ₁.

Two loops thus need one phase held. Squeezed light brings a phase of its own, so there the phases on the
inputs matter.

## Settings for a network

### `time-bin-settings` *unitary* *lengths* `&key` *iterations* *starts*

The settings at which emptied loops of *lengths*, in the order in which light meets them, make *unitary* on as many bins: a
list with the settings of each loop, and the distance left, the Frobenius distance after the best phase on each output, over
the norm of *unitary*. **Look at the distance:** a row of loops that is too short can't make every network, and
the function then returns the nearest it found.

- **When each length divides the next,** or each the one before, the settings are found exactly, and refined by at most *iterations*
  Levenberg–Marquardt steps, 100 by default, against rounding.
- **Otherwise** the same steps search from *starts* random starts, 10 by default and the same in every call.
  Nothing says that no better settings exist.

```lisp
(defparameter *row*
  (make-time-bin-machine 6 (list (make-delay-loop 1 '(1 1 1 1 1)) (make-delay-loop 2 '(1 1 1 1)))))

(multiple-value-bind (settings distance) (time-bin-settings (time-bin-matrix *row*) '(1 2))
  (list (mapcar #'length settings) (< distance 1d-14)))
;; => ((5 4) T)

(defparameter *haar* (random-unitary 6 :random-state (make-random-stream 1)))

(> (nth-value 1 (time-bin-settings *haar* '(1 2))) 1/2)
;; => T
(< (nth-value 1 (time-bin-settings *haar* '(1 1 1 1 1))) 1d-14)
;; => T
```

### `program-time-bins` *machine* *unitary* `&key` *iterations* *starts*

*machine* with the settings that `time-bin-settings` finds, and the distance. The phases that its loops add
are made up for. The machine must have one rail and nothing on it but emptied loops. The distance
leaves loss out: loss that differs from path to path takes the network further away.

### How the exact method works, and what was checked

F. R. Rytter and J. E. Andersen prove which networks a row of loops can make when each
length divides the next: those with the zeros given above, and with bounds on the ranks of certain
blocks. Their proof builds the settings, and this layer follows it. It works out the network of the
loops before the last one, column by column, each in the space that the zeros and the later columns
leave, and so on back to the first loop. Each loop alone is then read off by eliminating one entry at a time. A row in
the other order is the same problem turned round in time.

**The preprint is dated 21 December 2026 and hasn't been peer reviewed.** Claude, who wrote this page, read its proof through and
found no fault, and the result was tested by brute force, which covers this:

- **Networks that loops can make,** the products of random switches, are all found. The tests draw 100 new ones a
  run, of 5 to 12 bins with one to four loops, in either order. While the layer was built about 1,000 were
  tried on up to 24 bins and four loops, and a few on 48 and 100. The exact method alone was off by at most
  6·10⁻¹³ up to 11 bins and 5·10⁻¹¹ at 24, and 3·10⁻¹⁵ after refining.
- **Switches fully open, shut or balanced,** where the choices aren't unique, are among them.
- **Networks that loops can't make,** Haar-random ones on loops of 1 and 2, are refused by the exact method, and left at a large
  distance by the search.
- **Universal rows:** Haar-random networks of 5 bins on four loops of length 1 are all found.

It doesn't cover more than four loops of unequal lengths, nor show that the conditions are the
only ones. A wrong answer can't pass unnoticed, though: the distance is worked out from the settings
returned, whatever found them.

## Light, bin by bin

### `make-bin-light` *descriptions* `&key` *cut*

Light that is independent and pure in each mode, with one description for each:

- an integer, for so many photons;
- a property list of any of `:squeezing` (−2 to 2) and `:phase`, `:displacement` (of modulus at most 5) and `:subtracted`, a number of photons, from 0 to 20,
  that are taken away last. The conventions are those of [`squeeze` and `displace`](gaussian.md);
- `(:amplitudes` *list*`)`, the amplitudes for 0, 1, … photons, normalised here.

Such light may have no largest number of photons, so it is **cut**: each mode keeps the fewest photons that leave
out at most *cut* of its weight, 10⁻¹⁰ by default. `bin-light-error-bound` says how far that, and
what the sampler leaves out on the way, can move the probability of any set of patterns.

`bin-light-descriptions`, `bin-light-amplitudes`, `bin-light-cut` and `bin-light-error-bound`
read a `bin-light`, and `bin-light-p` recognises one.

### `bin-light-modes` *light*

The number of modes that *light* describes.

```lisp
(defparameter *light* (make-bin-light (make-list 4 :initial-element '(:squeezing 1/5 :subtracted 1))))

(bin-light-modes *light*)
;; => 4
(first (bin-light-descriptions *light*))
;; => (:SQUEEZING 0.2d0 :PHASE 0.0d0 :DISPLACEMENT #C(0.0d0 0.0d0) :SUBTRACTED 1)
(loop for z across (first (bin-light-amplitudes *light*)) repeat 6 collect (/ (round (abs z) 1d-4) 1d4))
;; => (0.0d0 0.9706d0 0.0d0 0.2346d0 0.0d0 0.0518d0)
(bin-light-error-bound *light*)
;; => 1.6685903541645823d-5
```

**Photon-subtracted light** is squeezed vacuum from which a photon was taken. A weak mirror and a detector that sees one
photon behind it do that (M. Dakna and others), in the limit of a mirror that reflects next to nothing. Squeezed vacuum
holds photons in pairs, so what is left holds an odd number: at a squeezing of 0.1, one photon in 98.5 % of the bins, and at 0.5 in 70 %. Weakly squeezed, it is a
source of single photons.

For the vacuum squeezed by *r*_*j* at the phase θ_*j*, a photon taken from each mode of the set *J*, and a lossless network *U*, the chance of the counts *n*
is one hafnian,

    |haf B|² / (Π nᵢ!) · Π 1/cosh rⱼ · Π_J 1/sinh² rⱼ.

*B* has a row for every photon counted and for every photon taken away. With *A* the diagonal matrix of −e^(iθ_*j*) tanh *r*_*j*, its entries are *U A U*ᵀ between two
counted, *U A* between a counted and a taken one, and *A* between two taken.

*Proof.* The amplitude is the overlap of the vacuum with a product of lowering operators, those of the counts behind *U* and those
of *J* in front of it, on the exponential of a quadratic form in raising operators. Lowering operators commute, and the form pairs them off in
every way, each pair giving its coefficient. That sum over pairings is a hafnian. The squared norm of the squeezed vacuum with one photon taken is sinh² *r*. ∎

The sign of *A* doesn't matter to the counts, since it turns every amplitude alike. The sampler doesn't use this formula; the tests hold it to it.

## Samples as the light goes through

### `time-bin-samples` *machine* *input* *count* `&key` *detection* *random-state* *uniform*

*count* patterns, exact, for *input*: a Fock state of identical photons, a [photon source](sources.md) of as many modes, whose rule on the
fewest photons holds as in `source-samples`, or light described bin by bin. *detection*, *random-state* and *uniform* are as for [`boson-samples`](sampling.md): with a random
stream, each sample has a substream of its own.

```lisp
(time-bin-samples *machine* '(1 0 1 1) 3 :random-state (make-random-stream 1))
;; => ((0 0 3 0) (0 0 3 0) (0 2 0 1))
(time-bin-samples *machine* *light* 3 :random-state (make-random-stream 1))
;; => ((1 1 2 0) (1 1 2 0) (0 1 0 3))
```

### `time-bin-distribution` *machine* *input* `&key` *detection*

The whole law of `time-bin-samples` for a Fock state or light described bin by bin: a list of (pattern . probability) without the patterns that never come up, and
the bound on what the cut can change. It follows every way that the sampler can go, so it is for small machines. For a photon source use
`source-distribution` with the machine's matrix.

```lisp
(time-bin-distribution *machine* '(1 0 1 0))
;; => (((2 0 0 0) . 0.015625d0) ((1 1 0 0) . 0.06250000000000004d0) ((1 0 1 0) . 0.031250000000000014d0)
;;     ((1 0 0 1) . 0.06250000000000001d0) ((0 2 0 0) . 0.01562500000000003d0) ((0 1 1 0) . 0.3642766952966368d0)
;;     ((0 1 0 1) . 0.28125d0) ((0 0 2 0) . 0.1406250000000001d0) ((0 0 1 1) . 0.010723304703363135d0)
;;     ((0 0 0 2) . 0.01562499999999998d0)), 0.0d0
```

### How it works

**Claim.** Keep the state of the light inside the loops only. At each tick let a bin in, apply the switches, then draw what leaves
and forget it. Draw lost photons in the same way when they are lost. The counts have exactly the right joint law.

*Proof.* Nothing that happens later acts on a bin that has left, or on lost light. A measurement of those commutes with every later step, so
making it at once doesn't change the joint law. The bins still to come are independent of the rest. If each bin enters in a pure
state, the state in the loops stays pure, given what was drawn. ∎

- **Any light** that is independent from mode to mode fits, which is why bins can be squeezed or photon-subtracted.
- **A photon source** is a mixture: its photons fall into groups in orthogonal internal states ([sources](sources.md)), which don't
  interfere, and the groups' counts add up. The group in the shared state goes through as above, and a photon alone in its state
  arrives in bin *i* with the chance |*T*[*i*, *j*]|².
- **Loss that all modes share** is taken out in front, and the rest is drawn where it happens.
- **Size.** With *n* photons in the *F* bins inside the loops the state has at most C(*n* + *F*, *F*) amplitudes, and with the bin at
  the switch C(*n* + *F* + 1, *F* + 1). It grows with the light inside, not with the train.
- **What is left out.** Light with a cut has many tiny amplitudes, and a switch multiplies them. Each of *S* switches leaves out the smallest, up to
  a weight of ((*e*/2)/*S*)², where *e* is the light's error bound. The distances of pure states add up, so all switches together move the
  chances by at most *e*/2, and the cut, whose own bound is √(1 − *F*) for a share *F* kept, by the other half. Photons and sources lose nothing.

S. Novák and others describe the same idea for ORCA's machines, and others before them for one loop, so no novelty
is claimed.

### `*amplitude-limit*`

The most amplitudes that the state may have, 1,000,000 by default and at most 100,000,000. Past it `time-bin-samples` signals `photon-limit-exceeded`
rather than fill the memory. Settings that let the loops hoard light, or long loops, get there:

```lisp
(defparameter *long*
  (make-time-bin-machine 48 (list (make-delay-loop 1 (make-list 47 :initial-element *half*))
                                  (make-delay-loop 8 (make-list 40 :initial-element *half*)))))

(time-bin-samples *long* (make-list 48 :initial-element 1) 1 :random-state (make-random-stream 1))
;; signals PHOTON-LIMIT-EXCEEDED: TIME-BIN-SAMPLES: 15 photons exceed the limit of 12 for exact computation.
```

The limit in the message is the number of photons up to which every input of this machine fits.

### Times

One sample on SBCL 2.6.11, on an Intel Xeon at 2.60 GHz in a shared cloud workspace, with random settings. The first
three columns have a photon in every bin, and the last two, through loops of 1 and 2, light squeezed by 0.2 with a photon
taken from every bin:

| Bins | Loops 1 and 2 (s) | The same, 95 % kept a pass and a trip (s) | Loops 1, 2 and 4 (s) | Photon-subtracted (s) | With a cut of 10⁻⁶ (s) |
|---|---|---|---|---|---|
| 8 | 0.0001 | 0.0001 | 0.003 | 0.05 | 0.01 |
| 16 | 0.0002 | 0.0003 | 0.02 | 0.14 | 0.04 |
| 24 | 0.0003 | 0.0004 | 0.07 | 0.24 | 0.05 |
| 32 | 0.0005 | 0.0006 | 0.08 | 0.33 | 0.08 |
| 48 | 0.0007 | 0.0009 | 0.28 | 0.51 | 0.15 |

Brighter light costs more: squeezed by 0.4, 16 such bins took 1.3 s, or 0.24 s with a cut of 10⁻⁶. The settings matter too, and
times wander by tens of per cent. `tests/tools/timing.lisp` remakes the table.

Through the machine's matrix, 24 photons in 48 bins took 8.6 s a sample with 0.7.0, and 48 were refused.

## ORCA's processors

ORCA publishes the shapes of its processors and little about their loss, so the presets are shapes. Each figure in
`time-bin-machine-sources` says whether it is published, derived or assumed.

### `orca-pt-1-machine` `&key` *transmission*

PT-1: 8 bins and two loops of length 1, with 14 settings. The paper says that its loops are of equal length, and only
length 1 gives 14 settings for 8 bins. No loss was found published, so *transmission* is 1 unless you set it.

### `orca-pt-2-machine` `&key` *bins* *transmission*

PT-2: up to 48 bins and loops of 1 and 2. One paper puts the loss of the whole system at "roughly 70%", at 16 bins, so *transmission*, one loss for everything, is 0.3 by default.
Longer trains may lose another share. How the loss divides between the source, the loops and the detector isn't published.

```lisp
(defparameter *pt-2*
  (time-bin-machine-at (orca-pt-2-machine) (loop repeat 93 collect *half* collect 0)))

(first (time-bin-samples *pt-2* (make-list 48 :initial-element 1) 1 :random-state (make-random-stream 1)))
;; => (1 0 0 0 0 1 0 0 0 0 0 0 0 1 0 1 0 1 1 0 0 0 0 0 1 0 0 0 0 0 2 0 0 1 0 0 0 0 1 2 0 0 1 0 0 1 0 0)
(assoc :transmission (time-bin-machine-sources *pt-2*))
;; => (:TRANSMISSION 0.3d0 :ASSUMPTION "Kailasanathan et al., arXiv:2508.21438 v2: losses of roughly 70%, for the whole system at 16 bins, with each delay line said to be as long as the time between photons")
```

**Two things are open.** The sources disagree on PT-2's light: J. Park and others say that it samples photon-subtracted squeezed states, and two papers with
authors at ORCA describe single photons. Weakly squeezed, the two are the same. And PT-2's published examples set angles
alone, so its switches may have no phases. The model has both kinds of light and the phases, and leaves the choice to you.

TuringQ's preprint describes four rails and two loops of different lengths, which `make-rail-network` and `make-delay-loop` can
model, but its text gives no lengths or settings, so there is no preset.

## The model against an experiment

L. Carosini and others sent the photons of a quantum dot through one loop of one bin. What goes in is what they publish:

| Figure | Value |
|---|---|
| Indistinguishability, taken as the photons' overlap | 0.942 |
| *g*²(0) | 0.0139 |
| Kept by the delay fibre | 94 % |
| Lost in each of two splitters and a modulator | under 1 %, taken as 1 % |
| Detector | 85 % |

What comes out, with nothing fitted:

| Result | Model | Measured |
|---|---|---|
| Visibility of two photons | 0.917 | 0.860 ± 0.001 |
| Fidelity to ideal photons, 5 photons in 10 bins | 0.999 | 0.939 |
| Fidelity to ideal photons, 6 photons in 12 bins | 0.9995 | 0.914 |

- **The visibility's gap is real.** The paper names imperfect switching, and photons that are less alike the further apart they
  were emitted, but gives no figures for either, so the model leaves them out.
- **The fidelities say little about the model.** By the same measure, photons that don't interfere at all score 0.924 and 0.947 against ideal ones.
  Counting alone costs as much: 300 events drawn from the model score about 0.95 and 0.91. The paper gives its number of events
  for another test only, 300 to 700.

The visibility comes from this, where a loop's 97 % is the three parts' 1 % each:

```lisp
(defparameter *dot-loop*
  (time-bin-matrix
   (make-time-bin-machine 2 (list (make-delay-loop 1 (list *half*) :switch-transmission 97/100 :trip-transmission 94/100))
                          :transmission 85/100)))

(defparameter *dot* (make-photon-source 2 '(0 1) :mean-photons 1/4 :g2 139/10000 :overlap 9421/10000))

(loop for ((a b) . p) in (source-distribution *dot-loop* *dot*)
      sum (* p (+ (* a (1- a)) (* b (1- b)))) into together
      sum (* 2 p a b) into apart
      finally (return (- 1 (/ (* 2 apart) (+ together apart)))))
;; => 0.9165108042792652d0
```

`tests/comparisons.lisp` runs the comparison with 5 photons, so a change to the model that moves it fails a test.

## Limits

- **Size**, as above: the cost grows with the light inside, so with the loops' lengths, and settings that hoard light can be refused.
- **Partly overlapping photons** are sampled for photon sources. An arbitrary Gram matrix goes through the machine's matrix.
- **Settings** are for one rail. A machine with several takes the settings you give it.
- **Not modelled:** jitter, dark counts, light that differs from bin to bin in colour or shape, a detector that counts to a limit, as PT-2's does to 6, a switch whose loss depends on its
  setting, and networks chosen by what earlier bins showed.

## How the layer is tested

The cl-falsify suite `time-bins` has 28 tests. The reference for the matrix is a model of the fibre: one photon goes in, and its
amplitude is followed tick by tick through a ring of slots that turns by one at each tick. It knows nothing of bins that take
the numbers of others, which is what the layer rests on, and a comparison with a setting off by 10⁻⁶ or loops exchanged
fails. For the sampler, `time-bin-distribution` goes every way that it can go, with the same moves and weights, and the whole law agrees with the exact tables
within 10⁻¹², on one to three rails, with emptied and open loops and with loss. Another test holds the sampler itself to those ways, and its samples pass
Pearson's χ² test, for photons and for sources with every kind of extra photon. Light described bin by bin is held to the [Gaussian layer](gaussian.md), the hafnian
above and a weak mirror whose reflection falls to nothing. Settings are found for random networks that loops make, for ones with switches open, shut, balanced or
nearly so, and refused or left at a distance where loops can't make them. Other tests check what loops can't reach, loss by path, which phases matter, limits, hostile
arguments and strict float traps. The [devices](devices.md#how-the-layer-is-tested) and [conformance](conformance.md) suites add theirs.

Under sb-cover 384 of the 402 branches of `src/time-bins.lisp` are taken. Those left are guards that nothing outside the layer
reaches, most of them type checks of slots that only the layer fills. Each of the deliberate breaks of the layer in `tests/tools/deliberate-breaks.lisp` is caught.

## Sources

| Work | What was read | Used for |
|---|---|---|
| K. R. Motes, A. Gilchrist, J. P. Dowling and P. P. Rohde, *Phys. Rev. Lett.* 113, 120501 (2014), arXiv:1403.4007 | v1, not compared with the published text | The architecture |
| F. R. Rytter and J. E. Andersen, arXiv:2612.35526 | v1 of 2026-12-21; no journal reference | What loops can make, and the exact settings |
| S. Novák and others, *Quantum* 9, 1915 (2025), arXiv:2411.16873 | v4, dated five days before publication, not compared | The sampler's idea |
| M. Dakna and others, *Phys. Rev. A* 55, 3184 (1997), arXiv:quant-ph/9612011 | v1, not compared | Taking photons away |
| J. P. Olson and others, *Phys. Rev. A* 91, 022317 (2015), arXiv:1406.7821 | v3, not compared | Sampling such light |
| M. Slysz and others, arXiv:2508.16297 | v2; no journal reference | PT-1 |
| T. Wijayasiri and others, arXiv:2611.13671 | v1; no journal reference | PT-2's bins and loops |
| R. Kailasanathan and others, arXiv:2508.21438 | v2; no journal reference on its page | PT-2's loss and detector |
| J. Park, S. Stepney and I. D'Amico, arXiv:2605.30935 | v2; no journal reference | PT-2's light |
| Y.-X. Fu and others, arXiv:2609.11922 | v1; no journal reference | TuringQ's chip |
| L. Carosini and others, *Science Advances*, doi:10.1126/sciadv.adj0993, arXiv:2305.11157 | v1; the published page didn't open for the reader used | The experiment |

All were read on 2026-12-24. The proofs, but for the exact settings, are this page's own.

See also: [the documentation index](README.md), [devices](devices.md#delay-loops), [photon
sources](sources.md) and [Gaussian states](gaussian.md).
