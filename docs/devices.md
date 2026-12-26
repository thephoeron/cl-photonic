# Devices

Package: `cl-photonic/devices`, also exported from `cl-photonic`.

The layer defines the device protocol, the generic functions every vendor
architecture implements: a device's modes, detector model and phase
setting, programming it to a unitary or a mesh, injecting an input,
detecting, characterising it and, where it can, its exact output
distribution. It implements the protocol for a simulated device on a
processor of the [hardware layer](hardware.md), with the detector model
set by the user, for one with [feed-forward](#feed-forward), whose detectors
choose networks mid-run, and for one of [delay loops](#delay-loops). It returns raw sample records as the protocol's main
output: every record keeps the full occupation of every mode
as the detectors report it, and probability tables are computed from the
records. It is pure Common Lisp. It uses `common-lisp` and
`cl-photonic/conditions`, and imports four symbols from
[`cl-photonic/matrices`](matrices.md) (`copy-matrix`, `identity-matrix`,
`complex-matrix-p`, `ensure-unitary`), three from
[`cl-photonic/meshes`](meshes.md) (`mesh-p`, `mesh-unitary`,
`clements-decomposition`), one from
[`cl-photonic/permanents`](permanents.md) (`*photon-limit*`), six from
[`cl-photonic/photons`](photons.md) (`fock-state-p`, `detection-types`,
`detect-pattern`, `detect-distribution`, `lossy-output-distribution`,
`*distinguishability-limit*`), two
from [`cl-photonic/sampling`](sampling.md) (`lossy-boson-samples`,
`sample-distribution`), six from [`cl-photonic/gaussian`](gaussian.md)
(`gaussian-state`, `gaussian-state-p`, `gaussian-modes`, `apply-network`,
`gaussian-distribution`, `gaussian-samples`), five from
[`cl-photonic/sources`](sources.md) (`photon-source`, `photon-source-p`,
`photon-source-modes`, `source-distribution`, `source-samples`), four from
[`cl-photonic/adaptive`](adaptive.md) (`make-adaptive-program`,
`adaptive-program-steps`, `adaptive-distribution`, `adaptive-samples`),
nineteen from [`cl-photonic/hardware`](hardware.md)
(`make-processor`, `processor-convention`, `control-unit-p`,
`control-unit-inputs`, `control-unit-outputs`, `control-unit-transmission`,
`make-control-unit`, `processor-p`, `processor-name`, `processor-modes`, `processor-sources`,
`processor-element-count`, `transfer-matrix`, `mesh-drives`,
`programming-distance`, `program-unitary`, `characterise`,
`quix-20-mode-processor`, `quandela-processor`), and fifteen from
[`cl-photonic/time-bins`](time-bins.md) (`bin-light`, `bin-light-p`, `bin-light-modes`,
`time-bin-machine-p`, `time-bin-machine-name`, `time-bin-machine-bins`,
`time-bin-machine-modes`, `time-bin-machine-stages`, `time-bin-machine-phases`,
`time-bin-machine-at`, `time-bin-matrix`, `time-bin-samples`, `time-bin-distribution`,
`program-time-bins`, `delay-loop-length`).

No live device is implemented: a live device needs a vendor's control
software, which is outside this library. The protocol is written so that
one can be added as a subclass of `device` without changing the layer, and
the [conformance suite](conformance.md) checks such a device against what
the protocol promises.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them. The examples use the hardware page's
3-mode processor with loss and the 3-mode discrete Fourier transform, and
a device whose clock always reads the same time:

```lisp
(defparameter *p*
  (make-processor 3 :facet-loss 1 :propagation-loss 1/10 :path-lengths 2 :excess-loss 3/10))

(defparameter *u*
  (let ((w (cis (/ (* 2 pi) 3))) (s (sqrt (/ 1d0 3))))
    (make-complex-matrix 3 3 :initial-contents
      (loop for a below 3 collect (loop for b below 3 collect (* s (expt w (* a b))))))))

(defparameter *device* (make-simulated-device *p* :clock (constantly 3975000000)))
```

## The protocol

Every operation is a generic function whose first argument is the device.
Each has a method for the class `device` that signals
`unsupported-operation` (see [conditions](conditions.md)), so a vendor's
subclass that leaves an operation out says so by name rather than with a
missing-method error, and a method for anything else that signals
`argument-error`:

```lisp
(defclass my-chip (device) ())

(device-modes (make-instance 'my-chip :name "My chip"))
;; signals UNSUPPORTED-OPERATION:
;; DEVICE-MODES: the device My chip does not support DEVICE-MODES.
```

An argument error, dimension mismatch, non-unitary matrix, photon limit or
method substitution from a lower layer inside an operation is signalled
again as that operation's, with the same details:

```lisp
(progn (inject *device* '(1 1 0))
       (detect *device* -1))
;; signals ARGUMENT-ERROR:
;; DETECT: the argument COUNT should be a non-negative integer below 17592186044416, but it is -1.
```

### class `device`

A photonic device, the class every vendor architecture's devices
specialise. Its one slot is its name, a string, given by `:name`.

### `device-name` *device*

The device's name.

```lisp
(device-name *device*)
"Simulated device"
```

### `device-modes` *device*

The number of modes.

```lisp
(device-modes *device*)
3
```

### `device-detection` *device*

The detector model: `:number-resolving` or `:threshold`, as in the
[photons layer](photons.md).

```lisp
(device-detection *device*)
:NUMBER-RESOLVING
```

### `device-simulated-p` *device*

True for a simulated device, false for a live one.

```lisp
(device-simulated-p *device*)
T
```

### `device-phases` *device*

The phase setting: a fresh vector of the device's drives, one per element
(the hardware layer's drives for a simulated device).

### `set-phases` *device* *drives*

Sets the phase setting to *drives* and returns it as a fresh vector of
double-floats.

### `device-calibration` *device*

The calibration reference in effect, a fresh property list. A simulated
device starts with the model itself, and each `characterise-device`
replaces it.

```lisp
(device-calibration *device*)
(:ID 0 :METHOD :MODEL :PROCESSOR "")
```

### `program-device` *device* *target* `&key` *iterations*

Sets the phases to realise *target*, a mesh of the
[meshes layer](meshes.md) or a unitary, and returns the drives and the
device's distance from the target. A simulated device programs a mesh
with the hardware layer's `mesh-drives` and a unitary with
`program-unitary` (*iterations* steps, 20 by default); the distance is
`programming-distance`, to the mesh's unitary for a mesh.

```lisp
(program-device *device* (clements-decomposition *u*))
#(1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
  4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
3.3622657836741263d-16

(device-phases *device*)
#(1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
  4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
```

### `program-feed-forward` *device* *steps*

Sets what the device's detectors decide while the light is on its way, after the
network that `set-phases` or `program-device` gives it: *steps* is a list of property lists as
[`make-adaptive-program`](adaptive.md#make-adaptive-program-network-steps-key-detection)
takes them, whose networks are unitary. They stay set until the next call, and with `()` the
device has no feed-forward, as at first. Returns a fresh list of the steps. Added in 0.7.0;
only a device that [has feed-forward](#feed-forward) supports it.

`device-phases` is about the first network alone. **Each record's phases are those of
its own run,** so records of one call can differ in them. The phases between
the modes that wait are those of the network the device was programmed to, which
photon counting alone couldn't tell from others but a later network can.

### `inject` *device* *input* `&key` *gram*

Sets the light the device takes: the Fock state *input*, with the photons'
internal states given by the Gram matrix *gram* as in the photons layer
(indistinguishable photons when it is `nil`), or, on a device whose
`device-input-types` include `:gaussian`, a Gaussian state of the
[gaussian layer](gaussian.md), or, where they include `:source`, a photon source
of the [sources layer](sources.md), or, where they include `:bins`, light described
[bin by bin](time-bins.md#light-bin-by-bin), each with no *gram*. Returns *input*. A
simulated device checks a Fock state and *gram* as the sampling layer does, and
takes a Gaussian state or a photon source of its modes; with either and a *gram*
it signals `argument-error`.

```lisp
(inject *device* '(1 1 0))
(1 1 0)
```

### `detect` *device* *count* `&key` *random-state* *uniform*

*count* runs of the device with its injected input, as a fresh list of
sample records. A simulated device draws the patterns with the sampling
layer's `lossy-boson-samples` from its transfer matrix, loss included, and
passes each through its detector model; *random-state* and *uniform* are
as for the sampling layer. For a Gaussian input it draws them with the
gaussian layer's `gaussian-samples` from the state through its transfer
matrix (`apply-network`), for its detector model, and for a photon source with
the sources layer's `source-samples`. Every record of one call
carries the same timestamp, read once from the device's clock.

```lisp
(defparameter *records* (detect *device* 1000 :random-state (sb-ext:seed-random-state 2)))

(first *records*)
#S(SAMPLE-RECORD
   :PATTERN (2 0 0)
   :DETECTION :NUMBER-RESOLVING
   :DEVICE "Simulated device"
   :PHASES #(1.5707963267948961d0 6.636865628050824d0 1.2309594173407747d0
             4.4505895925855405d0 1.5707963267948968d0 5.235987755982988d0)
   :CALIBRATION (:ID 0 :METHOD :MODEL :PROCESSOR "")
   :TIMESTAMP 3975000000
   :INPUT (1 1 0)
   :SIMULATED-P T)
```

### `exact-distribution` *device*

The exact distribution of what the detectors report for the injected
input, for a device that can compute it: an alist (pattern . probability)
as the photons layer gives it. A simulated device gives the photons
layer's `lossy-output-distribution` of its transfer matrix through
`detect-distribution` for its detector model.

```lisp
(exact-distribution *device*)
(((0 0 0) . 0.19154511563613968d0) ((1 0 0) . 0.16407570611567412d0)
 ((0 1 0) . 0.16407570611567404d0) ((0 0 1) . 0.164075706115674d0)
 ((2 0 0) . 0.07027283689263064d0) ((1 1 0) . 0.03513641844631533d0)
 ((1 0 1) . 0.03513641844631531d0) ((0 2 0) . 0.07027283689263066d0)
 ((0 1 1) . 0.03513641844631537d0) ((0 0 2) . 0.07027283689263064d0))
```

For a Gaussian input, a simulated device with threshold detectors gives
the gaussian layer's table of every click pattern of the state through its
transfer matrix, and as the second value the sum of the bounds on the
entries' rounding errors. With number-resolving detectors the patterns
never end, so no table holds them all, and the device signals
`unsupported-operation`, whose description points to
`gaussian-distribution` with a photon cap: it gives the table up to the cap
and the probability left out.

```lisp
(defparameter *clicks* (make-simulated-device *p* :detection :threshold :clock (constantly 3975000000)))

(program-device *clicks* *u*)

(defparameter *squeezed* (squeezed-vacuum '(0.5d0 0.5d0 0)))

(eq *squeezed* (inject *clicks* *squeezed*))
T

(exact-distribution *clicks*)
(((0 0 0) . 0.8199893084495831d0) ((1 0 0) . 0.034856946124585786d0)
 ((0 1 0) . 0.034856946124585786d0) ((0 0 1) . 0.04645666859561004d0)
 ((1 1 0) . 0.036606395501415756d0) ((1 0 1) . 0.01087308000811793d0)
 ((0 1 1) . 0.01087308000811793d0) ((1 1 1) . 0.0054875751879837065d0))
2.1600346950666697d-13

(records-distribution (detect *clicks* 1000 :random-state (sb-ext:seed-random-state 2)))
(((0 0 0) . 0.826d0) ((1 0 0) . 0.03d0) ((0 1 0) . 0.032d0) ((0 0 1) . 0.045d0)
 ((1 1 0) . 0.031d0) ((1 0 1) . 0.011d0) ((0 1 1) . 0.018d0)
 ((1 1 1) . 0.007d0))
```

```lisp
(eq *squeezed* (inject *device* *squeezed*))
;; => T

(exact-distribution *device*)
;; signals UNSUPPORTED-OPERATION:
;; EXACT-DISTRIBUTION: the device Simulated device does not support EXACT-DISTRIBUTION of a Gaussian input on number-resolving detectors, whose patterns never end; for the table up to a photon cap, with the probability left out, call GAUSSIAN-DISTRIBUTION with :PHOTONS on the state after the device's transfer matrix (APPLY-NETWORK).

(inject *device* '(1 1 0))
;; => (1 1 0)
```

For a photon source, a simulated device gives the sources layer's
`source-distribution` through its transfer matrix, up to that layer's
[photon limit](sources.md#limits), which counts the photons the pulses can hold.
Belenos's 12 pulses can hold 24, so its table is refused, while its samples are
not. `source-probability`, with the device's transfer matrix, gives one outcome:

```lisp
(defparameter *belenos* (make-quandela-device :belenos :clock (constantly 3975000000)))

(< (nth-value 1 (program-device *belenos* (random-unitary 24 :random-state (make-random-stream 1)))) 1d-12)
T

(photon-source-p (inject *belenos* (quandela-source :belenos :fewest-photons 12)))
T

(mapcar #'sample-record-pattern (detect *belenos* 2 :random-state (make-random-stream 1)))
((0 1 0 0 2 0 0 3 0 1 2 0 0 0 0 0 0 1 0 0 0 1 0 1)
 (1 0 0 0 1 0 0 3 0 0 0 0 0 0 1 1 0 0 0 0 0 2 2 1))

(exact-distribution *belenos*)
;; signals PHOTON-LIMIT-EXCEEDED:
;; EXACT-DISTRIBUTION: 24 photons exceed the limit of 13 for exact computation.
```

### `characterise-device` *device* `&key` *photons* *detector-noise* *random-state* *uniform*

Characterises the device and returns its estimated |T| and the calibration
reference it now records. A simulated device uses the hardware layer's
`characterise` at its phase setting, with the same keywords, and records
`(:id n :method :characterised :timestamp t :photons p :detector-noise d)`,
*n* counting its characterisations from 1. Records drawn afterwards carry
the new reference.

```lisp
(characterise-device *device* :photons 1000 :random-state (sb-ext:seed-random-state 3))
#2A((#C(0.408656334834051d0 0.0d0) #C(0.4207136793592526d0 0.0d0)
     #C(0.42544094772365293d0 0.0d0))
    (#C(0.43703546766824314d0 0.0d0) #C(0.408656334834051d0 0.0d0)
     #C(0.39496835316262996d0 0.0d0))
    (#C(0.4472135954999579d0 0.0d0) #C(0.4230839160261236d0 0.0d0)
     #C(0.433589667773576d0 0.0d0)))
(:ID 1 :METHOD :CHARACTERISED :TIMESTAMP 3975000000 :PHOTONS 1000
 :DETECTOR-NOISE 0)

(sample-record-calibration (first (detect *device* 1 :random-state (sb-ext:seed-random-state 4))))
(:ID 1 :METHOD :CHARACTERISED :TIMESTAMP 3975000000 :PHOTONS 1000
 :DETECTOR-NOISE 0)
```

## What a device supports

A device can be asked what it supports before it is used, instead of being
tried until it signals `unsupported-operation`. These five queries answer
on every device. The first four were added in 0.2.0, and
`device-input-types` in 0.3.0.

### `device-operations` *device*

The protocol operations the device supports, as a fresh list of their
names in the protocol's order. `device-name` and the five queries of this
section always work, so they aren't listed. A class needs to do nothing
for this: an operation is listed when the device's class, or a superclass
below `device`, has a primary method for it. A class whose methods
specialise an argument after the device, or signal `unsupported-operation`
themselves, defines its own method.

```lisp
(defclass fixed-chip (device) ())

(defmethod device-modes ((device fixed-chip)) 12)

(defmethod inject ((device fixed-chip) input &key gram) (declare (ignore gram)) input)

(device-operations (make-instance 'fixed-chip :name "Fixed chip"))
(DEVICE-MODES INJECT)

(device-operations *device*)
(DEVICE-MODES DEVICE-DETECTION DEVICE-SIMULATED-P DEVICE-PHASES
 DEVICE-CALIBRATION SET-PHASES PROGRAM-DEVICE INJECT DETECT CHARACTERISE-DEVICE
 EXACT-DISTRIBUTION)
```

### `device-universal-p` *device*

True when the device's design lets `program-device` realise any unitary on
its modes, up to phases that photon counting can't see and the device's
own imperfections. False, the default, also when a device doesn't say.
True for a simulated device, since both of the hardware layer's layouts,
Clements and Reck, realise any unitary; how close it comes with coupler
errors is `program-device`'s second value.

```lisp
(device-universal-p *device*)
T
```

### `device-photon-limit` *device* `&key` *gram*

The number of photons up to which the device takes every input, whatever
modes they are in, for every operation it supports, or `nil`, the default,
when it declares no limit. *gram* is as for `inject`. Past the limit an
operation may still work, and otherwise signals `photon-limit-exceeded`. A
simulated device's limits are `*photon-limit*` and, with *gram*,
`*distinguishability-limit*` if that is smaller; past the second it can
still `detect` partly distinguishable photons in separate modes, but not
give their exact distribution. The limit speaks of Fock states; for a photon
source the [sources layer's](sources.md#limits) hold.

```lisp
(device-photon-limit *device*)
25

(device-photon-limit *device* :gram (uniform-gram-matrix 2 1/2))
13
```

### `device-time-limit` *device*

The longest one call of `detect` may run on the device, in seconds, or
`nil`, the default, when it declares no limit. A simulated device declares
none.

```lisp
(device-time-limit *device*)
NIL
```

### `device-input-types` *device*

The kinds of light `inject` takes on the device, as a fresh list of
keywords: `:fock` for Fock states, the default and the only kind before
0.3.0, `:gaussian` for Gaussian states of the
[gaussian layer](gaussian.md), and, since 0.5.0, `:source` for photon sources of
the [sources layer](sources.md), and, since 0.8.0, `:bins` for light described
[bin by bin](time-bins.md#light-bin-by-bin). A device written for 0.2.0 is still
described correctly by the default. A `simulated-device` takes the first three, and a device
of [delay loops](#delay-loops) all four.

```lisp
(device-input-types *device*)
(:FOCK :GAUSSIAN :SOURCE)

(device-input-types (make-instance 'fixed-chip :name "Fixed chip"))
(:FOCK)
```

## The simulated device

### class `simulated-device`

A device simulated on a processor of the hardware layer. Its processor is
`simulated-device-processor`.

### `make-simulated-device` *processor* `&key` *name* *detection* *phases* *clock*

A simulated device on *processor*, with detectors of the type *detection*
(`:number-resolving`, the default, or `:threshold`), named *name* (by
default "Simulated " and the processor's name, or "Simulated device" for a
processor without one), with its phases at *phases* (one drive per
element, all 0 by default). *clock*, a function of no arguments returning
a universal time (`get-universal-time` by default), stamps its records
and calibrations.

A threshold device reports only a click or no click in each mode, so a
bunched occupation is lost from its records:

```lisp
(defparameter *clicks* (make-simulated-device *p* :detection :threshold :phases (device-phases *device*)))

(inject *clicks* '(2 0 0))
(2 0 0)

(exact-distribution *clicks*)
(((0 0 0) . 0.19154511563613963d0) ((1 0 0) . 0.19921212456198928d0)
 ((0 1 0) . 0.1992121245619894d0) ((0 0 1) . 0.19921212456198953d0)
 ((1 1 0) . 0.07027283689263064d0) ((1 0 1) . 0.07027283689263063d0)
 ((0 1 1) . 0.07027283689263072d0))
```

### `make-quix-device` `&key` *detection* *clock*

A simulated device on the hardware layer's `quix-20-mode-processor`,
named "Simulated QuiX 20-mode processor". The preset models the chip
alone, without detectors, so the detector model is the user's choice.

```lisp
(defparameter *quix* (make-quix-device))

(device-modes *quix*)
20

(nth-value 1 (program-device *quix* (embed-unitary *u* '(0 1 2) 20)))
8.665765577708824d-16
```

### `make-quandela-device` *name* `&key` *detection* *clock*

A simulated device on the hardware layer's `quandela-processor` of the name
*name*: `:ascella`, `:altair`, `:belenos` or `:mosaiq-24`. *detection* defaults to
`:threshold` for Ascella, whose detectors are published, and to
`:number-resolving` for the others. Belenos mixes 16 detectors that count
photons with 8 that only click, which a simulated device can't, so its default
sees more than the machine does. Inject the hardware layer's `quandela-source`
for the machine's own light, as with *belenos* above. A Fock state is ideal light
that only the chip dims.

```lisp
(let ((device (make-quandela-device :ascella)))
  (list (device-name device) (device-modes device) (device-detection device)))
("Simulated Quandela Ascella" 12 :THRESHOLD)
```

## Feed-forward

### class `feed-forward-device`

A `simulated-device` whose detectors decide, mid-run, what the light left goes through. Added in
0.7.0. Its [control unit](hardware.md#control-units) is `feed-forward-device-control`.

### `make-feed-forward-device` *processor* `&key` *name* *detection* *phases* *clock* *control*

A device with feed-forward: `make-simulated-device`'s, with *control*, a control unit of the hardware layer, by
default one without limits or delay. Until `program-feed-forward` gives it steps, it gives the
records and distributions of that device, bit for bit.

Here a photon in the first of three modes either is seen there or not, and the network
on the other two follows:

```lisp
(defparameter *half* (let ((h (sqrt 0.5d0))) (make-complex-matrix 2 2 :initial-contents (list (list h h) (list h (- h))))))

(defparameter *forward*
  (make-feed-forward-device (make-processor 3) :control (quix-control-unit) :clock (constantly 3975000000)))

(nth-value 1 (program-device *forward* (embed-unitary *half* '(0 1) 3)))
2.287290701519731d-16

(length (program-feed-forward *forward* (list (list :read '(0) :to '(1 2)
                                                    :network (lambda (record) (if (equal record '(1)) *half* nil))))))
1

(inject *forward* '(1 0 1))
(1 0 1)

(remove-if (lambda (entry) (< (cdr entry) 1/100)) (exact-distribution *forward*))
(((1 1 0) . 0.2496475761364132d0) ((1 0 1) . 0.2496475761364132d0) ((0 1 1) . 0.4985912981662899d0))

(loop for record in (detect *forward* 3 :random-state (make-random-stream 4))
      collect (list (sample-record-pattern record) (subseq (sample-record-phases record) 6)))
(((1 0 1) #(1.5707963267948966d0 3.141592653589793d0))
 ((0 1 1) #(3.141592653589793d0 6.283185307179586d0))
 ((0 1 1) #(3.141592653589793d0 6.283185307179586d0)))
```

The sums fall short of 1/4 and 1/2 by the light that waiting costs. The last two phases of each record are those of the
network its own reading chose.

**What is simulated.** The processor is the first network. The control unit then reads
detectors and sets the phase shifters of one more mesh for each step with a
network. A mesh on *k* modes has *k*(*k* − 1) of them, before its beam splitters, and gives any unitary up to a phase
on each output. So does a processor whose cells are `:ps-then-tbs`. Such a phase doesn't matter
when the mode is read next. When a later step takes the mode, that step's mesh is set to
undo it, so the light meets the networks that were asked for. The later meshes are ideal.

- **Phases.** A record's phases are the processor's drives and then, for each step with a network, its mesh's
  phases in radians: a step that returns `nil` has those of the identity.
- **The control unit.** A step with a network makes the light wait once, which costs what
  `control-unit-transmission` says, beside the step's own `:transmission`. A program that needs more inputs, one for each mode read before the last
  network is chosen, or more outputs, *k*(*k* − 1) for each network, than the unit has signals `argument-error`, and the steps set before stay.
- **Step functions** are called from the caller's thread only, once for each reading met in a call, and must return
  unitary matrices or `nil`: `not-unitary` is signalled by the `detect` or `exact-distribution` that asked.
- **Gaussian input.** With steps set, `detect` signals `unsupported-operation`, since the adaptive layer has no Gaussian samples yet;
  `exact-distribution` gives the clicks' table.
- **The photon limit** with steps set is at most `*distinguishability-limit*`, which bounds the exact distribution of a device with loss.

[A worked example](heralded-experiments.md#a-qubit-rotated-by-measurement) rotates a qubit by measurement.

## Delay loops

### class `time-bin-device`

A simulated device on a [time-bin machine](time-bins.md), whose modes are moments in fibre loops. Added in
0.8.0. It is a `device` and not a `simulated-device`, since it has no processor of the hardware layer, but
`device-simulated-p` is true of it. `time-bin-device-machine` returns its machine, with the settings it has now.

### `make-time-bin-device` *machine* `&key` *name* *detection* *clock*

A device on *machine*, with the detectors, name and clock as for `make-simulated-device`.

```lisp
(defparameter *loops*
  (make-time-bin-device
   (make-time-bin-machine 6 (list (make-delay-loop 1 '(1 1 1 1 1) :trip-transmission 19/20)
                                  (make-delay-loop 2 '(1 1 1 1) :trip-transmission 9/10))
                          :name "Two loops")
   :clock (constantly 3975000000)))

(list (device-modes *loops*) (device-input-types *loops*) (device-universal-p *loops*))
;; => (6 (:FOCK :GAUSSIAN :SOURCE :BINS) NIL)

(eq (type-of (inject *loops* (make-bin-light '(1 (:squeezing 1/5 :subtracted 1) 0 1 0 1)))) 'bin-light)
;; => T

(mapcar #'sample-record-pattern (detect *loops* 3 :random-state (make-random-stream 1)))
;; => ((0 0 2 0 0 2) (2 0 1 0 0 1) (0 0 1 1 0 1))
```

- **Programming.** `program-device` finds the settings with
  [`program-time-bins`](time-bins.md#program-time-bins-machine-unitary-key-iterations-starts). Most rows of loops can't make every network,
  so past a distance of 10⁻⁶ it signals `argument-error` and leaves the settings as they were, rather than sample from another network. A
  machine that this doesn't suit, with several rails, a network across rails or an open loop, doesn't list `program-device` among its
  operations, and takes `set-phases` instead.
- **`device-universal-p`** is true for *m* bins on one rail with at least *m* − 1 emptied loops, all of length 1.
- **Phases** are the settings of the loops' switches, θ and φ in turn.
- **Samples.** Photons, photon sources and light described bin by bin are sampled as the light goes through, so long trains are fine. Gaussian states
  and photons with a Gram matrix go through the machine's matrix, as on a simulated device.
- **`exact-distribution`** gives, for light described bin by bin, the law of its samples and the bound on what
  its cut can change. For the rest it gives what a simulated device would with that matrix.
- **`device-photon-limit`** is the smaller of `*photon-limit*` and the photons of which every input keeps within
  [`*amplitude-limit*`](time-bins.md#amplitude-limit). Far more can often be sampled.
- **`characterise-device`** isn't supported.

## Sample records

### structure `sample-record`

One run of a device, with the readers `sample-record-pattern` (what the
detectors reported in each mode), `sample-record-detection` (the detector
model), `sample-record-device` (the device's name), `sample-record-phases`
(its phase setting in that run, a vector of drives), `sample-record-calibration` (the
calibration reference in effect), `sample-record-timestamp` (a universal
time), `sample-record-input` (the input injected: a Fock state, or a
Gaussian state, a photon source or light described bin by bin, which the record keeps as it is, since nothing
changes one) and
`sample-record-simulated-p`; `sample-record-p` tests for one. Each record
has its own copies, so changing the device afterwards changes no record.

### `make-sample-record` `&key` *pattern* *detection* *device* *phases* *calibration* *timestamp* *input* *simulated-p*

A sample record, for a live device's implementation to return from
`detect`. *pattern* is a list of non-negative integers (each 0 or 1 for
threshold detection), *phases* a sequence of reals (kept as a vector of
double-floats), *calibration* a property list, *timestamp* a universal
time and *input* a Fock state, a Gaussian state, a photon source or light described bin by bin, of as many
modes as *pattern*.

```lisp
(make-sample-record :pattern '(1 0 1) :device "My chip" :phases '(0 1/2) :timestamp 3975000000
                    :input '(1 1 0) :simulated-p nil)
#S(SAMPLE-RECORD
   :PATTERN (1 0 1)
   :DETECTION :NUMBER-RESOLVING
   :DEVICE "My chip"
   :PHASES #(0.0d0 0.5d0)
   :CALIBRATION NIL
   :TIMESTAMP 3975000000
   :INPUT (1 1 0)
   :SIMULATED-P NIL)
```

### `records-distribution` *records*

The probability table of *records*, a non-empty list of sample records of
one detector model and as many modes: each pattern reported, with the
fraction of the records that report it, as the sampling layer's
`sample-distribution` gives it.

```lisp
(records-distribution *records*)
(((0 0 0) . 0.194d0) ((1 0 0) . 0.156d0) ((0 1 0) . 0.171d0)
 ((0 0 1) . 0.163d0) ((2 0 0) . 0.077d0) ((1 1 0) . 0.034d0) ((1 0 1) . 0.03d0)
 ((0 2 0) . 0.07d0) ((0 1 1) . 0.034d0) ((0 0 2) . 0.071d0))
```

## Limits and underflow

A simulated device's limits are those of the layers it uses: the photon
limits of the photons and sampling layers, and the hardware layer's
bounds on its figures. With underflow trapped (CLISP and ABCL trap it
where SBCL flushes to zero), a device on the darkest processor the
hardware layer allows still programs, detects, characterises and gives
its exact distribution, with partly distinguishable photons too: the photons
layer sets parts of a loss dilation below 1e-120 to zero, and parts of an
amplitude below 1e-150 before squaring it (both added when this layer's tests
found the underflows), and since 0.4.0 the kernels scale their input so that
no product comes near the smallest double-float
([permanents](permanents.md#arithmetic-scaling-and-chunks)).

## How the layer is tested

The cl-falsify suite `devices` has 37 tests: a lossless device programmed
to a Haar-random unitary's mesh against the photons layer's distribution
of that unitary, with both detector models; a lossy device with coupler
errors, crosstalk and partial distinguishability against the photons
layer's lossy distribution; `detect` against the sampling layer's samples
from the same deviates; Pearson's test of 3000 records against the exact
distribution for five inputs; records, threshold records and
`make-sample-record`; programming, characterisation and the QuiX device;
a Gaussian input, with `detect` against the gaussian layer's samples of the
state through the transfer matrix from the same deviates and
`exact-distribution` against its click table, or its refusal with
number-resolving detectors; a photon source, with `detect` and
`exact-distribution` against the sources layer's from the same deviates;
every operation on a device that implements none of the protocol; what
devices say they support, and simulated devices held to their photon
limits; a device with feed-forward against a simulated one while it has no steps, bit
for bit, and with steps against the adaptive layer on the unitary asked for, with loss, delay and
every layout and convention; the phases of each record, from which the run's network is built again
and gives the record's probability; its control unit's limits and its refusals; a device of delay
loops against the time-bins layer and, through its matrix, the layers below, from the same deviates, what it says of itself, the networks
its loops can't make, and the inputs it refuses; errors
of the lower layers signalled again under the device's operator; hostile
arguments; strict float traps; and a check that every export is tested.
Under sb-cover 168 of the 170 branches of `src/devices.lisp` are taken. The
two left are the type check of a sample record's input slot, which takes a
Gaussian state, a photon source or light described bin by bin as well as a list, failing; `make-sample-record`
checks the input first, so nothing reaches it. Each of the deliberate
breaks of the layer in `tests/tools/deliberate-breaks.lisp` is caught.

## Sources

The layer adds no physics of its own: its simulated device is the
hardware layer's model sampled by the sampling layer, or by the gaussian or
the sources layer for an input of theirs, or the time-bins layer's machine, so its sources are those of
[time-bin processors](time-bins.md), [hardware](hardware.md), [sampling](sampling.md), [photons](photons.md),
[gaussian](gaussian.md) and [photon sources](sources.md).

See also: [the documentation index](README.md).
