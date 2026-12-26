# Conformance suite

Package: `cl-photonic/conformance`, in the system `cl-photonic/conformance`.
Added in 0.2.0.

The conformance suite checks what the [device protocol](devices.md) promises
its callers. Any subclass of `device` can be run through it, so a simulated
device and one that implements the protocol in another library are checked
the same way. It is a system of its own because it needs
[cl-falsify](https://github.com/thephoeron/cl-falsify), which is not in
Quicklisp yet, while cl-photonic itself depends on nothing; the package
`cl-photonic` doesn't export its symbols. It uses only the protocol's
exported operations.

```lisp
(asdf:load-system "cl-photonic/conformance")
```

### `check-device` *make-device* `&key` *tolerance* *photons* *runs* *trials* *seed* *stream*

Runs the suite on the devices that *make-device*, a function of no
arguments, returns, prints cl-falsify's report to *stream* (nothing when
it is `nil`) and returns the report. Each trial makes a device of its own.

- *tolerance* (1e-6): the largest programming distance allowed to a device
  that says it is universal. Coupler errors call for a larger one.
- *photons* (2): the most photons injected, when the device's limit allows
  them.
- *runs* (1000): how many runs each trial compares with the exact
  distribution.
- *trials* (10): how often each test is run.
- *seed*: an integer that fixes every draw. Without one, a fresh seed is
  drawn and reported.

```lisp
(cl-falsify:report-passed-p
 (cl-photonic/conformance:check-device
  (lambda () (make-simulated-device (make-processor 3)))
  :stream nil))
T
```

An argument it can't use signals `argument-error`. On a live device the
suite sets phases, injects light and takes runs, so choose *runs* and
*trials* for what they cost.

### suite `device-conformance`

The cl-falsify suite that `check-device` runs. Run without `check-device`,
it has no device to check and skips every test.

## What is checked

A device is held to what it declares. A test that needs an operation the
device doesn't list in `device-operations` is skipped, with the reason in
the report, so a report with many skips says little: read what was skipped
as well as what passed.

| Test | Claim |
|------|-------|
| `queries-answer` | The name, `device-operations` and the limits have the values the protocol allows. |
| `operations-are-as-declared` | No listed operation signals `unsupported-operation`; every other one does, naming itself and the device. |
| `description-is-steady` | Modes, detector model and simulated flag are valid and don't change. |
| `phases-are-kept` | `set-phases` sets what it is given, and callers get copies. |
| `programming-reaches-the-target` | A universal device programs the identity, permutations and Haar-random unitaries to within *tolerance*, by the distance it reports. |
| `programmed-photons-go-where-sent` | On a universal device programmed to a permutation, a photon comes out where it was sent or not at all, whatever distance the device reports. |
| `inputs-within-the-limit-are-taken` | Every input within `device-photon-limit` works, bunched or not; one photon more works or signals `photon-limit-exceeded`. |
| `records-are-complete` | `detect` returns as many records as asked, each with the device's name, detector model, phases, calibration, simulated flag and input. |
| `records-do-not-change` | Using the device afterwards changes no record. |
| `distribution-is-one` | `exact-distribution` gives each pattern at most once, with probabilities that sum to 1. |
| `samples-fit-the-distribution` | How often each pattern occurs is consistent with its exact probability. |
| `simulated-samples-replay` | A simulated device returns the same patterns for the same *uniform* sequence. |
| `detection-keeps-to-the-time-limit` | One `detect` of *runs* runs keeps to `device-time-limit`. |
| `characterisation-is-recorded` | `characterise-device` returns a matrix of the device's modes and the calibration it then keeps. |
| `bad-arguments-are-refused` | Phases, targets, feed-forward steps, inputs and run counts no device can take signal a `photonic-error`. |
| `input-types-answer` | `device-input-types` lists kinds of input the protocol knows, `:fock`, `:gaussian`, `:source` and `:bins`, each once and at least one. |
| `gaussian-records-are-complete` | For a Gaussian input, `detect` returns as many records as asked, each with the device's name and detector model and the injected state. |
| `gaussian-distribution-is-one` | For a Gaussian input on threshold detectors, `exact-distribution` gives every click pattern once, with probabilities that sum to 1; on number-resolving detectors it signals `unsupported-operation`. |
| `gaussian-samples-fit-the-distribution` | For a Gaussian input on threshold detectors, how often each click pattern occurs is consistent with its exact probability. |
| `source-records-are-complete` | For a photon source, `detect` returns as many records as asked, each with the device's name and detector model and the injected source, and with no fewer photons than its rule asks for. |
| `source-distribution-is-one` | For a photon source, `exact-distribution` gives each pattern at most once, none with fewer photons than its rule or more than two a pulse, with probabilities that sum to 1. |
| `source-samples-fit-the-distribution` | For a photon source, how often each pattern occurs is consistent with its exact probability. |
| `bins-records-are-complete` | For light described bin by bin, `detect` returns as many records as asked, each with the device's name and detector model and the injected light. |
| `bins-distribution-is-one` | For light described bin by bin, `exact-distribution` gives each pattern at most once, with probabilities that sum to 1 within the light's error bound, and for whole photons it is the Fock state's. |
| `bins-samples-fit-the-distribution` | For light described bin by bin, how often each pattern occurs is consistent with its exact probability. |
| `feed-forward-follows-the-reading` | On a universal device with a step set, what a detector reads chooses the network the other photon meets, and the phases between the modes that wait are the target's. |
| `feed-forward-records-are-complete` | With a step set, `detect` returns as many records as asked, with the device's name and input, and the same phases for the same reading. |
| `feed-forward-distribution-is-one` | With a step set, `exact-distribution` gives each pattern at most once, with probabilities that sum to 1. |
| `feed-forward-samples-fit-the-distribution` | With a step set, how often each pattern occurs is consistent with its exact probability. |
| `feed-forward-can-be-taken-back` | With its steps set to none, a device is as it was before it had any. |

The five `feed-forward-` tests, new in 0.7.0, run only on a device that lists
`program-feed-forward` and has three modes or more, and are skipped otherwise, so
nothing changes for a device without it. Each sets one step that reads one mode and changes
two. `feed-forward-follows-the-reading` works out its target and its step from a random unitary that the step must
undo exactly, phases included, and allows a stray probability of ten times *tolerance*² times the number
of modes.

The three `source-` tests run only on a device whose `device-input-types`
include `:source`, and are skipped otherwise. They inject as many pulses as the
suite injects photons, one at least, of half a photon to one, with a *g*² of up to
0.4 and any overlap, half the time with a rule that keeps only the runs with a
photon.

The three `bins-` tests, new in 0.8.0, run only on a device whose `device-input-types`
include `:bins`, and are skipped otherwise, so nothing changes for a device without it. They light as many
modes as the suite injects photons, one at least, each with a photon, a superposition of none, one and two, or
weakly squeezed and displaced light, from which half the time a photon was taken. The other modes are dark, so that
the table stays small.

The three `gaussian-` tests run only on a device whose `device-input-types`
include `:gaussian`, and are skipped otherwise. They inject up to three squeezed
and displaced modes (squeezing at most 0.5 and displacement at most 0.5,
or 0.3 for number-resolving detectors, so that samples almost never need
more photons than a mixed state's limit allows), sent through a
Haar-random unitary, and, on a universal device, program another. A device of more than 10 modes skips
the click-table tests, whose tables have 2^*M* patterns.

`samples-fit-the-distribution` and the tests like it for Gaussian states, photon
sources, light described bin by bin and feed-forward apply the exact binomial test to each pattern, with the significance level shared out over the patterns, so a
device whose samples follow its exact distribution fails a trial with a
chance of at most 1e-6.

`programmed-photons-go-where-sent` allows a stray probability of
*tolerance*² times the number of modes. That is the most a transfer matrix
can put outside a permutation when its relative Frobenius distance from the
permutation, scaled by losses of at most 1, is *tolerance*: the squared
norm of the scaled permutation is at most the number of modes.

## What isn't checked

- **Distances to other unitaries.** For a Haar-random unitary the suite
  takes the device's own word for its distance. Only permutations are
  checked independently of it, because loss that differs between modes
  doesn't affect them.
- **Partial distinguishability.** The suite checks that a device takes a
  Gram matrix within its declared limit, not what it does with it.
- **Photons from nowhere.** A live device can have dark counts, so only a
  simulated one must detect no more photons than it was given.
- **A time limit** a device doesn't declare. No simulated device declares
  one.
- **The fit of Gaussian samples on number-resolving detectors.** They have
  no finite table to compare with, so only the records are checked.

## Writing a device

A device outside this library is a subclass of `device` with a method for
each operation it supports:

- `detect` returns records made with `make-sample-record`.
- An input past the device's photon limit signals `photon-limit-exceeded`,
  and other bad arguments `argument-error` or another `photonic-error`.
- An operation it lacks needs no method: it signals
  `unsupported-operation`, and `device-operations` leaves it out.
- `device-universal-p`, `device-photon-limit`, `device-time-limit` and
  `device-input-types` say what callers can count on. What they leave undeclared isn't checked.

`fixed-chip` in `tests/conformance.lisp` is a complete small example.

## How the suite is tested

The cl-falsify suite `conformance` has 9 tests. Simulated devices with both
layouts, conventions and detector models, with loss and with coupler
errors, pass, with feed-forward and without, and so do the QuiX device, Quandela's Altair, devices of delay loops and a device written
with the protocol's exports alone. Then 41 devices, each broken in one way, must
each fail the test aimed at that way, and every test of the suite must
catch at least one of them.

See also: [the documentation index](README.md) and [devices](devices.md).
