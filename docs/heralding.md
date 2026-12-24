# Heralded sources

Package: `cl-photonic/heralding`, also exported from `cl-photonic`. Added in
0.7.0.

A pumped crystal or resonator makes photons in pairs. Detecting one photon of a
pair, the **herald**, announces the other, the **signal**. The layer describes such a
source by its pair rate, its purity and its efficiencies, and gives the chance
of a herald, what a heralded pulse holds, and what is gained by keeping the first heralded pulse of
many tries. It hands the light on in two ways: as a
[photon source](sources.md), which is fast, or as a [Gaussian
state](gaussian.md) with the heralds' own modes, which leaves nothing out.

It uses `common-lisp` and `cl-photonic/conditions`, and imports
`identity-matrix` from [`cl-photonic/matrices`](matrices.md), `detection-types`
from [`cl-photonic/photons`](photons.md), four symbols from
[`cl-photonic/gaussian`](gaussian.md) (`gaussian-state-p`, `gaussian-modes`,
`squeeze`, `apply-network`) and `make-photon-source` from
[`cl-photonic/sources`](sources.md).

Every example below was run against the library on SBCL 2.6.11; printed results
are as SBCL prints them. They use a source that makes a pair in one pulse of
twenty, with good detectors:

```lisp
(defparameter *pairs*
  (make-pair-source :pairs 1/20 :purity 99/100 :herald-efficiency 9/10 :signal-efficiency 8/10))
```

## The model

The pairs come in **Schmidt modes**. Mode *k* makes *n* pairs with probability
(1 − *l*ₖ) *l*ₖⁿ, *l*ₖ being its weight. The herald's detector sees each photon of
its arm with probability *h*, and each photon of the signal arrives with
probability *s*. One pair then contributes (1 − *h* + *hw*)(1 − *s* + *sz*) to the
generating function of the herald's count (*w*) and the signal's (*z*), and
summing each mode's geometric series gives

    G(w, z) = ∏ₖ (1 − lₖ) / (1 − lₖ (1 − h + hw)(1 − s + sz)).

- **A click** as the herald: the signal holds *n* photons with the probability
  [*z*ⁿ] (*G*(1, *z*) − *G*(0, *z*)), over the chance of a click, since no click is
  *w* = 0.
- **A count of one photon** as the herald: with [*w* *z*ⁿ] *G*, likewise.

**Weak pumping.** With the pair rate *m* = Σ *l*ₖ and the purity *M* = Σ *l*ₖ² / *m*²,
two pairs come with probability *m*²(1 + *M*)/2. To first order a click then gives

    g² = (2 − h)(1 + M) m,

so a dim source is a clean one. The library computes the full formula, and writes
differences of nearly equal numbers as sums of positive ones, so weak pumping
costs no digits.

**Overlap.** A heralded photon is a mixture of the Schmidt modes with weights
*p*ₖ, *l*ₖ/*m* at weak pumping, so photons from two such sources overlap by
Σ *p*ₖ², the purity. A pulse of the [sources layer](sources.md) gives a cycle of three
photons the weight *M*^(3/2), and the pair source Σ *p*ₖ³. For *M* = 1 − 2ε both
are 1 − 3ε to first order; they differ at second order.

**As a photon source.** A pulse of that layer holds its two photons
independently, with probabilities *a* and *b*. If heralded light has probability *q* for
two photons and none for three, *a* + *b* = its mean and *ab* = *q* fix both,
and the probabilities of 0, 1 and 2 photons all agree. So matching the mean and
*g*² is exact up to two photons, and leaves out the third, of order *m*². The Gaussian
state keeps it.

**Multiplexing.** Of *N* tries, each heralded with probability *p*, one at least is with
1 − (1 − *p*)^*N*. The tries are independent and the choice looks at
heralds only, so the pulse kept holds what any heralded pulse does, whatever *N* is,
and loses 1 − *t*^*d* on its way through *d* switches of transmission *t*.

## Pair sources

### `make-pair-source` `&key` *pairs* *purity* *weights* *herald-efficiency* *signal-efficiency* *herald-detection*

A source of photon pairs, a `pair-source`. Give the light as *pairs*, the mean number of pairs a
pulse, from 0 to 1000, and *purity*, from 1/64 to 1, the default: the source then
has the fewest Schmidt modes that give that purity. Or give it as *weights*, a list of
at most 64 Schmidt weights from 0 to 0.999. The efficiencies are 1 by default. *herald-detection* is
`:threshold`, the default, for a click, or `:number-resolving` for a count of
exactly one photon. Signals `argument-error` for anything else. Dark counts are
not modelled.

```lisp
(pair-source-weights *pairs*)
;; => (0.04740179494955838d0 2.3940911170368542d-4)
(pair-source-purity *pairs*)
;; => 0.9900000000000002d0
```

`pair-source-weights`, `pair-source-pairs`, `pair-source-purity`,
`pair-source-herald-efficiency`, `pair-source-signal-efficiency` and
`pair-source-herald-detection` read a source, and `pair-source-p` recognises one. A
source never changes.

### `herald-probability` *source* `&key` *tries*

The probability that at least one of *tries* pulses is heralded, one by default.

```lisp
(herald-probability *pairs*)
;; => 0.0430710394477932d0
(herald-probability *pairs* :tries 64)
;; => 0.9402551203257958d0
```

## The heralded pulse

### `heralded-distribution` *source* *photons*

The probabilities that a heralded pulse holds 0, 1, … *photons* photons, a list.
What they leave of 1 is the probability of more.

```lisp
(heralded-distribution *pairs* 3)
;; => (0.19161283610192256d0 0.7745146395685235d0 0.03256463974585468d0
;;     0.001257770909642844d0)
```

### `heralded-mean-photons` *source*

The mean number of photons in a heralded pulse. At weak pumping it is the
signal's efficiency, the **Klyshko efficiency** when that holds the detector's too.

### `heralded-g2` *source*

The heralded pulse's second-order correlation *g*²(0).

```lisp
(heralded-mean-photons *pairs*)
;; => 0.8436196815987727d0
(heralded-g2 *pairs*)
;; => 0.10298438876011767d0
```

The first-order formula above gives 0.109 for these figures; brighter light has
relatively fewer pairs of pairs.

### `heralded-overlap` *source*

The overlap of single photons heralded by two such sources.

```lisp
(heralded-overlap *pairs*)
;; => 0.9901025535278231d0
```

## Heralded light in a network

### `heralded-source` *modes* *inputs* *source* `&key` *tries* *switches* *switch-transmission* *extra-photon* *fewest-photons*

The [photon source](sources.md#make-photon-source-modes-inputs-key-mean-photons-g2-overlap-extra-photon-fewest-photons)
that feeds a network of *modes* modes with a heralded pulse in each mode of *inputs*,
with their mean, *g*² and overlap. Its extra photon is `:identical` to the main one
unless *extra-photon* says otherwise, since both come from the same process.

By default every pulse is heralded. With *tries*, each is the first heralded one of so
many tries, and holds nothing when none was. The kept pulse passes *switches*
switches, 0 by default, each transmitting the share *switch-transmission*. *fewest-photons* is as
for `make-photon-source`. Signals `argument-error` when a pulse's *g*² would be above
1/2, that layer's limit.

```lisp
(defparameter *four* (heralded-source 4 '(0 2) *pairs* :tries 64 :switches 6 :switch-transmission 99/100))

(photon-source-mean-photons *four*)
;; => 0.7467987424578747d0
(source-visibility *four*)
;; => 0.88057441958431d0
```

### `squeeze-pairs` *state* *source* *signal-modes* *herald-modes*

The [Gaussian state](gaussian.md) *state* after *source* has put its light, heralds and
all, into *signal-modes* and *herald-modes*, lists with one mode for each Schmidt mode. The
two modes of each pair are squeezed together, and then lose what the efficiencies
lose, so a herald is a pattern of counts or clicks of perfect detectors in
*herald-modes*. Nothing is left out, but the photons of one pulse need one copy of
a network for each Schmidt mode.

```lisp
(let ((state (squeeze-pairs (vacuum-state 4) *pairs* '(0 1) '(2 3))))
  (- (gaussian-probability (gaussian-marginal state '(0 1)) '(0 0))
     (gaussian-probability state '(0 0 0 0))))
;; => 0.008252964022449683d0
(* (herald-probability *pairs*) (first (heralded-distribution *pairs* 0)))
;; => 0.00825296402244944d0
```

Both are the probability of a click at the herald with no photon in the signal.

## Limits

- **Dark counts, noise photons from the pump and jitter** are not modelled.
- **A third photon** in a pulse is left out of `heralded-source`, not of the
  Gaussian state.
- **Every try is alike,** and a machine's switches are a number of equal losses.

## How the layer is tested

The cl-falsify suite `heralding` has 12 tests. The heralded counts are checked against a sum
over every number of pairs in every Schmidt mode, and against the Gaussian layer,
which knows nothing of heralds; the first-order formulas in the limit of weak
pumping; many tries against every pattern of heralds for up to 6 tries; the light in a network against the
Gaussian state; limits, argument errors and hostile arguments; and
that every export is tested. Under sb-cover every branch of `src/heralding.lisp` is taken, and each
of the deliberate breaks of the layer in `tests/tools/deliberate-breaks.lisp` is caught.

PsiQuantum's published source is a [preset](hardware.md#psiquantum-pair-source-key-pairs-purity-herald-efficiency-signal-efficiency-herald-detection),
and [compared](heralded-experiments.md) with what was measured.

## Sources

The formulas are derived on this page and in the header of `src/heralding.lisp`,
and checked by the tests. That pair light has a geometric number of pairs in each
Schmidt mode is the standard description of two-mode squeezing; no paper was read
for it.

See also: [the documentation index](README.md), [photon sources](sources.md),
[Gaussian states](gaussian.md) and [adaptive networks](adaptive.md).
