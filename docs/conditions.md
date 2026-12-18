# Conditions

Package: `cl-photonic/conditions`, also exported from `cl-photonic`.

Every condition cl-photonic signals is a `photonic-condition`, so one
handler can take all of them. Errors mean the call can't go on as asked;
warnings mean it went on in a way the caller should know about.

```
photonic-condition
  photonic-error
    argument-error
    dimension-mismatch
    not-unitary
    photon-limit-exceeded
    unsupported-operation
  photonic-warning
    method-substituted
```

Each report begins with the operator that signalled the condition, followed
by a colon, when the operator is known. The slots below are given to
`make-condition`, `error` or `warn` by their initargs, named like the slot.

## `photonic-condition`

*Condition type*, a subtype of `condition`. The root of every condition
cl-photonic signals.

- **`:operator`**, read by **`photonic-condition-operator`**: the exported
  operator that signalled the condition, or `nil` (the default) when it
  isn't known.

## `photonic-error`

*Condition type*, a subtype of `photonic-condition` and `error`. The root of
the errors cl-photonic signals.

## `photonic-warning`

*Condition type*, a subtype of `photonic-condition` and `warning`. The root
of the warnings cl-photonic signals. It is not an error.

## `argument-error`

*Condition type*, a subtype of `photonic-error`. Signalled when an operator
gets an argument it can't accept.

- **`:name`**, read by **`argument-error-name`**: the argument's name.
- **`:value`**, read by **`argument-error-value`**: the value given.
- **`:expected`**, read by **`argument-error-expected`**: a string saying
  what was expected.

```lisp
(format nil "~A" (make-condition 'argument-error :operator 'make-unitary :name 'size
                                                 :value -1 :expected "a positive integer"))
;; => "MAKE-UNITARY: the argument SIZE should be a positive integer, but it is -1."
```

## `dimension-mismatch`

*Condition type*, a subtype of `photonic-error`. Signalled when matrices,
meshes, states or patterns don't have the dimensions an operation needs.

- **`:expected`**, read by **`dimension-mismatch-expected`**: the
  dimensions needed, as a list.
- **`:actual`**, read by **`dimension-mismatch-actual`**: the dimensions
  given, as a list.

## `not-unitary`

*Condition type*, a subtype of `photonic-error`. Signalled when an
operation needs a unitary matrix and the matrix fails the unitarity check.

- **`:deviation`**, read by **`not-unitary-deviation`**: how far the
  matrix is from unitary, as the check measures it.
- **`:tolerance`**, read by **`not-unitary-tolerance`**: the largest
  deviation the check accepts.

## `photon-limit-exceeded`

*Condition type*, a subtype of `photonic-error`. Signalled when an exact
computation is asked for more photons than the library computes exactly.

- **`:photons`**, read by **`photon-limit-exceeded-photons`**: the number
  of photons asked for.
- **`:limit`**, read by **`photon-limit-exceeded-limit`**: the largest
  number computed exactly.

## `unsupported-operation`

*Condition type*, a subtype of `photonic-error`. Signalled when a device is
asked for an operation its architecture doesn't offer.

- **`:device`**, read by **`unsupported-operation-device`**: the device or
  its description.
- **`:operation`**, read by **`unsupported-operation-operation`**: the
  operation, as a symbol or description.

## `method-substituted`

*Condition type*, a subtype of `photonic-warning`. Signalled when the
library uses another method than the one asked for, such as sampling in
place of an exact computation, so that it always says which method it used.

- **`:requested`**, read by **`method-substituted-requested`**: the method
  asked for.
- **`:used`**, read by **`method-substituted-used`**: the method used.
- **`:reason`**, read by **`method-substituted-reason`**: a string giving
  the reason.

See also: [the documentation index](README.md).
