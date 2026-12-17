# Permanents

Package: `cl-photonic.permanents`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md), milestone M4.

**Status: stub.** This layer exports nothing yet. Its API is documented
here as it is built.

The layer will compute exact matrix permanents by Ryser's and Glynn's
formulas with Gray-code ordering, cross-checked against a naive permanent
in the tests, and will set the photon count past which the library
refuses or samples (signalling `photon-limit-exceeded` or
`method-substituted`, see [conditions](conditions.md)).

See also: [the documentation index](README.md).
