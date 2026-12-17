# Devices

Package: `cl-photonic.devices`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md), milestone M8.

**Status: stub.** This layer exports nothing yet. Its API is documented
here as it is built.

The layer will define the device protocol as generic functions that every
vendor architecture implements, a simulated QuiX device on the M7 hardware
model, and raw sample records as the protocol's main output (decision D3).
A device asked for an operation it lacks signals `unsupported-operation`
(see [conditions](conditions.md)).

See also: [the documentation index](README.md).
