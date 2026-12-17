# Meshes

Package: `cl-photonic/meshes`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md), milestone M3.

**Status: stub.** This layer exports nothing yet. Its API is documented
here as it is built.

The layer will compile an N×N unitary to a mesh of tunable beam
splitters and phase shifters, and rebuild the unitary from the mesh's
phases: Clements (rectangular) and Reck (triangular) decompositions, a
selectable cell convention with QuiX's TBS-then-PS cell as the default, and
permutation programming as a special case.

See also: [the documentation index](README.md).
