# Meshes

Package: `cl-photonic/meshes`. Planned in [BUILD-PLAN.md](../BUILD-PLAN.md),
milestone M3 (features F3.1–F3.4).

The layer compiles an N×N unitary to a mesh of tunable beam splitters
(TBS) and phase shifters (PS), and rebuilds the unitary from the mesh's
angles: the Clements (rectangular) and Reck (triangular) decompositions,
a selectable cell convention with QuiX's TBS-then-PS cell as the default,
and permutation programming as a special case. It is pure Common Lisp.
It uses `common-lisp` and `cl-photonic/conditions`, and imports seven
symbols from [`cl-photonic/matrices`](matrices.md), the layer it builds on.

Every example below was run against the library on SBCL 2.6.11; printed
results are as SBCL prints them, with long lines wrapped.

## Cells and their conventions (F3.1)

A cell acts on two neighbouring modes *m* and *m*+1. Its TBS, with angle
θ, is modelled as the real rotation

R(θ) = [[cos θ, −sin θ], [sin θ, cos θ]],

and its PS, with angle φ, acts on mode *m*: D(φ) = diag(e^{iφ}, 1).
θ = 0 is the bar state, which passes each mode straight through, and
θ = π/2 the cross state, which swaps them (with a sign). The two
conventions differ in which comes first, from input to output:

| Convention | Order | Matrix |
|------------|-------|--------|
| `:tbs-then-ps` (default) | TBS, then PS on its output *m* | D(φ) R(θ) = [[e^{iφ} cos θ, −e^{iφ} sin θ], [sin θ, cos θ]] |
| `:ps-then-tbs` | PS on input *m*, then TBS | R(θ) D(φ) = [[e^{iφ} cos θ, −sin θ], [e^{iφ} sin θ, cos θ]] |

`:tbs-then-ps` is the cell QuiX Quantum describes for its processors
(Taballione et al., *Quantum* 7, 1071, 2023); `:ps-then-tbs` is the cell
of Clements et al., *Optica* 3, 1460 (2016), eq. 1. QuiX doesn't publish
the phase convention of its TBS, so modelling it as a real rotation is
this library's choice. The `:tbs-then-ps` matrix at (θ, φ) is the
transpose of the `:ps-then-tbs` matrix at (−θ, φ).

Angles are reals in radians, stored as double-floats. Bad arguments signal
`cl-photonic/conditions:argument-error`, naming the operator and the
argument.

### Variable `*cell-convention*`

The convention that every operator taking a `:convention` uses by default:
`:tbs-then-ps` unless rebound.

```lisp
*cell-convention*   ; => :TBS-THEN-PS
```

### `cell-conventions`

The conventions, as a fresh list of keywords, the default first.

```lisp
(cell-conventions)   ; => (:TBS-THEN-PS :PS-THEN-TBS)
```

### `cell-matrix` *theta phi* `&key` *convention*

The 2×2 complex matrix of the cell with angles *theta* and *phi* in
*convention* (default `*cell-convention*`). Its rows and columns are
modes *m* and *m*+1.

```lisp
(cell-matrix (/ pi 2) 0)
;; => #2A((#C(6.123233995736766d-17 0.0d0) #C(-1.0d0 -0.0d0))
;;        (#C(1.0d0 0.0d0) #C(6.123233995736766d-17 0.0d0)))
(cell-matrix 0.3d0 1d0 :convention :ps-then-tbs)
;; => #2A((#C(0.5161705079545379d0 0.8038879363274419d0) #C(-0.29552020666133955d0 0.0d0))
;;        (#C(0.15967024908975094d0 0.2486716793299505d0) #C(0.955336489125606d0 0.0d0)))
```

## Meshes

### Structure `mesh-cell`: `make-mesh-cell` *mode theta phi*, `mesh-cell-p`, `mesh-cell-mode`, `mesh-cell-theta`, `mesh-cell-phi`

A cell on modes *mode* and *mode*+1 (*mode* a non-negative integer) with
angles *theta* and *phi*, stored as double-floats. Cells are immutable.

```lisp
(make-mesh-cell 1 (/ pi 4) 0)
;; => #S(MESH-CELL :MODE 1 :THETA 0.7853981633974483d0 :PHI 0.0d0)
(mesh-cell-theta (make-mesh-cell 1 1/2 0))   ; => 0.5d0
```

### Structure `mesh`: `make-mesh` *modes* `&key` *cells phases layout convention*, `mesh-p`, `mesh-modes`, `mesh-cells`, `mesh-phases`, `mesh-layout`, `mesh-convention`

A mesh on *modes* modes: *cells*, a sequence of cells from input to
output (default none), each on modes below *modes*; *phases*, a sequence
of *modes* angles, one single-mode phase per mode (default all 0);
*convention* (default `*cell-convention*`); and *layout*, `nil` (the
default), `:clements` or `:reck`. A layout other than `nil` requires the
cells to sit at that layout's positions, `(layout-modes layout modes)`.
Meshes are immutable; `mesh-cells` and `mesh-phases` are vectors.

The phases are a layer of phase shifters on every mode. With
`:tbs-then-ps` cells it sits at the input, before every cell; with
`:ps-then-tbs` cells, at the output, after every cell. That is where each
decomposition leaves the phases it can't put in a cell.

Phases of the wrong length signal `dimension-mismatch`; anything else
wrong signals `argument-error`.

```lisp
(make-mesh 2 :cells (list (make-mesh-cell 0 (/ pi 2) 0)))
;; => #S(MESH :MODES 2
;;            :CELLS #(#S(MESH-CELL :MODE 0 :THETA 1.5707963267948966d0 :PHI 0.0d0))
;;            :PHASES #(0.0d0 0.0d0) :LAYOUT NIL :CONVENTION :TBS-THEN-PS)
(make-mesh 3 :cells (list (make-mesh-cell 2 0 0)))
;; signals ARGUMENT-ERROR: MAKE-MESH: the argument CELLS should be a sequence
;; of mesh cells on modes below 3, but it is
;; (#S(MESH-CELL :MODE 2 :THETA 0.0d0 :PHI 0.0d0)).
```

### `layout-modes` *layout n*

The lower modes of the cells of *layout*'s mesh on *n* modes, from input
to output, column by column and, within a column, by mode. Both layouts
have *n*(*n*−1)/2 cells. The Clements mesh has *n* columns for *n* ≥ 3
(one for *n* = 2), column *k* holding a cell on every mode of the parity
of *k*; the Reck mesh has 2*n*−3 columns.

```lisp
(layout-modes :clements 4)   ; => (0 2 1 0 2 1)
(layout-modes :reck 4)       ; => (0 1 0 2 1 0)
```

### `mesh-layers` *mesh*

The mesh's cells grouped into columns, a list of lists from input to
output: each cell goes in the first column after every earlier cell that
shares a mode with it, and each column is sorted by mode. The length of
the list is the mesh's optical depth. Here and below, `*u4*` is this
random unitary:

```lisp
(defparameter *u4* (random-unitary 4 :random-state (sb-ext:seed-random-state 7)))
(mapcar #'length (mesh-layers (clements-decomposition *u4*)))   ; => (2 1 2 1)
(mapcar #'length (mesh-layers (reck-decomposition *u4*)))       ; => (1 1 2 1 1)
```

### `mesh-unitary` *mesh*

The *n*×*n* unitary the mesh applies: the product of its cells, from
input to output, with its phase layer at the input (`:tbs-then-ps`) or
at the output (`:ps-then-tbs`). A photon entering mode *j* leaves in mode
*i* with amplitude *U*[*i*, *j*].

```lisp
(frobenius-distance (mesh-unitary (clements-decomposition *u4*)) *u4*)
;; => 1.4525095633775712d-15
```

## Decompositions (F3.2, F3.3)

Both decompositions reduce the unitary to a diagonal matrix of phases
with complex Givens rotations, each of which nulls one entry, and then
factor the rotations into cells, carrying the leftover phases through
the mesh: from the output to the input for `:tbs-then-ps`, from the
input to the output for `:ps-then-tbs`. What is left at the end is the
mesh's phase layer. Every cell has θ in [0, π/2], and every φ and phase
is in [0, 2π). The cells come in the order `layout-modes` gives, and the
mesh's layout is set.

Both check first that *unitary* is a square complex matrix that is
unitary within *tolerance* (default `*unitarity-tolerance*`, 1e-10), and
signal `cl-photonic/conditions:not-unitary` naming themselves when it
isn't. Over random unitaries of 0 to 10 modes, the test suite checks that
the rebuilt unitary is within 1e-12 of the original (Frobenius distance);
the examples here show errors near 1e-15.

### `clements-decomposition` *unitary* `&key` *convention tolerance*

The rectangular mesh of Clements et al., "Optimal design for universal
multiport interferometers", *Optica* 3(12), 1460 (2016),
doi:10.1364/OPTICA.3.001460 (details checked on Crossref 2026-12-18): the
rotations null the lower-left triangle diagonal by diagonal, alternately
from the right (columns) and from the left (rows), which gives the
shallowest mesh, *n* columns deep.

```lisp
(clements-decomposition
 (make-complex-matrix 2 2 :initial-contents '((1 1) (0 1))))
;; signals NOT-UNITARY: CLEMENTS-DECOMPOSITION: the matrix is not unitary:
;; its deviation 1.7320508075688772d0 exceeds the tolerance 1.0d-10.
```

### `reck-decomposition` *unitary* `&key` *convention tolerance*

The triangular mesh of Reck et al., "Experimental realization of any
discrete unitary operator", *Phys. Rev. Lett.* 73(1), 58–61 (1994),
doi:10.1103/PhysRevLett.73.58 (details checked on Crossref 2026-12-18): the
rotations null the lower-left triangle row by row from the bottom, each
row from the left, all from the right (columns), which gives a mesh
2*n*−3 columns deep.

```lisp
(frobenius-distance (mesh-unitary (reck-decomposition *u4* :convention :ps-then-tbs)) *u4*)
;; => 1.2921442709844378d-15
```

## Permutations (F3.4)

### `program-permutation` *permutation* `&key` *layout convention*

The mesh of *layout* (`:clements`, the default, or `:reck`) and
*convention* that routes a photon entering mode *j* to mode
`(elt permutation j)`: its unitary is `(permutation-matrix permutation)`
up to rounding. *permutation* is a sequence of the integers 0 to *n*−1,
each once. Every cell is in the bar state (θ exactly 0) or the cross
state (θ exactly the double-float nearest π/2), and every φ and phase is
a multiple of π/2.

```lisp
(let ((m (program-permutation '(1 0 2))))
  (values (map 'list (lambda (c) (list (mesh-cell-mode c) (mesh-cell-theta c)))
               (mesh-cells m))
          (mesh-phases m)))
;; => ((0 0.0d0) (1 0.0d0) (0 1.5707963267948966d0))
;;    #(0.0d0 3.141592653589793d0 0.0d0)
```

See also: [the documentation index](README.md), [matrices](matrices.md),
[conditions](conditions.md).
