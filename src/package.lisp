;;;; src/package.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The packages of cl-photonic: one for the conditions every layer
;;;; signals, one per layer, and the top-level package CL-PHOTONIC, which
;;;; exports every symbol the others export (see src/cl-photonic.lisp).
;;;; Each layer package uses only CL and the conditions package.  A layer
;;;; that builds on another imports just the symbols it needs with
;;;; :IMPORT-FROM (the layers that draw from streams, meshes and permanents from
;;;; matrices, photons from matrices and permanents), so that no layer
;;;; inherits all of another's exports, and a layer exports only its own
;;;; symbols.  Layers gained their exports milestone by milestone, as
;;;; notes/BUILD-PLAN.md lays out.
;;;;
;;;; Each package gets its docstring from SETF DOCUMENTATION after its
;;;; DEFPACKAGE rather than from DEFPACKAGE's :DOCUMENTATION option, because
;;;; ABCL 1.9.2 drops that option (found in CI on 2026-12-17); SETF
;;;; DOCUMENTATION on a package is standard and works there.

(in-package #:cl-user)

(defpackage #:cl-photonic/conditions
  (:use #:cl)
  (:export #:photonic-condition
           #:photonic-condition-operator
           #:photonic-error
           #:photonic-warning
           #:argument-error
           #:argument-error-name
           #:argument-error-value
           #:argument-error-expected
           #:dimension-mismatch
           #:dimension-mismatch-expected
           #:dimension-mismatch-actual
           #:not-unitary
           #:not-unitary-deviation
           #:not-unitary-tolerance
           #:photon-limit-exceeded
           #:photon-limit-exceeded-photons
           #:photon-limit-exceeded-limit
           #:unsupported-operation
           #:unsupported-operation-device
           #:unsupported-operation-operation
           #:method-substituted
           #:method-substituted-requested
           #:method-substituted-used
           #:method-substituted-reason))
(setf (documentation (find-package '#:cl-photonic/conditions) t)
      "The condition hierarchy of cl-photonic, shared by every layer.")

(defpackage #:cl-photonic/tasks
  (:use #:cl)
  (:export #:*runner*
           #:*least-work*
           #:runner-workers
           #:run-tasks
           #:spread-p
           #:map-tasks
           #:list-tasks
           #:mapcar-tasks
           #:fold-tasks))
(setf (documentation (find-package '#:cl-photonic/tasks) t)
      "Numbered tasks: how the layers say which parts of a loop may be computed
in any order.  Internal to the library, and used by cl-photonic/parallel.")

(defpackage #:cl-photonic/streams
  (:use #:cl #:cl-photonic/conditions)
  ;; For the layers that draw, which import them by name; not part of the
  ;; interface.
  (:intern #:uniform-source
           #:sample-sources)
  (:export #:random-stream
           #:random-stream-p
           #:make-random-stream
           #:substream
           #:stream-uniform))
(setf (documentation (find-package '#:cl-photonic/streams) t)
      "Streams of uniform random numbers with random access, the same on every
Lisp, and the source of uniform numbers of every layer that draws.")

(defpackage #:cl-photonic/matrices
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:spread-p
                #:fold-tasks)
  (:import-from #:cl-photonic/streams
                #:uniform-source)
  ;; Arithmetic for the kernels of the layers above, which import it by
  ;; name; it is not part of the interface.
  (:intern #:parts
           #:make-parts
           #:floored
           #:part-exponent
           #:larger-exponent
           #:shifted
           #:scaled-part
           #:scaled-back
           #:sum-chunks
           #:+chunk-terms+
           #:sum-terms
           ;; the check of a number's range
           #:finite-double)
  (:export #:complex-matrix
           #:complex-matrix-p
           #:make-complex-matrix
           #:matrix-rows
           #:matrix-columns
           #:copy-matrix
           #:identity-matrix
           #:permutation-matrix
           #:matrix*
           #:adjoint
           #:frobenius-norm
           #:frobenius-distance
           #:qr-decomposition
           #:*unitarity-tolerance*
           #:unitarity-deviation
           #:unitaryp
           #:ensure-unitary
           #:random-unitary))
(setf (documentation (find-package '#:cl-photonic/matrices) t)
      "Complex double-float matrices: products, adjoints, identity and
permutation matrices, Householder QR, unitarity checks and Haar-random
unitaries, in pure Common Lisp.  Matrices are plain two-dimensional arrays
of complex double-floats.")

(defpackage #:cl-photonic/meshes
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:make-complex-matrix
                #:copy-matrix
                #:identity-matrix
                #:permutation-matrix
                #:ensure-unitary
                #:*unitarity-tolerance*
                #:finite-double)        ; internal
  (:export #:*cell-convention*
           #:cell-conventions
           #:cell-matrix
           #:mesh-cell
           #:make-mesh-cell
           #:mesh-cell-p
           #:mesh-cell-mode
           #:mesh-cell-theta
           #:mesh-cell-phi
           #:mesh
           #:make-mesh
           #:mesh-p
           #:mesh-modes
           #:mesh-cells
           #:mesh-phases
           #:mesh-layout
           #:mesh-convention
           #:layout-modes
           #:mesh-layers
           #:mesh-unitary
           #:clements-decomposition
           #:reck-decomposition
           #:program-permutation))
(setf (documentation (find-package '#:cl-photonic/meshes) t)
      "Meshes of tunable beam splitters and phase shifters: cell
conventions, Clements and Reck decompositions in both directions, and
permutation programming.")

(defpackage #:cl-photonic/permanents
  (:use #:cl #:cl-photonic/conditions)
  ;; Shared with the photons layer, and not part of the interface.
  (:intern #:gray-code
           #:lowest-bit
           #:advance-product)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                ;; internal arithmetic for the kernels
                #:parts
                #:make-parts
                #:floored
                #:part-exponent
                #:larger-exponent
                #:scaled-part
                #:scaled-back
                #:sum-terms)
  (:export #:permanent
           #:permanent-methods
           #:*photon-limit*))
(setf (documentation (find-package '#:cl-photonic/permanents) t)
      "Exact matrix permanents: Ryser's and Glynn's formulas with
Gray-code ordering, and the photon count past which the library refuses or
samples.")

(defpackage #:cl-photonic/hafnians
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:parts
                #:make-parts
                #:part-exponent
                #:larger-exponent
                #:scaled-part
                #:scaled-back
                #:sum-terms)
  (:import-from #:cl-photonic/permanents
                #:gray-code
                #:lowest-bit)
  ;; Shared with the Gaussian layer, and not part of the interface.
  (:intern #:pairs-work
           #:pairs-chunks)
  (:export #:hafnian
           #:loop-hafnian
           #:hafnian-methods
           #:*hafnian-limit*))
(setf (documentation (find-package '#:cl-photonic/hafnians) t)
      "Exact hafnians and loop hafnians, by a sum over sign vectors and by
Bjorklund's removal of pairs, and the size past which the library refuses
them.")

(defpackage #:cl-photonic/photons
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:mapcar-tasks)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:make-complex-matrix
                #:identity-matrix
                #:matrix*
                #:adjoint
                #:ensure-unitary
                #:*unitarity-tolerance*
                ;; internal: the check of a number's range, and arithmetic
                ;; for the kernels
                #:finite-double
                #:parts
                #:make-parts
                #:part-exponent
                #:larger-exponent
                #:scaled-part
                #:scaled-back
                #:+chunk-terms+
                #:sum-terms)
  (:import-from #:cl-photonic/permanents
                #:permanent
                #:*photon-limit*
                ;; internal: Gray codes and the pass over one term
                #:gray-code
                #:lowest-bit
                #:advance-product)
  ;; Shared with the sources layer, and not part of the interface.
  (:intern #:hermitian-functions
           #:lost-light
           #:interference-distribution
           ;; and with the adaptive layer
           #:hermitian-eigensystem
           #:check-photons
           #:check-gram
           #:probability
           #:input-norm
           #:interference-probability)
  (:export #:fock-state-p
           #:make-fock-state
           #:occupied-modes
           #:photon-count
           #:output-patterns
           #:transition-amplitude
           #:output-probability
           #:output-distribution
           #:detection-types
           #:detect-pattern
           #:detect-distribution
           #:loss-dilation
           #:lossy-output-probability
           #:lossy-output-distribution
           #:uniform-loss-output-probability
           #:uniform-loss-output-distribution
           #:gram-matrix
           #:uniform-gram-matrix
           #:*distinguishability-limit*
           #:embed-unitary
           #:marginal-distribution
           #:herald
           #:postselect
           #:pattern-probability))
(setf (documentation (find-package '#:cl-photonic/photons) t)
      "Photons through a linear-optical network: Fock-state inputs,
number-resolving and threshold detection, loss, partial distinguishability,
ancillas, heralding and postselection.")

(defpackage #:cl-photonic/gaussian
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:map-tasks
                #:list-tasks
                #:mapcar-tasks)
  (:import-from #:cl-photonic/streams
                #:sample-sources)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:*unitarity-tolerance*
                #:finite-double)        ; internal
  (:import-from #:cl-photonic/hafnians
                #:loop-hafnian
                #:*hafnian-limit*
                ;; internal: what one takes
                #:pairs-work
                #:pairs-chunks)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:detection-types
                #:output-patterns)
  (:export #:gaussian-state
           #:gaussian-state-p
           #:make-gaussian-state
           #:gaussian-modes
           #:gaussian-mean
           #:gaussian-number-matrix
           #:gaussian-pair-matrix
           #:vacuum-state
           #:thermal-state
           #:squeezed-vacuum
           #:squeeze
           #:displace
           #:apply-network
           #:gaussian-marginal
           #:mean-photon-number
           #:gaussian-pure-p
           #:quadrature-means
           #:quadrature-covariance
           #:gaussian-from-quadratures
           #:gaussian-probability
           #:gaussian-distribution
           #:gaussian-samples))
(setf (documentation (find-package '#:cl-photonic/gaussian) t)
      "Gaussian states (squeezed, displaced and thermal light) through
lossless and lossy networks, read by photon counters and threshold
detectors: exact probabilities, distributions and samples, and the states'
quadrature moments.")

(defpackage #:cl-photonic/sampling
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:spread-p
                #:list-tasks
                #:fold-tasks)
  (:import-from #:cl-photonic/streams
                #:sample-sources)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:ensure-unitary
                #:*unitarity-tolerance*
                #:parts
                #:make-parts
                #:+chunk-terms+)
  (:import-from #:cl-photonic/permanents
                #:*photon-limit*
                #:gray-code
                #:lowest-bit)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:output-distribution
                #:lossy-output-distribution
                #:loss-dilation
                #:*distinguishability-limit*)
  ;; Shared with the sources layer, and not part of the interface.
  (:intern #:clifford-clifford-sample
           #:sample-work
           #:minors-chunks
           ;; and with the adaptive layer
           #:photon-modes
           #:orthonormal-modes-p
           #:internal-states
           #:column-parts
           #:clifford-clifford
           #:draw-index
           #:table-sampler)
  (:export #:sampling-methods
           #:boson-samples
           #:lossy-boson-samples
           #:sample-distribution))
(setf (documentation (find-package '#:cl-photonic/sampling) t)
      "Boson sampling: Clifford-Clifford sampling, and sampling with
loss and partial distinguishability.")

(defpackage #:cl-photonic/sources
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:list-tasks
                #:mapcar-tasks)
  (:import-from #:cl-photonic/streams
                #:sample-sources)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:copy-matrix
                #:identity-matrix
                #:matrix*
                #:adjoint
                #:unitarity-deviation
                #:*unitarity-tolerance*
                ;; internal arithmetic for the kernels
                #:parts
                #:make-parts
                #:floored
                #:part-exponent
                #:larger-exponent
                #:scaled-part
                #:scaled-back
                #:+chunk-terms+
                #:sum-terms)
  (:import-from #:cl-photonic/permanents
                #:*photon-limit*
                ;; internal: Gray codes
                #:gray-code
                #:lowest-bit)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:output-patterns
                #:detection-types
                #:detect-pattern
                #:detect-distribution
                #:loss-dilation
                #:gram-matrix
                #:*distinguishability-limit*
                ;; internal: eigenvalues, and one set of photons
                #:hermitian-functions
                #:lost-light
                #:interference-distribution)
  (:import-from #:cl-photonic/sampling
                ;; internal: one draw of a group of photons, and what it takes
                #:clifford-clifford-sample
                #:sample-work
                #:minors-chunks)
  ;; Shared with the adaptive layer, and not part of the interface.
  (:intern #:without-common-loss
           #:light-path
           #:most-photons
           #:kept-chance
           #:check-kept
           #:pattern-chances
           #:run-drawer)
  (:export #:photon-source
           #:photon-source-p
           #:make-photon-source
           #:photon-source-modes
           #:photon-source-inputs
           #:photon-source-mean-photons
           #:photon-source-g2
           #:photon-source-overlap
           #:photon-source-extra-photon
           #:photon-source-fewest-photons
           #:source-visibility
           #:overlap-from-visibility
           #:source-probability
           #:source-distribution
           #:source-samples))
(setf (documentation (find-package '#:cl-photonic/sources) t)
      "Pulsed single-photon sources such as quantum dots, with their extra
photons and partial overlap: exact probabilities, distributions and samples
behind lossless and lossy networks, and the runs that hold enough photons.")

(defpackage #:cl-photonic/heralding
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/matrices
                #:identity-matrix)
  (:import-from #:cl-photonic/photons
                #:detection-types)
  (:import-from #:cl-photonic/gaussian
                #:gaussian-state-p
                #:gaussian-modes
                #:squeeze
                #:apply-network)
  (:import-from #:cl-photonic/sources
                #:make-photon-source)
  (:export #:pair-source
           #:pair-source-p
           #:make-pair-source
           #:pair-source-weights
           #:pair-source-pairs
           #:pair-source-purity
           #:pair-source-herald-efficiency
           #:pair-source-signal-efficiency
           #:pair-source-herald-detection
           #:herald-probability
           #:heralded-distribution
           #:heralded-mean-photons
           #:heralded-g2
           #:heralded-overlap
           #:heralded-source
           #:squeeze-pairs))
(setf (documentation (find-package '#:cl-photonic/heralding) t)
      "Heralded sources: photon pairs, one photon of each announcing the other,
with their purity and efficiencies; what a heralded pulse holds; and one pulse
kept among many tries.")

(defpackage #:cl-photonic/adaptive
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:list-tasks
                #:mapcar-tasks)
  (:import-from #:cl-photonic/streams
                #:sample-sources)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:make-complex-matrix
                #:copy-matrix
                #:matrix*
                #:adjoint
                #:qr-decomposition
                #:unitarity-deviation
                #:*unitarity-tolerance*
                #:scaled-back)          ; internal
  (:import-from #:cl-photonic/meshes
                #:clements-decomposition
                #:cell-matrix
                #:mesh-cells
                #:mesh-phases
                #:mesh-cell-mode
                #:mesh-cell-theta
                #:mesh-cell-phi)
  (:import-from #:cl-photonic/permanents
                #:permanent)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:output-patterns
                #:detection-types
                #:detect-pattern
                #:detect-distribution
                #:pattern-probability
                #:loss-dilation
                #:uniform-gram-matrix
                #:*distinguishability-limit*
                ;; internal: eigenvectors, checks, and one outcome
                #:hermitian-eigensystem
                #:check-photons
                #:check-gram
                #:probability
                #:lost-light
                #:input-norm
                #:interference-probability)
  (:import-from #:cl-photonic/gaussian
                #:gaussian-state-p
                #:gaussian-modes
                #:apply-network
                #:gaussian-probability)
  (:import-from #:cl-photonic/sampling
                ;; internal: photons with internal states, and draws
                #:photon-modes
                #:orthonormal-modes-p
                #:internal-states
                #:column-parts
                #:clifford-clifford
                #:draw-index
                #:table-sampler
                #:sample-work)
  (:import-from #:cl-photonic/sources
                #:photon-source-p
                #:photon-source-modes
                #:photon-source-inputs
                #:photon-source-mean-photons
                #:photon-source-fewest-photons
                ;; internal: loss taken out of a network, a list of outcomes,
                ;; and the photons of one run
                #:without-common-loss
                #:light-path
                #:most-photons
                #:kept-chance
                #:check-kept
                #:pattern-chances
                #:run-drawer)
  (:export #:adaptive-program
           #:adaptive-program-p
           #:make-adaptive-program
           #:adaptive-program-modes
           #:adaptive-program-network
           #:adaptive-program-steps
           #:adaptive-program-detection
           #:adaptive-network
           #:adaptive-probability
           #:adaptive-distribution
           #:adaptive-samples))
(setf (documentation (find-package '#:cl-photonic/adaptive) t)
      "Feed-forward: networks that depend on what detectors read while the light
is on its way, with exact probabilities, distributions and samples.")

(defpackage #:cl-photonic/entanglement
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:map-tasks)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:make-complex-matrix
                #:copy-matrix
                #:identity-matrix
                #:matrix*
                #:qr-decomposition
                #:unitaryp
                #:ensure-unitary
                #:finite-double)        ; internal
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:transition-amplitude
                #:output-probability
                #:lossy-output-probability
                #:embed-unitary)
  (:import-from #:cl-photonic/gaussian
                #:gaussian-state-p
                #:apply-network
                #:gaussian-probability)
  (:import-from #:cl-photonic/sources
                #:photon-source-p
                #:source-probability)
  (:import-from #:cl-photonic/adaptive
                #:make-adaptive-program)
  (:export #:ghz-stabilizers
           #:bell-stabilizers
           #:cluster-stabilizers
           #:measurement-network
           #:stabilizer-fidelity
           #:state-generator
           #:state-generator-p
           #:make-state-generator
           #:state-generator-network
           #:state-generator-input
           #:state-generator-qubits
           #:state-generator-stabilizers
           #:state-generator-heralds
           #:generator-program
           #:generator-fidelity
           #:state-generator-names
           #:find-state-generator
           #:fusion-types
           #:fusion-network
           #:fusion-result))
(setf (documentation (find-package '#:cl-photonic/entanglement) t)
      "Entangled dual-rail qubits: heralded generators of Bell and GHZ states,
type-I and type-II fusion, and the fidelity with a Bell, GHZ or cluster state
from photon counts.")

(defpackage #:cl-photonic/hardware
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:map-tasks)
  (:import-from #:cl-photonic/streams
                #:uniform-source)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:make-complex-matrix
                #:ensure-unitary
                #:parts
                #:make-parts)
  (:import-from #:cl-photonic/meshes
                #:cell-conventions
                #:mesh-p
                #:mesh-modes
                #:mesh-cells
                #:mesh-convention
                #:mesh-cell-mode
                #:mesh-cell-theta
                #:mesh-cell-phi
                #:layout-modes
                #:clements-decomposition
                #:reck-decomposition)
  (:import-from #:cl-photonic/sources
                #:make-photon-source
                #:photon-source-inputs
                #:photon-source-mean-photons
                #:photon-source-g2
                #:photon-source-overlap
                #:overlap-from-visibility)
  (:import-from #:cl-photonic/heralding
                #:make-pair-source)
  ;; internal: for the devices layer, strings put together, and for the
  ;; time-bins layer, a least-squares step
  (:intern #:joined
           #:normal-equations
           #:solve-real)
  (:export #:phase-response
           #:make-phase-response
           #:phase-response-p
           #:phase-response-offset
           #:phase-response-gain
           #:phase-response-exponent
           #:processor
           #:make-processor
           #:processor-p
           #:processor-name
           #:processor-modes
           #:processor-layout
           #:processor-convention
           #:processor-cell-modes
           #:processor-element-count
           #:processor-phase-responses
           #:processor-coupler-errors
           #:processor-crosstalk
           #:processor-facet-loss
           #:processor-propagation-loss
           #:processor-path-lengths
           #:processor-excess-loss
           #:processor-sources
           #:element-phases
           #:transfer-matrix
           #:cell-transfer-matrix
           #:insertion-loss
           #:mesh-drives
           #:programming-distance
           #:program-unitary
           #:characterise
           #:normalisations
           #:amplitude-fidelity
           #:reconstruct-transfer-matrix
           #:quix-20-mode-processor
           #:alquor-processor
           #:quandela-processor
           #:quandela-source
           #:random-coupler-errors
           #:control-unit
           #:make-control-unit
           #:control-unit-p
           #:control-unit-name
           #:control-unit-inputs
           #:control-unit-outputs
           #:control-unit-delay
           #:control-unit-line-loss
           #:control-unit-line-index
           #:control-unit-sources
           #:control-unit-transmission
           #:quix-control-unit
           #:quix-12-mode-processor
           #:psiquantum-components
           #:psiquantum-pair-source))
(setf (documentation (find-package '#:cl-photonic/hardware) t)
      "Models of programmable photonic processors: processor
descriptions, presets from the published figures of QuiX Quantum, Quandela and
PsiQuantum, programming under imperfections, simulated characterisation and the
control units that feed-forward needs.")

(defpackage #:cl-photonic/time-bins
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:list-tasks)
  (:import-from #:cl-photonic/streams
                #:make-random-stream
                #:stream-uniform
                #:sample-sources)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:make-complex-matrix
                #:copy-matrix
                #:identity-matrix
                #:matrix*
                #:adjoint
                #:ensure-unitary
                #:unitarity-deviation
                #:*unitarity-tolerance*
                ;; internal arithmetic for the kernels
                #:parts
                #:make-parts)
  (:import-from #:cl-photonic/meshes
                #:clements-decomposition
                #:cell-matrix
                #:mesh-cells
                #:mesh-phases
                #:mesh-cell-mode
                #:mesh-cell-theta
                #:mesh-cell-phi)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:detection-types
                #:detect-pattern
                #:detect-distribution)
  (:import-from #:cl-photonic/sampling
                #:draw-index)           ; internal
  (:import-from #:cl-photonic/sources
                #:photon-source-p
                #:photon-source-modes
                #:photon-source-inputs
                #:photon-source-g2
                #:photon-source-overlap
                #:photon-source-fewest-photons
                ;; internal: the photons of one run
                #:check-kept
                #:run-drawer)
  (:import-from #:cl-photonic/hardware
                ;; internal: strings put together, and a least-squares step
                #:joined
                #:normal-equations
                #:solve-real)
  ;; internal, for the devices layer: what a machine can be asked
  (:intern #:programmable-p
           #:photons-that-fit)
  (:export #:delay-loop
           #:delay-loop-p
           #:make-delay-loop
           #:delay-loop-length
           #:delay-loop-settings
           #:delay-loop-rail
           #:delay-loop-ends
           #:delay-loop-switch-transmission
           #:delay-loop-trip-transmission
           #:delay-loop-phase
           #:rail-network
           #:rail-network-p
           #:make-rail-network
           #:rail-network-networks
           #:rail-network-transmission
           #:time-bin-machine
           #:time-bin-machine-p
           #:make-time-bin-machine
           #:time-bin-machine-name
           #:time-bin-machine-bins
           #:time-bin-machine-rails
           #:time-bin-machine-modes
           #:time-bin-machine-stages
           #:time-bin-machine-transmission
           #:time-bin-machine-sources
           #:time-bin-matrix
           #:time-bin-settings
           #:time-bin-machine-phases
           #:time-bin-machine-at
           #:program-time-bins
           #:bin-light
           #:bin-light-p
           #:make-bin-light
           #:bin-light-modes
           #:bin-light-descriptions
           #:bin-light-amplitudes
           #:bin-light-cut
           #:bin-light-error-bound
           #:*amplitude-limit*
           #:time-bin-samples
           #:time-bin-distribution
           #:orca-pt-1-machine
           #:orca-pt-2-machine))
(setf (documentation (find-package '#:cl-photonic/time-bins) t)
      "Time-bin processors: light sent bin after bin through fibre delay loops,
on one rail or several, and the network that makes of its bins.")

(defpackage #:cl-photonic/devices
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/matrices
                #:copy-matrix
                #:identity-matrix
                #:complex-matrix-p
                #:ensure-unitary)
  (:import-from #:cl-photonic/meshes
                #:mesh-p
                #:mesh-unitary
                #:clements-decomposition)
  (:import-from #:cl-photonic/permanents
                #:*photon-limit*)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:detection-types
                #:detect-pattern
                #:detect-distribution
                #:lossy-output-distribution
                #:*distinguishability-limit*)
  (:import-from #:cl-photonic/sampling
                #:lossy-boson-samples
                #:sample-distribution)
  (:import-from #:cl-photonic/gaussian
                #:gaussian-state
                #:gaussian-state-p
                #:gaussian-modes
                #:apply-network
                #:gaussian-distribution
                #:gaussian-samples)
  (:import-from #:cl-photonic/sources
                #:photon-source
                #:photon-source-p
                #:photon-source-modes
                #:source-distribution
                #:source-samples)
  (:import-from #:cl-photonic/adaptive
                #:make-adaptive-program
                #:adaptive-program-steps
                #:adaptive-distribution
                #:adaptive-samples)
  (:import-from #:cl-photonic/hardware
                #:make-processor
                #:processor-convention
                #:control-unit-p
                #:control-unit-inputs
                #:control-unit-outputs
                #:control-unit-transmission
                #:make-control-unit
                #:processor-p
                #:processor-name
                #:processor-modes
                #:processor-element-count
                #:transfer-matrix
                #:mesh-drives
                #:programming-distance
                #:program-unitary
                #:characterise
                #:processor-sources
                #:quix-20-mode-processor
                #:quandela-processor
                #:joined)               ; internal
  (:import-from #:cl-photonic/time-bins
                #:bin-light
                #:bin-light-p
                #:bin-light-modes
                #:time-bin-machine-p
                #:time-bin-machine-name
                #:time-bin-machine-bins
                #:time-bin-machine-modes
                #:time-bin-machine-stages
                #:time-bin-machine-phases
                #:time-bin-machine-at
                #:time-bin-matrix
                #:time-bin-samples
                #:time-bin-distribution
                #:program-time-bins
                #:delay-loop-length
                ;; internal: what a machine can be asked
                #:programmable-p
                #:photons-that-fit)
  (:export #:device
           #:device-name
           #:device-modes
           #:device-detection
           #:device-simulated-p
           #:device-phases
           #:device-calibration
           #:set-phases
           #:program-device
           #:program-feed-forward
           #:inject
           #:detect
           #:characterise-device
           #:exact-distribution
           #:device-operations
           #:device-universal-p
           #:device-photon-limit
           #:device-time-limit
           #:device-input-types
           #:simulated-device
           #:simulated-device-processor
           #:make-simulated-device
           #:make-quix-device
           #:make-quandela-device
           #:feed-forward-device
           #:feed-forward-device-control
           #:make-feed-forward-device
           #:time-bin-device
           #:time-bin-device-machine
           #:make-time-bin-device
           #:sample-record
           #:make-sample-record
           #:sample-record-p
           #:sample-record-pattern
           #:sample-record-detection
           #:sample-record-device
           #:sample-record-phases
           #:sample-record-calibration
           #:sample-record-timestamp
           #:sample-record-input
           #:sample-record-simulated-p
           #:records-distribution))
(setf (documentation (find-package '#:cl-photonic/devices) t)
      "The device protocol, as generic functions every vendor
architecture implements, its simulated QuiX and Quandela devices, and raw
sample records.")

(defpackage #:cl-photonic/reports
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:mapcar-tasks)
  (:import-from #:cl-photonic/matrices
                #:*unitarity-tolerance*
                #:complex-matrix-p
                #:make-complex-matrix
                #:identity-matrix
                #:ensure-unitary)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:photon-count
                #:output-distribution
                #:lossy-output-distribution)
  (:import-from #:cl-photonic/hardware
                #:processor-p
                #:processor-name
                #:processor-modes
                #:processor-layout
                #:processor-convention
                #:element-phases
                #:transfer-matrix
                #:program-unitary
                #:amplitude-fidelity)
  (:import-from #:cl-photonic/devices
                #:sample-record-p
                #:sample-record-pattern
                #:sample-record-detection
                #:sample-record-device
                #:sample-record-phases
                #:sample-record-calibration
                #:sample-record-timestamp
                #:sample-record-input
                #:sample-record-simulated-p)
  (:import-from #:cl-photonic/gaussian
                #:gaussian-state-p
                #:gaussian-modes
                #:gaussian-mean
                #:gaussian-number-matrix
                #:gaussian-pair-matrix
                #:make-gaussian-state)
  (:import-from #:cl-photonic/sources
                #:photon-source-p
                #:make-photon-source
                #:photon-source-modes
                #:photon-source-inputs
                #:photon-source-mean-photons
                #:photon-source-g2
                #:photon-source-overlap
                #:photon-source-extra-photon
                #:photon-source-fewest-photons)
  (:import-from #:cl-photonic/time-bins
                #:bin-light-p
                #:make-bin-light
                #:bin-light-descriptions
                #:bin-light-cut)
  (:export #:hom-dip
           #:interference-experiment
           #:line-graph
           #:cycle-graph
           #:walk-unitary
           #:quantum-walk
           #:report-p
           #:probability-report
           #:sample-report
           #:fidelity-report
           #:export-phase-setting
           #:import-phase-setting
           #:export-gaussian-state
           #:import-gaussian-state
           #:export-photon-source
           #:import-photon-source
           #:export-bin-light
           #:import-bin-light
           #:write-report
           #:read-report))
(setf (documentation (find-package '#:cl-photonic/reports) t)
      "Ready-made experiments (the Hong-Ou-Mandel dip, multi-photon
interference on a programmed processor, continuous-time quantum walks) and
plain-data results as s-expressions: probability tables, sample lists,
fidelity reports and exported phase settings.")

(defpackage #:cl-photonic
  (:use #:cl
        #:cl-photonic/conditions
        #:cl-photonic/streams
        #:cl-photonic/matrices
        #:cl-photonic/meshes
        #:cl-photonic/permanents
        #:cl-photonic/hafnians
        #:cl-photonic/photons
        #:cl-photonic/gaussian
        #:cl-photonic/sampling
        #:cl-photonic/sources
        #:cl-photonic/heralding
        #:cl-photonic/adaptive
        #:cl-photonic/entanglement
        #:cl-photonic/hardware
        #:cl-photonic/time-bins
        #:cl-photonic/devices
        #:cl-photonic/reports)
  (:export))
(setf (documentation (find-package '#:cl-photonic) t)
      "A framework for photonic quantum computing: simulation of
programmable linear-optical processors, hardware models and a vendor device
protocol.  It exports every symbol its layer packages export.")
