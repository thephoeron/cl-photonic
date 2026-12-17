;;;; src/package.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The packages of cl-photonic: one for the conditions every layer
;;;; signals, one per layer, and the top-level package CL-PHOTONIC, which
;;;; exports every symbol the others export (see src/cl-photonic.lisp).
;;;; Each layer is usable alone, so each one uses only CL and the
;;;; conditions package.  Layers gain their exports milestone by milestone,
;;;; as BUILD-PLAN.md lays out.

(in-package #:cl-user)

(defpackage #:cl-photonic.conditions
  (:use #:cl)
  (:documentation "The condition hierarchy of cl-photonic, shared by every layer.")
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

(defpackage #:cl-photonic.matrices
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "Complex double-float matrices: products, adjoints, identity and
permutation matrices, Householder QR, unitarity checks and Haar-random
unitaries, in pure Common Lisp.  Matrices are plain two-dimensional arrays
of complex double-floats (BUILD-PLAN.md, M2).")
  (:export))

(defpackage #:cl-photonic.meshes
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "Meshes of tunable beam splitters and phase shifters: cell
conventions, Clements and Reck decompositions in both directions, and
permutation programming (BUILD-PLAN.md, M3).")
  (:export))

(defpackage #:cl-photonic.permanents
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "Exact matrix permanents: Ryser's and Glynn's formulas with
Gray-code ordering, and the photon count past which the library refuses or
samples (BUILD-PLAN.md, M4).")
  (:export))

(defpackage #:cl-photonic.photons
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "Photons through a linear-optical network: Fock-state inputs,
number-resolving and threshold detection, loss, partial distinguishability,
ancillas, heralding and postselection (BUILD-PLAN.md, M5).")
  (:export))

(defpackage #:cl-photonic.sampling
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "Boson sampling: Clifford-Clifford sampling, and sampling with
loss and partial distinguishability (BUILD-PLAN.md, M6).")
  (:export))

(defpackage #:cl-photonic.hardware
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "Models of programmable photonic processors: processor
descriptions, QuiX Quantum presets from their published figures,
programming under imperfections and simulated characterisation
(BUILD-PLAN.md, M7).")
  (:export))

(defpackage #:cl-photonic.devices
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "The device protocol, as generic functions every vendor
architecture implements, its simulated QuiX device, and raw sample records
(BUILD-PLAN.md, M8).")
  (:export))

(defpackage #:cl-photonic.reports
  (:use #:cl #:cl-photonic.conditions)
  (:documentation "Plain-data results as s-expressions: probability tables, sample
lists, fidelity reports and exported phase settings (BUILD-PLAN.md, M9).")
  (:export))

(defpackage #:cl-photonic
  (:use #:cl
        #:cl-photonic.conditions
        #:cl-photonic.matrices
        #:cl-photonic.meshes
        #:cl-photonic.permanents
        #:cl-photonic.photons
        #:cl-photonic.sampling
        #:cl-photonic.hardware
        #:cl-photonic.devices
        #:cl-photonic.reports)
  (:documentation "A framework for photonic quantum computing: simulation of
programmable linear-optical processors, hardware models and a vendor device
protocol.  It exports every symbol its layer packages export.")
  (:export))
