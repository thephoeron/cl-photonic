;;;; conformance/package.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The conformance suite is its own system, because it needs cl-falsify
;;;; and the library itself depends on nothing.  CL-PHOTONIC doesn't export
;;;; its symbols.

(in-package #:cl-user)

(defpackage #:cl-photonic/conformance
  (:use #:cl #:cl-falsify #:cl-photonic/conditions)
  (:import-from #:cl-photonic/gaussian
                #:gaussian-state-p
                #:gaussian-modes
                #:gaussian-mean
                #:gaussian-number-matrix
                #:gaussian-pair-matrix
                #:vacuum-state
                #:squeeze
                #:displace
                #:apply-network)
  (:import-from #:cl-photonic/sources
                #:make-photon-source
                #:photon-source-inputs
                #:photon-source-fewest-photons)
  (:import-from #:cl-photonic/matrices
                #:make-complex-matrix
                #:identity-matrix
                #:permutation-matrix
                #:random-unitary
                #:adjoint
                #:matrix*)
  (:import-from #:cl-photonic/photons
                #:fock-state-p
                #:make-fock-state
                #:photon-count
                #:embed-unitary
                #:detection-types
                #:uniform-gram-matrix)
  (:import-from #:cl-photonic/time-bins
                #:make-bin-light
                #:bin-light-p
                #:bin-light-amplitudes
                #:bin-light-error-bound)
  (:import-from #:cl-photonic/devices
                #:device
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
                #:sample-record-p
                #:sample-record-pattern
                #:sample-record-detection
                #:sample-record-device
                #:sample-record-phases
                #:sample-record-calibration
                #:sample-record-timestamp
                #:sample-record-input
                #:sample-record-simulated-p)
  (:export #:check-device
           #:device-conformance))
(setf (documentation (find-package '#:cl-photonic/conformance) t)
      "The conformance suite of the device protocol: cl-falsify tests
that any device can be run through.")
