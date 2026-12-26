;;;; src/cl-photonic.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The top-level package exports every symbol the conditions package and
;;;; the layer packages export.  CL-PHOTONIC uses all of them, so each such
;;;; symbol is accessible there by inheritance, and EXPORT imports it first
;;;; (CLHS EXPORT).  Two layers exporting symbols of the same name would
;;;; already have made the DEFPACKAGE of CL-PHOTONIC signal a name conflict.

(in-package #:cl-photonic)

(eval-when (:compile-toplevel :load-toplevel :execute)
  (dolist (name '(#:cl-photonic/conditions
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
                  #:cl-photonic/reports))
    (do-external-symbols (symbol (find-package name))
      (export (list symbol) '#:cl-photonic))))
