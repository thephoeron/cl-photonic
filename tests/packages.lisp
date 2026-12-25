;;;; tests/packages.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; One test per package.  Each layer is usable alone (notes/PITCH.md), so a layer
;;; package uses CL and the conditions package and nothing else.

(defun package-uses (package)
  "The names of the packages PACKAGE uses, sorted."
  (sort (mapcar #'package-name (package-use-list package)) #'string<))

(defmacro define-layer-test (layer)
  "A test that the layer package named LAYER exists, uses only CL and the
conditions package, and has a docstring that describes the layer, not the
build plan (notes/BUILD-PLAN.md)."
  (let ((name (intern (format nil "LAYER-~A" (subseq (symbol-name layer) (length "CL-PHOTONIC."))))))
    `(deftest ,name (:suite packages :claim ,(format nil "~A exists, uses only CL and the conditions, and its docstring names no milestone" layer))
       (let ((package (find-package ',layer)))
         (expect package "the package exists")
         (expect (member package +layer-packages+) "it is one of the layers")
         (expect-equal (list "CL-PHOTONIC/CONDITIONS" "COMMON-LISP") (package-uses package))
         (expect (stringp (documentation package t)) "it has a docstring")
         (expect (not (contains (documentation package t) "BUILD-PLAN")) "it names no build-plan milestone")
         (expect (member package (package-use-list +top-package+)) "the top-level package uses it")))))

(define-layer-test #:cl-photonic/streams)
(define-layer-test #:cl-photonic/matrices)
(define-layer-test #:cl-photonic/meshes)
(define-layer-test #:cl-photonic/permanents)
(define-layer-test #:cl-photonic/hafnians)
(define-layer-test #:cl-photonic/photons)
(define-layer-test #:cl-photonic/gaussian)
(define-layer-test #:cl-photonic/sampling)
(define-layer-test #:cl-photonic/sources)
(define-layer-test #:cl-photonic/heralding)
(define-layer-test #:cl-photonic/adaptive)
(define-layer-test #:cl-photonic/entanglement)
(define-layer-test #:cl-photonic/hardware)
(define-layer-test #:cl-photonic/time-bins)
(define-layer-test #:cl-photonic/devices)
(define-layer-test #:cl-photonic/reports)

(deftest conditions-package (:suite packages :claim "The conditions package uses only CL and is documented")
  (expect-equal (list "COMMON-LISP") (package-uses +conditions-package+))
  (expect (stringp (documentation +conditions-package+ t)))
  (expect (member +conditions-package+ (package-use-list +top-package+))))

(deftest top-level-package (:suite packages :claim "CL-PHOTONIC exports exactly the symbols its layers and the conditions package export, the same symbols, and nothing else")
  (let* ((sources (cons +conditions-package+ +layer-packages+))
         (expected (loop for p in sources append (external-symbols p)))
         (actual (external-symbols +top-package+)))
    (expect-equal (length expected) (length (remove-duplicates expected)) :description "no two packages export the same symbol")
    (dolist (s expected)
      (expect-equal :external (nth-value 1 (find-symbol (symbol-name s) +top-package+))
                    :description (format nil "~S is external in CL-PHOTONIC" s))
      (expect-equal s (find-symbol (symbol-name s) +top-package+) :test #'eq
                    :description (format nil "~S is the layer's own symbol" s)))
    (expect-equal (length expected) (length actual) :description "and nothing else")
    (expect (null (set-difference actual expected)))
    (expect (stringp (documentation +top-package+ t)))
    (expect-equal (+ 2 (length +layer-packages+)) (length (package-use-list +top-package+))
                  :description "CL, the conditions and the layers")))
