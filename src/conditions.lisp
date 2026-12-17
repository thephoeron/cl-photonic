;;;; src/conditions.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The condition hierarchy.  Every condition cl-photonic signals is a
;;;; PHOTONIC-CONDITION, so a caller can handle the whole library's
;;;; conditions at once.  Errors mean the call can't go on as asked;
;;;; warnings mean it went on in a way the caller should know about.
;;;;
;;;;   photonic-condition
;;;;     photonic-error
;;;;       argument-error
;;;;       dimension-mismatch
;;;;       not-unitary
;;;;       photon-limit-exceeded
;;;;       unsupported-operation
;;;;     photonic-warning
;;;;       method-substituted

(in-package #:cl-photonic/conditions)

(defun report-operator (condition stream)
  "Begin a report with the operator that signalled CONDITION, when it is known."
  (let ((operator (photonic-condition-operator condition)))
    (when operator
      (format stream "~S: " operator))))

(define-condition photonic-condition (condition)
  ((operator :initarg :operator :initform nil :reader photonic-condition-operator
             :documentation "The exported operator that signalled the condition, or NIL
when it isn't known."))
  (:documentation "The root of every condition cl-photonic signals."))

(define-condition photonic-error (photonic-condition error)
  ()
  (:documentation "The root of the errors cl-photonic signals: the call can't go on as asked."))

(define-condition photonic-warning (photonic-condition warning)
  ()
  (:documentation "The root of the warnings cl-photonic signals: the call went on, in a
way the caller should know about."))

(define-condition argument-error (photonic-error)
  ((name :initarg :name :reader argument-error-name
         :documentation "The name of the argument that was wrong.")
   (value :initarg :value :reader argument-error-value
          :documentation "The value that was given.")
   (expected :initarg :expected :reader argument-error-expected
             :documentation "A string describing what was expected."))
  (:report (lambda (c stream)
             (report-operator c stream)
             (format stream "the argument ~A should be ~A, but it is ~S."
                     (argument-error-name c) (argument-error-expected c)
                     (argument-error-value c))))
  (:documentation "Signalled when an operator gets an argument it can't accept."))

(define-condition dimension-mismatch (photonic-error)
  ((expected :initarg :expected :reader dimension-mismatch-expected
             :documentation "The dimensions the operation needs, as a list.")
   (actual :initarg :actual :reader dimension-mismatch-actual
           :documentation "The dimensions it was given, as a list."))
  (:report (lambda (c stream)
             (report-operator c stream)
             (format stream "expected dimensions ~S, but got ~S."
                     (dimension-mismatch-expected c) (dimension-mismatch-actual c))))
  (:documentation "Signalled when matrices, meshes, states or patterns don't have the
dimensions an operation needs, such as a 3x3 unitary given to a 4-mode mesh."))

(define-condition not-unitary (photonic-error)
  ((deviation :initarg :deviation :reader not-unitary-deviation
              :documentation "How far the matrix is from unitary, as the check measures it.")
   (tolerance :initarg :tolerance :reader not-unitary-tolerance
              :documentation "The largest deviation the check accepts."))
  (:report (lambda (c stream)
             (report-operator c stream)
             (format stream "the matrix is not unitary: its deviation ~S exceeds the tolerance ~S."
                     (not-unitary-deviation c) (not-unitary-tolerance c))))
  (:documentation "Signalled when an operation needs a unitary matrix and the matrix
given fails the unitarity check at the stated tolerance."))

(define-condition photon-limit-exceeded (photonic-error)
  ((photons :initarg :photons :reader photon-limit-exceeded-photons
            :documentation "The number of photons asked for.")
   (limit :initarg :limit :reader photon-limit-exceeded-limit
          :documentation "The largest number of photons the operation computes exactly."))
  (:report (lambda (c stream)
             (report-operator c stream)
             (format stream "~D photons exceed the limit of ~D for exact computation."
                     (photon-limit-exceeded-photons c) (photon-limit-exceeded-limit c))))
  (:documentation "Signalled when an exact computation, such as a permanent, is asked
for more photons than the library computes exactly."))

(define-condition unsupported-operation (photonic-error)
  ((device :initarg :device :reader unsupported-operation-device
           :documentation "The device, or device description, that was asked.")
   (operation :initarg :operation :reader unsupported-operation-operation
              :documentation "The operation it doesn't support, as a symbol or description."))
  (:report (lambda (c stream)
             (report-operator c stream)
             (format stream "the device ~A does not support ~A."
                     (unsupported-operation-device c) (unsupported-operation-operation c))))
  (:documentation "Signalled when a device is asked for an operation its architecture
doesn't offer, such as phase setting on a fixed interferometer."))

(define-condition method-substituted (photonic-warning)
  ((requested :initarg :requested :reader method-substituted-requested
              :documentation "The method that was asked for.")
   (used :initarg :used :reader method-substituted-used
         :documentation "The method that was used instead.")
   (reason :initarg :reason :reader method-substituted-reason
           :documentation "A string giving the reason."))
  (:report (lambda (c stream)
             (report-operator c stream)
             (format stream "used ~A instead of ~A: ~A."
                     (method-substituted-used c) (method-substituted-requested c)
                     (method-substituted-reason c))))
  (:documentation "Signalled when the library uses another method than the one asked
for, such as sampling in place of an exact computation, so that it always
says which method it used."))
