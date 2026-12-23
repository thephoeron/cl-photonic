;;;; tests/conditions.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Each concrete condition: its class, its direct parent, its slots as
;;; (initarg reader how-the-report-prints-it), and a fixed piece of its
;;; report text.  :PRINC slots print with ~A, :PRIN1 slots with ~S.

(defparameter +concrete-conditions+
  '((argument-error photonic-error
     ((:name argument-error-name :princ) (:value argument-error-value :prin1)
      (:expected argument-error-expected :princ))
     "the argument ")
    (dimension-mismatch photonic-error
     ((:expected dimension-mismatch-expected :prin1) (:actual dimension-mismatch-actual :prin1))
     "expected dimensions ")
    (not-unitary photonic-error
     ((:deviation not-unitary-deviation :prin1) (:tolerance not-unitary-tolerance :prin1))
     "the matrix is not unitary")
    (photon-limit-exceeded photonic-error
     ((:photons photon-limit-exceeded-photons :decimal) (:limit photon-limit-exceeded-limit :decimal))
     "for exact computation")
    (unsupported-operation photonic-error
     ((:device unsupported-operation-device :princ) (:operation unsupported-operation-operation :princ))
     "does not support")
    (method-substituted photonic-warning
     ((:requested method-substituted-requested :princ) (:used method-substituted-used :princ)
      (:reason method-substituted-reason :princ))
     "instead of")))

(defun printed (value how)
  "VALUE as the report prints it: with ~A, ~S, or ~D (which prints a
non-integer as ~A would)."
  (ecase how
    (:princ (princ-to-string value))
    (:prin1 (prin1-to-string value))
    (:decimal (format nil "~D" value))))

;;; Known answers: the hierarchy.

(deftest hierarchy (:suite conditions :claim "Every condition descends from PHOTONIC-CONDITION; errors are ERRORs, warnings are WARNINGs and not ERRORs")
  (expect (subtypep 'photonic-condition 'condition))
  (expect (subtypep 'photonic-error 'photonic-condition))
  (expect (subtypep 'photonic-error 'error))
  (expect (subtypep 'photonic-warning 'photonic-condition))
  (expect (subtypep 'photonic-warning 'warning))
  (expect (not (subtypep 'photonic-warning 'error)) "a photonic warning is not an error")
  (expect (not (subtypep 'photonic-error 'warning)) "a photonic error is not a warning")
  (expect (not (subtypep 'photonic-condition 'error)) "the root is neither an error nor a warning")
  (expect (not (subtypep 'photonic-condition 'warning)))
  (dolist (entry +concrete-conditions+)
    (destructuring-bind (class parent slots fragment) entry
      (declare (ignore slots fragment))
      (expect-equal t (subtypep class parent) :description (format nil "~S under ~S" class parent))
      (expect-equal t (subtypep class 'photonic-condition) :description (format nil "~S is photonic" class)))))

(deftest known-reports (:suite conditions :claim "Each condition's report reads as written, with and without an operator")
  (expect-equal "MAKE-UNITARY: the argument SIZE should be a positive integer, but it is -1."
                (report-of (make-condition 'argument-error :operator 'make-unitary :name 'size
                                                           :value -1 :expected "a positive integer")))
  (expect-equal "expected dimensions (4 4), but got (3 3)."
                (report-of (make-condition 'dimension-mismatch :expected '(4 4) :actual '(3 3))))
  ;; How a double-float prints (0.5d0, 0.5D0, 1.d-12) differs between
  ;; implementations, so the floats are printed here as the report prints them.
  (expect-equal (with-plain-printing
                  (format nil "the matrix is not unitary: its deviation ~S exceeds the tolerance ~S." 0.5d0 1d-12))
                (report-of (make-condition 'not-unitary :deviation 0.5d0 :tolerance 1d-12)))
  (expect-equal "PERMANENT: 30 photons exceed the limit of 25 for exact computation."
                (report-of (make-condition 'photon-limit-exceeded :operator 'permanent :photons 30 :limit 25)))
  (expect-equal "the device fixed interferometer does not support phase setting."
                (report-of (make-condition 'unsupported-operation :device "fixed interferometer"
                                                                  :operation "phase setting")))
  (expect-equal "SAMPLE: used Clifford-Clifford sampling instead of the exact distribution: 30 photons."
                (report-of (make-condition 'method-substituted :operator 'sample
                                                               :requested "the exact distribution"
                                                               :used "Clifford-Clifford sampling"
                                                               :reason "30 photons"))))

;;; Properties.

(deftest slots-and-readers
    (:suite conditions :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Every reader of every condition returns the value its initarg was given, and the operator defaults to NIL")
  (with-factors ((entry (one-of +concrete-conditions+)) (operator (operators)) (given-operator (booleans)))
    (destructuring-bind (class parent slots fragment) entry
      (declare (ignore parent fragment))
      (let* ((values (loop repeat (length slots) collect (draw (slot-values))))
             (initargs (loop for (initarg) in slots for v in values append (list initarg v)))
             (c (apply #'make-condition class (if given-operator (list* :operator operator initargs) initargs))))
        (loop for (nil reader) in slots for v in values
              do (expect-equal v (funcall reader c) :test #'eq
                               :description (format nil "~S returns its initarg" reader)))
        (expect-equal (and given-operator operator) (photonic-condition-operator c) :test #'eq)))))

(deftest reports-carry-every-slot
    (:suite conditions :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "A report names every slot's value, its fixed text, and begins with the operator exactly when one is known")
  (with-factors ((entry (one-of +concrete-conditions+)) (operator (operators)))
    (destructuring-bind (class parent slots fragment) entry
      (declare (ignore parent))
      (let* ((values (loop repeat (length slots) collect (draw (slot-values))))
             (initargs (loop for (initarg) in slots for v in values append (list initarg v)))
             (text (report-of (apply #'make-condition class :operator operator initargs)))
             (bare (report-of (apply #'make-condition class initargs)))
             (prefix (if operator (with-plain-printing (format nil "~S: " operator)) "")))
        (expect (contains text fragment) "the fixed text")
        (loop for (nil nil how) in slots for v in values
              do (expect (contains text (with-plain-printing (printed v how))) (format nil "the value ~S" v)))
        (expect-equal (concatenate '(simple-array character (*)) prefix bare) text
                      :description "the operator, when known, then the report without it")))))

(deftest signalling
    (:suite conditions :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Errors are caught as PHOTONIC-ERROR and PHOTONIC-CONDITION; the warning is caught as WARNING and returns NIL from WARN when muffled")
  (with-factors ((entry (one-of +concrete-conditions+)))
    (destructuring-bind (class parent slots fragment) entry
      (declare (ignore fragment))
      (let ((initargs (loop for (initarg) in slots append (list initarg (draw (slot-values))))))
        (if (eq parent 'photonic-error)
            (progn
              (expect-signals photonic-error (apply #'error class initargs))
              (expect-signals photonic-condition (apply #'error class initargs))
              (expect-equal class (handler-case (apply #'error class initargs)
                                    (photonic-condition (c) (type-of c)))))
            (let ((seen nil))
              (expect-equal nil (handler-bind ((photonic-warning (lambda (c) (setf seen (type-of c)) (muffle-warning c))))
                                  (apply #'warn class initargs)))
              (expect-equal class seen)
              (expect-equal nil (handler-case (progn (handler-bind ((warning #'muffle-warning))
                                                       (apply #'warn class initargs))
                                                     nil)
                                  (error () :error))
                            :description "a muffled warning signals no error")))))))

(deftest every-export-is-covered (:suite conditions :claim "Every symbol the conditions package exports is a condition class or a reader named in this suite")
  (let ((named (list* 'photonic-condition 'photonic-condition-operator 'photonic-error 'photonic-warning
                      (loop for (class nil slots) in +concrete-conditions+
                            collect class
                            append (mapcar #'second slots)))))
    (expect-equal (length named) (length (remove-duplicates named)) :description "no name twice")
    (expect-equal (sort (mapcar #'symbol-name (external-symbols +conditions-package+)) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (s named)
      (expect (or (and (find-class s nil) (subtypep s 'photonic-condition)) (fboundp s))
              (format nil "~S is a condition class or a function" s)))))
