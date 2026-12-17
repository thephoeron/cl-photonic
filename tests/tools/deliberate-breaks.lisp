;;;; tests/tools/deliberate-breaks.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Shows that the tests can fail: each break redefines part of the library
;;;; wrongly, runs the tests aimed at it, and expects at least one of them to
;;;; be falsified; then the real source is loaded again.  From the
;;;; repository root, with cl-falsify where ASDF finds it:
;;;;   sbcl --non-interactive --no-userinit --load tests/tools/deliberate-breaks.lisp
;;;; It prints one line per break and exits 1 if any break goes unnoticed.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))
(push (uiop:getcwd) asdf:*central-registry*)
(ql:quickload "cl-photonic/tests" :silent t)

(defpackage #:cl-photonic-breaks (:use #:cl))
(in-package #:cl-photonic-breaks)

(defun source (name) (asdf:system-relative-pathname "cl-photonic" (format nil "src/~A.lisp" name)))

(defun load-edited-source (name old new)
  "Load the source file NAME with the text OLD replaced by NEW, which must occur in it."
  (let* ((text (uiop:read-file-string (source name)))
         (at (or (search old text) (error "~S is not in ~A.lisp" old name))))
    (with-input-from-string (in (concatenate 'string (subseq text 0 at) new (subseq text (+ at (length old)))))
      (load in))))

(defun restore ()
  "Load the real source again, over whatever a break changed."
  (handler-bind ((warning #'muffle-warning))
    (dolist (name '("package" "conditions" "cl-photonic")) (load (source name)))))

;;; Each break: a description, the forms that break the library, and the tests
;;; aimed at it.  The forms are read and evaluated in the conditions package,
;;; so that their symbols are the library's own; the tests are read here.
(defmacro breaks (&rest entries)
  `(list ,@(loop for (description forms tests) in entries
                 collect `(list ,description ,(prin1-to-string forms) ',tests))))

(defparameter *breaks*
  (breaks
   ("the operator prefix is never printed"
     ((defun report-operator (condition stream) (declare (ignore condition stream)) nil))
     (cl-photonic-tests::known-reports cl-photonic-tests::reports-carry-every-slot))
    ("the operator prefix is printed even when the operator is unknown"
     ((defun report-operator (condition stream) (format stream "~S: " (photonic-condition-operator condition))))
     (cl-photonic-tests::reports-carry-every-slot))
    ("a report leaves out a slot's value"
     ((define-condition dimension-mismatch (photonic-error)
        ((expected :initarg :expected :reader dimension-mismatch-expected)
         (actual :initarg :actual :reader dimension-mismatch-actual))
        (:report (lambda (c stream) (report-operator c stream)
                   (format stream "expected dimensions ~S." (dimension-mismatch-expected c))))))
     (cl-photonic-tests::known-reports cl-photonic-tests::reports-carry-every-slot))
    ("a reader returns another slot"
     ((define-condition photon-limit-exceeded (photonic-error)
        ((photons :initarg :photons :reader photon-limit-exceeded-limit)
         (limit :initarg :limit :reader photon-limit-exceeded-photons))
        (:report (lambda (c stream) (report-operator c stream)
                   (format stream "~D photons exceed the limit of ~D for exact computation."
                           (photon-limit-exceeded-photons c) (photon-limit-exceeded-limit c))))))
     (cl-photonic-tests::slots-and-readers cl-photonic-tests::known-reports))
    ("the operator slot has no default"
     ((funcall (find-symbol "LOAD-EDITED-SOURCE" "CL-PHOTONIC-BREAKS") "conditions"
               ":initform nil :reader photonic-condition-operator" ":reader photonic-condition-operator"))
     (cl-photonic-tests::slots-and-readers))
    ("the warning root is an error"
     ((define-condition photonic-warning (photonic-condition error) ()))
     (cl-photonic-tests::hierarchy cl-photonic-tests::signalling))
    ("an error class sits outside PHOTONIC-ERROR"
     ((define-condition unsupported-operation (photonic-condition error)
        ((device :initarg :device :reader unsupported-operation-device)
         (operation :initarg :operation :reader unsupported-operation-operation))))
     (cl-photonic-tests::hierarchy cl-photonic-tests::signalling))
    ("the conditions package exports a stray symbol"
     ((export (intern "STRAY-EXPORT" '#:cl-photonic.conditions) '#:cl-photonic.conditions))
     (cl-photonic-tests::every-export-is-covered))
    ("a layer uses another layer"
     ((use-package '#:cl-photonic.matrices '#:cl-photonic.meshes))
     (cl-photonic-tests::layer-meshes))
    ("a layer loses its docstring"
     ((setf (documentation (find-package '#:cl-photonic.sampling) t) nil))
     (cl-photonic-tests::layer-sampling))
    ("the conditions package loses its docstring"
     ((setf (documentation (find-package '#:cl-photonic.conditions) t) nil))
     (cl-photonic-tests::conditions-package))
    ("the top-level package stops using the conditions"
     ((unuse-package '#:cl-photonic.conditions '#:cl-photonic))
     (cl-photonic-tests::conditions-package))
    ("the top-level package stops using matrices"
     ((unuse-package '#:cl-photonic.matrices '#:cl-photonic))
     (cl-photonic-tests::layer-matrices))
    ("the top-level package stops using permanents"
     ((unuse-package '#:cl-photonic.permanents '#:cl-photonic))
     (cl-photonic-tests::layer-permanents))
    ("photons is documented as another milestone"
     ((setf (documentation (find-package '#:cl-photonic.photons) t) "Photons (BUILD-PLAN.md, M6)."))
     (cl-photonic-tests::layer-photons))
    ("hardware uses a package other than CL and the conditions"
     ((use-package '#:cl-photonic.reports '#:cl-photonic.hardware))
     (cl-photonic-tests::layer-hardware))
    ("devices loses its docstring"
     ((setf (documentation (find-package '#:cl-photonic.devices) t) nil))
     (cl-photonic-tests::layer-devices))
    ("the top-level package stops using reports"
     ((unuse-package '#:cl-photonic.reports '#:cl-photonic))
     (cl-photonic-tests::layer-reports))
    ("the top-level package misses a layer's export"
     ((let ((s (intern "LAYER-ONLY" '#:cl-photonic.reports)))
        (export s '#:cl-photonic.reports)))
     (cl-photonic-tests::top-level-package))
    ("the top-level package exports a symbol of its own"
     ((export (intern "TOP-ONLY" '#:cl-photonic) '#:cl-photonic))
     (cl-photonic-tests::top-level-package))))

(defun undo-package-breaks ()
  "Take back the package changes that reloading the source doesn't undo."
  (let ((top (find-package '#:cl-photonic)))
    (dolist (spec '(("STRAY-EXPORT" #:cl-photonic.conditions) ("LAYER-ONLY" #:cl-photonic.reports)
                    ("TOP-ONLY" #:cl-photonic)))
      (destructuring-bind (name package) spec
        (let ((s (find-symbol name package)))
          (when s
            (when (eq (nth-value 1 (find-symbol name top)) :external) (unexport s top))
            (unless (eq (find-package package) top) (unexport s package))
            (unintern s top)
            (unintern s package)))))
    (unuse-package '#:cl-photonic.matrices '#:cl-photonic.meshes)
    (unuse-package '#:cl-photonic.reports '#:cl-photonic.hardware)
    (use-package '(#:cl-photonic.conditions #:cl-photonic.matrices #:cl-photonic.permanents
                   #:cl-photonic.reports)
                 top)))

(let ((unnoticed 0))
  (dolist (break *breaks*)
    (destructuring-bind (description forms tests) break
      (let ((*package* (find-package '#:cl-photonic.conditions)))
        (handler-bind ((warning #'muffle-warning))
          (dolist (form (read-from-string forms)) (eval form))))
      (let* ((report (cl-falsify:run tests :print nil))
             (falsified (remove-if-not (lambda (r) (member (cl-falsify:result-status r) '(:failed :errored)))
                                       (cl-falsify:report-results report))))
        (format t "~&~:[UNNOTICED~;falsified~]: ~A~@[ (by ~{~(~A~)~^, ~})~]~%"
                falsified description (mapcar #'cl-falsify:result-name falsified))
        (unless falsified (incf unnoticed)))
      (undo-package-breaks)
      (restore)))
  (let ((report (cl-falsify:run 'cl-photonic-tests:all :print nil)))
    (format t "~&After restoring: ~:[the suite FAILS~;the whole suite passes~].~%"
            (cl-falsify:report-passed-p report))
    (uiop:quit (if (and (zerop unnoticed) (cl-falsify:report-passed-p report)) 0 1))))
