;;;; tests/tools/threads.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Runs the suite of the library and that of cl-photonic/parallel on a Lisp
;;;; that CI doesn't cover, LispWorks above all, with Quicklisp and cl-falsify
;;;; installed.  From the repository root:
;;;;   lw81.exe -build tests/tools/threads.lisp
;;;; or, in a Lisp that is running, load this file.  It never quits the Lisp.
;;;; The report goes to standard output and to threads.log in the repository
;;;; root, and its last line is THREADS-TOOL: PASSED or THREADS-TOOL: FAILED.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))

(defpackage #:cl-photonic/threads-tool (:use #:cl))
(in-package #:cl-photonic/threads-tool)

(defparameter *root*
  (uiop:pathname-parent-directory-pathname
   (uiop:pathname-parent-directory-pathname (uiop:pathname-directory-pathname *load-truename*)))
  "The root of the repository this file is in.")

(defun passed-p (system)
  "Test SYSTEM, printing its report.  True when it passes."
  (handler-case (progn (asdf:test-system system) t)
    (serious-condition (condition)
      (format t "~&~A: ~S: ~A~%" system (type-of condition) condition)
      nil)))

(push *root* asdf:*central-registry*)
(ql:quickload "cl-photonic/parallel-tests")
(with-open-file (log (merge-pathnames "threads.log" *root*)
                     :direction :output :if-exists :supersede :external-format :utf-8)
  (let ((*standard-output* (make-broadcast-stream *standard-output* log)))
    (format t "~&~A ~A, ~A, ~:[no threads~;threads by lparallel~]~%"
            (lisp-implementation-type) (lisp-implementation-version) (machine-version)
            (symbol-value (uiop:find-symbol* '#:*make-runner* '#:cl-photonic/parallel)))
    (let ((results (mapcar #'passed-p '("cl-photonic" "cl-photonic/parallel"))))
      (format t "~&THREADS-TOOL: ~:[FAILED~;PASSED~]~%" (every #'identity results)))))
