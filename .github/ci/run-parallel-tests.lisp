;;;; .github/ci/run-parallel-tests.lisp

;;;; Load cl-photonic/parallel and its suite from this checkout through
;;;; Quicklisp, which brings lparallel where it runs, and run the suite.
;;;; Print THREADS-USED or NO-THREADS, by whether this Lisp has a runner,
;;;; and then CL-PHOTONIC-PARALLEL-TESTS-PASSED, exiting 0, only when the
;;;; suite passes; exit 1 on any test failure or error.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))

(push (uiop:getcwd) asdf:*central-registry*)

(handler-case
    (progn
      (ql:quickload "cl-photonic/parallel-tests")
      (format t "~&~:[NO-THREADS~;THREADS-USED~]~%"
              (symbol-value (uiop:find-symbol* '#:*make-runner* '#:cl-photonic/parallel)))
      (asdf:test-system "cl-photonic/parallel")
      (format t "~&CL-PHOTONIC-PARALLEL-TESTS-PASSED~%")
      (finish-output)
      (uiop:quit 0))
  (serious-condition (condition)
    (format *error-output* "~&Test run failed: ~S: ~A~%" (type-of condition) condition)
    (finish-output *error-output*)
    (uiop:quit 1)))
