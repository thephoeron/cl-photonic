;;;; .github/ci/run-parallel-tests.lisp

;;;; Load cl-photonic/parallel and its suite from this checkout through
;;;; Quicklisp, which brings lparallel where it runs, and run the suite.
;;;; When the environment variable NEWER_LPARALLEL names a folder that holds
;;;; lparallel's later sources, use those instead of Quicklisp's release.
;;;; Print where lparallel came from, THREADS-USED or NO-THREADS, by whether
;;;; this Lisp has a runner, and then CL-PHOTONIC-PARALLEL-TESTS-PASSED,
;;;; exiting 0, only when the suite passes; exit 1 on any test failure or
;;;; error.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))

(push (uiop:getcwd) asdf:*central-registry*)

(defun use-newer-lparallel (folder)
  "Have ASDF find lparallel in FOLDER.  Its later sources need atomics, too,
whose own system also loads another library to set its docstrings; here its
one file of code is loaded without them."
  (push (uiop:ensure-directory-pathname folder) asdf:*central-registry*)
  (let ((release (ql-dist:find-release "atomics")))
    (ql-dist:ensure-installed release)
    (eval `(asdf:defsystem "atomics"
             :pathname ,(ql-dist:base-directory release)
             :components ((:file "atomics"))))))

(handler-case
    (progn
      (let ((folder (uiop:getenv "NEWER_LPARALLEL")))
        (when (and folder (string/= folder "")) (use-newer-lparallel folder)))
      (ql:quickload "cl-photonic/parallel-tests")
      (let ((lparallel (and (find-package '#:lparallel) (asdf:find-system "lparallel"))))
        (format t "~&LPARALLEL: ~:[none~;~:*~A~]~%"
                (and lparallel (asdf:system-source-directory lparallel))))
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
