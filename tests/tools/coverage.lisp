;;;; tests/tools/coverage.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Branch coverage of cl-photonic and cl-photonic/parallel under their
;;;; cl-falsify suites, on SBCL with sb-cover.  From the repository root, with cl-falsify where ASDF
;;;; finds it:
;;;;   sbcl --non-interactive --no-userinit --load tests/tools/coverage.lisp
;;;; writes an HTML report to ./coverage/ and exits 1 if a suite fails.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))
(require :sb-cover)
(push (uiop:getcwd) asdf:*central-registry*)
(ql:quickload '("cl-falsify" "lparallel") :silent t)
(declaim (optimize sb-cover:store-coverage-data))
(asdf:load-system "cl-photonic/parallel" :force '("cl-photonic" "cl-photonic/parallel"))
(declaim (optimize (sb-cover:store-coverage-data 0)))
(asdf:load-system "cl-photonic/parallel-tests" :force '("cl-photonic/tests" "cl-photonic/parallel-tests"))
(let ((reports (list (cl-falsify:run 'cl-photonic/tests:all) (cl-falsify:run 'cl-photonic/parallel-tests:all))))
  (sb-cover:report (merge-pathnames "coverage/" (uiop:getcwd)))
  (uiop:quit (if (every #'cl-falsify:report-passed-p reports) 0 1)))
