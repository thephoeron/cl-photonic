;;;; parallel-tests/package.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-user)

(defpackage #:cl-photonic/parallel-tests
  (:use #:cl #:cl-photonic #:cl-photonic/parallel #:cl-falsify)
  (:import-from #:cl-photonic/tests
                #:same-bits-p
                #:table-jobs
                #:sum-jobs
                #:external-symbols
                #:capturing-substitutions)
  (:documentation "The cl-falsify test suite for cl-photonic/parallel.")
  (:export #:all))
