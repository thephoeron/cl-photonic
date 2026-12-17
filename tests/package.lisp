;;;; tests/package.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-user)

(defpackage #:cl-photonic-tests
  (:use #:cl #:cl-photonic #:cl-falsify)
  (:documentation "The cl-falsify test suite for cl-photonic.")
  (:export #:all))
