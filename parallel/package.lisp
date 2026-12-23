;;;; parallel/package.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-user)

(defpackage #:cl-photonic/parallel
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/tasks
                #:*runner*
                #:runner-workers
                #:run-tasks)
  (:export #:with-workers
           #:call-with-workers
           #:worker-count))
(setf (documentation (find-package '#:cl-photonic/parallel) t)
      "Threads for cl-photonic: inside WITH-WORKERS the library's long loops run
on several threads, with the same results bit for bit.")
