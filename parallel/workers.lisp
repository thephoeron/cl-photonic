;;;; parallel/workers.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; WITH-WORKERS, on any Lisp (ROADMAP.md, 0.6.0; docs/parallel.md).
;;;;
;;;; The library hands its loops to cl-photonic/tasks:*RUNNER* as numbered
;;;; tasks (src/tasks.lisp).  WITH-WORKERS binds it to one that uses threads,
;;;; which parallel/lparallel.lisp makes on the Lisps that can load lparallel.
;;;; On the others, *MAKE-RUNNER* stays NIL and the caller's thread does
;;;; everything, after a warning.

(in-package #:cl-photonic/parallel)

(defvar *make-runner* nil
  "A function of a number of workers and a function, which it calls with a runner
that has those workers, ending them afterwards; NIL where threads can't be
used.")

(defconstant +most-workers+ 1024
  "The most workers WITH-WORKERS takes.  Each is a thread of the Lisp.")

(defun worker-count ()
  "The number of workers the library's loops can use here: 1 outside
WITH-WORKERS."
  (runner-workers *runner*))

(defun call-with-workers (count function)
  "Call FUNCTION, of no arguments, as the body of WITH-WORKERS with COUNT
workers, and return its values."
  (unless (typep count `(integer 1 ,+most-workers+))
    (error 'argument-error :operator 'with-workers :name 'count :value count
                           :expected (format nil "an integer from 1 to ~D" +most-workers+)))
  (cond ((= count 1)
         (let ((*runner* nil)) (funcall function)))
        ((null *make-runner*)
         (warn 'method-substituted :operator 'with-workers :requested :workers :used :one-thread
                                   :reason "lparallel, which has the threads, doesn't load on this Lisp")
         (let ((*runner* nil)) (funcall function)))
        (t
         (funcall *make-runner* count
                  (lambda (runner)
                    (let ((*runner* runner)) (funcall function)))))))

(defmacro with-workers ((count) &body body)
  "Evaluate BODY, an implicit PROGN, with the library's long loops running on
COUNT threads, an integer from 1 to 1024, and return its values.  The results
have the same bits as with one thread.  COUNT is best the number of cores: more
gain nothing.  The threads start here and end when BODY does, however it does.

It holds for calls made by the thread that evaluates BODY, not by others.  With
a COUNT of 1 no thread starts, and any workers around are left out.  Where the
Lisp can't load lparallel it signals METHOD-SUBSTITUTED, a warning, and BODY
runs on one thread."
  `(call-with-workers ,count (lambda () ,@body)))
