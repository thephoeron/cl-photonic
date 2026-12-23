;;;; src/tasks.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Numbered tasks (ROADMAP.md, 0.6.0): how the library's long loops say what
;;;; may be computed in any order.  Internal to the library.
;;;;
;;;; A loop hands MAP-TASKS a function of a task's number, and gets the
;;;; results back in order.  *RUNNER* says who computes them: NIL, the
;;;; default, the caller's own thread, one after another; otherwise an object
;;;; with methods on RUNNER-WORKERS and RUN-TASKS.  The system
;;;; cl-photonic/parallel has one that uses threads, and the tests one that
;;;; does the tasks in a drawn order.  This file starts no thread.
;;;;
;;;; Which loop.  Loops nest: samples, the sums inside a sample, their chunks.
;;;; One of them is given to the runner, and inside its tasks *RUNNER* is NIL.
;;;; That is the outermost loop with at least as many tasks as there are
;;;; workers, or with more tasks than the loops inside it have, if its work
;;;; is worth it (SPREAD-P).  The choice depends on the workers, so it must
;;;; change no result: a task reads nothing another task writes, and a sum is
;;;; added along a tree that depends on its size alone (FOLD-TASKS).
;;;;
;;;; Why the cut of a tree changes no bit.  Let T be the binary tree that
;;;; halves the range of N numbered parts.  Take any set K of its nodes that
;;;; every path from the root to a leaf meets once.  The sum at a node is a
;;;; fixed expression in the parts below it, so it has one value, whenever and
;;;; wherever it is computed; and the additions above K have the same operands
;;;; in the same places as when the whole tree is walked at once.  Nothing is
;;;; regrouped, so no rounding changes.
;;;;
;;;; Work is counted in steps, each about one complex multiplication and
;;;; addition of a kernel, 1 to 2 ns on SBCL.  Estimates may be off by a few
;;;; times; they decide only whether a loop is worth handing out.

(in-package #:cl-photonic/tasks)

(defvar *runner* nil
  "Who computes the tasks of MAP-TASKS: NIL for the caller's thread, one after
another, or an object with methods on RUNNER-WORKERS and RUN-TASKS.")

(defgeneric runner-workers (runner)
  (:documentation "The number of tasks RUNNER can compute at the same time.")
  (:method ((runner null)) 1))

(defgeneric run-tasks (runner function count)
  (:documentation "The values of FUNCTION on the integers from 0 below COUNT, a
simple vector in that order, computed by RUNNER in any order.  *RUNNER* is NIL
while a task runs.  When tasks signal errors, it signals the one of the lowest
number, as the caller's thread would have on its own."))

(defvar *least-work* (ash 1 18)
  "The steps below which a loop stays in the caller's thread, where handing it
out would cost more than it saves.  Tests set it to 0.")

(defconstant +cut-depth+ 8
  "The depth at which FOLD-TASKS cuts a tree, so into at most 256 parts.")

(defun spread-p (count work &optional (inner 1))
  "True when a loop of COUNT tasks of about WORK steps each should go to
*RUNNER*: it is there, the work is worth it, and the loops inside a task,
with at most INNER tasks, wouldn't use the workers better."
  (and *runner*
       (> count 1)
       (>= (* count work) *least-work*)
       (or (>= count (runner-workers *runner*))
           (>= count inner))))

(defun map-tasks (function count work &key (inner 1) in-order)
  "The values of FUNCTION on the integers from 0 below COUNT, as a simple
vector in that order.  Each is about WORK steps, with loops of at most INNER
tasks inside.  They are computed by *RUNNER* when SPREAD-P says so, and
otherwise, or when IN-ORDER is true, by the caller's thread one after another."
  (if (and (not in-order) (spread-p count work inner))
      (run-tasks *runner* function count)
      (let ((values (make-array count)))
        (dotimes (i count values)
          (setf (svref values i) (funcall function i))))))

(defun list-tasks (function count work &rest keys &key inner in-order)
  "The values of MAP-TASKS as a fresh list."
  (declare (ignore inner in-order))
  (coerce (apply #'map-tasks function count work keys) 'list))

(defun mapcar-tasks (function list work &key (inner 1))
  "The values of FUNCTION on the elements of LIST, as a fresh list in their
order, by MAP-TASKS."
  (let ((items (coerce list 'simple-vector)))
    (list-tasks (lambda (i) (funcall function (svref items i))) (length items) work :inner inner)))

(defun block-tasks (function count work &key in-order)
  "The lists that FUNCTION returns for blocks of neighbours of the integers from
0 below COUNT, each about WORK steps, appended in order.  FUNCTION is called
with LOW and HIGH for the numbers from LOW below HIGH, so that a block can
share what it computes: once for all of them in the caller's thread, or for
four blocks a worker by *RUNNER*."
  (let ((blocks (if *runner* (min count (* 4 (runner-workers *runner*))) 1)))
    (if (or in-order (< blocks 2) (not (spread-p blocks (* work (ceiling count blocks)))))
        (funcall function 0 count)
        (reduce #'append
                (run-tasks *runner*
                           (lambda (b)
                             (funcall function (floor (* b count) blocks) (floor (* (1+ b) count) blocks)))
                           blocks)
                :from-end t))))

(defun fold-tasks (function join count)
  "Compute COUNT parts, numbered from 0, as tasks of *RUNNER*, which is there
(SPREAD-P), and join them along the binary tree that halves the range.  FUNCTION,
called with LOW and HIGH, returns the parts from LOW below HIGH joined along
their own part of that tree; JOIN joins two neighbours."
  (let ((ranges '()))
    (labels ((cut (low high depth)
               (if (or (zerop depth) (= 1 (- high low)))
                   (push (cons low high) ranges)
                   (let ((middle (ash (+ low high) -1)))
                     (cut low middle (1- depth))
                     (cut middle high (1- depth))))))
      (cut 0 count +cut-depth+))
    (let* ((ranges (coerce (nreverse ranges) 'simple-vector))
           (parts (run-tasks *runner*
                             (lambda (i)
                               (let ((range (svref ranges i)))
                                 (funcall function (car range) (cdr range))))
                             (length ranges)))
           (next -1))
      (labels ((join-from (low high depth)
                 (if (or (zerop depth) (= 1 (- high low)))
                     (svref parts (incf next))
                     (let* ((middle (ash (+ low high) -1))
                            (left (join-from low middle (1- depth)))
                            (right (join-from middle high (1- depth))))
                       (funcall join left right)))))
        (join-from 0 count +cut-depth+)))))
