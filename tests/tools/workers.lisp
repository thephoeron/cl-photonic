;;;; tests/tools/workers.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The timing table of docs/parallel.md, in Markdown: the library's long
;;;; loops with several numbers of workers.  From the repository root, on SBCL
;;;; with Quicklisp installed:
;;;;   sbcl --non-interactive --no-userinit --load tests/tools/workers.lisp
;;;; and on another Lisp, load this file.
;;;;
;;;; Every result is compared bit for bit with that of one thread, and the
;;;; tool exits 1 when one differs.  The times are only for information: the
;;;; fastest of three calls, wall clock, threads already started.  Nothing
;;;; judges them, since they depend on the machine and on what else it does.
;;;;
;;;; The environment variable CL_PHOTONIC_WORKERS gives the numbers of workers,
;;;; separated by spaces, "2 4" when it isn't set, and CL_PHOTONIC_SMALLER a
;;;; number of photons or modes to take off each size, for a slower Lisp.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))
(push (uiop:getcwd) asdf:*central-registry*)
(ql:quickload '("cl-photonic/parallel" "cl-photonic/tests") :silent t)

(defpackage #:cl-photonic/worker-times
  (:use #:cl #:cl-photonic #:cl-photonic/parallel)
  (:import-from #:cl-photonic/tests #:first-photons #:same-bits-p))
(in-package #:cl-photonic/worker-times)

(defun numbers (text)
  "The integers written in TEXT, separated by spaces."
  (loop for word in (uiop:split-string text)
        when (plusp (length word)) collect (parse-integer word)))

(defparameter *counts* (numbers (or (uiop:getenv "CL_PHOTONIC_WORKERS") "2 4"))
  "The numbers of workers to time.")

(defparameter *smaller* (or (first (numbers (or (uiop:getenv "CL_PHOTONIC_SMALLER") "0"))) 0)
  "What to take off every size.")

(defun seconds (function)
  "The fewest seconds of wall-clock time that three calls of FUNCTION take, and
its value."
  (let ((value nil))
    (values (loop repeat 3
                  minimize (let ((start (get-internal-real-time)))
                             (setf value (funcall function))
                             (/ (- (get-internal-real-time) start) (float internal-time-units-per-second 1d0))))
            value)))

(defun sized (size)
  "SIZE, less *SMALLER*."
  (- size *smaller*))

(defun jobs ()
  "The loops to time, as lists of a name and a function that does the same
computation every time."
  (let* ((photons (sized 25)) (differing (sized 13)) (sampled (sized 21)) (few (sized 11))
         (indices (* 2 (sized 13))) (clicks (sized 13)) (modes (sized 20))
         (stream (make-random-stream 1))
         (u (random-unitary photons :random-state (substream stream 1)))
         (v (random-unitary (* 2 differing) :random-state (substream stream 2)))
         (w (random-unitary (* 2 sampled) :random-state (substream stream 3)))
         (x (random-unitary (* 2 few) :random-state (substream stream 4)))
         (a (random-unitary indices :random-state (substream stream 5)))
         (light (apply-network (squeezed-vacuum (make-list clicks :initial-element 1/2))
                               (random-unitary clicks :random-state (substream stream 6))))
         (target (random-unitary modes :random-state (substream stream 7)))
         (processor (make-processor modes :coupler-errors (random-coupler-errors
                                                           modes 1/20 :random-state (substream stream 8))))
         (pattern (first-photons differing (* 2 differing)))
         (gram (uniform-gram-matrix differing 1/2)))
    (flet ((draws () (substream stream 9)))
      (list
       (list (format nil "Permanent, ~D photons" photons)
             (lambda () (permanent u)))
       (list (format nil "One outcome, ~D photons of overlap 1/2" differing)
             (lambda () (output-probability v pattern pattern :gram gram)))
       (list (format nil "Hafnian, ~D indices" indices)
             (lambda () (hafnian a)))
       (list (format nil "Table of outcomes, ~D photons in ~D modes" (sized 7) 12)
             (lambda ()
               (output-distribution (random-unitary 12 :random-state (substream stream 10))
                                    (first-photons (sized 7) 12))))
       (list (format nil "One sample, ~D photons in ~D modes" sampled (* 2 sampled))
             (lambda () (boson-samples w (first-photons sampled (* 2 sampled)) 1 :random-state (draws))))
       (list (format nil "1000 samples, ~D photons in ~D modes" few (* 2 few))
             (lambda () (boson-samples x (first-photons few (* 2 few)) 1000 :random-state (draws))))
       (list (format nil "100 samples of clicks, ~D modes" clicks)
             (lambda () (gaussian-samples light 100 :detection :threshold :random-state (draws))))
       (list (format nil "Programming, one step, ~D modes" modes)
             (lambda () (multiple-value-list (program-unitary processor target :iterations 1))))))))

(let ((differs '()))
  (format t "~&~A ~A, ~A~2%" (lisp-implementation-type) (lisp-implementation-version) (machine-version))
  (format t "| Loop | One thread (s) |~{ ~D workers (s) | Gain |~}~%|---|---|~:*~{~*---|---|~}~%" *counts*)
  (loop for (name function) in (jobs)
        do (multiple-value-bind (alone expected) (seconds function)
             (format t "| ~A | ~,3F |" name alone)
             (dolist (count *counts*)
               (multiple-value-bind (time value) (with-workers (count) (seconds function))
                 (unless (same-bits-p expected value) (push (cons name count) differs))
                 (format t " ~,3F | ~,1F |" time (/ alone (max time 1d-9)))
                 (finish-output)))
             (terpri)))
  (format t "~&~:[SAME-BITS~;DIFFERENT-BITS: ~:*~S~]~%" (reverse differs))
  (finish-output)
  (uiop:quit (if differs 1 0)))
