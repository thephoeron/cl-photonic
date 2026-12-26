;;;; tests/tools/timing.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The timing tables of docs/permanents.md, docs/photons.md,
;;;; docs/sampling.md, docs/hafnians.md, docs/hardware.md, docs/sources.md and
;;;; docs/time-bins.md, in Markdown, on any Lisp with Quicklisp installed.  From the repository
;;;; root, on SBCL:
;;;;   sbcl --non-interactive --no-userinit --load tests/tools/timing.lisp
;;;; and on another Lisp, load this file.
;;;;
;;;; Every input comes from a random stream (cl-photonic/streams), so each
;;;; Lisp times the same matrices.  Each time is wall-clock time for one call:
;;;; the fastest of three batches below 0.02 s and of one batch above, a batch
;;;; calling the function for at least 0.2 s.  A column stops, and shows a dash
;;;; from there on, before the size it expects to take longer than the
;;;; environment variable CL_PHOTONIC_TIMING_LIMIT says, in seconds, 30 when
;;;; it isn't set: it expects the last step's growth again.  Times depend on
;;;; the machine; the first line says which one it ran on.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))
(push (uiop:getcwd) asdf:*central-registry*)
(asdf:load-system "cl-photonic")

(defpackage #:cl-photonic/timing (:use #:cl #:cl-photonic))
(in-package #:cl-photonic/timing)

(defparameter *time-limit*
  (let ((text (uiop:getenv "CL_PHOTONIC_TIMING_LIMIT")))
    (or (and text (parse-integer text :junk-allowed t)) 30))
  "The seconds a single call may be expected to take.")

(defun elapsed (start)
  "Seconds of wall-clock time since the internal real time START."
  (/ (- (get-internal-real-time) start) (float internal-time-units-per-second 1d0)))

(defun batch (thunk)
  "The time of one call of THUNK, in seconds, from calls made until at least
0.2 s have passed, since the clock may tick in milliseconds."
  (let ((start (get-internal-real-time)) (calls 0))
    (loop do (funcall thunk) (incf calls)
          until (>= (elapsed start) 0.2d0))
    (/ (elapsed start) calls)))

(defun seconds (thunk)
  "The time of one call of THUNK, in seconds (see the header)."
  (let ((first (batch thunk)))
    (if (< first 0.02d0)
        (min first (batch thunk) (batch thunk))
        first)))

(defun table (heading size-name columns sizes thunks)
  "Print a table with a row for each of SIZES and a column for each of
COLUMNS, their names.  THUNKS, called with a size, returns a list of
functions to time, one for each column."
  (format t "~2&### ~A~2%| ~A |~{ ~A (s) |~}~%|---|~{~*---|~}~%" heading size-name columns columns)
  (let ((last (make-list (length columns)))     ; each column's last (size . time), or :STOPPED
        (before (make-list (length columns))))
    (flet ((expected (column size)
             ;; the growth per unit of size of the last two rows, at least 2 a row
             (let ((a (nth column before)) (b (nth column last)))
               (cond ((null b) 0)
                     ((null a) (* 2 (cdr b)))
                     (t (* (cdr b)
                           (max 2 (expt (/ (cdr b) (max 1d-9 (cdr a)))
                                        (/ (- size (car b)) (- (car b) (car a)))))))))))
      (dolist (size sizes)
        (when (some (lambda (l) (not (eq l :stopped))) last)
          (let ((row (funcall thunks size)))
            (format t "| ~D |" size)
            (loop for thunk in row
                  for column from 0
                  do (cond ((eq (nth column last) :stopped) (format t " - |"))
                           ((> (expected column size) *time-limit*)
                            (setf (nth column last) :stopped)
                            (format t " - |"))
                           (t (let ((time (seconds thunk)))
                                (shiftf (nth column before) (nth column last) (cons size time))
                                (format t " ~,5F |" time))))
                     (finish-output))
            (terpri)))))))

(defun first-modes (photons modes)
  "One photon in each of the first PHOTONS of MODES modes."
  (make-fock-state modes (loop for i below photons collect i)))

(defun pulses-like-belenos (pulses)
  "A source of PULSES pulses into every other mode of twice as many, with the
published figures of Belenos's, that keeps the runs of at least PULSES photons."
  (let ((belenos (quandela-source :belenos)))
    (make-photon-source (* 2 pulses) (loop for i below pulses collect (* 2 i))
                        :mean-photons (photon-source-mean-photons belenos)
                        :g2 (photon-source-g2 belenos) :overlap (photon-source-overlap belenos)
                        :fewest-photons pulses)))

(defun random-loops (bins lengths &key (kept 1))
  "A machine of BINS with emptied loops of LENGTHS at random settings, in which
the share KEPT of the light outlives each pass and each trip."
  (let ((stream (make-random-stream 5)))
    (flet ((angle () (* 2 (coerce pi 'double-float) (stream-uniform stream))))
      (make-time-bin-machine
       bins (loop for length in lengths
                  collect (make-delay-loop length (loop repeat (- bins length) collect (list (angle) (angle)))
                                           :switch-transmission kept :trip-transmission kept))))))

(format t "~&~A ~A, ~A, *PHOTON-LIMIT* ~D, *DISTINGUISHABILITY-LIMIT* ~D, *HAFNIAN-LIMIT* ~D~%"
        (lisp-implementation-type) (lisp-implementation-version) (machine-version)
        *photon-limit* *distinguishability-limit* *hafnian-limit*)

(let ((*photon-limit* 62) (*distinguishability-limit* 20) (*hafnian-limit* 62)
      (*random-state* (make-random-state nil)))
  ;; docs/permanents.md: one permanent of a Haar-random unitary
  (table "Permanents" "Photons" '("Glynn" "Ryser") '(10 12 14 16 18 20 21 22 23 24 25 26 27 28)
         (lambda (n)
           (let ((u (random-unitary n :random-state (make-random-stream n))))
             (list (lambda () (permanent u :method :glynn))
                   (lambda () (permanent u :method :ryser))))))
  ;; docs/photons.md: one OUTPUT-PROBABILITY of N photons, one in each of the
  ;; first N modes of a Haar-random unitary of 2N modes, to the same pattern,
  ;; with every pairwise overlap 1/2; and the same with 10 % loss in every
  ;; mode, to a pattern of one photon fewer
  (table "Partially distinguishable photons" "Photons" '("No loss" "One photon lost")
         '(2 4 6 7 8 9 10 11 12 13 14)
         (lambda (n)
           (let ((u (random-unitary (* 2 n) :random-state (make-random-stream n)))
                 (pattern (first-modes n (* 2 n)))
                 (gram (uniform-gram-matrix n 1/2)))
             (list (lambda () (output-probability u pattern pattern :gram gram))
                   (lambda ()
                     (uniform-loss-output-probability u pattern (first-modes (1- n) (* 2 n)) 9/10 :gram gram))))))
  ;; docs/sampling.md: one sample by BOSON-SAMPLES, N photons in the first N
  ;; modes of a Haar-random unitary of 2N modes, identical and with every
  ;; pairwise overlap 1/2, a Gram matrix of full rank, so N internal states
  (table "Sampling" "Photons" '("Identical" "Overlap 1/2") '(4 8 12 14 16 18 20 22)
         (lambda (n)
           (let ((u (random-unitary (* 2 n) :random-state (make-random-stream n)))
                 (input (first-modes n (* 2 n)))
                 (gram (uniform-gram-matrix n 1/2))
                 (stream (make-random-stream n)))
             (list (lambda () (boson-samples u input 1 :random-state stream))
                   (lambda () (boson-samples u input 1 :gram gram :random-state stream))))))
  ;; docs/hafnians.md: one LOOP-HAFNIAN of a random symmetric complex matrix
  ;; with entries in the unit square
  (table "Loop hafnians" "Indices" '("Pairs" "Signs") '(8 12 16 20 22 24 26 28)
         (lambda (m)
           (let ((stream (make-random-stream m)) (a (make-complex-matrix m m)))
             (flet ((part () (- (* 2 (stream-uniform stream)) 1)))
               (dotimes (i m)
                 (loop for j from i below m
                       do (let ((z (complex (part) (part))))
                            (setf (aref a i j) z (aref a j i) z)))))
             (list (lambda () (loop-hafnian a :method :pairs))
                   (lambda () (loop-hafnian a :method :signs))))))
  ;; docs/hardware.md: PROGRAM-UNITARY with one refinement step, for a
  ;; Haar-random unitary and coupler errors of spread 1/20
  (table "Programming a processor, one step" "Modes" '("Program") '(4 8 12 16 20)
         (lambda (n)
           (let* ((stream (make-random-stream n))
                  (u (random-unitary n :random-state stream))
                  (processor (make-processor n :coupler-errors (random-coupler-errors n 1/20 :random-state stream))))
             (list (lambda () (program-unitary processor u :iterations 1))))))
  ;; docs/sources.md: N pulses with Belenos's published figures into every
  ;; other mode of a Haar-random unitary of 2N modes, only runs with at least
  ;; N photons kept: the probability of one photon in each of the first N
  ;; modes, and one sample
  (table "Photon sources" "Photons" '("One outcome" "One sample") '(2 4 6 8 9 10 11 12 13 14 16 18 20)
         (lambda (n)
           (let ((u (random-unitary (* 2 n) :random-state (make-random-stream n)))
                 (source (pulses-like-belenos n))
                 (stream (make-random-stream n)))
             (list (lambda () (source-probability u source (first-modes n (* 2 n))))
                   (lambda () (source-samples u source 1 :random-state stream))))))
  ;; docs/time-bins.md: one sample of a photon in each bin, through loops of 1
  ;; and 2, the same with 95 % kept a pass and a trip, and loops of 1, 2 and 4;
  ;; and one of a bin squeezed by 0.2 with a photon taken away, through loops of
  ;; 1 and 2, cut as by default and by 1e-6
  (table "Delay loops" "Bins" '("Loops 1, 2" "95 % kept" "Loops 1, 2, 4" "Photon-subtracted" "Cut 1e-6")
         '(8 16 24 32 48)
         (lambda (n)
           (let ((two (random-loops n '(1 2))) (stream (make-random-stream n)))
             (flet ((sampler (machine input)
                      (lambda () (time-bin-samples machine input 1 :random-state stream)))
                    (light (cut) (make-bin-light (make-list n :initial-element '(:squeezing 0.2d0 :subtracted 1)) :cut cut)))
               (let ((photons (make-list n :initial-element 1)))
                 (list (sampler two photons)
                       (sampler (random-loops n '(1 2) :kept 0.95d0) photons)
                       (sampler (random-loops n '(1 2 4)) photons)
                       (sampler two (light 1d-10))
                       (sampler two (light 1d-6)))))))))
(format t "~&TIMING-DONE~%")
(finish-output)
(uiop:quit 0)
