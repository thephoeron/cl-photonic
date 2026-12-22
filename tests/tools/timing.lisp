;;;; tests/tools/timing.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The timing table of docs/permanents.md (notes/BUILD-PLAN.md, F4.2): the
;;;; wall-clock time of one permanent of a Haar-random unitary, by Glynn's
;;;; and Ryser's formulas, for 10 to 28 photons (every even count to 18,
;;;; then every count), and the timing tables of docs/photons.md and
;;;; docs/sampling.md (below).
;;;; From the repository root:
;;;;   sbcl --non-interactive --no-userinit --load tests/tools/timing.lisp
;;;; It prints the table in Markdown.  Each time is the fastest of three
;;;; batches below 20 photons and of one from 20 on, a batch running the
;;;; permanent for at least 0.2 s.  Times depend on the
;;;; machine; the table says which one it ran on.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))
(push (uiop:getcwd) asdf:*central-registry*)
(asdf:load-system "cl-photonic")

(defpackage #:cl-photonic/timing (:use #:cl #:cl-photonic))
(in-package #:cl-photonic/timing)

(defun elapsed (start)
  "Seconds of wall-clock time since the internal real time START."
  (/ (- (get-internal-real-time) start) (float internal-time-units-per-second 1d0)))

(defun seconds (thunk runs)
  "The time of one call of THUNK, in seconds: the shortest of RUNS
batches, where a batch calls THUNK until at least 0.2 s have passed and
counts the time per call, since the clock may tick in milliseconds."
  (loop repeat runs
        minimize (let ((start (get-internal-real-time)) (calls 0))
                   (loop do (funcall thunk) (incf calls)
                         until (>= (elapsed start) 0.2d0))
                   (/ (elapsed start) calls))))

(format t "~&~A ~A, ~A, *PHOTON-LIMIT* ~D~2%"
        (lisp-implementation-type) (lisp-implementation-version) (machine-version) *photon-limit*)
(format t "| Photons | Glynn (s) | Ryser (s) |~%|---------|-----------|-----------|~%")
(loop for n in (append (list 10 12 14 16 18) (loop for n from 20 to 28 collect n))
      do (let* ((u (random-unitary n :random-state (sb-ext:seed-random-state n)))
                (runs (if (< n 20) 3 1))
                (*photon-limit* 62))
           (format t "| ~D | ~,5F | ~,5F |~%" n
                   (seconds (lambda () (permanent u :method :glynn)) runs)
                   (seconds (lambda () (permanent u :method :ryser)) runs))
           (finish-output)))

;;; The timing table of docs/photons.md (notes/BUILD-PLAN.md, F5.3): the
;;; wall-clock time of one OUTPUT-PROBABILITY of N partially
;;; distinguishable photons, one in each of the first N modes of a
;;; Haar-random 2N-mode unitary, to one in each of the first N, with every
;;; pairwise overlap 1/2, so that no term of the sum over the N!
;;; permutations vanishes.  For 2 to 9 photons, one batch each (10 photons
;;; take minutes).

(format t "~2&*DISTINGUISHABILITY-LIMIT* ~D~2%" *distinguishability-limit*)
(format t "| Photons | Partially distinguishable (s) |~%|---------|-------------------------------|~%")
(loop for n from 2 to 9
      do (let* ((u (random-unitary (* 2 n) :random-state (sb-ext:seed-random-state n)))
                (pattern (append (make-list n :initial-element 1) (make-list n :initial-element 0)))
                (gram (uniform-gram-matrix n 1/2))
                (*distinguishability-limit* 20))
           (format t "| ~D | ~,5F |~%" n
                   (seconds (lambda () (output-probability u pattern pattern :gram gram)) 1))
           (finish-output)))

;;; The timing table of docs/sampling.md (notes/BUILD-PLAN.md, F6.1 and F6.2):
;;; the wall-clock time of one sample by BOSON-SAMPLES, N photons in the
;;; first N modes of a Haar-random 2N-mode unitary, identical and with
;;; every pairwise overlap 1/2 (a Gram matrix of full rank, so N internal
;;; states), for 4 to 20 photons, one batch each.

(format t "~2&Sampling~2%")
(format t "| Photons | Identical (s) | Overlap 1/2 (s) |~%|---------|---------------|-----------------|~%")
(loop for n in '(4 8 12 16 20)
      do (let* ((u (random-unitary (* 2 n) :random-state (sb-ext:seed-random-state n)))
                (input (append (make-list n :initial-element 1) (make-list n :initial-element 0)))
                (gram (uniform-gram-matrix n 1/2)))
           (format t "| ~D | ~,5F | ~,5F |~%" n
                   (seconds (lambda () (boson-samples u input 1)) 1)
                   (seconds (lambda () (boson-samples u input 1 :gram gram)) 1))
           (finish-output)))

;;; The timing table of docs/hafnians.md (ROADMAP.md, 0.3.0): the wall-clock
;;; time of one LOOP-HAFNIAN of an M x M random symmetric complex matrix with
;;; entries in the unit square, by both methods, for 8 to 28 indices, one
;;; batch each.  :SIGNS stops at 24 indices, past which it takes minutes.

(format t "~2&*HAFNIAN-LIMIT* ~D~2%" *hafnian-limit*)
(format t "| Indices | Pairs (s) | Signs (s) |~%|---------|-----------|-----------|~%")
(loop for m in '(8 12 16 20 22 24 26 28)
      do (let* ((state (sb-ext:seed-random-state m))
                (a (make-complex-matrix m m))
                (*hafnian-limit* 62))
           (dotimes (i m)
             (loop for j from i below m
                   do (let ((z (complex (- (random 2d0 state) 1) (- (random 2d0 state) 1))))
                        (setf (aref a i j) z (aref a j i) z))))
           (format t "| ~D | ~,5F | ~:[–~;~:*~,5F~] |~%" m
                   (seconds (lambda () (loop-hafnian a :method :pairs)) 1)
                   (and (<= m 24) (seconds (lambda () (loop-hafnian a :method :signs)) 1)))
           (finish-output)))
