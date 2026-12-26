;;;; tests/comparisons.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; The model against three published experiments, two with heralded photons and
;;; heralded states and one with a delay loop, and a qubit rotated by measurement
;;; alone.  docs/heralded-experiments.md and docs/time-bins.md tell the same
;;; comparisons in words.  Nothing here
;;; is fitted: the figures that go in are of the sources, those that come out of
;;; the states.
;;;
;;;   S. Chen et al., Phys. Rev. Lett. 132, 130603 (2024): a heralded GHZ state of
;;;   three qubits, from a quantum dot and QuiX's 12-mode chip.
;;;   PsiQuantum team, Nature 641, 876 (2025): interference and fusion of photons
;;;   heralded by pairs.

;;; ------------------------------------------------------------------
;;; PsiQuantum: interference and fusion

(defun fused-network ()
  "The network of the fusion experiment: two photons, in the modes 0 and 2, make
the qubits |+> and |->, whose second modes then change places.  Runs with one
photon in each qubit hold the Bell state PHI-."
  (matrix* (permutation-matrix '(0 3 2 1))
           (embed-unitary (matrix* (cm '(-1 0) '(0 1)) (measurement-network :x)) '(2 3) 4)
           (embed-unitary (measurement-network :x) '(0 1) 4)))

(deftest fused-pairs-against-the-experiment (:suite comparisons :claim "With PsiQuantum's published purity and heralded g2 the model gives a visibility of 0.991 where 0.9950 +- 0.0025 was measured, and a fused Bell state of fidelity 0.9949, or 0.9935 with extra photons unlike the main ones, where 0.9922 +- 0.0012 was; without extra photons the fidelity is (1 + M) / 2 for the overlap M")
  (let ((source (psiquantum-pair-source)))
    (flet ((fidelity (light) (values (stabilizer-fidelity (fused-network) light '((0 1) (2 3)) (bell-stabilizers :phi-))))
           (light (&rest options) (apply #'heralded-source 4 '(0 2) source options)))
      (expect (< (abs (- (source-visibility (light)) 0.9914d0)) 5d-5) "the visibility")
      (expect (< (abs (- (fidelity (light)) 0.9949d0)) 5d-5) "extra photons like the main one")
      (expect (< (abs (- (fidelity (light :extra-photon :distinguishable)) 0.9935d0)) 5d-5) "and unlike it")
      (expect (< (abs (- (fidelity (make-photon-source 4 '(0 2) :overlap 0.995d0)) 0.9975d0)) 1d-12) "(1 + M) / 2")
      (expect (< (abs (- (fidelity '(1 0 1 0)) 1)) 1d-12) "ideal photons"))))

;;; ------------------------------------------------------------------
;;; A heralded GHZ state on QuiX's chip

(defun ghz-light (overlap &key (g2 0.026d0) (mean 0.1d0))
  "Six pulses of a quantum dot for the ten modes of the GHZ generator."
  (make-photon-source 10 '(0 1 2 3 4 5) :mean-photons mean :g2 g2 :overlap overlap))

(defun misset (network size random-state)
  "NETWORK and then a random unitary near the identity: the closest one, by QR,
to the identity plus SIZE times a random antihermitian matrix."
  (let* ((n (array-dimension network 0)) (error (identity-matrix n)) (u (random-unitary n :random-state random-state)))
    (dotimes (i n)
      (dotimes (j n)
        (incf (aref error i j) (* size (- (aref u i j) (conjugate (aref u j i)))))))
    (matrix* (nth-value 0 (qr-decomposition error)) network)))

(deftest heralded-ghz-against-the-experiment (:suite comparisons :claim "With the source figures of the GHZ experiment, g2 0.026 and an indistinguishability of 0.871, the model gives a heralded fidelity of 0.70 when that is the overlap and 0.76 when it is a raw visibility, far above the 0.573 +- 0.024 measured; a chip whose settings are off by a random unitary, at an amplitude fidelity near 0.98, would bring the first to about the measured value")
  (let* ((generator (find-state-generator :ghz-ten-mode)) (network (state-generator-network generator)))
    (flet ((fidelity (light &rest options) (values (apply #'generator-fidelity generator light options))))
      (expect (< (abs (- (fidelity (ghz-light 0.871d0)) 0.696d0)) 5d-3) "taken as the overlap")
      (expect (< (abs (- (fidelity (ghz-light (overlap-from-visibility 0.871d0 0.026d0))) 0.758d0)) 5d-3) "taken as a raw visibility")
      (let* ((stream (make-random-stream 3))
             (chips (loop repeat 6 collect (misset network 0.18d0 stream)))
             (amplitude (/ (reduce #'+ (mapcar (lambda (u) (amplitude-fidelity network u)) chips)) 6))
             (mean (/ (reduce #'+ (mapcar (lambda (u) (fidelity (ghz-light 0.871d0) :network u)) chips)) 6)))
        (expect (< 0.975 amplitude 0.99) (format nil "an amplitude fidelity of ~,4F" amplitude))
        (expect (< 0.52 mean 0.63) (format nil "a fidelity of ~,3F" mean))))))

;;; ------------------------------------------------------------------
;;; A rotation done by measurement
;;;
;;; A GHZ state is a line of three qubits, a cluster state, but for a Hadamard
;;; gate on each end.  Reading its first qubit along the angle a and its second
;;; along b leaves the third in the state J(-b) J(-a) |+>, J(x) being a phase
;;; shift x and then a Hadamard gate, up to an X and a Z that the two readings
;;; decide, as they decide the sign of b (R. Raussendorf and H. J. Briegel, Phys.
;;; Rev. Lett. 86, 5188, 2001, whose text was not read; the signs are worked out in
;;; docs/heralded-experiments.md).

(defun rail-phase (angle)
  "The 2 x 2 network that shifts the phase of a qubit's second mode by ANGLE."
  (cm '(1 0) (list 0 (cis (coerce angle 'double-float)))))

(defun rotated-readout (a b)
  "The network that sends J(-B) J(-A) |+> to the first of a qubit's modes."
  (let* ((h (measurement-network :x))
         (made (matrix* h (rail-phase (- b)) h (rail-phase (- a)) h)))
    ;; H puts |0> into |+>, so MADE prepares the state from |0>
    (adjoint made)))

(defun one-way-steps (a b &key (feed-forward t))
  "Steps for the ten-mode GHZ generator that rotate a qubit by the angles A and B
and check it: the last qubit shows 0 when it is as it should be.  The heralds are
the modes 6 to 9.  Without FEED-FORWARD the same networks are set whatever is
read, as if every herald were (1 1 1 0) and every qubit showed 0."
  (let ((h (measurement-network :x)))
    (labels ((sign (record) (if (equal (subseq record 0 4) '(1 1 0 1)) 1 0))
             (bit-read (record qubit) (min 1 (nth (+ 5 (* 2 qubit)) record)))
             (deciding (function)
               (if feed-forward
                   function
                   (lambda (record) (funcall function (subseq '(1 1 1 0 1 0 1 0) 0 (length record)))))))
      (list (list :read '(6 7 8 9) :to '(0 1)
                  :network (deciding (lambda (record)
                                       (matrix* (measurement-network a) h (rail-phase (* pi (sign record)))))))
            (list :read '(0 1) :to '(2 3)
                  :network (deciding (lambda (record)
                                       (measurement-network (if (= 1 (bit-read record 0)) (- b) b)))))
            (list :read '(2 3) :to '(4 5)
                  :network (deciding (lambda (record)
                                       (matrix* (rotated-readout a b)
                                                (rail-phase (* pi (bit-read record 0)))
                                                (if (= 1 (bit-read record 1)) (cm '(0 1) '(1 0)) (identity-matrix 2))
                                                h))))))))

(defun heralded-run-p (pattern)
  "True when PATTERN, of the generator's ten modes and any after them, has a
herald and one photon in each qubit."
  (and (member (subseq pattern 6 10) '((1 1 1 0) (1 1 0 1)) :test #'equal)
       (loop for (first second) on (subseq pattern 0 6) by #'cddr always (= 1 (+ first second)))))

(defun one-way-success (light a b &rest options)
  "The probability that the rotated qubit shows 0 in the heralded runs of LIGHT,
and that of such a run, exactly."
  (let ((program (make-adaptive-program (state-generator-network (find-state-generator :ghz-ten-mode))
                                        (apply #'one-way-steps a b options)))
        (right 0) (all 0))
    (dolist (herald '((1 1 1 0) (1 1 0 1)))
      (dotimes (bits 8)
        (let ((p (adaptive-probability program light
                                       (append (loop for q from 2 downto 0 for bit = (ldb (byte 1 q) bits)
                                                     collect (- 1 bit) collect bit)
                                               herald))))
          (incf all p)
          (when (evenp bits) (incf right p)))))
    (values (/ right all) all)))

(deftest rotation-by-measurement (:suite comparisons :trials 6
                                    :claim "Six ideal photons, the ten-mode GHZ generator and three readings that each choose the next rotate a qubit by any two angles: the last qubit always shows 0, in the 1 run of 54 that is heralded; without feed-forward it does so about half the time over eight pairs of angles; with the photons of the GHZ experiment feed-forward gives 0.75 to 0.9")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed)) (ideal '(1 1 1 1 1 1 0 0 0 0))
           (a (* 6 (prng-float prng))) (b (* 6 (prng-float prng))))
      (multiple-value-bind (right all) (one-way-success ideal a b)
        (expect (< (abs (- right 1)) 1d-12) (format nil "~A right" right))
        (expect (< (abs (- all 1/54)) 1d-12) "1 run in 54"))
      (let ((blind (/ (loop for turn in (list 0 (/ pi 2) pi (* 3/2 pi))
                            sum (one-way-success ideal (+ a turn) (+ b turn) :feed-forward nil)
                            sum (one-way-success ideal (+ a turn) (+ b turn pi) :feed-forward nil))
                      8)))
        (expect (< (abs (- blind 1/2)) 0.2) (format nil "without feed-forward ~,3F" blind)))
      (let ((right (one-way-success (ghz-light 0.871d0 :mean 0.3d0) a b)))
        (expect (< 0.75 right 0.9) (format nil "with the experiment's photons ~,3F" right))))))

(deftest rotation-on-a-device (:suite comparisons
                                 :claim "A device with QuiX's 12 modes and control unit, but no loss, runs the rotation: with ideal photons every heralded sample is right, and with the GHZ experiment's photons, six at least in each run kept, as many are as the exact probability says, by the exact binomial test at 1e-4; its unit has 32 inputs and outputs, of which the rotation takes 8 and 6")
  (flet ((runs (light count seed)
           (let ((device (make-feed-forward-device (make-processor 12) :control (make-control-unit :inputs 8 :outputs 6))))
             (program-device device (embed-unitary (state-generator-network (find-state-generator :ghz-ten-mode))
                                                   '(0 1 2 3 4 5 6 7 8 9) 12)
                             :iterations 0)
             (program-feed-forward device (one-way-steps 0.7d0 1.9d0))
             (inject device light)
             (loop for record in (detect device count :random-state (make-random-stream seed))
                   for pattern = (sample-record-pattern record)
                   when (heralded-run-p pattern)
                     collect (nth 4 pattern)))))
    (let ((right (runs '(1 1 1 1 1 1 0 0 0 0 0 0) 1200 1)))
      (expect (< 5 (length right) 50) (format nil "~D heralds in 1200 runs" (length right)))
      (expect (every #'plusp right) "every one right"))
    (flet ((light (modes) (make-photon-source modes '(0 1 2 3 4 5) :mean-photons 0.9d0 :g2 0.026d0 :overlap 0.871d0)))
      (let* ((right (runs (light 12) 2500 2))
             (n (length right)) (k (reduce #'+ right))
             (p (one-way-success (light 10) 0.7d0 1.9d0))
             (chance (lambda (i) (* (binomial n i) (expt p i) (expt (- 1 p) (- n i))))))
        (expect (> n 8) (format nil "~D heralds" n))
        (expect (> (loop for i to k sum (funcall chance i)) 1d-4) (format nil "~D of ~D right, chance ~,3F: not too few" k n p))
        (expect (> (loop for i from k to n sum (funcall chance i)) 1d-4) "not too many")))))

;;; ------------------------------------------------------------------
;;; A quantum dot's photons in one fibre loop (docs/time-bins.md)
;;;
;;;   L. Carosini et al., arXiv:2305.11157v1, the preprint of Science Advances,
;;;   doi:10.1126/sciadv.adj0993, which wasn't compared with it.

(defun dot-loop (shares)
  "The transfer matrix of the experiment's loop, one bin long, and of its detector,
with 85 % efficiency, when its switch sends the SHARES of the bins' light round.
The paper puts the loss of two splitters and a modulator each below 1 %, taken here
as 1 %, and 6 % in the fibre."
  (time-bin-matrix
   (make-time-bin-machine (1+ (length shares))
                          (list (make-delay-loop 1 (mapcar (lambda (r) (acos (sqrt (coerce r 'double-float)))) shares)
                                                 :switch-transmission 97/100 :trip-transmission 94/100))
                          :transmission 85/100)))

(defun dot-pulses (bins places overlap &optional (g2 0))
  "The dot's pulses in PLACES of BINS, as bright as its 17.1 million counts from 80
million pulses a second make it."
  (make-photon-source bins places :mean-photons (/ 171 800 85/100) :g2 g2 :overlap overlap))

(defun one-photon-patterns (bins photons)
  "The patterns of PHOTONS, at most one in each of BINS."
  (cond ((zerop bins) (if (zerop photons) '(()) '()))
        (t (append (when (plusp photons) (mapcar (lambda (p) (cons 1 p)) (one-photon-patterns (1- bins) (1- photons))))
                   (mapcar (lambda (p) (cons 0 p)) (one-photon-patterns (1- bins) photons))))))

(defun statistical-fidelity (p q)
  "The sum of sqrt(P Q) over two lists of weights, each normalised."
  (let ((a (reduce #'+ p)) (b (reduce #'+ q)))
    (loop for x in p for y in q sum (sqrt (* (/ x a) (/ y b))))))

(deftest one-loop-against-the-experiment
    (:suite comparisons
     :claim "With the figures of the one-loop experiment, an overlap of 0.942 and g2 0.0139, the model gives a two-photon visibility of 0.917 where 0.860 +- 0.001 was measured, and 0.942 without extra photons; and with 5 photons in 10 bins a fidelity to ideal photons of 0.999 where 0.939 was, but photons that don't interfere have 0.924 too, and 300 events drawn from the model about 0.95")
  (flet ((visibility (g2)
           ;; twice the coincidences over all pairs, as numbers of photons count them
           (loop for (p . x) in (source-distribution (dot-loop '(1/2)) (dot-pulses 2 '(0 1) 0.9421d0 g2))
                 sum (* x (loop for n in p sum (* n (1- n)))) into same
                 sum (* 2 x (reduce #'* p)) into cross
                 finally (return (- 1 (/ (* 2 cross) (+ cross same)))))))
    (expect (< (abs (- (visibility 0.0139d0) 0.9165d0)) 5d-5))
    (expect (< (abs (- (visibility 0) 0.9423d0)) 5d-5)))
  (let* ((transfer (dot-loop '(0.5 0.6 0.7 0.8 0.8 0.8 0.7 0.5 0.4))) (places '(1 3 5 7 9))
         (patterns (one-photon-patterns 10 5)) (input (loop for i below 10 collect (if (member i places) 1 0)))
         (ideal (mapcar (lambda (p) (lossy-output-probability transfer input p)) patterns))
         (model (mapcar (lambda (p) (source-probability transfer (dot-pulses 10 places 0.9421d0) p)) patterns))
         (apart (mapcar (lambda (p) (source-probability transfer (dot-pulses 10 places 0) p)) patterns))
         (prng (make-prng 5)) (counts (make-array (length patterns) :initial-element 0)))
    (expect-equal 252 (length patterns))
    (expect (< (abs (- (statistical-fidelity ideal model) 0.9989d0)) 5d-5))
    (expect (< (abs (- (statistical-fidelity ideal apart) 0.9243d0)) 5d-5))
    (loop with total = (reduce #'+ model)
          repeat 300
          do (incf (aref counts (loop with left = (* total (prng-float prng))
                                      for x in model for i from 0
                                      do (decf left x)
                                      when (or (minusp left) (= i 251)) return i))))
    (expect (< 0.93d0 (statistical-fidelity ideal (coerce counts 'list)) 0.97d0))))
