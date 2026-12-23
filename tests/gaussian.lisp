;;;; tests/gaussian.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the Gaussian layer (ROADMAP.md, 0.3.0).  Every probability is
;;; checked by brute force in the Fock basis, with code that shares nothing
;;; with the layer's hafnians: one squeezed and displaced mode is a list of
;;; photon-number amplitudes from a recurrence, and a lossless network acts
;;; on them through the photons layer's TRANSITION-AMPLITUDE, by permanents.
;;; A lossless network keeps the photon number, so its checks are finite
;;; sums with no truncation error.  Loss and clicks do need a cut: every term
;;; left out is non-negative, so the true value lies between the partial sum
;;; and the partial sum plus the probability that more photons entered, and
;;; the tests check that interval.
;;;
;;; The helpers SEEDS, UNIFORM-FROM, CM and EXPECT-ARGUMENT-ERROR come from
;;; tests/matrices.lisp, HOSTILE-VALUES from tests/meshes.lisp, HAAR,
;;; DIAGONAL and RANDOM-CONTRACTION from tests/photons.lisp,
;;; CHI-SQUARED-TEST from tests/statistics.lisp and +SAMPLING-FAMILY-ALPHA+
;;; from tests/sampling.lisp, whose family of goodness-of-fit tests
;;; GAUSSIAN-SAMPLES-FIT joins: one trial, its two cases sharing the level.

;;; ------------------------------------------------------------------
;;; The Fock-basis reference, used only here

(defparameter *fock-cut* 150
  "How many photon numbers a single mode's amplitudes are computed to.  For
the squeezing (r <= 0.8) and displacement (|beta| <= 0.8) the tests draw,
the probability past it is below 1e-20.")

(defun flushed-amplitude (z)
  "Z, or 0 when both its parts are below 1e-100.  The references multiply
up to three amplitudes and square the products, so smaller ones would
underflow on Lisps that trap it (CLISP, ABCL); what they drop is far below
every tolerance."
  (if (and (< (abs (realpart z)) 1d-100) (< (abs (imagpart z)) 1d-100)) #C(0d0 0d0) z))

(defun mode-amplitudes (squeezing phase displacement)
  "The amplitudes psi_0 ... psi_*FOCK-CUT* of D(beta) S(xi) |0>, normalised,
from the recurrence c sqrt(n+1) psi_(n+1) = (c beta - s conj beta) psi_n +
s sqrt n psi_(n-1), c = cosh r, s = e^(i phi) sinh r, which follows from
(c a - s a+ - c beta + s conj beta) annihilating the state (docs/gaussian.md)."
  (let* ((c (cosh (coerce squeezing 'double-float)))
         (s (* (sinh (coerce squeezing 'double-float)) (cis (coerce phase 'double-float))))
         (beta (coerce displacement '(complex double-float)))
         (shift (- (* c beta) (* s (conjugate beta))))
         (psi (make-array (1+ *fock-cut*) :initial-element #C(0d0 0d0))))
    (setf (aref psi 0) #C(1d0 0d0))
    (loop for n from 0 below *fock-cut*
          do (setf (aref psi (1+ n))
                   (flushed-amplitude
                    (/ (+ (* shift (aref psi n)) (if (plusp n) (* s (sqrt (coerce n 'double-float)) (aref psi (1- n))) 0))
                       (* c (sqrt (coerce (1+ n) 'double-float)))))))
    (let ((norm (sqrt (loop for z across psi sum (expt (abs z) 2)))))
      (map 'vector (lambda (z) (flushed-amplitude (/ z norm))) psi))))

(defun input-amplitude (amplitudes input)
  "The amplitude of the Fock state INPUT in the product of the modes'
AMPLITUDES."
  (loop with product = #C(1d0 0d0)
        for n in input
        for psi in amplitudes
        do (setf product (* product (if (< n (length psi)) (aref psi n) 0)))
        finally (return product)))

(defun lossless-reference (amplitudes unitary output)
  "The probability of OUTPUT, by photon counting, when the product state of
AMPLITUDES goes through UNITARY: |sum over inputs s with as many photons of
psi(s) <OUTPUT|U|s>|^2, a finite sum."
  (let ((photons (reduce #'+ output)))
    (expt (abs (loop for input in (output-patterns (length output) photons)
                     sum (* (input-amplitude amplitudes input) (transition-amplitude unitary input output))))
          2)))

(defun photon-number-probability (amplitudes photons)
  "The probability that the product state of AMPLITUDES holds exactly PHOTONS
photons."
  (loop for input in (output-patterns (length amplitudes) photons)
        sum (expt (abs (input-amplitude amplitudes input)) 2)))

(defun lossy-reference (amplitudes transmission output most)
  "Bounds on the probability of OUTPUT when the product state of AMPLITUDES
goes through the lossy TRANSMISSION: the sum, over at most MOST photons
entering, of the probabilities through its LOSS-DILATION with every pattern
of lost photons, and that sum plus the probability that more than MOST
entered."
  (let* ((m (length output))
         (w (loss-dilation transmission))
         (kept (reduce #'+ output))
         (sum 0d0)
         (entered 0d0))
    (loop for photons from 0 to most
          do (incf entered (photon-number-probability amplitudes photons))
             (when (>= photons kept)
               (dolist (lost (output-patterns m (- photons kept)))
                 (incf sum (expt (abs (loop for input in (output-patterns m photons)
                                            sum (* (input-amplitude amplitudes input)
                                                   (transition-amplitude w (append input (make-list m :initial-element 0))
                                                                         (append output lost)))))
                                 2)))))
    (values sum (+ sum (max 0d0 (- 1 entered))))))

(defun prepared-state (squeezings phases displacements network)
  "The Gaussian state of the reference: each mode squeezed and then
displaced, then sent through NETWORK."
  (let ((state (vacuum-state (length squeezings))))
    (loop for r in squeezings for phi in phases for beta in displacements for mode from 0
          do (setf state (displace (squeeze state mode r :phase phi) mode beta)))
    (apply-network state network)))

(defun draw-preparation (prng modes)
  "Squeezings in [0, 0.8], phases in [0, 2 pi) and displacements of modulus
at most 0.8, one of each for each of MODES modes, from PRNG; a quarter of
the modes are left unsqueezed and a quarter undisplaced."
  (flet ((uniform (low high) (+ low (* (- high low) (prng-float prng)))))
    (loop repeat modes
          collect (if (zerop (prng-below prng 4)) 0d0 (uniform 0 0.8d0)) into rs
          collect (uniform 0 (* 2 pi)) into phis
          collect (if (zerop (prng-below prng 4))
                      #C(0d0 0d0)
                      (* (uniform 0 0.8d0) (cis (uniform 0 (* 2 pi)))))
            into betas
          finally (return (values rs phis betas)))))

(defun random-pattern (prng modes most)
  "A pattern of MODES modes with at most MOST photons, drawn from PRNG."
  (let ((pattern (make-list modes :initial-element 0)))
    (loop repeat (prng-below prng (1+ most))
          do (incf (nth (prng-below prng modes) pattern)))
    pattern))

(defmacro with-mixed-formula (&body body)
  "Run BODY with every state treated as mixed, so that probabilities use the
loop hafnian of twice as many indices."
  `(let ((cl-photonic/gaussian::*purity-tolerance* -1d0)) ,@body))

;;; ------------------------------------------------------------------
;;; Known answers

(deftest gaussian-known (:suite gaussian :claim "Squeezed vacuum, coherent and thermal states, one squeezed and displaced mode and one squeezed mode through loss give their closed-form photon-number probabilities and mean photon numbers")
  (let* ((r 0.6d0) (s (squeezed-vacuum (list r))))
    (expect (< (abs (- (gaussian-probability s '(0)) (/ (cosh r)))) 1d-14) "squeezed vacuum: P(0) = 1/cosh r")
    (expect (< (abs (- (gaussian-probability s '(2)) (/ (expt (tanh r) 2) 2 (cosh r)))) 1d-14) "P(2) = tanh^2 r / 2 cosh r")
    (expect-equal 0d0 (gaussian-probability s '(1)) :description "no odd photon numbers")
    (expect (< (abs (- (mean-photon-number s) (expt (sinh r) 2))) 1d-14) "sinh^2 r photons")
    (expect (gaussian-pure-p s) "pure"))
  (let* ((beta #C(0.7d0 0.3d0)) (n (expt (abs beta) 2)) (s (displace (vacuum-state 1) 0 beta)))
    (dotimes (k 6)
      (expect (< (abs (- (gaussian-probability s (list k)) (* (exp (- n)) (/ (expt n k) (factorial k))))) 1d-14)
              (format nil "coherent: Poisson at ~D" k))))
  (let ((s (thermal-state '(4/5))))
    (dotimes (k 6)
      (expect (< (abs (- (gaussian-probability s (list k)) (/ (expt 4/5 k) (expt 9/5 (1+ k))))) 1d-14)
              (format nil "thermal: geometric at ~D" k)))
    (expect (not (gaussian-pure-p s)) "a thermal state is mixed"))
  ;; beta real, t = tanh r: P(1)/P(0) = beta^2 (1-t)^2, P(2)/P(0) = (t + beta^2 (1-t)^2)^2 / 2.
  (let* ((r 0.4d0) (b 0.5d0) (tt (tanh r)) (s (displace (squeezed-vacuum (list r)) 0 b))
         (p0 (gaussian-probability s '(0))))
    (expect (< (abs (- (/ (gaussian-probability s '(1)) p0) (* b b (expt (- 1 tt) 2)))) 1d-13) "P(1)/P(0)")
    (expect (< (abs (- (/ (gaussian-probability s '(2)) p0) (/ (expt (+ tt (* b b (expt (- 1 tt) 2))) 2) 2))) 1d-13) "P(2)/P(0)"))
  (let* ((r 0.7d0) (eta 0.6d0)
         (s (apply-network (squeezed-vacuum (list r)) (cm (list (sqrt eta))))))
    (expect (< (abs (- (gaussian-probability s '(0)) (/ (sqrt (+ 1 (* eta (- 2 eta) (expt (sinh r) 2))))))) 1d-14)
            "loss: P(0) = (1 + eta (2 - eta) sinh^2 r)^(-1/2)")
    (expect (not (gaussian-pure-p s)) "loss makes it mixed")
    (expect (< (abs (- (mean-photon-number s) (* eta (expt (sinh r) 2)))) 1d-14) "loss scales the photons by eta"))
  (expect-equal 1d0 (gaussian-probability (vacuum-state 3) '(0 0 0)))
  (expect-equal 0d0 (gaussian-probability (vacuum-state 3) '(0 1 0)))
  (expect-equal 1d0 (gaussian-probability (vacuum-state 0) '()) :description "no modes"))

;;; ------------------------------------------------------------------
;;; Photon counting against the Fock basis

(deftest pure-probabilities-match-the-fock-basis
    (:suite gaussian :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For squeezed and displaced modes through a Haar-random network of 1 to 3 modes, every pattern of up to 5 photons has the probability of the finite Fock-basis sum, within 1e-12 plus 1e-9 of it, by the pure formula and by the mixed one")
  (with-factors ((m (integers 1 3)) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (multiple-value-bind (rs phis betas) (draw-preparation prng m)
        (let* ((u (haar (prng-below prng (expt 2 40)) m))
               (state (prepared-state rs phis betas u))
               (pattern (random-pattern prng m 5))
               (reference (lossless-reference (mapcar #'mode-amplitudes rs phis betas) u pattern))
               (tolerance (+ 1d-12 (* 1d-9 reference))))
          (expect (gaussian-pure-p state) "the state is pure")
          (let ((pure (gaussian-probability state pattern))
                (mixed (with-mixed-formula (gaussian-probability state pattern))))
            (observe :reference reference)
            (expect (<= (abs (- pure reference)) tolerance) (format nil "~S: pure ~A, reference ~A" pattern pure reference))
            (expect (<= (abs (- mixed reference)) tolerance) (format nil "~S: mixed ~A, reference ~A" pattern mixed reference))))))))

(deftest lossy-probabilities-lie-in-the-fock-bounds
    (:suite gaussian :trials 100 :evidence (:max-failure-rate 1/30)
     :claim "For squeezed (r <= 0.8) and displaced modes through a random lossy network of 1 or 2 modes, every pattern of up to 3 photons has a probability between the Fock-basis sum over at most 10 entering photons and that sum plus the probability that more entered, each within 1e-12")
  (with-factors ((m (integers 1 2)) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (multiple-value-bind (rs phis betas) (draw-preparation prng m)
        (let* ((transmission (random-contraction prng m))
               (state (prepared-state rs phis betas transmission))
               (pattern (random-pattern prng m 3))
               (value (gaussian-probability state pattern)))
          (multiple-value-bind (low high) (lossy-reference (mapcar #'mode-amplitudes rs phis betas) transmission pattern 10)
            (observe :gap (- high low))
            (expect (<= (- low 1d-12) value (+ high 1d-12))
                    (format nil "~S: ~A, not in [~A, ~A]" pattern value low high))))))))

(deftest thermal-probabilities-match-the-fock-basis
    (:suite gaussian :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Thermal modes of mean 0 to 1.5 photons through a Haar-random network of 1 to 3 modes give every pattern of up to 5 photons the probability of the finite sum over Fock inputs, within 1e-12 plus 1e-9 of it")
  (with-factors ((m (integers 1 3)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (means (loop repeat m collect (* 1.5d0 (prng-float prng))))
           (u (haar (prng-below prng (expt 2 40)) m))
           (state (apply-network (thermal-state means) u))
           (pattern (random-pattern prng m 5))
           (photons (reduce #'+ pattern))
           (reference (loop for input in (output-patterns m photons)
                            sum (* (loop with p = 1d0
                                         for k in input for n in means
                                         do (setf p (* p (/ (expt n k) (expt (+ 1 n) (1+ k)))))
                                         finally (return p))
                                   (expt (abs (transition-amplitude u input pattern)) 2))))
           (value (gaussian-probability state pattern)))
      (expect (<= (abs (- value reference)) (+ 1d-12 (* 1d-9 reference)))
              (format nil "~S: ~A, reference ~A" pattern value reference)))))

;;; ------------------------------------------------------------------
;;; Threshold detection

(deftest click-probabilities-lie-in-the-fock-bounds
    (:suite gaussian :trials 100 :evidence (:max-failure-rate 1/30)
     :claim "For squeezed (r <= 0.8) and displaced modes through a Haar-random network of 1 to 3 modes, each click pattern's probability lies between the Fock-basis sum over the patterns of at most 8 photons that give those clicks and that sum plus the probability of more than 8 photons, allowing the bound returned with it")
  (with-factors ((m (integers 1 3)) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (multiple-value-bind (rs phis betas) (draw-preparation prng m)
        (let* ((u (haar (prng-below prng (expt 2 40)) m))
               (amplitudes (mapcar #'mode-amplitudes rs phis betas))
               (state (prepared-state rs phis betas u))
               (clicks (loop repeat m collect (prng-below prng 2)))
               (low (loop for photons from 0 to 8
                          sum (loop for pattern in (output-patterns m photons)
                                    when (equal (mapcar (lambda (n) (min n 1)) pattern) clicks)
                                      sum (lossless-reference amplitudes u pattern))))
               (tail (max 0d0 (- 1 (loop for photons from 0 to 8 sum (photon-number-probability amplitudes photons))))))
          (multiple-value-bind (value bound) (gaussian-probability state clicks :detection :threshold)
            (observe :bound bound)
            (expect (<= (- low bound 1d-12) value (+ low tail bound 1d-12))
                    (format nil "~S: ~A, not in [~A, ~A] with bound ~A" clicks value low (+ low tail) bound))))))))

(deftest click-distribution-sums-photon-counts
    (:suite gaussian :trials 60
     :claim "On random lossy states of 1 to 3 modes, the click distribution lists the 2^M patterns, sums to 1 within its bound, and gives each pattern the sum of the photon-counting probabilities that click alike, to within the probability those leave out past 4 photons")
  (with-factors ((m (integers 1 3)) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (multiple-value-bind (rs phis betas) (draw-preparation prng m)
        (let ((state (prepared-state (mapcar (lambda (r) (* r 0.5d0)) rs) phis
                                     (mapcar (lambda (b) (* b 0.5d0)) betas) (random-contraction prng m))))
          (multiple-value-bind (clicks bound) (gaussian-distribution state :detection :threshold)
            (multiple-value-bind (counts left) (gaussian-distribution state :photons 4)
              (expect-equal (expt 2 m) (length clicks))
              (expect (<= (abs (- 1 (reduce #'+ clicks :key #'cdr))) (+ bound 1d-12)) "sums to 1")
              (dolist (entry clicks)
                (let ((sum (loop for (pattern . p) in counts
                                 when (equal (mapcar (lambda (n) (min n 1)) pattern) (car entry)) sum p)))
                  (expect (<= (- sum bound 1d-12) (cdr entry) (+ sum left bound 1d-12))
                          (format nil "~S: ~A against ~A + ~A" (car entry) (cdr entry) sum left)))))))))))

;;; ------------------------------------------------------------------
;;; The operations

(defun same-state-p (a b tolerance)
  "True when the Gaussian states A and B have the same moments within
TOLERANCE."
  (and (= (gaussian-modes a) (gaussian-modes b))
       (every (lambda (x y) (<= (abs (- x y)) tolerance)) (gaussian-mean a) (gaussian-mean b))
       (loop for (x y) in (list (list (gaussian-number-matrix a) (gaussian-number-matrix b))
                                (list (gaussian-pair-matrix a) (gaussian-pair-matrix b)))
             always (dotimes (i (array-total-size x) t)
                      (unless (<= (abs (- (row-major-aref x i) (row-major-aref y i))) tolerance)
                        (return nil))))))

(deftest gaussian-operations
    (:suite gaussian :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "On random mixed states of 1 to 4 modes: a unitary keeps the photon number and two networks compose as their product, uniform loss eta scales it by eta, displacing by beta and then -beta changes nothing, squeezing by r and then -r changes nothing, and the identity changes nothing, each within 1e-12")
  (with-factors ((m (integers 1 4)) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (multiple-value-bind (rs phis betas) (draw-preparation prng m)
        (let* ((state (apply-network (prepared-state rs phis betas (haar (prng-below prng (expt 2 40)) m))
                                     (random-contraction prng m)))
               (u (haar (prng-below prng (expt 2 40)) m))
               (v (haar (prng-below prng (expt 2 40)) m))
               (eta (prng-float prng))
               (mode (prng-below prng m))
               (beta (complex (- (prng-float prng) 0.5d0) (- (prng-float prng) 0.5d0)))
               (r (prng-float prng))
               (photons (mean-photon-number state)))
          (expect (< (abs (- (mean-photon-number (apply-network state u)) photons)) 1d-12) "a unitary keeps the photons")
          (expect (same-state-p (apply-network (apply-network state u) v) (apply-network state (matrix* v u)) 1d-12) "networks compose")
          (expect (< (abs (- (mean-photon-number (apply-network state (diagonal (make-list m :initial-element (sqrt eta)))))
                             (* eta photons)))
                     1d-12)
                  "uniform loss")
          (expect (same-state-p (displace (displace state mode beta) mode (- beta)) state 1d-12) "displacements cancel")
          (expect (same-state-p (squeeze (squeeze state mode r :phase 0.3) mode (- r) :phase 0.3) state 1d-12) "squeezes cancel")
          (expect (same-state-p (apply-network state (identity-matrix m)) state 0d0) "the identity"))))))

(deftest gaussian-states-checked (:suite gaussian :claim "MAKE-GAUSSIAN-STATE takes physical moments and refuses a non-Hermitian N, a non-symmetric K, unphysical moments and parts of the wrong size; the readers return fresh copies")
  (let ((s (make-gaussian-state 2 :mean '(1 #C(0 1)) :number-matrix (cm '(0.5 0) '(0 0.25)))))
    (expect (gaussian-state-p s))
    (expect (not (gaussian-state-p '(1 2))))
    (expect-equal 2 (gaussian-modes s))
    (expect (< (abs (- (mean-photon-number s) 2.75d0)) 1d-15) "0.5 + 0.25 + 1 + 1")
    (let ((mean (gaussian-mean s)) (n (gaussian-number-matrix s)))
      (setf (aref mean 0) #C(9d0 0d0) (aref n 0 0) #C(9d0 0d0))
      (expect (= 1 (aref (gaussian-mean s) 0)) "the mean is a copy")
      (expect (= 0.5d0 (aref (gaussian-number-matrix s) 0 0)) "N is a copy")))
  (expect (gaussian-state-p (make-gaussian-state 1 :pair-matrix (cm '(0.5)) :number-matrix (cm '(0.25))))
          "|K|^2 = N (N + 1): squeezed vacuum's moments")
  ;; Moments of no state are reported against NUMBER-MATRIX, which sets the
  ;; bound on |K|.
  (expect-argument-error (number-matrix make-gaussian-state) (make-gaussian-state 1 :pair-matrix (cm '(0.5))))
  (expect-argument-error (number-matrix make-gaussian-state) (make-gaussian-state 1 :number-matrix (cm '(-0.1))))
  (expect-argument-error (number-matrix make-gaussian-state) (make-gaussian-state 2 :number-matrix (cm '(1 1) '(0 1))))
  (expect-argument-error (pair-matrix make-gaussian-state) (make-gaussian-state 2 :pair-matrix (cm '(0 0.1) '(0 0))))
  (expect-argument-error (number-matrix make-gaussian-state) (make-gaussian-state 2 :number-matrix (cm '(1))))
  (expect-argument-error (mean make-gaussian-state) (make-gaussian-state 2 :mean '(1)))
  (expect-argument-error (modes make-gaussian-state) (make-gaussian-state -1))
  (expect-argument-error (photons thermal-state) (thermal-state '(-1)))
  (expect-argument-error (phases squeezed-vacuum) (squeezed-vacuum '(1 2) :phases '(0)))
  (expect-argument-error (mode squeeze) (squeeze (vacuum-state 2) 2 0.5))
  (expect-argument-error (mode displace) (displace (vacuum-state 2) -1 0.5))
  (expect-argument-error (transmission apply-network) (apply-network (vacuum-state 2) (cm '(1.1 0) '(0 1))))
  (expect-argument-error (transmission apply-network) (apply-network (vacuum-state 2) (identity-matrix 3)))
  (expect-argument-error (modes gaussian-marginal) (gaussian-marginal (vacuum-state 2) '(0 0)))
  (expect-equal 1 (gaussian-modes (gaussian-marginal (thermal-state '(1 2)) '(1))))
  (expect (= 2 (mean-photon-number (gaussian-marginal (thermal-state '(1 2)) '(1)))) "the marginal keeps its mode's photons"))

;;; ------------------------------------------------------------------
;;; Quadratures

(deftest quadratures-known (:suite gaussian :claim "The vacuum's quadrature covariance is the identity, a squeezed mode's is diag(e^2r, e^-2r) at phase 0, a coherent state's means are sqrt 2 times the parts of beta, and moments that break the uncertainty principle are refused")
  (let ((sigma (quadrature-covariance (vacuum-state 2))))
    (dotimes (i 4)
      (dotimes (j 4)
        (expect (= (aref sigma i j) (if (= i j) 1 0)) "the identity"))))
  (let ((sigma (quadrature-covariance (squeezed-vacuum '(0.5)))))
    (expect (< (abs (- (aref sigma 0 0) (exp 1d0))) 1d-14) "q spreads by e^r: variance e^2r")
    (expect (< (abs (- (aref sigma 1 1) (exp -1d0))) 1d-14) "p narrows")
    (expect (< (abs (aref sigma 0 1)) 1d-15)))
  (let ((means (quadrature-means (displace (vacuum-state 1) 0 #C(0.3d0 -0.4d0)))))
    (expect (< (abs (- (aref means 0) (* (sqrt 2d0) 0.3d0))) 1d-15))
    (expect (< (abs (- (aref means 1) (* (sqrt 2d0) -0.4d0))) 1d-15)))
  (let ((below (make-array '(2 2) :initial-contents '((0.5 0) (0 0.5)))))
    (expect-argument-error (covariance gaussian-from-quadratures) (gaussian-from-quadratures '(0 0) below)))
  (expect-argument-error (covariance gaussian-from-quadratures)
                         (gaussian-from-quadratures '(0 0) (make-array '(2 2) :initial-contents '((1 0.5) (0 1)))))
  (expect-argument-error (means gaussian-from-quadratures) (gaussian-from-quadratures '(0) (make-array '(1 1) :initial-element 1))))

(deftest quadratures-round-trip
    (:suite gaussian :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Random mixed states of 1 to 4 modes come back from their quadrature means and covariance within 1e-12, and the covariance is symmetric and has det >= 1 for one mode")
  (with-factors ((m (integers 1 4)) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (multiple-value-bind (rs phis betas) (draw-preparation prng m)
        (let* ((state (apply-network (prepared-state rs phis betas (haar (prng-below prng (expt 2 40)) m))
                                     (random-contraction prng m)))
               (sigma (quadrature-covariance state)))
          (dotimes (i (* 2 m))
            (dotimes (j i)
              (expect (< (abs (- (aref sigma i j) (aref sigma j i))) 1d-12) "symmetric")))
          (when (= m 1)
            (expect (>= (- (* (aref sigma 0 0) (aref sigma 1 1)) (expt (aref sigma 0 1) 2)) (- 1 1d-12))
                    "the uncertainty principle"))
          (expect (same-state-p (gaussian-from-quadratures (quadrature-means state) sigma) state 1d-12) "round trip"))))))

;;; ------------------------------------------------------------------
;;; Sampling

(defun check-gaussian-chi-squared (label samples distribution)
  "Pearson's test of SAMPLES against DISTRIBUTION at half the family-wise
level +SAMPLING-FAMILY-ALPHA+."
  (multiple-value-bind (p statistic df) (chi-squared-test samples distribution)
    (observe label p)
    (expect (>= p (/ +sampling-family-alpha+ 2))
            (format nil "~A: chi-squared ~,3F on ~D degrees of freedom, p ~,3E" label statistic df p))))

(deftest gaussian-samples-fit
    (:suite gaussian :trials 1
     :claim "4000 samples of a lossy two-mode state with squeezing (r = 0.4 and 0.25) and displacement fit its photon-counting distribution, and 4000 click samples its click distribution, each by Pearson's test at half the family-wise level of the goodness-of-fit tests")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (state (prepared-state '(0.4d0 0.25d0) '(0d0 1d0) '(#C(0.3d0 0.1d0) 0d0) (random-contraction prng 2)))
           (uniform (uniform-from (prng-below prng (expt 2 40)))))
      ;; Samples past the cap of 7 photons share one bin, of the probability
      ;; the cap leaves out.  About once in a thousand runs one sample passes
      ;; the default limit of 13 photons from lossy light, so it is raised to
      ;; 20: without that sample the rest wouldn't fit.
      (multiple-value-bind (counts left) (gaussian-distribution state :photons 7)
        (expect (< left 1d-3) "the photon cap leaves little out")
        (check-gaussian-chi-squared :counts
                                    (mapcar (lambda (s) (if (> (reduce #'+ s) 7) :beyond s))
                                            (let ((*hafnian-limit* 40))
                                              (gaussian-samples state 4000 :uniform uniform)))
                                    (append counts (list (cons :beyond left)))))
      (check-gaussian-chi-squared :clicks (gaussian-samples state 4000 :detection :threshold :uniform uniform)
                                  (gaussian-distribution state :detection :threshold)))))

(deftest gaussian-samples-replay (:suite gaussian :claim "The same uniform sequence gives the same samples, and samples have the state's modes, 0s and 1s for clicks")
  (let ((state (apply-network (squeezed-vacuum '(0.6 0.6 0)) (haar 3 3))))
    (dolist (detection '(:number-resolving :threshold))
      (let ((a (gaussian-samples state 20 :detection detection :uniform (uniform-from 5)))
            (b (gaussian-samples state 20 :detection detection :uniform (uniform-from 5))))
        (expect-equal a b)
        (expect (every (lambda (s) (= 3 (length s))) a))
        (when (eq detection :threshold)
          (expect (every (lambda (s) (every (lambda (n) (<= n 1)) s)) a)))))
    (expect-equal '() (gaussian-samples state 0))))

(deftest click-samples-in-turn
    (:suite gaussian :trials 20
     :claim "Samples of clicks, which go through the modes together, are the ones drawn one after another from the same uniform numbers, a number a mode: bit for bit the same decisions, in the same order")
  (with-factors ((seed (seeds)) (modes (integers 1 5)) (count (integers 1 12)))
    (let* ((prng (make-prng seed)) (numbers (prng-below prng (expt 2 40))) (drawn 0)
           (state (prepared-state (loop repeat modes collect (/ (prng-below prng 10) 10d0))
                                  (make-list modes :initial-element 0d0) (make-list modes :initial-element #C(0.3d0 0.1d0))
                                  (random-contraction prng modes)))
           (together (uniform-from numbers)) (alone (uniform-from numbers)))
      (expect-equal (loop repeat count append (gaussian-samples state 1 :detection :threshold :uniform alone))
                    (gaussian-samples state count :detection :threshold
                                                  :uniform (lambda () (incf drawn) (funcall together))))
      (expect-equal (* modes count) drawn :description "numbers drawn"))))

;;; ------------------------------------------------------------------
;;; Limits and hostile arguments

(deftest gaussian-photon-limit (:suite gaussian :claim "Past *HAFNIAN-LIMIT* photons from a pure state, or half as many from a mixed one, or past *HAFNIAN-LIMIT* clicks, probabilities signal PHOTON-LIMIT-EXCEEDED")
  (flet ((refusal (thunk)
           (handler-case (progn (funcall thunk) :none)
             (photon-limit-exceeded (c) (list (photon-limit-exceeded-photons c) (photon-limit-exceeded-limit c))))))
    (let ((*hafnian-limit* 4))
      (expect-equal '(5 4) (refusal (lambda () (gaussian-probability (squeezed-vacuum '(0.5)) '(5)))))
      (expect (numberp (gaussian-probability (squeezed-vacuum '(0.5)) '(4))) "4 photons from a pure state")
      (expect-equal '(3 2) (refusal (lambda () (gaussian-probability (thermal-state '(1)) '(3)))))
      (expect-equal '(5 4) (refusal (lambda () (gaussian-probability (thermal-state '(1 1 1 1 1)) '(1 1 1 1 1) :detection :threshold))))
      (expect-equal '(3 2) (refusal (lambda () (gaussian-distribution (thermal-state '(1)) :photons 3)))))))

(deftest gaussian-argument-errors (:suite gaussian :claim "Probabilities, distributions and samples refuse a state, pattern, detection, count, cap, uniform source or *HAFNIAN-LIMIT* they can't use with ARGUMENT-ERROR")
  (let ((s (vacuum-state 2)))
    (expect-argument-error (state gaussian-probability) (gaussian-probability '(0 0) '(0 0)))
    (expect-argument-error (pattern gaussian-probability) (gaussian-probability s '(0)))
    (expect-argument-error (pattern gaussian-probability) (gaussian-probability s '(2 0) :detection :threshold))
    (expect-argument-error (detection gaussian-probability) (gaussian-probability s '(0 0) :detection :clicks))
    (expect-argument-error (photons gaussian-distribution) (gaussian-distribution s))
    (expect-argument-error (count gaussian-samples) (gaussian-samples s -1))
    (expect-argument-error (uniform gaussian-samples) (gaussian-samples s 1 :uniform (lambda () 1)))
    (expect-argument-error (random-state gaussian-samples) (gaussian-samples s 1 :random-state 5))
    (expect-argument-error (uniform gaussian-samples) (gaussian-samples s 1 :uniform 5))
    (expect-argument-error (uniform gaussian-samples) (gaussian-samples s 1 :uniform (lambda () :half)))
    (let ((*hafnian-limit* -1))
      (expect-argument-error (*hafnian-limit* gaussian-probability) (gaussian-probability s '(1 0)))
      (expect-argument-error (*hafnian-limit* gaussian-probability)
                             (gaussian-probability s '(1 0) :detection :threshold)))))

(deftest gaussian-numbers-beyond-range (:suite gaussian :claim "Displacements, squeezings and moments too large for a double-float are argument errors, whether or not overflow is trapped")
  (let ((s (vacuum-state 1)))
    (expect-range-error (amount displace) (x) (displace s 0 x))
    (expect-range-error (amount displace) (x) (displace s 0 (complex 0 x)))
    (expect-range-error (squeezing squeeze) (x) (squeeze s 0 x))
    (expect-range-error (mean make-gaussian-state) (x) (make-gaussian-state 1 :mean (list x)))))

(defun attenuator (transmission modes)
  "The network that keeps the amplitude TRANSMISSION of each of MODES modes."
  (let ((matrix (identity-matrix modes)))
    (dotimes (i modes matrix)
      (setf (aref matrix i i) (complex transmission 0d0)))))

(deftest gaussian-strict-float-traps (:suite gaussian :claim "With underflow, overflow, invalid and divide-by-zero trapped, two squeezed modes, one displaced, through attenuators of amplitude 1e-100, 1e-160 and 1e-200 give photon-count and click probabilities, distributions, samples and quadratures, all of next to no light; modes squeezed by r = 3 and displaced by 5 give probabilities and samples; photon counts far in the tail of slight squeezing give probabilities below 1e-30; and coherent light of amplitude 40 gives 0 for no photons, whose probability e^-1600 is below the double-float range")
  (with-strict-float-traps
    (dolist (amplitude '(1d-100 1d-160 1d-200))
      (let ((state (apply-network (displace (squeezed-vacuum '(1.5d0 0.7d0)) 0 #C(2d0 1d0)) (attenuator amplitude 2)))
            (name (format nil "amplitude ~A" amplitude)))
        (expect (close-number-p 1d0 (gaussian-probability state '(0 0)) 1d-12) name)
        (expect (<= 0d0 (gaussian-probability state '(1 0)) 1d-150) name)
        (expect (<= 0d0 (gaussian-probability state '(2 1)) 1d-150) name)
        (expect (<= 0d0 (gaussian-probability state '(1 1) :detection :threshold) 1d-12) name)
        (expect (close-number-p 1d0 (cdr (first (gaussian-distribution state :detection :threshold))) 1d-12) name)
        (expect (close-number-p 1d0 (cdr (first (gaussian-distribution state :photons 3))) 1d-12) name)
        (expect-equal '((0 0) (0 0) (0 0)) (gaussian-samples state 3 :uniform (uniform-from 1)) :description name)
        (expect-equal '((0 0) (0 0) (0 0)) (gaussian-samples state 3 :detection :threshold :uniform (uniform-from 1))
                      :description name)
        (let ((sigma (quadrature-covariance state)))
          (expect (dotimes (i 4 t)
                    (dotimes (j 4)
                      (unless (close-number-p (if (= i j) 1d0 0d0) (aref sigma i j) 1d-12) (return-from nil nil))))
                  (format nil "~A: the vacuum's covariance" name)))
        (expect (gaussian-state-p (gaussian-from-quadratures (quadrature-means state) (quadrature-covariance state)))
                name)))
    (let ((big (displace (squeezed-vacuum '(3d0 3d0)) 0 #C(5d0 0d0))))
      (expect (every (lambda (p) (<= 0d0 p 1d0))
                     (list (gaussian-probability big '(0 0)) (gaussian-probability big '(3 0))
                           (gaussian-probability big '(1 1) :detection :threshold)))
              "strong squeezing")
      (expect-equal 2 (length (gaussian-samples big 2 :detection :threshold :uniform (uniform-from 1)))))
    (let ((slight (squeezed-vacuum '(0.01d0 0.01d0))))
      (expect (<= 0d0 (gaussian-probability slight '(12 12)) 1d-30) "far tail")
      (expect (<= 0d0 (gaussian-probability (apply-network slight (attenuator 0.5d0 2)) '(6 6)) 1d-30)
              "far tail, mixed"))
    (expect-equal 0d0 (gaussian-probability (displace (vacuum-state 1) 0 40) '(0)) :description "e^-1600")))

(deftest gaussian-hostile-arguments (:suite gaussian :claim "Every operator of the Gaussian layer, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (let ((s (squeezed-vacuum '(0.3 0))))
    (dolist (x (hostile-values))
      (dolist (call (list (lambda () (make-gaussian-state 2 :mean x)) (lambda () (make-gaussian-state x))
                          (lambda () (make-gaussian-state 2 :number-matrix x)) (lambda () (vacuum-state x))
                          (lambda () (thermal-state x)) (lambda () (squeezed-vacuum x))
                          (lambda () (squeeze s x 0.1)) (lambda () (squeeze s 0 x)) (lambda () (displace s 0 x))
                          (lambda () (apply-network s x)) (lambda () (apply-network x (identity-matrix 2)))
                          (lambda () (gaussian-marginal s x)) (lambda () (mean-photon-number x))
                          (lambda () (gaussian-pure-p x)) (lambda () (quadrature-means x))
                          (lambda () (gaussian-from-quadratures x (identity-matrix 2)))
                          (lambda () (gaussian-from-quadratures '(0 0) x))
                          (lambda () (gaussian-probability s x)) (lambda () (gaussian-probability s '(0 0) :detection x))
                          (lambda () (gaussian-distribution s :photons x)) (lambda () (gaussian-samples s x))))
        (expect-equal :fine
                      (handler-case (progn (funcall call) :fine)
                        (photonic-error () :fine)
                        (error (c) (list :other-error (type-of c))))
                      :description (let ((*print-circle* t)) (format nil "with ~S" x)))))))

(deftest every-gaussian-export-is-covered (:suite gaussian :claim "Every symbol the Gaussian package exports is one this suite tests, each function has a docstring, and the layer imports only what its header says")
  (let ((named '(gaussian-state gaussian-state-p make-gaussian-state gaussian-modes gaussian-mean
                 gaussian-number-matrix gaussian-pair-matrix vacuum-state thermal-state squeezed-vacuum
                 squeeze displace apply-network gaussian-marginal mean-photon-number gaussian-pure-p
                 quadrature-means quadrature-covariance gaussian-from-quadratures
                 gaussian-probability gaussian-distribution gaussian-samples)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/gaussian))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (symbol (remove 'gaussian-state named))
      (expect (stringp (documentation symbol 'function)) (format nil "~S has a docstring" symbol)))
    (expect (stringp (documentation 'gaussian-state 'type))))
  (let ((imported (loop for s being the present-symbols of '#:cl-photonic/gaussian
                        unless (member (symbol-package s) (list (find-package '#:cl-photonic/gaussian)
                                                                (find-package '#:cl-photonic/conditions)
                                                                (find-package '#:cl-photonic/tasks)
                                                                (find-package '#:common-lisp)))
                          collect (symbol-name s))))
    (expect-equal (sort (list "COMPLEX-MATRIX-P" "*UNITARITY-TOLERANCE*" "FINITE-DOUBLE" "LOOP-HAFNIAN" "*HAFNIAN-LIMIT*"
                              "PAIRS-WORK" "PAIRS-CHUNKS"
                              "FOCK-STATE-P" "DETECTION-TYPES" "OUTPUT-PATTERNS" "SAMPLE-SOURCES")
                        #'string<)
                  (sort imported #'string<))))
