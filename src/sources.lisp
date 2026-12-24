;;;; src/sources.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Pulsed single-photon sources such as quantum dots (ROADMAP.md, 0.5.0):
;;;; pulses that hold no photon, one, or now and then two, whose photons
;;;; overlap only partly; what counters behind a network report for them;
;;;; and the rule that keeps only the runs with enough photons.
;;;;
;;;; Conventions are the photons layer's.  Everything below was derived for
;;;; this library and is checked by brute force in tests/sources.lisp.
;;;;
;;;; The source.  Each pulse holds its main photon with probability a and,
;;;; independently, one extra photon with probability b.  With r = b/a its
;;;; mean photon number is m = a + b, and since it holds two photons with
;;;; probability ab,
;;;;   g2(0) = 2ab / (a + b)^2 = 2r / (1 + r)^2,
;;;;   r = (1 - g2 - sqrt(1 - 2 g2)) / g2,   g2 at most 1/2.
;;;; Losing each photon with probability 1 - t turns (a, b) into (ta, tb), so
;;;; r and g2 stay, and a loss that is the same for every mode can be moved
;;;; into the source wherever it happens, since it commutes with a network.
;;;; A main photon is in the state all pulses share with probability x, and
;;;; otherwise in a state of its own, orthogonal to every other.  Two pulses'
;;;; photons then overlap by M = x^2: in a probability, a permutation that
;;;; moves n photons has the weight x^n, as it has for pure states whose
;;;; overlaps are all x (UNIFORM-GRAM-MATRIX with sqrt(M)).  The extra photon
;;;; is :DISTINGUISHABLE, in a state orthogonal to every other, or
;;;; :IDENTICAL, in the state of its own pulse's main photon.
;;;;
;;;; HOM visibility.  Two such pulses on a balanced beam splitter give
;;;; coincidences <n1 n2> = m^2/2 (1 + g2 - J), J = M / (1 + r)^2 when only
;;;; the main photons interfere and J = M when the extra ones do too, and
;;;;   V = 1 - 2 <n1 n2> / m^2 = J - g2.
;;;;
;;;; One outcome.  Let n photons be detected in the modes t_1 .. t_n behind
;;;; the unitary U, pulse i entering mode c_i, with the uniform loss already
;;;; in a and b.  For sign vectors u and v of length n put
;;;;   A_i = sum_j u_j U[t_j, c_i],   B_i = sum_j v_j conj(U[t_j, c_i]),
;;;;   D_i = sum_j u_j v_j |U[t_j, c_i]|^2,   H_i = x A_i B_i + (1 - x) D_i.
;;;; Then, for :DISTINGUISHABLE extra photons,
;;;;   P = 4^-n / prod_m t_m!  sum_(u, v) prod_j u_j v_j
;;;;       [z^n] prod_i (1 - a + a z H_i) (1 - b + b z D_i),
;;;; [z^n] being the coefficient of z^n; for :IDENTICAL ones D_i becomes H_i in
;;;; the second factor, except that the term with both photons is
;;;; a b z^2 (x (A_i B_i)^2 / 2 + (1 - x) D_i^2).
;;;; Proof.  Choose which photons are there, and which of them are in the
;;;; shared state.  A photon in the shared state has independent places in the
;;;; amplitude and in its conjugate, A_i B_i; one in a state of its own must
;;;; have the same place in both, D_i.  The average over signs keeps the
;;;; products in which every detected place occurs exactly once on each side,
;;;; which leaves the double sum over permutations of the photons layer's
;;;; header, since the coefficient of z^n has n photons for n places.  Two
;;;; photons in one state have the squared norm 2: hence the 1/2 for a shared
;;;; pair, while a private pair's two orders cancel it.  Summed over the
;;;; choices with their probabilities, that factorises over the pulses.
;;;; Flipping all of u or all of v changes nothing, so u_1 = v_1 = 1, and
;;;; swapping u and v conjugates the term: about 4^n / 8 terms, each a product
;;;; of one polynomial a pulse.  The cost grows with the photons detected, not
;;;; with those the pulses might have held.
;;;;
;;;; Loss that isn't the same for every mode doesn't fit that sum, because a
;;;; lost photon in the shared state links the pulses.  The largest uniform
;;;; part of it still goes into the source: T = sqrt(e) T', e the largest
;;;; eigenvalue of T+ T.  When T' isn't unitary the outcome is summed over
;;;; every set of photons the pulses can hold, with the photons layer's
;;;; probabilities.  For :IDENTICAL extra photons a pulse with one photon has
;;;; the pure state sqrt(x) e_0 + sqrt(1 - x) e_i and a pulse with two has
;;;; both in e_0 or both in e_i, which gives every permutation the weights
;;;; above.
;;;;
;;;; Samples.  Draw the photons that survive the uniform loss, and for each
;;;; whether its state is shared.  Photons in orthogonal states don't
;;;; interfere, so the shared ones are one group, sampled by Clifford and
;;;; Clifford's algorithm, and every other group is a photon alone or a pair
;;;; of one pulse; their counts add up.  When a run must hold at least f
;;;; photons, which may happen once in 10^16 runs, the photons are drawn given
;;;; that at least f survive.  Let R_j(k) be the probability that the draws
;;;; from number j on give at least k photons, over that of at least k - 1.
;;;; With p the probability of draw j and R' = R_j+1,
;;;;   R_j(k) = R'(k-1) (p + (1-p) R'(k)) / (p + (1-p) R'(k-1)),  R(0) = 1,
;;;; and draw j succeeds, when k more photons are needed from it on, with
;;;; probability p / (p + (1-p) R'(k)).  No quantity in that is as small as
;;;; the probability of the whole run, so none of it can underflow.  What the
;;;; detectors report is then held to the rule again, since they may lose
;;;; photons to a remaining loss or not count them.

(in-package #:cl-photonic/sources)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun check-real (operator name value low high expected)
  "VALUE, a real from LOW to HIGH, as a double-float; ARGUMENT-ERROR, saying
that it should be EXPECTED, otherwise.  A size below 1e-30 counts as 0."
  (unless (and (realp value) (<= low value high))
    (argument-fail operator name value expected))
  (if (< (abs value) 1/1000000000000000000000000000000)
      0d0
      (coerce value 'double-float)))

(defun check-extra-photon (operator value)
  "Signal ARGUMENT-ERROR unless VALUE is a kind of extra photon."
  (unless (member value '(:distinguishable :identical))
    (argument-fail operator 'extra-photon value "one of :DISTINGUISHABLE or :IDENTICAL")))

(defun check-limit (operator photons limit name largest)
  "Signal ARGUMENT-ERROR unless LIMIT, the value of the variable NAME, is an
integer from 0 to LARGEST, and PHOTON-LIMIT-EXCEEDED when PHOTONS is past it."
  (unless (typep limit `(integer 0 ,largest))
    (argument-fail operator name limit (format nil "an integer from 0 to ~D" largest)))
  (when (> photons limit)
    (error 'photon-limit-exceeded :operator operator :photons photons :limit limit)))

;;; ------------------------------------------------------------------
;;; The source

(defclass photon-source ()
  ((modes :initarg :modes :reader %modes
          :documentation "The number of modes of the network the pulses enter.")
   (inputs :initarg :inputs :reader %inputs
           :documentation "The input modes that take a pulse, a list in increasing order.")
   (mean-photons :initarg :mean-photons :reader %mean-photons
                 :documentation "The mean photon number of a pulse, a + b.")
   (g2 :initarg :g2 :reader %g2
       :documentation "g2(0), 2ab / (a + b)^2.")
   (overlap :initarg :overlap :reader %overlap
            :documentation "The mean wave-packet overlap M of two pulses' main photons.")
   (extra-photon :initarg :extra-photon :reader %extra-photon
                 :documentation "The extra photon's state: :DISTINGUISHABLE or :IDENTICAL.")
   (fewest-photons :initarg :fewest-photons :reader %fewest-photons
                   :documentation "The fewest photons detectors must report for a run to be kept.")
   (main :initarg :main :reader %main
         :documentation "The probability a that a pulse holds its main photon.")
   (extra :initarg :extra :reader %extra
          :documentation "The probability b that a pulse holds an extra photon.")
   (shared :initarg :shared :reader %shared
           :documentation "The probability x that a main photon is in the shared state."))
  (:documentation "A pulsed single-photon source feeding some of a network's
input modes, one pulse each.  It never changes.  See MAKE-PHOTON-SOURCE."))

(defun photon-source-p (object)
  "True when OBJECT is a photon source."
  (typep object 'photon-source))

(defmethod print-object ((source photon-source) stream)
  (print-unreadable-object (source stream :type t :identity t)
    (format stream "~D pulse~:P in ~D mode~:P, ~,4F photons each, g2 ~,4F, overlap ~,4F~@[, at least ~D reported~]"
            (length (%inputs source)) (%modes source) (%mean-photons source) (%g2 source) (%overlap source)
            (and (plusp (%fewest-photons source)) (%fewest-photons source)))))

(defun check-source (operator source)
  "Signal ARGUMENT-ERROR from OPERATOR unless SOURCE is a photon source."
  (unless (photon-source-p source)
    (argument-fail operator 'source source "a photon source (MAKE-PHOTON-SOURCE)")))

(defun extra-ratio (g2)
  "The ratio r = b/a, from 0 to 1, for which 2r / (1 + r)^2 is G2, a
double-float from 0 to 1/2: (1 - g2 - sqrt(1 - 2 g2)) / g2, written without
its cancellation."
  (/ g2 (+ (- 1 g2) (sqrt (max 0d0 (- 1 (* 2 g2)))))))

(defun make-photon-source (modes inputs &key (mean-photons 1) (g2 0) (overlap 1)
                                          (extra-photon :distinguishable) (fewest-photons 0))
  "A pulsed single-photon source, such as a quantum dot behind a
demultiplexer, feeding a network of MODES modes: one pulse into each of the
distinct input modes INPUTS, a list of integers below MODES.

MEAN-PHOTONS is the mean photon number of a pulse as it enters the network,
and G2, from 0 (the default) to 1/2, its second-order correlation at zero
delay.  A pulse holds its main photon with probability a and, independently,
an extra one with probability b, where a + b is MEAN-PHOTONS and 2ab / (a +
b)^2 is G2; MEAN-PHOTONS is at most 1 for a G2 of 0, and otherwise at most
what makes a equal to 1.  The defaults are exactly one photon a pulse.

OVERLAP, from 0 to 1 (the default), is the mean wave-packet overlap of two
pulses' main photons, corrected for the extra ones: OVERLAP-FROM-VISIBILITY
gives it from a raw Hong-Ou-Mandel visibility.  EXTRA-PHOTON is
:DISTINGUISHABLE (the default) when an extra photon is unlike every other,
and :IDENTICAL when it is in the state of its pulse's main photon.

With FEWEST-PHOTONS, 0 by default, only runs whose detectors report at least
that many photons (clicks, for threshold detectors) count: probabilities and
samples are those of the runs kept."
  (unless (typep modes '(integer 1))
    (argument-fail 'make-photon-source 'modes modes "a positive integer"))
  (unless (and (fock-state-p inputs)
               (every (lambda (i) (< i modes)) inputs)
               (= (length inputs) (length (remove-duplicates inputs))))
    (argument-fail 'make-photon-source 'inputs inputs
                   (format nil "a list of distinct input modes, integers from 0 below ~D" modes)))
  (let* ((g2 (check-real 'make-photon-source 'g2 g2 0 1/2 "a real from 0 to 1/2"))
         (overlap (check-real 'make-photon-source 'overlap overlap 0 1 "a real from 0 to 1"))
         (ratio (extra-ratio g2))
         ;; rounding may take the largest mean a little past itself
         (mean (check-real 'make-photon-source 'mean-photons mean-photons 0 (* (+ 1 ratio) (+ 1 1d-12))
                           (format nil "a real from 0 to ~F, for a main photon at most once a pulse" (+ 1 ratio))))
         (main (min 1d0 (/ mean (+ 1 ratio))))
         (extra (* ratio main)))
    (check-extra-photon 'make-photon-source extra-photon)
    (unless (typep fewest-photons `(integer 0 ,(cond ((zerop main) 0)
                                                     ((zerop extra) (length inputs))
                                                     (t (* 2 (length inputs))))))
      (argument-fail 'make-photon-source 'fewest-photons fewest-photons
                     "a non-negative integer, at most the photons the pulses can hold"))
    (make-instance 'photon-source :modes modes :inputs (sort (copy-list inputs) #'<)
                                  :mean-photons mean :g2 g2 :overlap overlap
                                  :extra-photon extra-photon :fewest-photons fewest-photons
                                  :main main :extra extra :shared (sqrt overlap))))

(defun photon-source-modes (source)
  "The number of modes of the network the photon source SOURCE feeds."
  (check-source 'photon-source-modes source)
  (%modes source))

(defun photon-source-inputs (source)
  "The input modes that take a pulse of SOURCE, as a fresh list in increasing
order."
  (check-source 'photon-source-inputs source)
  (copy-list (%inputs source)))

(defun photon-source-mean-photons (source)
  "The mean photon number of a pulse of SOURCE as it enters the network."
  (check-source 'photon-source-mean-photons source)
  (%mean-photons source))

(defun photon-source-g2 (source)
  "The second-order correlation g2(0) of a pulse of SOURCE."
  (check-source 'photon-source-g2 source)
  (%g2 source))

(defun photon-source-overlap (source)
  "The mean wave-packet overlap of two pulses' main photons of SOURCE."
  (check-source 'photon-source-overlap source)
  (%overlap source))

(defun photon-source-extra-photon (source)
  "The state of an extra photon of SOURCE: :DISTINGUISHABLE from every other
photon, or :IDENTICAL to its pulse's main one."
  (check-source 'photon-source-extra-photon source)
  (%extra-photon source))

(defun photon-source-fewest-photons (source)
  "The fewest photons, or clicks, that detectors must report for a run of
SOURCE to count."
  (check-source 'photon-source-fewest-photons source)
  (%fewest-photons source))

(defun interference-share (g2 extra-photon)
  "The factor by which the overlap of main photons counts in the interference
of whole pulses: 1 / (1 + r)^2 when extra photons are :DISTINGUISHABLE and 1
when they are :IDENTICAL."
  (if (eq extra-photon :identical) 1d0 (/ 1 (expt (+ 1 (extra-ratio g2)) 2))))

(defun source-visibility (source)
  "The raw Hong-Ou-Mandel visibility of two pulses of SOURCE on a balanced
beam splitter, 1 - 2 <n1 n2> / m^2 for the photon numbers n1 and n2 of the
two outputs and the pulses' mean photon number m.  Loss doesn't change it."
  (check-source 'source-visibility source)
  (- (* (%overlap source) (interference-share (%g2 source) (%extra-photon source))) (%g2 source)))

(defun overlap-from-visibility (visibility g2 &key (extra-photon :distinguishable))
  "The mean wave-packet overlap of the main photons of a source with the raw
Hong-Ou-Mandel visibility VISIBILITY and the second-order correlation G2:
the inverse of SOURCE-VISIBILITY.  ARGUMENT-ERROR when no overlap from 0 to 1
gives VISIBILITY."
  (check-extra-photon 'overlap-from-visibility extra-photon)
  (let* ((g2 (check-real 'overlap-from-visibility 'g2 g2 0 1/2 "a real from 0 to 1/2"))
         (share (interference-share g2 extra-photon)))
    (unless (and (realp visibility) (<= -1 visibility 1) (<= -1d-12 (/ (+ visibility g2) share) (+ 1 1d-12)))
      (argument-fail 'overlap-from-visibility 'visibility visibility
                     (format nil "a real from ~F to ~F, what overlaps from 0 to 1 give" (- g2) (- share g2))))
    (max 0d0 (min 1d0 (/ (+ visibility g2) share)))))

;;; ------------------------------------------------------------------
;;; Numbers with an exponent of their own
;;;
;;; The probability of a whole run can be as small as the chance that every
;;; pulse is lost, to a power; so such numbers are kept as a double-float
;;; and a power of two until the last step.

(defun scaled-product (numbers)
  "The product of NUMBERS, a list of non-negative double-floats, as F and E for
F 2^E, with F in [1/2, 1), or zero."
  (let ((f 1d0) (e 0))
    (dolist (x numbers (values f e))
      (let ((k (part-exponent x)))
        (when (null k) (return (values 0d0 0)))
        (setf f (* f (scale-float x (- k))))
        (let ((j (part-exponent f)))
          (setf f (scale-float f (- j)))
          (incf e (+ k j)))))))


;;; ------------------------------------------------------------------
;;; Runs that hold enough photons

(defun reach-ratios (chances fewest)
  "For the independent draws whose probabilities, all above 0, are the vector
CHANCES: a vector whose entry j holds, at index k from 0 to FEWEST, the
probability that the draws from number j on give at least k photons over that
of at least k - 1 (1 at index 0).  See the header."
  (let* ((n (length chances))
         (table (make-array (1+ n)))
         (last (make-array (1+ fewest) :initial-element 0d0)))
    (setf (aref last 0) 1d0
          (aref table n) last)
    (loop for j from (1- n) downto 0
          do (let* ((p (aref chances j))
                    (next (aref table (1+ j)))
                    (ratios (make-array (1+ fewest) :initial-element 1d0)))
               (flet ((reach (k) (+ p (* (- 1 p) (aref next k)))))
                 (loop for k from 1 to fewest
                       do (setf (aref ratios k) (* (/ (aref next (1- k)) (reach (1- k))) (reach k)))))
               (setf (aref table j) ratios)))
    table))

(defun draw-photons (chances ratios fewest uniform)
  "Which of the draws CHANCES succeed, given that at least FEWEST do: a vector
of booleans.  RATIOS is REACH-RATIOS of them."
  (let ((needed fewest)
        (present (make-array (length chances))))
    (dotimes (j (length chances) present)
      (let* ((p (aref chances j))
             (chance (if (plusp needed)
                         (/ p (+ p (* (- 1 p) (aref (aref ratios (1+ j)) needed))))
                         p)))
        (when (setf (aref present j) (< (funcall uniform) chance))
          (decf needed))))))

(defun photon-chances (source survival)
  "The probabilities above 0 with which the photons of SOURCE survive a loss
that keeps each with probability SURVIVAL: every pulse's main photon, and
then, when there are any, every pulse's extra one."
  (let ((pulses (length (%inputs source)))
        (main (* survival (%main source)))
        (extra (* survival (%extra source))))
    (coerce (append (and (plusp main) (make-list pulses :initial-element main))
                    (and (plusp extra) (make-list pulses :initial-element extra)))
            'vector)))

(defun most-photons (source)
  "The largest number of photons the pulses of SOURCE can hold."
  (length (photon-chances source 1)))

;;; ------------------------------------------------------------------
;;; Moving loss into the source

(defun without-common-loss (operator name transmission)
  "The square complex matrix TRANSMISSION, the argument NAME of OPERATOR, taken
apart: the probability with which each photon survives the largest loss that is
the same for every mode, a double-float, and what is left of the network
without it, a complex matrix; the third value is true when that is unitary.
ARGUMENT-ERROR when a singular value is above 1."
  (let ((largest (nth-value 2 (hermitian-functions (matrix* (adjoint transmission) transmission)))))
    (when (> largest (+ 1 *unitarity-tolerance*))
      (argument-fail operator name transmission
                     "a transmission matrix: square, with singular values at most 1"))
    (if (< largest 1d-100)
        (values 0d0 (identity-matrix (array-dimension transmission 0)) t)
        (let* ((survival (min 1d0 largest))
               (scale (/ (sqrt largest)))
               (rest (copy-matrix transmission)))
          (dotimes (i (array-total-size rest))
            (setf (row-major-aref rest i) (* scale (row-major-aref rest i))))
          (values survival rest (<= (unitarity-deviation rest) *unitarity-tolerance*))))))

(defun light-path (operator transmission source)
  "How SOURCE's photons go through the network TRANSMISSION:
WITHOUT-COMMON-LOSS of it, a square complex matrix of SOURCE's modes."
  (unless (and (complex-matrix-p transmission)
               (= (array-dimension transmission 0) (array-dimension transmission 1)))
    (argument-fail operator 'transmission transmission "a square complex matrix"))
  (unless (= (array-dimension transmission 0) (%modes source))
    (error 'dimension-mismatch :operator operator
                               :expected (list (%modes source) (%modes source))
                               :actual (array-dimensions transmission)))
  (without-common-loss operator 'transmission transmission))

;;; ------------------------------------------------------------------
;;; One outcome, behind a network without loss of its own

(defstruct (pulse (:copier nil))
  "The coefficients of one pulse's polynomial in z (see the header), scaled by
powers of two: NONE for no photon, MAIN and EXTRA for that photon alone, BOTH
for the two; the probability SHARED of the shared state, and whether the extra
photon is IDENTICAL to the main one.  Such a product over N pulses for D
photons is 2^(N ONE-EXPONENT + D Z-EXPONENT) times that of these numbers."
  (none 0d0 :type double-float)
  (main 0d0 :type double-float)
  (extra 0d0 :type double-float)
  (both 0d0 :type double-float)
  (shared 0d0 :type double-float)
  (identical nil :type boolean)
  (one-exponent 0 :type fixnum)
  (z-exponent 0 :type fixnum))

(defun source-pulse (source survival photons)
  "The PULSE of SOURCE after a loss that keeps each photon with probability
SURVIVAL, scaled for an outcome of PHOTONS photons: so that the coefficients
for no photon and for one are near 1 when that is at most one a pulse, and
those for one and for two otherwise.  The third is then at most 1, and the
products that matter stay clear of the floors."
  (let* ((a (* survival (%main source)))
         (b (* survival (%extra source)))
         (none (* (- 1 a) (- 1 b)))
         (main (* a (- 1 b)))
         (e0 (part-exponent none))
         (e1 (part-exponent main))
         (e2 (and (plusp b) (+ (part-exponent a) (part-exponent b)))))
    (multiple-value-bind (one z)
        (cond ((and (> photons (length (%inputs source))) e2)
               (if e1 (values (- (* 2 e1) e2) (- e2 e1)) (values e2 0)))
              ((null e1) (values 0 0))
              (e0 (values e0 (- e1 e0)))
              (t (values e1 0)))
      (flet ((scaled (x k) (scaled-part x (- (+ one (* k z))))))
        (make-pulse :none (scaled none 0)
                    :main (scaled main 1)
                    :extra (scaled (* b (- 1 a)) 1)
                    ;; in two parts, since ab can be far below either
                    :both (* (scaled a 1) (scaled-part b (- z)))
                    :shared (scaled-part (%shared source) 0)
                    :identical (eq (%extra-photon source) :identical)
                    :one-exponent one :z-exponent z)))))

(defun outcome-block (network inputs output)
  "The parts, by detected photon and then by pulse, of the amplitudes of
NETWORK from the input modes INPUTS to the mode of each photon of OUTPUT,
and their squared moduli, each row scaled by a power of two; and the sum of
the rows' exponents.  NIL when a detected mode gets no light."
  (let* ((rows (loop for count in output
                     for mode from 0
                     nconc (make-list count :initial-element mode)))
         (n (length rows))
         (pulses (length inputs))
         (re (make-parts (* n pulses)))
         (im (make-parts (* n pulses)))
         (exponents 0))
    (loop for row in rows
          for j from 0
          do (let ((e (loop with largest = nil
                            for c in inputs
                            for z = (aref network row c)
                            do (setf largest (larger-exponent largest (larger-exponent (part-exponent (realpart z))
                                                                                       (part-exponent (imagpart z)))))
                            finally (return largest))))
               (when (null e) (return-from outcome-block nil))
               (incf exponents e)
               (loop for c in inputs
                     for i from (* j pulses)
                     for z = (aref network row c)
                     do (setf (aref re i) (scaled-part (realpart z) (- e))
                              (aref im i) (scaled-part (imagpart z) (- e))))))
    (values re im
            (map 'parts (lambda (x y) (+ (* x x) (* y y))) re im)
            exponents)))

(defun signed-pulses-chunk (re im square n pulses pulse first count)
  "The sum of the terms of the sign vectors u whose Gray-code numbers are the
COUNT from FIRST, each with every v at or before it, for N detected photons
from PULSES pulses, both at least 1: the header's sum without its factor 4^-N
/ prod t!, with u_1 = v_1 = 1.  A pair of two different vectors counts twice,
for itself and its swap.  RE, IM and SQUARE are OUTCOME-BLOCK's and PULSE is
the pulses' polynomial.  The second value is 0d0, for SUM-CHUNKS."
  (declare (type parts re im square) (type (integer 1 20) n) (type (integer 1 1024) pulses)
           (type pulse pulse) (type (unsigned-byte 20) first count) (optimize speed))
  (let* ((a-re (make-parts pulses)) (a-im (make-parts pulses)) ; sum_j u_j U
         (b-re (make-parts pulses)) (b-im (make-parts pulses)) ; sum_j v_j U
         (d (make-parts pulses))                               ; sum_j u_j v_j |U|^2
         (c-re (make-parts (+ n 1))) (c-im (make-parts (+ n 1)))
         (none (pulse-none pulse)) (main (pulse-main pulse)) (extra (pulse-extra pulse))
         (both (pulse-both pulse)) (shared (pulse-shared pulse)) (private (- 1 shared))
         (identical (pulse-identical pulse))
         (degree (if (zerop both) 1 2))
         (total 0d0))
    (declare (type parts a-re a-im b-re b-im d c-re c-im)
             (type double-float none main extra both shared private total) (type (integer 1 2) degree))
    (labels ((add-line (j factor to-re to-im)
               (declare (type (integer 0 20) j) (type double-float factor) (type parts to-re to-im))
               (loop with base of-type (unsigned-byte 30) = (* j pulses)
                     for i of-type (unsigned-byte 20) below pulses
                     do (incf (aref to-re i) (* factor (aref re (+ base i))))
                        (incf (aref to-im i) (* factor (aref im (+ base i))))))
             (add-squares (j factor)
               (declare (type (integer 0 20) j) (type double-float factor))
               (loop with base of-type (unsigned-byte 30) = (* j pulses)
                     for i of-type (unsigned-byte 20) below pulses
                     do (incf (aref d i) (* factor (aref square (+ base i))))))
             (sign (code j)
               (declare (type (unsigned-byte 20) code) (type (integer 0 20) j))
               (if (and (plusp j) (logbitp (1- j) code)) -1d0 1d0))
             (term ()
               ;; the real part of the coefficient of z^N of the product
               (fill c-re 0d0)
               (fill c-im 0d0)
               (setf (aref c-re 0) 1d0)
               (dotimes (i pulses (aref c-re n))
                 (let* ((ar (aref a-re i)) (ai (aref a-im i)) (br (aref b-re i)) (bi (aref b-im i))
                        (dd (floored (aref d i)))
                        (gr (floored (+ (* ar br) (* ai bi)))) ; A times B, the conjugate of b
                        (gi (floored (- (* ai br) (* ar bi))))
                        (hr (+ (* shared gr) (* private dd)))
                        (hi (* shared gi))
                        (one-re (floored (+ (* main hr) (* extra (if identical hr dd)))))
                        (one-im (floored (+ (* main hi) (if identical (* extra hi) 0d0))))
                        (two-re 0d0) (two-im 0d0)
                        (after (* degree (- pulses i 1))))
                   (declare (type double-float ar ai br bi dd gr gi hr hi one-re one-im two-re two-im)
                            (type (unsigned-byte 20) after))
                   (when (= degree 2)
                     (if identical
                         (setf two-re (floored (* both (+ (* shared 0.5d0 (- (* gr gr) (* gi gi))) (* private dd dd))))
                               two-im (floored (* both shared gr gi)))
                         (setf two-re (floored (* both hr dd))
                               two-im (floored (* both hi dd)))))
                   ;; only the powers that can still reach z^N, or are reached
                   (loop for k of-type fixnum from (min n (the (unsigned-byte 20) (* degree (+ i 1))))
                           downto (max 0 (- n after))
                         do (let ((x (* none (aref c-re k))) (y (* none (aref c-im k))))
                              (declare (type double-float x y))
                              (when (>= k 1)
                                (let ((p (aref c-re (- k 1))) (q (aref c-im (- k 1))))
                                  (incf x (- (* one-re p) (* one-im q)))
                                  (incf y (+ (* one-re q) (* one-im p)))))
                              (when (and (= degree 2) (>= k 2))
                                (let ((p (aref c-re (- k 2))) (q (aref c-im (- k 2))))
                                  (incf x (- (* two-re p) (* two-im q)))
                                  (incf y (+ (* two-re q) (* two-im p)))))
                              (setf (aref c-re k) (floored x)
                                    (aref c-im k) (floored y))))))))
      (declare (inline add-line add-squares sign))
      (loop with outer of-type (unsigned-byte 20) = (gray-code first)
            initially (dotimes (j n) (add-line j (sign outer j) a-re a-im))
            for g of-type (unsigned-byte 20) from first below (+ first count)
            do (when (> g first)
                 (let ((bit (lowest-bit g)))
                   (declare (type (integer 0 19) bit))
                   (setf outer (logxor outer (ash 1 bit)))
                   (add-line (1+ bit) (* 2 (sign outer (1+ bit))) a-re a-im)))
               (fill b-re 0d0)
               (fill b-im 0d0)
               (fill d 0d0)
               (dotimes (j n)
                 (add-line j 1d0 b-re b-im)
                 (add-squares j (sign outer j)))
               (let ((sum 0d0) (inner 0) (last (term)))
                 (declare (type double-float sum last) (type (unsigned-byte 20) inner))
                 (loop for h of-type (unsigned-byte 20) from 1 to g
                       do (let ((bit (lowest-bit h)))
                            (declare (type (integer 0 19) bit))
                            (setf sum (if (evenp h) (- sum (* 2 last)) (+ sum (* 2 last)))
                                  inner (logxor inner (ash 1 bit)))
                            (let ((step (* 2 (sign inner (1+ bit)))))
                              (declare (type double-float step))
                              (add-line (1+ bit) step b-re b-im)
                              (add-squares (1+ bit) (* step (sign outer (1+ bit)))))
                            (setf last (term))))
                 (setf sum (if (evenp g) (+ sum last) (- sum last))
                       total (if (evenp g) (+ total sum) (- total sum))))))
    (values total 0d0)))

(defun signed-pulses-sum (re im square n pulses pulse)
  "The sum of SIGNED-PULSES-CHUNK over every sign vector, in chunks of about
+CHUNK-TERMS+ pairs of vectors: a fixed number of vectors for each N.  A pair
takes a pass over the N + 1 powers of z for each pulse."
  (let ((vectors (ash 1 (1- n))))
    (values (sum-terms (lambda (first count) (signed-pulses-chunk re im square n pulses pulse first count))
                       vectors (* pulses (1+ n) (ceiling vectors 2)) (max 1 (floor +chunk-terms+ vectors))))))

(defun factorial-product (pattern)
  "The product of the factorials of PATTERN's entries, an integer."
  (let ((product 1))
    (dolist (n pattern product)
      (loop for i from 2 to n do (setf product (* product i))))))

(defun unitary-outcome (network source survival output kept-f kept-e)
  "The probability of OUTPUT, by number-resolving detection, for SOURCE's
photons that survive with probability SURVIVAL and then go through the unitary
NETWORK, over the probability KEPT-F 2^KEPT-E of a run that is kept.  The
pulses can hold as many photons as OUTPUT has."
  (let* ((n (reduce #'+ output))
         (inputs (%inputs source))
         (pulses (length inputs))
         (pulse (source-pulse source survival n)))
    (cond ((zerop n)
           (multiple-value-bind (f e)
               (scaled-product (make-list pulses :initial-element (pulse-none pulse)))
             (scaled-back (/ f kept-f) (- (+ e (* pulses (pulse-one-exponent pulse))) kept-e))))
          (t (multiple-value-bind (re im square exponents) (outcome-block network inputs output)
               (if (null re)
                   0d0
                   (max 0d0
                        (scaled-back (/ (signed-pulses-sum re im square n pulses pulse)
                                        kept-f
                                        (coerce (factorial-product output) 'double-float))
                                     (- (+ (* 2 exponents)
                                           (* pulses (pulse-one-exponent pulse))
                                           (* n (pulse-z-exponent pulse)))
                                        (* 2 (1- n))
                                        kept-e)))))))))

;;; ------------------------------------------------------------------
;;; Any loss: every set of photons

(defun pulse-options (source survival pulse)
  "What pulse number PULSE of SOURCE can hold after a loss that keeps each
photon with probability SURVIVAL: a list of (probability . states), each state
of a photon a list of real components, the first the shared state's."
  (let* ((a (* survival (%main source)))
         (b (* survival (%extra source)))
         (x (%shared source))
         (dimension (+ 1 (* 2 (length (%inputs source))))))
    (flet ((state (shared own)
             (let ((s (make-list dimension :initial-element 0d0)))
               (incf (nth 0 s) (sqrt shared))
               (incf (nth own s) (sqrt (- 1 shared)))
               s)))
      (let* ((main (state x (+ 1 (* 2 pulse))))
             (own (state 0 (+ 1 (* 2 pulse))))
             (unlike (state 0 (+ 2 (* 2 pulse))))
             (common (state 1 (+ 1 (* 2 pulse)))))
        (remove-if (lambda (option) (zerop (car option)))
                   (if (eq (%extra-photon source) :identical)
                       (list (list (* (- 1 a) (- 1 b)))
                             (list (+ (* a (- 1 b)) (* b (- 1 a))) main)
                             (list (* a b x) common common)
                             (list (* a b (- 1 x)) own own))
                       (list (list (* (- 1 a) (- 1 b)))
                             (list (* a (- 1 b)) main)
                             (list (* b (- 1 a)) unlike)
                             (list (* a b) main unlike))))))))

(defun map-photon-sets (function source survival)
  "Call FUNCTION for every set of photons the pulses of SOURCE can hold after a
loss that keeps each with probability SURVIVAL, with the probabilities that
make up the set's, the Fock state it enters the network in, and its photons'
states in mode order."
  (let ((inputs (%inputs source))
        (modes (%modes source)))
    (labels ((walk (rest pulse weights input states)
               (if (null rest)
                   (funcall function weights input (reduce #'append (reverse states)))
                   (dolist (option (pulse-options source survival pulse))
                     (let ((input (copy-list input)))
                       (setf (nth (first rest) input) (length (cdr option)))
                       (walk (rest rest) (1+ pulse) (cons (car option) weights) input
                             (cons (cdr option) states)))))))
      (walk inputs 0 '() (make-list modes :initial-element 0) '()))))

(defun summed-distribution (network source survival patterns kept-f kept-e)
  "The probabilities of PATTERNS, over KEPT-F 2^KEPT-E, for SOURCE's photons
that survive with probability SURVIVAL and then go through NETWORK, whose
loss may differ from mode to mode: the sum over every set of photons."
  (let* ((modes (%modes source))
         (lost-light (lost-light (loss-dilation network) modes))
         (totals (make-hash-table :test #'equal)))
    (dolist (p patterns) (setf (gethash p totals) 0d0))
    (map-photon-sets
     (lambda (weights input states)
       (multiple-value-bind (f e) (scaled-product weights)
         (let ((weight (scaled-back (/ f kept-f) (- e kept-e)))
               (photons (reduce #'+ input)))
           (loop for (pattern . p) in (interference-distribution
                                       network lost-light input
                                       (remove-if (lambda (p) (> (reduce #'+ p) photons)) patterns)
                                       (gram-matrix states))
                 do (incf (gethash pattern totals) (* weight (if (< p 1d-150) 0d0 p)))))))
     source survival)
    (mapcar (lambda (p) (cons p (gethash p totals))) patterns)))

;;; ------------------------------------------------------------------
;;; Probabilities and distributions

(defun kept-chance (source survival)
  "The probability that at least SOURCE's FEWEST-PHOTONS survive a loss that
keeps each with probability SURVIVAL, as SCALED-PRODUCT's F and E."
  (let ((fewest (%fewest-photons source)))
    (scaled-product (rest (coerce (aref (reach-ratios (photon-chances source survival) fewest) 0) 'list)))))

(defun check-kept (operator source survival &optional (name 'source))
  "Signal ARGUMENT-ERROR from OPERATOR about its argument NAME when no run of
SOURCE can be kept because no photon survives."
  (when (and (zerop survival) (plusp (%fewest-photons source)))
    (argument-fail operator name source
                   "a source whose FEWEST-PHOTONS can reach the detectors through this network")))

(defun pattern-chances (network lossless source survival patterns kept-f kept-e)
  "The probabilities, over KEPT-F 2^KEPT-E, that number-resolving detectors
report each of PATTERNS for SOURCE through a network that LIGHT-PATH took apart
into SURVIVAL, NETWORK and LOSSLESS: an alist in the order of PATTERNS, none of
which holds more photons than the pulses can."
  (if lossless
      (let* ((most (reduce #'max patterns :key (lambda (p) (reduce #'+ p)) :initial-value 0))
             (pairs (ash 1 (* 2 (max 0 (1- most))))))
        (mapcar-tasks (lambda (p) (cons p (unitary-outcome network source survival p kept-f kept-e))) patterns
                      (+ 1000 (* pairs most (length (%inputs source))))
                      :inner (ceiling pairs +chunk-terms+)))
      (summed-distribution network source survival patterns kept-f kept-e)))

(defun number-distribution (operator network lossless source survival)
  "The distribution of the counts of number-resolving detectors for SOURCE
through NETWORK (LIGHT-PATH), given that at least FEWEST-PHOTONS photons
survive the uniform loss: patterns of at least that many photons only."
  (check-limit operator (most-photons source) *distinguishability-limit* '*distinguishability-limit* 20)
  (let* ((fewest (%fewest-photons source))
         (most (if (zerop survival) 0 (most-photons source)))
         (patterns (delete-if (lambda (p) (< (reduce #'+ p) fewest))
                              (output-patterns (%modes source) most :at-most t))))
    (multiple-value-bind (f e) (kept-chance source survival)
      (pattern-chances network lossless source survival patterns f e))))

(defun normalised (operator source entries)
  "ENTRIES, an alist of probabilities, divided by their sum; ARGUMENT-ERROR
from OPERATOR when that is zero."
  (let ((sum (reduce #'+ entries :key #'cdr :initial-value 0d0)))
    (unless (plusp sum)
      (argument-fail operator 'source source
                     "a source whose FEWEST-PHOTONS the detectors can report behind this network"))
    (mapcar (lambda (e) (cons (car e) (/ (cdr e) sum))) entries)))

(defun source-distribution (transmission source &key (detection :number-resolving))
  "The distribution of what detectors of the type DETECTION report when the
photon source SOURCE feeds the network TRANSMISSION, a square complex matrix
with singular values at most 1: a fresh list of (pattern . probability) in
pattern order.  With FEWEST-PHOTONS, only patterns with that many photons, or
clicks, are listed, and the probabilities are those among the runs kept.

Signals PHOTON-LIMIT-EXCEEDED when the pulses can hold more photons than
*DISTINGUISHABILITY-LIMIT*, and ARGUMENT-ERROR when no run can be kept."
  (check-source 'source-distribution source)
  (unless (member detection (detection-types))
    (argument-fail 'source-distribution 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
  (multiple-value-bind (survival network lossless) (light-path 'source-distribution transmission source)
    (check-kept 'source-distribution source survival)
    (let* ((fewest (%fewest-photons source))
           (counts (number-distribution 'source-distribution network lossless source survival))
           (entries (if (eq detection :threshold)
                        (delete-if (lambda (e) (< (reduce #'+ (car e)) fewest))
                                   (detect-distribution counts detection))
                        counts)))
      ;; without a remaining loss, counts are already those of the runs kept
      (if (and (plusp fewest) (or (eq detection :threshold) (not lossless)))
          (normalised 'source-distribution source entries)
          entries))))

(defun source-probability (transmission source output)
  "The probability that number-resolving detectors report OUTPUT, a list of
photon counts, when the photon source SOURCE feeds the network TRANSMISSION,
a square complex matrix with singular values at most 1; with FEWEST-PHOTONS,
among the runs kept.

When TRANSMISSION is a unitary times a loss that is the same for every mode,
this is one sum of about 4^n / 8 terms for the n photons of OUTPUT, however
many the pulses might have held.  Otherwise it is a sum over every set of
photons the pulses can hold, and with FEWEST-PHOTONS over every pattern too,
as in SOURCE-DISTRIBUTION.  Signals PHOTON-LIMIT-EXCEEDED past
*DISTINGUISHABILITY-LIMIT* photons: OUTPUT's for the first kind of network,
those the pulses can hold for the second."
  (check-source 'source-probability source)
  (unless (fock-state-p output)
    (argument-fail 'source-probability 'output output "a Fock state (a list of non-negative integers)"))
  (unless (= (length output) (%modes source))
    (error 'dimension-mismatch :operator 'source-probability
                               :expected (list (%modes source)) :actual (list (length output))))
  (multiple-value-bind (survival network lossless) (light-path 'source-probability transmission source)
    (check-kept 'source-probability source survival)
    (let ((photons (reduce #'+ output)))
      (check-limit 'source-probability (if lossless photons (most-photons source))
                   *distinguishability-limit* '*distinguishability-limit* 20)
      (cond ((or (< photons (%fewest-photons source)) (> photons (most-photons source))) 0d0)
            (lossless
             (if (zerop survival)
                 (if (zerop photons) 1d0 0d0)
                 (multiple-value-bind (f e) (kept-chance source survival)
                   (unitary-outcome network source survival output f e))))
            ((zerop (%fewest-photons source))
             (cdr (first (summed-distribution network source survival (list output) 1d0 0))))
            (t (or (cdr (assoc output
                               (normalised 'source-probability source
                                           (number-distribution 'source-probability network nil source survival))
                               :test #'equal))
                   0d0))))))

;;; ------------------------------------------------------------------
;;; Samples

(defconstant +most-draws+ 1000000
  "The draws one sample may take before the source's rule counts as one the
detectors can't meet.")

(defun photon-groups (source present uniform)
  "The photons PRESENT, DRAW-PHOTONS's, as a list of groups, each a list of
input modes: photons of one group are in one internal state, and those of
different groups in orthogonal ones.  The shared state's group comes first."
  (let* ((inputs (%inputs source))
         (pulses (length inputs))
         (x (%shared source))
         (shared '())
         (others '()))
    (loop for mode in inputs
          for i from 0
          for main = (and (< i (length present)) (aref present i))
          for extra = (and (< (+ pulses i) (length present)) (aref present (+ pulses i)))
          do (if (eq (%extra-photon source) :identical)
                 (let ((photons (append (and main (list mode)) (and extra (list mode)))))
                   (when photons
                     (if (< (funcall uniform) x)
                         (setf shared (append photons shared))
                         (push photons others))))
                 (progn
                   (when main
                     (if (< (funcall uniform) x)
                         (push mode shared)
                         (push (list mode) others)))
                   (when extra
                     (push (list mode) others)))))
    (cons (reverse shared) (nreverse others))))

(defun run-drawer (source survival)
  "A function of a uniform source that draws the photons of one run of SOURCE
after a loss that keeps each with probability SURVIVAL, given that at least
FEWEST-PHOTONS are left, as PHOTON-GROUPS."
  (let* ((fewest (%fewest-photons source))
         (chances (photon-chances source survival))
         (ratios (reach-ratios chances fewest)))
    (lambda (uniform)
      (photon-groups source (draw-photons chances ratios fewest uniform) uniform))))

(defun source-samples (transmission source count &key (detection :number-resolving)
                                                   (random-state *random-state*) uniform)
  "COUNT samples, as a fresh list of patterns, of what detectors of the type
DETECTION report when the photon source SOURCE feeds the network
TRANSMISSION, a square complex matrix with singular values at most 1.  With
FEWEST-PHOTONS, they are samples of the runs kept: the photons are drawn given
that enough survive the loss all modes share, so runs that are rare in the
laboratory cost no more, and a draw the detectors then report too little of is
drawn again.

Each run is sampled exactly, by Clifford and Clifford's algorithm for the
photons in the shared state; past *PHOTON-LIMIT* of those it signals
PHOTON-LIMIT-EXCEEDED, and no run is ever left out silently.  After a million
draws without one the detectors report enough of, it signals ARGUMENT-ERROR.

Uniform numbers come from UNIFORM, a function of no arguments returning reals
in [0, 1), when given, and otherwise from RANDOM-STATE, a random state or a
random stream; with a stream, each sample has a SUBSTREAM of its own."
  (check-source 'source-samples source)
  (unless (member detection (detection-types))
    (argument-fail 'source-samples 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
  (unless (typep count `(integer 0 (,array-dimension-limit)))
    (argument-fail 'source-samples 'count count
                   (format nil "a non-negative integer below ~D" array-dimension-limit)))
  (check-limit 'source-samples 0 *photon-limit* '*photon-limit* 62)
  (multiple-value-bind (survival network lossless) (light-path 'source-samples transmission source)
    (check-kept 'source-samples source survival)
    (multiple-value-bind (stream any-order) (sample-sources 'source-samples random-state uniform)
      (let* ((modes (%modes source))
             (unitary (if lossless network (loss-dilation network)))
             (fewest (%fewest-photons source))
             (draw (run-drawer source survival))
             ;; about how many photons a run has
             (photons (max fewest (floor (* survival (photon-source-mean-photons source)
                                            (length (%inputs source)))))))
        (flet ((run (uniform)
                 (let ((pattern (make-list modes :initial-element 0)))
                   (dolist (group (funcall draw uniform)
                                  (detect-pattern pattern detection))
                     (check-limit 'source-samples (length group) *photon-limit* '*photon-limit* 62)
                     (when group
                       (map-into pattern #'+ pattern
                                 (clifford-clifford-sample unitary (coerce group 'vector) nil uniform modes)))))))
          (list-tasks (lambda (i)
                        (loop with uniform = (funcall stream i)
                              repeat +most-draws+
                              for pattern = (run uniform)
                              when (>= (reduce #'+ pattern) fewest)
                                return pattern
                              finally (argument-fail 'source-samples 'source source
                                                     "a source whose FEWEST-PHOTONS the detectors can report behind this network")))
                      count (sample-work photons)
                      :inner (minors-chunks photons) :in-order (not any-order)))))))
