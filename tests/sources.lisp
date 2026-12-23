;;;; tests/sources.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the sources layer (ROADMAP.md, 0.5.0).  The references are sums
;;; over every set of photons the pulses can hold and every choice of a
;;; shared or a private state, each set's photons taken through the network
;;; by the Fock-space expansion of tests/photons.lisp or by the photons
;;; layer.  They share no formula with the single sum they check.  Known
;;; answers follow from counting photons by hand.
;;;
;;; The helpers come from tests/matrices.lisp, tests/photons.lisp and
;;; tests/sampling.lisp, as that file's header says.

;;; ------------------------------------------------------------------
;;; Helpers

(defun pulse-chances (mean g2)
  "The probabilities a and b of a pulse's main and extra photon, found by
bisection on the ratio b/a from the definition of g2(0) alone."
  (let ((low 0d0) (high 1d0))
    (loop repeat 100
          do (let ((r (/ (+ low high) 2)))
               (if (< (/ (* 2 r) (expt (+ 1 r) 2)) g2) (setf low r) (setf high r))))
    (values (/ mean (+ 1 low)) (/ (* mean low) (+ 1 low)))))

(defun map-reference-sets (function pulses mean g2 overlap extra-photon)
  "Call FUNCTION for every way PULSES pulses can hold photons, main and extra,
and every choice of a shared or a private state for each: with the way's
probability, the number of photons in each pulse, and their states, basis
vectors, main photons before extra ones."
  (multiple-value-bind (a b) (pulse-chances mean g2)
    (let ((x (sqrt overlap)) (dimension (+ 1 (* 2 pulses))))
      (labels ((basis (k) (loop for i below dimension collect (if (= i k) 1 0)))
               (walk (pulse weight counts states)
                 (cond ((zerop weight))
                       ((= pulse pulses)
                        (funcall function weight (reverse counts) (reduce #'append (reverse states))))
                       (t (loop for (main extra) in '((nil nil) (t nil) (nil t) (t t))
                                do (loop for shared in '(t nil)
                                         for own = (basis (if shared 0 (+ 1 (* 2 pulse))))
                                         do (walk (1+ pulse)
                                                  (* weight (if main a (- 1 a)) (if extra b (- 1 b))
                                                     (if shared x (- 1 x)))
                                                  (cons (count t (list main extra)) counts)
                                                  (cons (append (and main (list own))
                                                                (and extra
                                                                     (list (if (eq extra-photon :identical)
                                                                               own
                                                                               (basis (+ 2 (* 2 pulse)))))))
                                                        states))))))))
        (walk 0 1d0 '() '())))))

(defun spread (counts inputs modes)
  "The Fock state of MODES modes with each of COUNTS in the mode of INPUTS at
its place."
  (let ((state (make-list modes :initial-element 0)))
    (loop for n in counts for i in inputs do (setf (nth i state) n))
    state))

(defun fock-space-source (unitary inputs mean g2 overlap extra-photon)
  "The distribution of the counts from pulses into INPUTS through UNITARY, by
the Fock-space expansion of every reference set: a table by pattern."
  (let ((table (make-hash-table :test #'equal)))
    (map-reference-sets
     (lambda (weight counts states)
       (maphash (lambda (pattern p) (incf (gethash pattern table 0d0) (* weight p)))
                (fock-space-probabilities unitary (spread counts inputs (array-dimension unitary 0))
                                          (or states '()))))
     (length inputs) mean g2 overlap extra-photon)
    table))

(defun summed-source-probability (unitary inputs mean g2 overlap extra-photon output)
  "The probability of OUTPUT, by the photons layer on every reference set of
as many photons."
  (let ((photons (reduce #'+ output)) (total 0d0) (known (make-hash-table :test #'equal)))
    (map-reference-sets
     (lambda (weight counts states)
       (when (= photons (reduce #'+ counts))
         (incf total
               (* weight
                  (let ((key (list counts states)))
                    (or (gethash key known)
                        (setf (gethash key known)
                              (output-probability unitary (spread counts inputs (length output)) output
                                                  :gram (gram-matrix states)))))))))
     (length inputs) mean g2 overlap extra-photon)
    total))

(defun random-source (prng modes pulses &rest options)
  "A photon source with random figures and random input modes, and the figures:
its inputs, mean photon number, g2, overlap and kind of extra photon.  One in
four has no extra photons, one in four a full overlap."
  (let* ((g2 (if (zerop (prng-below prng 4)) 0d0 (* 0.5d0 (prng-float prng))))
         (mean (* (prng-float prng) (+ 1 (nth-value 1 (pulse-chances 1 g2)))))
         (overlap (if (zerop (prng-below prng 4)) 1d0 (prng-float prng)))
         (kind (if (zerop (prng-below prng 2)) :identical :distinguishable))
         (inputs (occupied-modes (distinct-input prng modes pulses))))
    (values (apply #'make-photon-source modes inputs :mean-photons mean :g2 g2 :overlap overlap
                                                     :extra-photon kind options)
            inputs mean g2 overlap kind)))

(defun table-of (distribution)
  "DISTRIBUTION as a hash table from pattern to probability."
  (let ((table (make-hash-table :test #'equal)))
    (dolist (e distribution table) (setf (gethash (car e) table) (cdr e)))))

(defun kept-only (distribution fewest)
  "DISTRIBUTION's patterns of at least FEWEST photons, their probabilities
divided by their sum."
  (let* ((kept (remove-if (lambda (e) (< (reduce #'+ (car e)) fewest)) distribution))
         (sum (total-probability kept)))
    (mapcar (lambda (e) (cons (car e) (/ (cdr e) sum))) kept)))

;;; ------------------------------------------------------------------
;;; Figures

(deftest source-figures-known (:suite sources :claim "A photon source keeps its figures, gives fresh lists, prints them, and its defaults are one photon a pulse; and a single pulse's chance of two photons is g2 m^2 / 2")
  (let ((s (make-photon-source 4 '(2 0) :mean-photons 1/2 :g2 0.1 :overlap 0.9d0 :extra-photon :identical
                                        :fewest-photons 3)))
    (expect (photon-source-p s))
    (expect (not (photon-source-p '(1 0))))
    (expect-equal '(4 (0 2) 0.5d0 0.9d0 :identical 3)
                  (list (photon-source-modes s) (photon-source-inputs s) (photon-source-mean-photons s)
                        (photon-source-overlap s) (photon-source-extra-photon s) (photon-source-fewest-photons s)))
    (expect-equal (coerce 0.1 'double-float) (photon-source-g2 s))
    (expect (not (eq (photon-source-inputs s) (photon-source-inputs s))))
    (expect (search "2 pulses in 4 modes, 0.5000 photons each, g2 0.1000, overlap 0.9000, at least 3 reported"
                    (princ-to-string s))
            (princ-to-string s)))
  (let ((ideal (make-photon-source 3 '(1))))
    (expect-equal '(1d0 0d0 1d0 :distinguishable 0)
                  (list (photon-source-mean-photons ideal) (photon-source-g2 ideal) (photon-source-overlap ideal)
                        (photon-source-extra-photon ideal) (photon-source-fewest-photons ideal)))
    (expect-equal '(((0 1 0) . 1d0)) (support (source-distribution (identity-matrix 3) ideal) 0d0))
    (expect-equal '(1d0 0d0) (mapcar (lambda (pattern) (source-probability (make-complex-matrix 3 3) ideal pattern)) '((0 0 0) (0 1 0)))
                  :description "through a network that passes nothing"))
  (loop for (mean g2) in '((0.3d0 0.05d0) (1d0 0.2d0) (0.9d0 0.5d0) (2d0 0.5d0) (0.01d0 1d-9))
        do (let ((two (source-probability (identity-matrix 1) (make-photon-source 1 '(0) :mean-photons mean :g2 g2) '(2)))
                 (one (source-probability (identity-matrix 1) (make-photon-source 1 '(0) :mean-photons mean :g2 g2) '(1))))
             (expect (< (abs (- 1 (/ (* 2 two) (* g2 mean mean)))) 1d-12) (format nil "mean ~F, g2 ~F: ~S" mean g2 two))
             (expect (< (abs (- mean (+ one (* 2 two)))) 1d-12) "the mean"))))

(deftest source-visibility-is-the-measured-one
    (:suite sources :trials 100 :evidence (:max-failure-rate 1/25)
     :claim "SOURCE-VISIBILITY is 1 - 2 <n1 n2> / m^2 of the distribution two pulses give behind a balanced beam splitter, for both kinds of extra photon; loss doesn't change it, and OVERLAP-FROM-VISIBILITY takes it back to the overlap")
  (with-factors ((seed (seeds)))
    (multiple-value-bind (source inputs mean g2 overlap kind) (random-source (make-prng seed) 2 2)
      (declare (ignore inputs))
      (let ((v (source-visibility source)))
        (when (> mean 1d-3)
          (flet ((measured (network m)
                   (- 1 (/ (* 2 (loop for ((i j) . p) in (source-distribution network source) sum (* i j p))) (* m m)))))
            (expect (< (abs (- v (measured (balanced) mean))) 1d-8) (format nil "~S" source))
            (expect (< (abs (- v (measured (scaled (balanced) (sqrt 0.7d0)) (* 0.7d0 mean)))) 1d-8) "with loss")))
        (expect (< (abs (- overlap (overlap-from-visibility v g2 :extra-photon kind))) 1d-13))))))

(deftest ascella-visibility (:suite sources :claim "Ascella's published overlap of 0.9438 and g2 of 0.00732 give the raw visibility of 0.9296 that its authors measured (arXiv:2306.00874), and back")
  (let ((s (make-photon-source 2 '(0 1) :g2 0.00732d0 :overlap 0.9438d0)))
    (expect (< (abs (- 0.9296d0 (source-visibility s))) 1d-4) (format nil "~S" (source-visibility s))))
  (expect (< (abs (- 0.9438d0 (overlap-from-visibility 0.9296d0 0.00732d0))) 1d-4)))

;;; ------------------------------------------------------------------
;;; The single sum

(deftest sources-match-fock-space
    (:suite sources :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "SOURCE-DISTRIBUTION behind a Haar-random network is the Fock-space expansion's over every set of photons and every choice of states, within 1e-12, for up to 3 modes, 2 pulses and both kinds of extra photon; its probabilities sum to 1, and come in pattern order")
  (with-factors ((m (integers 1 3)) (pulses (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (u (haar (prng-below prng (expt 2 40)) m)))
      (multiple-value-bind (source inputs mean g2 overlap kind) (random-source prng m (min m pulses))
        (let ((d (source-distribution u source)))
          (expect (matches-table-p d (fock-space-source u inputs mean g2 overlap kind) 1d-12) (format nil "~S" source))
          (expect (< (abs (- 1 (total-probability d))) 1d-12))
          (expect (sorted-by-pattern-p d)))))))

(deftest single-sum-matches-every-set
    (:suite sources :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "SOURCE-PROBABILITY is the sum over every set of photons of the photons layer's probability, within 1e-12 of it, for 3 or 4 pulses in up to 6 modes, up to 6 photons detected and both kinds of extra photon")
  (with-factors ((pulses (integers 3 4)) (spare (integers 0 2)) (photons (integers 0 6)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (m (+ pulses spare)) (u (haar (prng-below prng (expt 2 40)) m))
           (output (random-input prng m photons)))
      (multiple-value-bind (source inputs mean g2 overlap kind) (random-source prng m pulses)
        (let ((p (source-probability u source output))
              (exact (summed-source-probability u inputs mean g2 overlap kind output)))
          (expect (<= (abs (- p exact)) (+ 1d-15 (* 1d-12 exact)))
                  (format nil "~S, ~S: ~S, every set ~S" source output p exact)))))))

(deftest sources-without-errors
    (:suite sources :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "Without extra photons a source gives the photons layer's distributions within 1e-13: a Fock state's for exactly one photon a pulse, the uniform loss's for fewer, both with the Gram matrix whose overlaps are the root of the source's")
  (with-factors ((m (integers 1 5)) (pulses (integers 0 4)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (pulses (min m pulses)) (u (haar (prng-below prng (expt 2 40)) m))
           (input (distinct-input prng m pulses)) (inputs (occupied-modes input))
           (overlap (prng-float prng)) (mean (prng-float prng))
           (gram (uniform-gram-matrix pulses (sqrt overlap))))
      (expect (close-supports-p (output-distribution u input :gram gram)
                                (source-distribution u (make-photon-source m inputs :overlap overlap)) 1d-13)
              "one photon a pulse")
      (expect (close-supports-p (output-distribution u input) (source-distribution u (make-photon-source m inputs)) 1d-13)
              "identical photons")
      (expect (close-supports-p (uniform-loss-output-distribution u input mean :gram gram)
                                (source-distribution u (make-photon-source m inputs :mean-photons mean :overlap overlap))
                                1d-13)
              "fewer than one a pulse"))))

(deftest source-loss-moves-through-the-network
    (:suite sources :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "Loss is the same wherever it happens: a uniform loss of the network, of the source or of the detectors, and a loss of each output, by the sum over every set of photons, against thinning the single sum's lossless counts; and a random lossy network against the single sum on its dilation; within 1e-12")
  (with-factors ((m (integers 1 3)) (pulses (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (pulses (min m pulses)) (u (haar (prng-below prng (expt 2 40)) m))
           (eta (prng-float prng)) (etas (loop repeat m collect (prng-float prng)))
           (tr (random-contraction prng m)))
      (multiple-value-bind (source inputs mean g2 overlap kind) (random-source prng m pulses)
        (flet ((with (&key (modes m) (mean mean))
                 (make-photon-source modes inputs :mean-photons mean :g2 g2 :overlap overlap :extra-photon kind)))
          (let ((lossless (source-distribution u source))
                (uniform (source-distribution (scaled u (sqrt eta)) source)))
            (expect (matches-table-p uniform (thinned lossless (make-list m :initial-element eta)) 1d-12) "uniform")
            (expect (close-supports-p uniform (source-distribution u (with :mean (* eta mean))) 1d-12) "in the source")
            (expect (matches-table-p (source-distribution (matrix* (diagonal (mapcar #'sqrt etas)) u) source)
                                     (thinned lossless etas) 1d-12)
                    "a loss of each output"))
          (let ((wide (make-hash-table :test #'equal)))
            (loop for (pattern . p) in (source-distribution (loss-dilation tr) (with :modes (* 2 m)))
                  do (incf (gethash (subseq pattern 0 m) wide 0d0) p))
            (expect (matches-table-p (source-distribution tr source) wide 1d-12) "a random lossy network")))))))

(deftest one-outcome-is-the-distributions
    (:suite sources :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "SOURCE-PROBABILITY gives each pattern the probability SOURCE-DISTRIBUTION does, exactly behind a unitary and within 1e-13 otherwise, with and without FEWEST-PHOTONS, and 0 for patterns with too few photons or more than the pulses can hold")
  (with-factors ((m (integers 1 3)) (pulses (integers 1 2)) (fewest (integers 0 2)) (lossy (one-of '(nil t))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (pulses (min m pulses))
           (source (random-source prng m pulses :fewest-photons (min fewest pulses)))
           (network (if lossy (random-contraction prng m) (haar (prng-below prng (expt 2 40)) m)))
           (table (handler-case (table-of (source-distribution network source))
                    (argument-error () nil))))
      (when table
        (dolist (pattern (output-patterns m (1+ (* 2 pulses)) :at-most t))
          (let ((p (source-probability network source pattern)) (q (gethash pattern table 0d0)))
            (expect (if lossy (<= (abs (- p q)) 1d-13) (= p q))
                    (format nil "~S ~S: ~S and ~S" source pattern p q))))))))

;;; ------------------------------------------------------------------
;;; Keeping only the runs with enough photons

(deftest fewest-photons-conditions
    (:suite sources :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "With FEWEST-PHOTONS the distribution is the whole one's part of at least that many photons, or clicks, over its sum, within 1e-12, for both kinds of detector, with and without a loss that differs between modes")
  (with-factors ((m (integers 2 3)) (fewest (integers 1 3)) (lossy (one-of '(nil t))) (detection (one-of (detection-types)))
                 (seed (seeds)))
    (let* ((prng (make-prng seed))
           (network (if lossy (random-contraction prng m) (haar (prng-below prng (expt 2 40)) m)))
           (fewest (min fewest 2)))
      (multiple-value-bind (source inputs mean g2 overlap kind) (random-source prng m 2)
        (let ((whole (detect-distribution (source-distribution network source) detection)))
          (when (> (total-probability (remove-if (lambda (e) (< (reduce #'+ (car e)) fewest)) whole)) 1d-3)
            (let ((kept (source-distribution network
                                             (make-photon-source m inputs :mean-photons mean :g2 g2 :overlap overlap
                                                                          :extra-photon kind :fewest-photons fewest)
                                             :detection detection)))
              (expect (close-distributions-p (kept-only whole fewest) kept 1d-12) (format nil "~S" source))
              (expect (< (abs (- 1 (total-probability kept))) 1d-12)))))))))

(deftest rare-runs-keep-their-probabilities (:suite sources :claim "However rare the runs kept, their probabilities are exact: from pulses of 1e-28 photons, runs of one photon a pulse give a Fock state's distribution, and runs of two a pulse that of pairs, whatever g2; and nothing underflows")
  (let ((u (haar 9 3)))
    (dolist (mean '(1d0 1d-3 1d-28))
      (expect (close-supports-p (output-distribution u '(1 1 1) :gram (uniform-gram-matrix 3 (sqrt 0.9d0)))
                                (with-strict-float-traps
                                  (source-distribution u (make-photon-source 3 '(0 1 2) :mean-photons mean :overlap 0.9d0
                                                                                       :fewest-photons 3)))
                                1d-13)
              (format nil "one a pulse, ~S photons" mean))
      (dolist (g2 '(0.5d0 0.01d0 1d-12))
        (expect (close-supports-p (output-distribution u '(2 2 0)
                                                       :gram (gram-matrix '((1 0 0) (0 1 0) (1 0 0) (0 0 1))))
                                  (with-strict-float-traps
                                    (source-distribution u (make-photon-source 3 '(0 1) :mean-photons mean :g2 g2
                                                                                        :fewest-photons 4)))
                                  1d-13)
                (format nil "two a pulse, ~S photons, g2 ~S" mean g2)))))
  (expect (< (abs (- 1 (/ 1d-56 (with-strict-float-traps
                                  (source-probability (identity-matrix 2) (make-photon-source 2 '(0 1) :mean-photons 1d-28)
                                                      '(1 1))))))
             1d-12)
          "without the rule, the rare probability itself")
  (expect-equal 0d0 (with-strict-float-traps
                      (source-probability (identity-matrix 12)
                                          (make-photon-source 12 (loop for i below 12 collect i) :mean-photons 1d-28)
                                          (make-list 12 :initial-element 1)))
                :description "1e-336 is below every double-float"))

(deftest reach-ratios-are-exact
    (:suite sources :trials 100 :evidence (:max-failure-rate 1/25)
     :claim "The ratios behind the draw of the photons are those of the exact probabilities, in rational arithmetic, that the draws from each number on give at least so many photons, within 1e-12, for up to 8 draws with probabilities down to 1e-30")
  (with-factors ((n (integers 0 8)) (fewest (integers 0 8)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (fewest (min n fewest))
           (chances (coerce (loop repeat n collect (let ((p (max 1d-6 (prng-float prng))))
                                                     (case (prng-below prng 6) (0 1d0) (1 (* p 1d-24)) (t p))))
                            'vector))
           (ratios (cl-photonic/sources::reach-ratios chances fewest)))
      (labels ((reach (j k)
                 ;; the exact probability that draws J on give at least K
                 (cond ((<= k 0) 1) ((= j n) 0)
                       (t (let ((p (rational (aref chances j)))) (+ (* p (reach (1+ j) (1- k))) (* (- 1 p) (reach (1+ j) k))))))))
        (dotimes (j (1+ n))
          (loop for k from 1 to fewest
                for before = (reach j (1- k))
                unless (zerop before)
                  do (let ((exact (/ (reach j k) before)) (got (aref (aref ratios j) k)))
                       (expect (<= (abs (- (rational got) exact)) (* 1/1000000000000 exact))
                               (format nil "from ~D, ~D photons: ~S, exactly ~S" j k got (coerce exact 'double-float))))))))))

(deftest pulse-sums-in-chunks
    (:suite sources :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "The single sum can start at any sign vector, and gives the same bits whatever the order in which its chunks are computed, for 1 to 7 detected photons and both kinds of extra photon")
  (with-factors ((n (integers 1 7)) (pulses (integers 1 5)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (m (+ 2 pulses)) (u (haar (prng-below prng (expt 2 40)) m))
           (source (random-source prng m pulses)))
      (multiple-value-bind (re im square)
          (cl-photonic/sources::outcome-block u (photon-source-inputs source) (random-input prng m n))
        (let ((pulse (cl-photonic/sources::source-pulse source 1d0 n)))
          (check-chunks (lambda (first count)
                          (cl-photonic/sources::signed-pulses-chunk re im square n pulses pulse first count))
                        (ash 1 (1- n)) 4))))))

;;; ------------------------------------------------------------------
;;; Samples

(deftest source-samples-match-exact
    (:suite sources :trials 1
     :claim "Samples of a source fit SOURCE-DISTRIBUTION by Pearson's test: with and without FEWEST-PHOTONS, for both kinds of extra photon and of detector, behind lossless networks, uniform and other losses, 4000 samples a case, 8 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) 4))
           ;; outputs that keep different shares of their light, none of them dark
           (tr (matrix* (diagonal (loop repeat 3 collect (+ 0.5d0 (* 0.5d0 (prng-float prng)))))
                        (haar (prng-below prng (expt 2 40)) 3))))
      (flet ((sampled (label network source detection)
               (list label
                     (source-samples network source +chi-squared-samples+ :detection detection
                                     :uniform (lambda () (prng-float prng)))
                     (source-distribution network source :detection detection)))
             (source (modes inputs mean kind fewest)
               (make-photon-source modes inputs :mean-photons mean :g2 0.2d0 :overlap 0.6d0
                                                :extra-photon kind :fewest-photons fewest)))
        (check-chi-squared
         (list (sampled :whole u (source 4 '(0 1 3) 0.7d0 :distinguishable 0) :number-resolving)
               (sampled :whole-identical u (source 4 '(0 2 3) 0.9d0 :identical 0) :number-resolving)
               (sampled :clicks u (source 4 '(0 1 2) 0.9d0 :distinguishable 0) :threshold)
               (sampled :kept u (source 4 '(0 1 3) 0.05d0 :distinguishable 3) :number-resolving)
               (sampled :kept-identical u (source 4 '(1 2 3) 0.05d0 :identical 3) :number-resolving)
               (sampled :kept-clicks u (source 4 '(0 1 2) 0.05d0 :distinguishable 3) :threshold)
               (sampled :kept-uniform-loss (scaled u 0.3d0) (source 4 '(0 1 3) 0.9d0 :distinguishable 3)
                        :number-resolving)
               (sampled :kept-loss tr (source 3 '(0 1 2) 1d0 :identical 2) :number-resolving)))))))

(deftest twelve-photon-samples (:suite sources :claim "Runs of at least 12 photons from 12 pulses of 0.05 photons in 24 modes, which happen about four times in 10^16, are drawn: every sample has 12 photons or more, some pulses give two and some none, and some runs are clean")
  (let* ((source (make-photon-source 24 (loop for i below 12 collect (* 2 i)) :mean-photons 0.0484d0 :g2 0.019d0
                                                                              :overlap 0.96d0 :fewest-photons 12))
         (samples (source-samples (random-unitary 24 :random-state (make-random-stream 24)) source 40
                                  :random-state (make-random-stream 12))))
    (expect-equal 40 (length samples))
    (expect (every (lambda (s) (and (= 24 (length s)) (>= (reduce #'+ s) 12))) samples))
    ;; into separate modes, the photons drawn show directly
    (let ((patterns (source-samples (identity-matrix 24) source 200 :random-state (make-random-stream 13))))
      (expect (some (lambda (s) (some (lambda (n) (= n 2)) s)) patterns) "a pulse with two")
      (expect (some (lambda (s) (zerop (nth 0 s))) patterns) "a pulse with none")
      (expect (some (lambda (s) (every (lambda (n) (<= n 1)) s)) patterns) "a clean run"))))

(deftest source-samples-known (:suite sources :claim "Known samples: ideal pulses give the Fock state's effects, no light the vacuum, a pair in one pulse stays in its mode, and a source's samples from a seeded stream are the same on every Lisp, sample i depending on the stream and i alone")
  (expect (null (remove '(2 0) (remove '(0 2) (source-samples (balanced) (make-photon-source 2 '(0 1)) 300
                                                              :uniform (uniform-from 1))
                                       :test #'equal)
                        :test #'equal))
          "the Hong-Ou-Mandel pair always bunches")
  (expect (member '(1 1) (source-samples (balanced) (make-photon-source 2 '(0 1) :overlap 0) 200 :uniform (uniform-from 2))
                  :test #'equal))
  (expect-equal '((0 0) (0 0)) (source-samples (balanced) (make-photon-source 2 '(0 1) :mean-photons 0) 2))
  (expect-equal '((0 0) (0 0)) (source-samples (cm '(0 0) '(0 0)) (make-photon-source 2 '(0 1)) 2))
  (expect-equal '((0 2)) (source-samples (identity-matrix 2) (make-photon-source 2 '(1) :mean-photons 2 :g2 1/2) 1))
  (expect-equal '((0 1)) (source-samples (identity-matrix 2) (make-photon-source 2 '(1) :mean-photons 2 :g2 1/2) 1
                                         :detection :threshold))
  ;; Three photons from pulses of 1e-9 happen once in 10^27 runs, and are
  ;; drawn at the first try.
  (let ((calls 0) (uniform (uniform-from 3)))
    (expect-equal '((1 1 1))
                  (source-samples (identity-matrix 3) (make-photon-source 3 '(0 1 2) :mean-photons 1d-9 :fewest-photons 3) 1
                                  :uniform (lambda () (assert (< (incf calls) 100)) (funcall uniform)))))
  (expect-equal '() (source-samples (balanced) (make-photon-source 2 '()) 0))
  (expect-equal '((0 0)) (source-samples (balanced) (make-photon-source 2 '()) 1))
  (let ((u (make-complex-matrix 4 4))
        (source (make-photon-source 4 '(0 1 2) :mean-photons 0.6d0 :g2 0.2d0 :overlap 0.5d0 :fewest-photons 2)))
    ;; the four-mode Fourier transform, whose entries are exact
    (dotimes (i 4)
      (dotimes (j 4)
        (setf (aref u i j) (aref #(#C(0.5d0 0d0) #C(0d0 0.5d0) #C(-0.5d0 0d0) #C(0d0 -0.5d0)) (mod (* i j) 4)))))
    (let ((six (source-samples u source 6 :random-state (make-random-stream 2026))))
      (expect-equal '((1 1 0 0) (1 0 0 2) (0 1 1 0) (2 0 0 0) (0 1 1 0) (0 0 1 2)) six)
      (expect-equal (subseq six 0 2) (source-samples u source 2 :random-state (make-random-stream 2026))))))

;;; ------------------------------------------------------------------
;;; Limits and wrong arguments

(deftest sources-limits (:suite sources :claim "The exact functions refuse more photons than *DISTINGUISHABILITY-LIMIT*, those detected behind a unitary and those the pulses can hold otherwise, and sampling more photons in the shared state than *PHOTON-LIMIT*; and a rule no run can meet is refused, not waited for")
  (flet ((refusal (thunk)
           (handler-case (progn (funcall thunk) :no-error)
             (photon-limit-exceeded (c) (list (photonic-condition-operator c) (photon-limit-exceeded-photons c)
                                              (photon-limit-exceeded-limit c)))))
         (pulses (n &rest options) (apply #'make-photon-source n (loop for i below n collect i) options)))
    (let ((*distinguishability-limit* 2) (lossy (diagonal '(1 0.5d0 1))))
      (expect-equal '(source-probability 3 2)
                    (refusal (lambda () (source-probability (identity-matrix 3) (pulses 3) '(1 1 1)))))
      (expect-equal :no-error (refusal (lambda () (source-probability (identity-matrix 3) (pulses 3 :g2 0.1) '(1 1 0)))))
      (expect-equal '(source-probability 6 2)
                    (refusal (lambda () (source-probability lossy (pulses 3 :g2 0.1) '(1 1 0)))))
      (expect-equal '(source-distribution 3 2) (refusal (lambda () (source-distribution (identity-matrix 3) (pulses 3))))))
    ;; before listing its patterns, of which this source has 32,247,603,683,100
    (expect-equal '(source-distribution 24 13)
                  (refusal (lambda () (source-distribution (identity-matrix 24) (quandela-source :belenos)))))
    (let ((*photon-limit* 2))
      (expect-equal '(source-samples 3 2) (refusal (lambda () (source-samples (identity-matrix 3) (pulses 3) 1))))
      (expect-equal :no-error (refusal (lambda () (source-samples (identity-matrix 3) (pulses 3 :overlap 0) 1)))
                    :description "photons in states of their own don't count towards it"))
    (let ((*photon-limit* 63))
      (expect-argument-error (*photon-limit* source-samples) (source-samples (identity-matrix 1) (pulses 1) 1)))
    (let ((*distinguishability-limit* 21))
      (expect-argument-error (*distinguishability-limit* source-probability)
                             (source-probability (identity-matrix 1) (pulses 1) '(1))))
    (let ((dark (cm '(0 0) '(0 0))) (kept (pulses 2 :fewest-photons 1)))
      (expect-argument-error (source source-samples) (source-samples dark kept 1))
      (expect-argument-error (source source-distribution) (source-distribution dark kept))
      (expect-argument-error (source source-probability) (source-probability dark kept '(1 0))))
    ;; two ideal photons behind a balanced beam splitter never give two clicks
    (expect-argument-error (source source-distribution)
                           (source-distribution (cm '(1 0) '(0 0)) (pulses 2 :fewest-photons 2)))
    (expect-argument-error (source source-distribution)
                           (source-distribution (identity-matrix 1) (make-photon-source 1 '(0) :mean-photons 2 :g2 1/2 :fewest-photons 2)
                                                :detection :threshold))))

(deftest sources-argument-errors (:suite sources :claim "The sources functions reject wrong modes, inputs, figures, networks, outputs, counts, detectors and uniform sources with the conditions of the photons layer")
  (expect-argument-error (modes make-photon-source) (make-photon-source 0 '()))
  (expect-argument-error (inputs make-photon-source) (make-photon-source 2 '(0 2)))
  (expect-argument-error (inputs make-photon-source) (make-photon-source 2 '(1 1)))
  (expect-argument-error (inputs make-photon-source) (make-photon-source 2 '(0 . 1)))
  (expect-argument-error (mean-photons make-photon-source) (make-photon-source 2 '(0) :mean-photons 1.1))
  (expect-argument-error (mean-photons make-photon-source) (make-photon-source 2 '(0) :mean-photons 1.1 :g2 0.1))
  (expect-argument-error (mean-photons make-photon-source) (make-photon-source 2 '(0) :mean-photons -1/2))
  (expect-argument-error (g2 make-photon-source) (make-photon-source 2 '(0) :g2 0.51))
  (expect-argument-error (overlap make-photon-source) (make-photon-source 2 '(0) :overlap 1.01))
  (expect-argument-error (extra-photon make-photon-source) (make-photon-source 2 '(0) :extra-photon :other))
  (expect-argument-error (fewest-photons make-photon-source) (make-photon-source 2 '(0) :fewest-photons 2))
  (expect-argument-error (fewest-photons make-photon-source) (make-photon-source 2 '(0) :mean-photons 0 :fewest-photons 1))
  (expect (photon-source-p (make-photon-source 2 '(0) :g2 0.1 :fewest-photons 2)))
  (let ((s (make-photon-source 2 '(0 1))) (bs (balanced)))
    (expect-argument-error (transmission source-distribution) (source-distribution (make-complex-matrix 2 3) s))
    (expect-argument-error (transmission source-samples) (source-samples (cm '(1 1) '(0 1)) s 1))
    (expect-equal '(source-probability (2 2) (3 3))
                  (handler-case (source-probability (identity-matrix 3) s '(1 1))
                    (dimension-mismatch (c) (list (photonic-condition-operator c) (dimension-mismatch-expected c)
                                                  (dimension-mismatch-actual c)))))
    (expect-equal '(source-probability (2) (3))
                  (handler-case (source-probability bs s '(1 1 0))
                    (dimension-mismatch (c) (list (photonic-condition-operator c) (dimension-mismatch-expected c)
                                                  (dimension-mismatch-actual c)))))
    (expect-argument-error (output source-probability) (source-probability bs s '(1 . 1)))
    (expect-argument-error (detection source-distribution) (source-distribution bs s :detection :homodyne))
    (expect-argument-error (detection source-samples) (source-samples bs s 1 :detection nil))
    (expect-argument-error (count source-samples) (source-samples bs s -1))
    (expect-argument-error (uniform source-samples) (source-samples bs s 1 :uniform (constantly 1)))
    (expect-argument-error (random-state source-samples) (source-samples bs s 1 :random-state 7)))
  (expect-argument-error (visibility overlap-from-visibility) (overlap-from-visibility 1 0.1))
  (expect-argument-error (visibility overlap-from-visibility) (overlap-from-visibility -0.2 0.1))
  (expect-argument-error (g2 overlap-from-visibility) (overlap-from-visibility 0.9 0.6))
  (expect-argument-error (extra-photon overlap-from-visibility) (overlap-from-visibility 0.9 0.1 :extra-photon t)))

(deftest sources-hostile-arguments (:suite sources :claim "Every operator of the sources layer, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (let ((s (make-photon-source 2 '(0 1) :g2 0.1)) (bs (balanced)))
    (dolist (x (hostile-values))
      (dolist (call (list (lambda () (make-photon-source x '(0))) (lambda () (make-photon-source 2 x))
                          (lambda () (make-photon-source 2 '(0) :mean-photons x)) (lambda () (make-photon-source 2 '(0) :g2 x))
                          (lambda () (make-photon-source 2 '(0) :overlap x)) (lambda () (make-photon-source 2 '(0) :extra-photon x))
                          (lambda () (make-photon-source 2 '(0) :fewest-photons x))
                          (lambda () (photon-source-modes x)) (lambda () (photon-source-inputs x))
                          (lambda () (photon-source-mean-photons x)) (lambda () (photon-source-g2 x))
                          (lambda () (photon-source-overlap x)) (lambda () (photon-source-extra-photon x))
                          (lambda () (photon-source-fewest-photons x)) (lambda () (source-visibility x))
                          (lambda () (overlap-from-visibility x 0.1)) (lambda () (overlap-from-visibility 0.9 x))
                          (lambda () (overlap-from-visibility 0.8 0.1 :extra-photon x))
                          (lambda () (source-probability x s '(1 1))) (lambda () (source-probability bs x '(1 1)))
                          (lambda () (source-probability bs s x))
                          (lambda () (source-distribution x s)) (lambda () (source-distribution bs x))
                          (lambda () (source-distribution bs s :detection x))
                          (lambda () (source-samples x s 1)) (lambda () (source-samples bs x 1))
                          (lambda () (source-samples bs s (if (integerp x) (min x 3) x)))
                          (lambda () (source-samples bs s 1 :detection x))
                          (lambda () (source-samples bs s 1 :random-state x))))
        (expect-equal :fine
                      (handler-case (progn (funcall call) :fine)
                        (photonic-error () :fine)
                        (error (c) (list :other-error (type-of c))))
                      :description (let ((*print-circle* t)) (format nil "with ~S" x)))))))

(deftest every-sources-export-is-covered (:suite sources :claim "Every symbol the sources package exports is one this suite tests, each function has a docstring, and the layer imports only the symbols of the layers below that it needs")
  (let ((named '(photon-source photon-source-p make-photon-source photon-source-modes photon-source-inputs
                 photon-source-mean-photons photon-source-g2 photon-source-overlap photon-source-extra-photon
                 photon-source-fewest-photons source-visibility overlap-from-visibility source-probability
                 source-distribution source-samples)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/sources))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (symbol (rest named))
      (expect (stringp (documentation symbol 'function)) (format nil "~S has a docstring" symbol)))
    (expect (stringp (documentation 'photon-source 'type))))
  (flet ((imported-from (layer)
           (sort (loop for s being the present-symbols of '#:cl-photonic/sources
                       when (eq (symbol-package s) (find-package layer))
                         collect (symbol-name s))
                 #'string<)))
    (expect-equal (kernel-imports "COMPLEX-MATRIX-P" "COPY-MATRIX" "IDENTITY-MATRIX" "MATRIX*" "ADJOINT"
                                  "UNITARITY-DEVIATION" "*UNITARITY-TOLERANCE*" "FLOORED" "+CHUNK-TERMS+")
                  (imported-from '#:cl-photonic/matrices))
    (expect-equal (list "*PHOTON-LIMIT*" "GRAY-CODE" "LOWEST-BIT") (imported-from '#:cl-photonic/permanents))
    (expect-equal (sort (list "FOCK-STATE-P" "OUTPUT-PATTERNS" "DETECTION-TYPES" "DETECT-PATTERN" "DETECT-DISTRIBUTION"
                              "LOSS-DILATION" "GRAM-MATRIX" "*DISTINGUISHABILITY-LIMIT*" "HERMITIAN-FUNCTIONS" "LOST-LIGHT"
                              "INTERFERENCE-DISTRIBUTION")
                        #'string<)
                  (imported-from '#:cl-photonic/photons))
    (expect-equal (list "CLIFFORD-CLIFFORD-SAMPLE" "MINORS-CHUNKS" "SAMPLE-WORK") (imported-from '#:cl-photonic/sampling))))
