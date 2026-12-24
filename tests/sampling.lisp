;;;; tests/sampling.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the sampling layer (notes/BUILD-PLAN.md, M6).  The samplers are
;;; checked against the exact distributions of the photons layer (M5),
;;; which share no code with them: Clifford-Clifford sampling computes no
;;; output probability, and the photons layer was itself checked against a
;;; Fock-space model.
;;;
;;; Significance.  A statistical test can reject a correct sampler by
;;; chance, and a failing trial replays from its seed, so it would count
;;; as falsified.  Each statistical test below therefore runs one trial
;;; with a fresh seed, and holds its several checks to a family-wise
;;; significance level of 10^-6, split evenly between them (Bonferroni):
;;; a correct sampler fails each such test in at most 1 run in a million.
;;; There are twelve such tests in the suite (these six, the Haar test in
;;; tests/matrices.lisp, the noise test in tests/hardware.lisp, the Gaussian
;;; sampling test in tests/gaussian.lisp, the source's in tests/sources.lisp
;;; and two in tests/streams.lisp), so
;;; a correct library fails a run of the suite on one of them at most about
;;; 1 time in 80,000.  The chi-squared tests
;;; draw 4000 samples a case (2000 in MANY-PHOTON-MARGINALS) and pool the
;;; patterns with expected counts below 5 (CHI-SQUARED-TEST,
;;; tests/statistics.lisp).
;;;
;;; The helpers SEEDS, UNIFORM-FROM, CM, HAAR and EXPECT-ARGUMENT-ERROR come
;;; from tests/matrices.lisp, HOSTILE-VALUES from tests/meshes.lisp, and
;;; RANDOM-INPUT, RANDOM-STATES, RANDOM-CONTRACTION, DIAGONAL, BALANCED and
;;; WITH-STRICT-FLOAT-TRAPS from tests/photons.lisp.

;;; ------------------------------------------------------------------
;;; Helpers

(defparameter +sampling-family-alpha+ 1/1000000)
(defparameter +chi-squared-samples+ 4000)

(defun distinct-input (prng modes photons)
  "A Fock state of MODES modes with one photon in each of PHOTONS distinct
modes drawn from PRNG."
  (let ((free (loop for i below modes collect i))
        (state (make-list modes :initial-element 0)))
    (dotimes (k photons state)
      (let ((m (nth (prng-below prng (length free)) free)))
        (setf free (remove m free))
        (setf (nth m state) 1)))))

(defun check-chi-squared (cases)
  "Run Pearson's test on each of CASES, a list of (label samples
distribution), at the family-wise level +SAMPLING-FAMILY-ALPHA+ split
evenly between them, recording each p-value as an observation."
  (let ((alpha (/ +sampling-family-alpha+ (length cases))))
    (dolist (case cases)
      (destructuring-bind (label samples distribution) case
        (multiple-value-bind (p statistic df) (chi-squared-test samples distribution)
          (observe label p)
          (expect (>= p alpha)
                  (format nil "~A: chi-squared ~,3F on ~D degrees of freedom, p ~,3E, alpha ~,3E"
                          label statistic df p alpha)))))))

(defmacro capturing-substitutions ((list) &body body)
  "Run BODY, collecting every METHOD-SUBSTITUTED warning it signals into
the variable LIST, as (operator requested used), and muffling it."
  `(handler-bind ((method-substituted
                    (lambda (w)
                      (push (list (photonic-condition-operator w)
                                  (method-substituted-requested w)
                                  (method-substituted-used w))
                            ,list)
                      (muffle-warning w))))
     ,@body))

;;; ------------------------------------------------------------------
;;; The chi-squared test itself

(deftest chi-squared-tail-known (:suite sampling :claim "The chi-squared tail matches published critical values, and Pearson's test accepts an exact fit, rejects a wrong distribution, pools patterns expected fewer than 5 times and gives p = 0 for an impossible pattern")
  ;; Upper critical values of the chi-squared distribution (any table, for
  ;; example Abramowitz and Stegun, Table 26.8).
  (loop for (x df q) in '((3.841d0 1 0.05d0) (5.991d0 2 0.05d0) (11.070d0 5 0.05d0)
                          (23.209d0 10 0.01d0) (31.410d0 20 0.05d0) (2.558d0 10 0.99d0)
                          (10.828d0 1 0.001d0) (0.004d0 1 0.95d0))
        do (expect (<= (abs (- q (chi-squared-tail x df))) (* 3d-3 q))
                   (format nil "Q(~F; ~D) is ~F, got ~F" x df q (chi-squared-tail x df))))
  (expect-equal 1d0 (chi-squared-tail 0 3))
  (expect (< (chi-squared-tail 2000 4) 1d-300) "far in the tail, and without underflow")
  (expect (< (abs (- (chi-squared-tail 4.99999d0 4) (chi-squared-tail 5.00001d0 4))) 1d-5)
          "the series and the continued fraction agree where they meet")
  (let ((fair '(((1 0) . 0.5d0) ((0 1) . 0.5d0)))
        (even (append (make-list 500 :initial-element '(1 0)) (make-list 500 :initial-element '(0 1))))
        (skewed (append (make-list 600 :initial-element '(1 0)) (make-list 400 :initial-element '(0 1)))))
    (expect-equal 1d0 (chi-squared-test even fair) :description "an exact fit")
    (expect (< (chi-squared-test skewed fair) 1d-9) "600 to 400 is not fair")
    (expect-equal 0d0 (chi-squared-test (cons '(2 0) even) fair) :description "a pattern the distribution doesn't list")
    (expect-equal 0d0 (chi-squared-test even (list '((1 0) . 1d0) '((0 1) . 0d0)))
                  :description "a pattern of probability zero")
    ;; One sample of a pattern of probability 1e-6 in 1000: alone, its bin
    ;; would add (1 - 0.001)^2 / 0.001, about 998, to the statistic.
    (expect (> (chi-squared-test (cons '(2 0) (rest even))
                                 (list '((1 0) . 0.4999995d0) '((0 1) . 0.4999995d0) '((2 0) . 1d-6)))
               0.5d0)
            "a rare pattern seen once is pooled, not counted on its own")))

;;; ------------------------------------------------------------------
;;; Known answers

(deftest sampling-known (:suite sampling :claim "Known samples: a Hong-Ou-Mandel pair never leaves a balanced beam splitter one photon to each side, the identity and a permutation move photons as they say, a single photon goes by the moduli of its column, and zero photons or zero samples give the vacuum or nothing")
  (let ((bs (balanced)))
    (expect (null (remove '(2 0) (remove '(0 2) (boson-samples bs '(1 1) 500 :uniform (uniform-from 1)) :test #'equal) :test #'equal))
            "the Hong-Ou-Mandel pair always bunches")
    (expect (member '(1 1) (boson-samples bs '(1 1) 200 :uniform (uniform-from 2)
                                                  :gram (uniform-gram-matrix 2 0)) :test #'equal)
            "distinguishable photons do leave one to each side"))
  (expect-equal (make-list 20 :initial-element '(1 0 1 1))
                (boson-samples (identity-matrix 4) '(1 0 1 1) 20 :uniform (uniform-from 3)))
  (let ((swap (cm '(0 0 1) '(1 0 0) '(0 1 0))))          ; input 0 -> output 1, 1 -> 2, 2 -> 0
    (expect-equal (make-list 10 :initial-element '(0 1 1)) (boson-samples swap '(1 1 0) 10))
    (expect-equal (make-list 10 :initial-element '(0 1 1))
                  (boson-samples swap '(1 1 0) 10 :gram (uniform-gram-matrix 2 1/2))))
  (let ((u (cm '(1 0) '(0 1) )))
    (expect-equal '((0 0) (0 0)) (boson-samples u '(0 0) 2))
    (expect-equal '() (boson-samples u '(1 1) 0))
    (expect-equal '((0 0)) (lossy-boson-samples u '(0 0) 1)))
  (expect-equal (make-list 5 :initial-element '(0 0)) (lossy-boson-samples (cm '(0 0) '(0 0)) '(1 1) 5)
                :description "total loss leaves the vacuum")
  (expect-equal (make-list 5 :initial-element '(1 1)) (lossy-boson-samples (identity-matrix 2) '(1 1) 5)
                :description "no loss loses nothing")
  ;; Should rounding ever leave every weight zero, a mode is drawn uniformly.
  (expect-equal '(0 1 2 2)
                (mapcar (lambda (u) (cl-photonic/sampling::draw-index (vector 0d0 0d0 0d0) (lambda () u)))
                        '(0d0 0.4d0 0.7d0 0.99d0))
                :description "all-zero weights draw uniformly")
  ;; One photon in mode 0 of [[0.6, 0.8], [0.8, -0.6]] leaves by mode 1 with
  ;; probability 0.64; 400 samples put the count within 0.64 * 400 +- 4.5
  ;; standard deviations (9.6) except with probability below 1e-5.
  (let* ((u (cm '(0.6d0 0.8d0) '(0.8d0 -0.6d0)))
         (ones (count '(0 1) (boson-samples u '(1 0) 400 :uniform (uniform-from 4)) :test #'equal)))
    (expect (<= (abs (- ones 256)) 44) (format nil "~D of 400 left by mode 1" ones)))
  (expect-equal '(:clifford-clifford :table) (sampling-methods))
  (expect (not (eq (sampling-methods) (sampling-methods))) "a fresh list each time"))

(deftest sample-distribution-known (:suite sampling :claim "SAMPLE-DISTRIBUTION gives the frequencies of the patterns in pattern order, as fresh conses, and nothing for no samples")
  (let* ((samples (list (list 0 1) (list 1 1) (list 0 1) (list 2 0)))
         (d (sample-distribution samples)))
    (expect-equal '(((0 1) . 0.5d0) ((2 0) . 0.25d0) ((1 1) . 0.25d0)) d)
    (setf (first (car (first d))) 9)
    (expect-equal '(0 1) (first samples) :description "the patterns are copies"))
  (expect-equal '() (sample-distribution '()))
  (expect-equal '((() . 1d0)) (sample-distribution '(() ())))
  (expect-equal '(((1 0 0) . 1d0)) (sample-distribution (list (list 1 0 0))))
  (expect-equal '(((1 1 0) . 0.5d0) ((1 0 1) . 0.5d0)) (sample-distribution (list (list 1 0 1) (list 1 1 0)))
                :description "patterns that agree in their first mode are ordered by the next"))

;;; ------------------------------------------------------------------
;;; Properties

(deftest sampled-patterns-are-possible
    (:suite sampling :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Every sample has as many modes as the network, the input's photons (or fewer, with loss), and an exact probability above 1e-20, with indistinguishable or partially distinguishable photons, with and without loss, by either method")
  (with-factors ((m (integers 1 5)) (n (integers 0 4)) (d (integers 0 2)) (lossy (one-of '(nil t)))
                 (bunched (one-of '(nil t))) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (n (if bunched n (min n m)))
           (input (if bunched (random-input prng m n) (distinct-input prng m n)))
           (gram (and (plusp d) (gram-matrix (random-states prng n d))))
           (u (if lossy (random-contraction prng m) (haar (prng-below prng (expt 2 40)) m)))
           (samples (handler-bind ((method-substituted #'muffle-warning))
                      (if lossy
                          (lossy-boson-samples u input 30 :gram gram :uniform (lambda () (prng-float prng)))
                          (boson-samples u input 30 :gram gram :uniform (lambda () (prng-float prng)))))))
      (expect-equal 30 (length samples))
      (dolist (s samples)
        (expect (and (fock-state-p s) (= (length s) m)) (format nil "~S is a pattern of ~D modes" s m))
        (if lossy
            (expect (<= (reduce #'+ s) n) (format nil "~S has at most ~D photons" s n))
            (expect-equal n (reduce #'+ s) :description (format nil "~S keeps the photons" s)))
        (let ((p (if lossy
                     (lossy-output-probability u input s :gram gram)
                     (output-probability u input s :gram gram))))
          (expect (> p 1d-20) (format nil "~S from ~S has probability ~S" s input p)))))))

(deftest samples-are-reproducible
    (:suite sampling :trials 60 :evidence (:max-failure-rate 1/20)
     :claim "Samples are a function of the uniform numbers: the same UNIFORM source, or copies of one random state, give the same samples, by either method, with and without loss and a Gram matrix; and each sample is a fresh list")
  (with-factors ((m (integers 1 4)) (n (integers 0 3)) (d (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (n (min n m))
           (input (distinct-input prng m n))
           (gram (and (plusp d) (gram-matrix (random-states prng n d))))
           (u (haar (prng-below prng (expt 2 40)) m))
           (tr (random-contraction prng m))
           (s (prng-below prng (expt 2 40))))
      (dolist (method '(:clifford-clifford :table))
        (expect-equal (boson-samples u input 10 :gram gram :method method :uniform (uniform-from s))
                      (boson-samples u input 10 :gram gram :method method :uniform (uniform-from s))
                      :description (format nil "~S, same uniforms" method))
        (expect-equal (lossy-boson-samples tr input 10 :gram gram :method method :uniform (uniform-from s))
                      (lossy-boson-samples tr input 10 :gram gram :method method :uniform (uniform-from s))
                      :description (format nil "~S, lossy, same uniforms" method))
        (let ((state (make-random-state t)))
          (expect-equal (boson-samples u input 10 :gram gram :method method :random-state (make-random-state state))
                        (boson-samples u input 10 :gram gram :method method :random-state (make-random-state state))
                        :description (format nil "~S, copies of a random state" method))))
      (let ((samples (boson-samples u input 3 :method :table :uniform (uniform-from s))))
        (expect (and (not (eq (first samples) (second samples)))
                     (not (eq (second samples) (third samples))))
                "the table hands out fresh patterns")))))

;;; ------------------------------------------------------------------
;;; F6.1  Clifford-Clifford against the exact distributions

(deftest clifford-clifford-matches-exact
    (:suite sampling :trials 1
     :claim "Clifford-Clifford samples of collision-free inputs through Haar-random unitaries fit OUTPUT-DISTRIBUTION by Pearson's test, 4000 samples a case, 7 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let ((prng (make-prng seed)))
      (check-chi-squared
       (loop for (m n) in '((2 2) (3 2) (3 3) (4 2) (4 3) (5 3) (5 4))
             collect (let ((u (haar (prng-below prng (expt 2 40)) m))
                           (input (distinct-input prng m n)))
                       (list (intern (format nil "M~D-N~D" m n) :keyword)
                             (boson-samples u input +chi-squared-samples+ :uniform (lambda () (prng-float prng)))
                             (output-distribution u input))))))))

(defun random-parts (prng rows columns)
  "A ROWS x COLUMNS array of double-floats in [-1, 1), one in eight of them
0 and one in eight times 1e-70 or 1e-130, below which products are set to
zero."
  (let ((parts (make-array (list rows columns) :element-type 'double-float)))
    (dotimes (i (* rows columns) parts)
      (let ((x (- (* 2 (prng-float prng)) 1)))
        (setf (row-major-aref parts i)
              (case (prng-below prng 16) ((0 1) 0d0) (2 (* x 1d-70)) (3 (* x 1d-130)) (t x)))))))

(deftest sampler-keeps-its-bits
    (:suite sampling :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "The typed loops of the sampler give exactly the numbers of 0.3.0's, for 1 to 9 photons in as many modes or more: the column-deleted minors, and the rows drawn from the same uniform numbers, for amplitudes of any size, those set to zero included")
  (with-factors ((n (integers 1 9)) (spare (integers 0 6)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (m (+ n spare))
           (re (random-parts prng m n))
           (im (random-parts prng m n))
           (rows (make-array n :element-type 'fixnum)))
      (dotimes (i n) (setf (aref rows i) (prng-below prng m)))
      (flet ((minors (function scale)
               (let ((a (make-array n :element-type 'double-float))
                     (b (make-array n :element-type 'double-float)))
                 (flet ((scaled (parts)
                          (let ((result (make-array (list m n) :element-type 'double-float)))
                            (dotimes (i (* m n) result)
                              (setf (row-major-aref result i) (* scale (row-major-aref parts i)))))))
                   (funcall function (scaled re) (scaled im) rows n a b))
                 (list (coerce a 'list) (coerce b 'list)))))
        ;; at 1e-65 the minors of two photons are small, but not negligible
        (dolist (scale '(1d0 1d-65))
          (expect-equal (minors #'cl-photonic/tests/reference::column-deleted-minors scale)
                        (minors #'cl-photonic/sampling::column-deleted-minors scale)
                        :test #'equalp)))
      (let ((draw-seed (prng-below prng (expt 2 40))))
        (expect-equal (cl-photonic/tests/reference::clifford-clifford re im (uniform-from draw-seed))
                      (cl-photonic/sampling::clifford-clifford re im (uniform-from draw-seed)))))))

(deftest minors-in-chunks
    (:suite sampling :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "The sampler's sum over subsets can start at any subset, and gives the same bits whatever the order in which its chunks are computed, for 1 to 8 columns")
  (with-factors ((k (integers 1 8)) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (check-minor-chunks (random-parts prng 8 k) (random-parts prng 8 k) k (prng-below prng k) 16))))

(defun check-minor-chunks (re im k l chunk)
  "CHECK-CHUNKS on minor L of the first K columns of RE and IM, from their
first K - 1 rows."
  (let ((rows (make-array k :element-type 'fixnum :initial-contents (loop for i below k collect i))))
    (multiple-value-bind (block-re block-im) (cl-photonic/sampling::rows-of re im rows (1- k) k)
      (flet ((minor (first count)
               (let ((a (make-array k :element-type 'double-float))
                     (b (make-array k :element-type 'double-float)))
                 (cl-photonic/sampling::minors-chunk block-re block-im k first count a b)
                 (values (aref a l) (aref b l)))))
        (check-chunks #'minor (ash 1 k) chunk)))))

(deftest minors-of-several-chunks (:suite sampling :claim "At 14 columns, four chunks, each minor is its chunks' sum along the fixed tree exactly, and 0.3.0's within 1e-14")
  (let* ((k 14)
         (u (random-unitary k :uniform (uniform-from 14)))
         (re (make-array (list k k) :element-type 'double-float))
         (im (make-array (list k k) :element-type 'double-float))
         (rows (make-array k :element-type 'fixnum :initial-contents (loop for i below k collect i))))
    (dotimes (i (* k k))
      (setf (row-major-aref re i) (realpart (row-major-aref u i))
            (row-major-aref im i) (imagpart (row-major-aref u i))))
    (check-minor-chunks re im k 5 cl-photonic/matrices::+chunk-terms+)
    (flet ((minors (function)
             (let ((a (make-array k :element-type 'double-float)) (b (make-array k :element-type 'double-float)))
               (funcall function re im rows k a b)
               (concatenate 'vector a b))))
      (let ((new (minors #'cl-photonic/sampling::column-deleted-minors)))
        (expect (every (lambda (x y) (< (abs (- x y)) 1d-14))
                       new (minors #'cl-photonic/tests/reference::column-deleted-minors)))
        (multiple-value-bind (block-re block-im) (cl-photonic/sampling::rows-of re im rows (1- k) k)
          (dotimes (l k)
            (multiple-value-bind (x y)
                (cl-photonic/matrices::sum-terms
                 (lambda (first count)
                   (let ((a (make-array k :element-type 'double-float)) (b (make-array k :element-type 'double-float)))
                     (cl-photonic/sampling::minors-chunk block-re block-im k first count a b)
                     (values (aref a l) (aref b l))))
                 (ash 1 k) 1)
              (expect-equal (list x y) (list (aref new l) (aref new (+ k l)))))))))))

;;; Several photons in one mode.  The algorithm's own distribution is
;;; computed without drawing: every order of the columns, forced through the
;;; uniform numbers the shuffle takes, and every sequence of rows, with the
;;; weights the sampler would draw it by.

(defun shuffle-numbers (photons)
  "Every list of uniform numbers that decides the order of PHOTONS columns:
one list for each order, all orders alike."
  (loop with lists = (list '())
        for i from 1 below photons
        do (setf lists (loop for rest in lists
                             nconc (loop for j to i collect (cons (/ (+ j 0.5d0) (1+ i)) rest))))
        finally (return lists)))

(defun algorithm-distribution (unitary input gram)
  "The distribution of the patterns the sampler draws for INPUT, with the Gram
matrix GRAM, through UNITARY, as a hash table of probabilities by pattern."
  (let* ((n (reduce #'+ input))
         (m (length input))
         (modes (cl-photonic/sampling::photon-modes input))
         (states (cl-photonic/sampling::internal-states 'test gram n))
         (orders (shuffle-numbers n))
         (rows (make-array n :element-type 'fixnum :initial-element 0))
         (table (make-hash-table :test #'equal)))
    (dolist (numbers orders table)
      (multiple-value-bind (re im d)
          (cl-photonic/sampling::column-parts unitary modes states (lambda () (pop numbers)))
        (labels ((walk (k probability)
                   (if (> k n)
                       (let ((pattern (make-list m :initial-element 0)))
                         (loop for row across rows do (incf (nth (floor row d) pattern)))
                         (incf (gethash pattern table 0d0) (/ probability (length orders))))
                       (let ((minor-re (make-array n :element-type 'double-float))
                             (minor-im (make-array n :element-type 'double-float))
                             (weights (make-array (* m d) :element-type 'double-float)))
                         (cl-photonic/sampling::column-deleted-minors re im rows k minor-re minor-im)
                         (cl-photonic/sampling::outcome-weights re im k minor-re minor-im weights)
                         (loop with sum = (reduce #'+ weights)
                               for row below (* m d)
                               for w = (/ (aref weights row) sum)
                               when (> w 1d-20)
                                 do (setf (aref rows (1- k)) row)
                                    (walk (1+ k) (* probability w)))))))
          (walk 1 1d0))))))

(deftest algorithm-b-is-exact
    (:suite sampling :trials 12 :evidence (:max-failure-rate 1/4)
     :claim "The distribution Clifford and Clifford's algorithm draws from, summed over every order of the photons and every sequence of modes, is OUTPUT-DISTRIBUTION's within 1e-13 for up to 4 photons, several of them in one mode in identical or orthogonal internal states included, and isn't for two in one mode that partly overlap")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) 3))
           (a (state-in 4 0 prng)))
      (flet ((largest-difference (input states)
               (let* ((gram (gram-matrix states))
                      (table (algorithm-distribution u input gram)))
                 (loop for (pattern . p) in (output-distribution u input :gram gram)
                       maximize (abs (- p (gethash pattern table 0d0))))))
             (extra (l) (loop for k below 6 collect (if (= k l) 1 0)))
             (main () (append (state-in 4 0 prng) '(0 0))))
        (let ((a (append a '(0 0))) (b (main)) (c (main)))
          (loop for (input . states) in (list (list '(1 1 1) a b c)
                                              (list '(0 2 0) a a)
                                              (list '(2 1 0) a a b)
                                              (list '(2 0 2) a a b b)
                                              (list '(1 0 3) b a a a)
                                              (list '(2 1 0) a (extra 4) b)
                                              (list '(2 2 0) a (extra 4) b (extra 5))
                                              (list '(0 1 3) b a (extra 4) a))
                do (let ((difference (largest-difference input states)))
                     (expect (< difference 1d-13) (format nil "~S: off by ~,2E" input difference)))))
        ;; two states in one mode at 45 degrees: the check can fail
        (let ((h (sqrt 0.5d0)))
          (expect (> (largest-difference '(2 1 0) (list '(1 0) (list h h) '(1 0))) 1d-6)
                  "a partly overlapping pair is off"))))))

(deftest bunched-sampling-matches-exact
    (:suite sampling :trials 1
     :claim "Samples of inputs with several photons in one mode, in identical or orthogonal internal states, with and without loss, fit the exact distributions by Pearson's test, with no METHOD-SUBSTITUTED warning, 4000 samples a case, 7 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) 3))
           (v (haar (prng-below prng (expt 2 40)) 4))
           (tr (random-contraction prng 3))
           (a (append (state-in 2 0 prng) '(0 0)))
           (b (append (state-in 2 0 prng) '(0 0)))
           (pairs (gram-matrix (list a '(0 0 1 0) b '(0 0 0 1))))
           (triple (gram-matrix (list a a '(0 0 1 0))))
           (substitutions '())
           (cases (capturing-substitutions (substitutions)
                    (flet ((exact (label network input &optional gram)
                             (list label
                                   (boson-samples network input +chi-squared-samples+ :gram gram
                                                  :uniform (lambda () (prng-float prng)))
                                   (output-distribution network input :gram gram)))
                           (lossy (label input &optional gram)
                             (list label
                                   (lossy-boson-samples tr input +chi-squared-samples+ :gram gram
                                                        :uniform (lambda () (prng-float prng)))
                                   (lossy-output-distribution tr input :gram gram))))
                      (list (exact :two (balanced) '(2 0))
                            (exact :two-and-one u '(2 1 0))
                            (exact :three-and-one v '(0 3 0 1))
                            (exact :two-with-extras v '(2 0 2 0) pairs)
                            (exact :two-alike-and-an-extra u '(0 0 3) triple)
                            (lossy :lossy '(1 2 0))
                            (lossy :lossy-extras '(2 2 0) pairs))))))
      (expect-equal '() substitutions :description "none falls back to the table")
      (check-chi-squared cases))))

(deftest substitution-needs-a-partial-overlap (:suite sampling :claim "The samplers fall back to :TABLE, with METHOD-SUBSTITUTED, exactly when two photons in one input mode have internal states that partly overlap: not for identical or orthogonal states, up to a phase and 1e-12, nor for partly overlapping photons in different modes")
  (let* ((h (sqrt 0.5d0))
         (almost (sqrt (- 1 1d-12))))
    (loop for (input states substituted) in `(((2 0 0) ((1 0) (1 0)) nil)
                                              ((2 0 0) ((1 0) (#C(0 1) 0)) nil)
                                              ((2 0 0) ((1 0) (0 1)) nil)
                                              ((0 3 0) ((1 0) (0 1) (1 0)) nil)
                                              ((1 1 0) ((1 0) (,h ,h)) nil)
                                              ((1 2 0) ((,h ,h) (1 0) (0 1)) nil)
                                              ((2 0 0) ((1 0) (,h ,h)) t)
                                              ((2 0 0) ((1 0) (1d-6 ,almost)) t)
                                              ((0 3 0) ((1 0) (0 1) (,h ,h)) t)
                                              ((0 3 0) ((1 0 0) (0 1 0) (,h 0 ,h)) t)
                                              ((1 0 2) ((1 0) (1 0) (0.8d0 0.6d0)) t))
          do (let ((gram (gram-matrix states))
                   (substitutions '()))
               (capturing-substitutions (substitutions)
                 (boson-samples (identity-matrix 3) input 2 :gram gram)
                 (lossy-boson-samples (identity-matrix 3) input 2 :gram gram))
               (expect-equal (and substituted '((lossy-boson-samples :clifford-clifford :table)
                                                (boson-samples :clifford-clifford :table)))
                             substitutions :description (format nil "~S ~S" input states)))))
  (let ((substitutions '()))
    (capturing-substitutions (substitutions)
      (expect-equal 1 (length (boson-samples (identity-matrix 3) '(0 14 0) 1))
                    :description "14 photons in one mode, without a table"))
    (expect-equal '() substitutions)))

(deftest samples-keep-their-values (:suite sampling :claim "Inputs with at most one photon in each mode give the samples 0.4.0 gave from the same random stream, with and without a Gram matrix and loss")
  ;; Each pattern is written as a decimal number, one digit a mode.
  (let ((u (random-unitary 6 :random-state (make-random-stream 50))))
    (flet ((samples (function network &rest arguments)
             (mapcar (lambda (s) (reduce (lambda (a n) (+ (* 10 a) n)) s))
                     (apply function network '(1 0 1 1 0 1) 8 :random-state (make-random-stream 51) arguments))))
      (expect-equal '(200200 2101 1300 100300 200200 100300 200020 101011) (samples #'boson-samples u))
      (expect-equal '(210001 100201 1300 100300 200200 12100 110002 11011) (samples #'boson-samples u :gram (uniform-gram-matrix 4 0.6d0)))
      (expect-equal '(3000 10001 1030 100011 110000 10003 110000 100001)
                    (samples #'lossy-boson-samples
                             (let ((lossy (make-complex-matrix 6 6)))
                               (dotimes (i 36 lossy)
                                 (setf (row-major-aref lossy i) (* 0.8d0 (row-major-aref u i))))))))))

(deftest table-method-matches-exact
    (:suite sampling :trials 1
     :claim "Inputs with two photons in one mode that partly overlap are sampled by the :TABLE method, with METHOD-SUBSTITUTED signalled from the sampler, and :TABLE samples fit the exact distributions by Pearson's test, 4000 samples a case, 6 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (uniform (lambda () (prng-float prng)))
           (substitutions '())
           (u3 (haar (prng-below prng (expt 2 40)) 3))
           (u4 (haar (prng-below prng (expt 2 40)) 4))
           (tr (random-contraction prng 3))
           (h (sqrt 0.5d0))
           ;; every pair partly overlaps, with a complex triad phase
           (gram (gram-matrix (list '(1 0) '(0.6d0 #C(0 0.8d0)) (list h h))))
           (cases
             (capturing-substitutions (substitutions)
               (list (list :overlapping-3 (boson-samples u3 '(2 1 0) +chi-squared-samples+ :uniform uniform :gram gram)
                           (output-distribution u3 '(2 1 0) :gram gram))
                     (list :overlapping-in-one (boson-samples u3 '(0 3 0) +chi-squared-samples+ :uniform uniform :gram gram)
                           (output-distribution u3 '(0 3 0) :gram gram))
                     (list :overlapping-lossy
                           (lossy-boson-samples tr '(1 2 0) +chi-squared-samples+ :uniform uniform :gram gram)
                           (lossy-output-distribution tr '(1 2 0) :gram gram))))))
      (expect-equal '((lossy-boson-samples :clifford-clifford :table)
                      (boson-samples :clifford-clifford :table)
                      (boson-samples :clifford-clifford :table))
                    substitutions :description "one METHOD-SUBSTITUTED per call")
      (setf substitutions '())
      (check-chi-squared
       (append cases
               (capturing-substitutions (substitutions)
                 (list (list :table-bunched (boson-samples u3 '(2 1 0) +chi-squared-samples+ :method :table :uniform uniform)
                             (output-distribution u3 '(2 1 0)))
                       (list :table-4 (boson-samples u4 '(1 0 1 1) +chi-squared-samples+ :method :table :uniform uniform)
                             (output-distribution u4 '(1 0 1 1)))
                       (list :table-lossy-gram
                             (lossy-boson-samples tr '(1 1 1) +chi-squared-samples+ :method :table :gram gram :uniform uniform)
                             (lossy-output-distribution tr '(1 1 1) :gram gram))))))
      (expect-equal '() substitutions :description ":TABLE asked for is no substitution"))))

;;; ------------------------------------------------------------------
;;; F6.2  Partially distinguishable and lossy sampling

(deftest distinguishable-sampling-matches-exact
    (:suite sampling :trials 1
     :claim "Sampling partially distinguishable photons, with their internal states as further modes, fits OUTPUT-DISTRIBUTION with their Gram matrix by Pearson's test, from fully distinguishable to identical internal states and with a complex Gram matrix whose triad phase changes the distribution, 4000 samples a case, 8 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let ((prng (make-prng seed)))
      (check-chi-squared
       (loop for (m n gram) in (list (list 2 2 (uniform-gram-matrix 2 0))
                                     (list 2 2 (uniform-gram-matrix 2 0.7d0))
                                     (list 3 3 (uniform-gram-matrix 3 0.5d0))
                                     (list 3 2 :random) (list 4 3 :random) (list 5 3 :random)
                                     (list 4 4 :random) (list 3 3 :triad))
             for k from 0
             ;; :TRIAD: three photons on a tritter (the 3-mode Fourier
             ;; matrix), with S[j, j+1] = (1/2) e^(i pi/6) cyclically.  The
             ;; triad phase arg(S12 S23 S31) = pi/2 swaps the probabilities
             ;; of (2 1 0) and (2 0 1) between S and its transpose (0.087
             ;; against 0.135), so sampling with conjugated internal states
             ;; fails here; two photons, or a real or rank-one Gram matrix,
             ;; can't tell S from its transpose.
             collect (let* ((u (if (eq gram :triad)
                                   (let ((w (cis (/ (* 2 pi) 3))))
                                     (apply #'cm (loop for j below 3
                                                       collect (loop for l below 3
                                                                     collect (/ (expt w (* j l)) (sqrt 3d0))))))
                                   (haar (prng-below prng (expt 2 40)) m)))
                            (input (if (eq gram :triad) '(1 1 1) (distinct-input prng m n)))
                            (gram (case gram
                                    (:random (gram-matrix (random-states prng n (1+ (prng-below prng 3)))))
                                    (:triad (let ((a (* 0.5d0 (cis (/ pi 6)))))
                                              (cm (list 1 a (conjugate a))
                                                  (list (conjugate a) 1 a)
                                                  (list a (conjugate a) 1))))
                                    (t gram))))
                       (list (intern (format nil "CASE-~D" k) :keyword)
                             (boson-samples u input +chi-squared-samples+ :gram gram
                                            :uniform (lambda () (prng-float prng)))
                             (output-distribution u input :gram gram))))))))

(deftest lossy-sampling-matches-exact
    (:suite sampling :trials 1
     :claim "Lossy samples, through the dilation, fit LOSSY-OUTPUT-DISTRIBUTION by Pearson's test, with indistinguishable and partially distinguishable photons, 4000 samples a case, 6 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let ((prng (make-prng seed)))
      (check-chi-squared
       (loop for (m n distinguishable) in '((1 1 nil) (2 2 nil) (3 2 nil) (3 3 nil) (2 2 t) (4 3 t))
             collect (let* ((tr (random-contraction prng m))
                            (input (distinct-input prng m n))
                            (gram (and distinguishable (gram-matrix (random-states prng n 2)))))
                       (list (intern (format nil "M~D-N~D~:[~;-GRAM~]" m n distinguishable) :keyword)
                             (lossy-boson-samples tr input +chi-squared-samples+ :gram gram
                                                  :uniform (lambda () (prng-float prng)))
                             (lossy-output-distribution tr input :gram gram))))))))

;;; Past the exact distributions of OUTPUT-DISTRIBUTION with a Gram matrix
;;; (*DISTINGUISHABILITY-LIMIT* photons), the joint distribution of two
;;; output counts (n_j, n_k) still has an exact form in two cases: fully
;;; distinguishable photons, each of which lands in mode j, mode k or
;;; elsewhere independently, and groups of photons whose internal states
;;; are orthogonal from group to group, whose counts add independently.
;;; The test compares those marginals by Pearson's test.  (A z-test on the
;;; sample means of n_j n_k was tried first; with eight identical photons
;;; that product is skewed enough that the test rejected the correct
;;; sampler about one run in twenty, where it claimed one in a thousand.)

(defun joint-marginal (distribution j k)
  "The distribution of the counts (n_J n_K) under DISTRIBUTION, as an alist
((a b) . probability)."
  (let ((table (make-hash-table :test #'equal)))
    (loop for (pattern . p) in distribution
          do (incf (gethash (list (nth j pattern) (nth k pattern)) table 0d0) p))
    (loop for key being the hash-keys of table using (hash-value p) collect (cons key p))))

(defun convolve-marginals (a b)
  "The distribution of the sum of independent count pairs distributed as A
and B, alists ((x y) . probability)."
  (let ((table (make-hash-table :test #'equal)))
    (loop for ((x1 y1) . p) in a
          do (loop for ((x2 y2) . q) in b
                   do (incf (gethash (list (+ x1 x2) (+ y1 y2)) table 0d0) (* p q))))
    (loop for key being the hash-keys of table using (hash-value p) collect (cons key p))))

(defun distinguishable-marginal (u modes j k)
  "The distribution of (n_J n_K) for fully distinguishable photons in
MODES through U: the convolution of one photon's three outcomes each."
  (reduce #'convolve-marginals
          (mapcar (lambda (i)
                    (let ((pj (expt (abs (aref u j i)) 2))
                          (pk (expt (abs (aref u k i)) 2)))
                      (list (cons '(1 0) pj) (cons '(0 1) pk) (cons '(0 0) (max 0d0 (- 1 pj pk))))))
                  modes)
          :initial-value (list (cons '(0 0) 1d0))))

(defun state-in (dimension first prng)
  "A random unit vector of DIMENSION complex numbers that is zero before
index FIRST, as a list."
  (let* ((v (loop for l below dimension collect (if (< l first) 0d0 (random-complex prng))))
         (norm (sqrt (reduce #'+ (mapcar (lambda (z) (expt (abs z) 2)) v)))))
    (mapcar (lambda (z) (/ z norm)) v)))

(deftest many-photon-marginals
    (:suite sampling :trials 1
     :claim "With 7 identical photons, 9 fully distinguishable photons, and 9 photons in two mutually distinguishable groups, one of 5 identical photons and one of 4 with random internal states (both past *DISTINGUISHABILITY-LIMIT*), in 9 modes, the joint counts of two output modes fit their exact distributions by Pearson's test, 2000 samples a case, 6 checks, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (uniform (lambda () (prng-float prng)))
           (m 9)
           (cases '()))
      (flet ((add (label u input gram exact-marginal)
               (let ((draws (boson-samples u input 2000 :gram gram :uniform uniform)))
                 (loop for (j k) in '((0 1) (4 8))
                       do (push (list (intern (format nil "~A-~D-~D" label j k) :keyword)
                                      (mapcar (lambda (s) (list (nth j s) (nth k s))) draws)
                                      (funcall exact-marginal j k))
                                cases)))))
        (let* ((u (haar (prng-below prng (expt 2 40)) m))
               (input '(1 1 1 1 1 1 1 0 0))
               (exact (output-distribution u input)))
          (add :identical u input nil (lambda (j k) (joint-marginal exact j k))))
        (let ((u (haar (prng-below prng (expt 2 40)) m))
              (input (make-list m :initial-element 1)))
          (add :distinguishable u input (uniform-gram-matrix m 0)
               (lambda (j k) (distinguishable-marginal u (loop for i below m collect i) j k))))
        (let* ((u (haar (prng-below prng (expt 2 40)) m))
               (input (make-list m :initial-element 1))
               (group-a (make-list 5 :initial-element '(1 0 0 0)))
               (group-b (loop repeat 4 collect (state-in 4 1 prng)))
               (a (output-distribution u '(1 1 1 1 1 0 0 0 0)))
               (b (output-distribution u '(0 0 0 0 0 1 1 1 1) :gram (gram-matrix group-b))))
          (add :groups u input (gram-matrix (append group-a group-b))
               (lambda (j k) (convolve-marginals (joint-marginal a j k) (joint-marginal b j k))))))
      (check-chi-squared (nreverse cases)))))

;;; ------------------------------------------------------------------
;;; Underflow, limits and hostile arguments

(deftest sampling-strict-float-traps (:suite sampling :claim "With underflow trapped, as on CLISP and ABCL, sampling a network, a Gram matrix and a loss with entries of 1e-152, whose products of three would underflow, signals nothing and gives the near-certain answers")
  (let* ((e 1d-152)
         (u (cm (list 1 e 0) (list (- e) 1 e) (list 0 (- e) 1)))
         (gram (cm (list 1 e e) (list e 1 e) (list e e 1)))
         (tr (cm (list 0.5d0 e 0) (list e 0.5d0 0) (list 0 0 1)))
         (all (make-list 20 :initial-element '(1 1 1))))
    (expect-equal all (with-strict-float-traps (boson-samples u '(1 1 1) 20 :uniform (uniform-from 5))))
    (expect-equal all (with-strict-float-traps (boson-samples u '(1 1 1) 20 :gram gram :uniform (uniform-from 6))))
    (let ((lossy (with-strict-float-traps (lossy-boson-samples tr '(1 1 1) 20 :uniform (uniform-from 7)))))
      (expect (every (lambda (s) (and (<= (first s) 1) (<= (second s) 1) (= (third s) 1))) lossy)
              (format nil "lossy samples ~S" lossy)))))

(deftest sampling-limits (:suite sampling :claim "The samplers refuse more photons than *PHOTON-LIMIT*, and the :TABLE method more partially distinguishable photons than *DISTINGUISHABILITY-LIMIT*, with PHOTON-LIMIT-EXCEEDED from the sampler called, and reject limits out of range")
  (flet ((refusal (thunk)
           (handler-case (progn (handler-bind ((method-substituted #'muffle-warning)) (funcall thunk)) :no-error)
             (photon-limit-exceeded (c) (list (photonic-condition-operator c)
                                              (photon-limit-exceeded-photons c)
                                              (photon-limit-exceeded-limit c))))))
    (let ((*photon-limit* 2))
      (expect-equal '(boson-samples 3 2) (refusal (lambda () (boson-samples (identity-matrix 3) '(1 1 1) 1))))
      (expect-equal '(lossy-boson-samples 3 2) (refusal (lambda () (lossy-boson-samples (identity-matrix 1) '(3) 1))))
      (expect-equal '(boson-samples 3 2) (refusal (lambda () (boson-samples (identity-matrix 1) '(3) 1 :method :table))))
      (expect-equal :no-error (refusal (lambda () (boson-samples (identity-matrix 2) '(1 1) 1)))
                    :description "at the limit it samples"))
    (let ((*distinguishability-limit* 2))
      (expect-equal '(boson-samples 3 2)
                    (refusal (lambda () (boson-samples (identity-matrix 3) '(1 1 1) 1 :method :table
                                                                                   :gram (uniform-gram-matrix 3 0)))))
      (expect-equal '(boson-samples 3 2)
                    (refusal (lambda () (boson-samples (identity-matrix 2) '(2 1) 1 :gram (uniform-gram-matrix 3 1/2))))
                    :description "a partly overlapping pair in one mode falls back to :TABLE, so the limit applies")
      (expect-equal :no-error
                    (refusal (lambda () (boson-samples (identity-matrix 2) '(2 1) 1 :gram (uniform-gram-matrix 3 0))))
                    :description "a distinguishable pair in one mode doesn't")
      (expect-equal :no-error
                    (refusal (lambda () (boson-samples (identity-matrix 3) '(1 1 1) 1 :gram (uniform-gram-matrix 3 0))))
                    :description "label sampling isn't bound by it"))
    (let ((*distinguishability-limit* 21))
      (expect-argument-error (*distinguishability-limit* boson-samples)
                             (boson-samples (balanced) '(1 1) 1 :method :table :gram (uniform-gram-matrix 2 0))))
    (let ((*photon-limit* :many))
      (expect-argument-error (*photon-limit* lossy-boson-samples) (lossy-boson-samples (balanced) '(1 0) 1)))))

(deftest sampling-argument-errors (:suite sampling :claim "The samplers reject wrong networks, inputs, counts, methods, Gram matrices and uniform sources: ARGUMENT-ERROR for what isn't one, NOT-UNITARY for a matrix that isn't unitary, DIMENSION-MISMATCH for the wrong size")
  (let ((bs (balanced)))
    (expect-argument-error (unitary boson-samples) (boson-samples (make-complex-matrix 2 3) '(1 0) 1))
    (expect (typep (nth-value 1 (ignore-errors (boson-samples (cm '(1 1) '(0 1)) '(1 0) 1))) 'not-unitary))
    (expect-argument-error (input boson-samples) (boson-samples bs '(1 . 0) 1))
    (expect-argument-error (input lossy-boson-samples) (lossy-boson-samples bs '(-1 0) 1))
    (expect-equal '(boson-samples (2) (3))
                  (handler-case (boson-samples bs '(1 0 0) 1)
                    (dimension-mismatch (c) (list (photonic-condition-operator c)
                                                  (dimension-mismatch-expected c) (dimension-mismatch-actual c)))))
    (expect (typep (nth-value 1 (ignore-errors (lossy-boson-samples (cm '(0.5)) '(1 0) 1))) 'dimension-mismatch))
    (expect-argument-error (count boson-samples) (boson-samples bs '(1 0) -1))
    (expect-argument-error (count boson-samples) (boson-samples bs '(1 0) 1.5))
    (expect-argument-error (method boson-samples) (boson-samples bs '(1 0) 1 :method :glynn))
    (expect-argument-error (gram boson-samples) (boson-samples bs '(1 1) 1 :gram (cm '(1 1) '(0 1))))
    (expect-argument-error (gram boson-samples) (boson-samples bs '(1 1) 1 :gram (cm '(2 0) '(0 1))))
    (expect-argument-error (gram boson-samples) (boson-samples bs '(1 1) 1 :gram '((1 0) (0 1))))
    (expect-argument-error (gram lossy-boson-samples)
                           (lossy-boson-samples (identity-matrix 3) '(1 1 1) 1
                                                :gram (cm '(1 1 1) '(1 1 -1) '(1 -1 1))))
    (expect (typep (nth-value 1 (ignore-errors (boson-samples bs '(1 1) 1 :gram (uniform-gram-matrix 3 0)))) 'dimension-mismatch))
    (expect-argument-error (uniform boson-samples) (boson-samples bs '(1 0) 1 :uniform (constantly 1)))
    (expect-argument-error (uniform boson-samples) (boson-samples bs '(1 0) 1 :uniform (constantly -0.5d0)))
    (expect-argument-error (uniform boson-samples) (boson-samples bs '(1 0) 1 :uniform 0.5d0))
    (expect-argument-error (random-state boson-samples) (boson-samples bs '(1 0) 1 :random-state 42))
    (expect-argument-error (transmission lossy-boson-samples) (lossy-boson-samples (cm '(1 1) '(0 1)) '(1 0) 1))
    (expect-argument-error (transmission lossy-boson-samples) (lossy-boson-samples (make-complex-matrix 2 3) '(1 0) 1))
    (expect-argument-error (samples sample-distribution) (sample-distribution '((1 0) (1))))
    (expect-argument-error (samples sample-distribution) (sample-distribution '((1 0) . 2)))
    (expect-argument-error (samples sample-distribution) (sample-distribution '((1.0 0))))))

(defun sampling-hostile-calls (x)
  "One call of each sampling operator with X in a place that wants
something else."
  (let ((bs (balanced))
        (count (if (integerp x) (min x 3) x)))
    (list (lambda () (boson-samples x '(1 0) 2))
          (lambda () (boson-samples bs x 2))
          (lambda () (boson-samples bs '(1 1) count))
          (lambda () (boson-samples bs '(1 1) 2 :gram x))
          (lambda () (boson-samples bs '(1 1) 2 :method x))
          (lambda () (boson-samples bs '(1 1) 2 :random-state x))
          (lambda () (lossy-boson-samples x '(1 0) 2))
          (lambda () (lossy-boson-samples bs x 2))
          (lambda () (lossy-boson-samples bs '(1 0) count))
          (lambda () (lossy-boson-samples bs '(1 1) 2 :gram x))
          (lambda () (lossy-boson-samples bs '(2 0) 2 :method x))
          (lambda () (sample-distribution x))
          (lambda () (sample-distribution (list x))))))

(deftest sampling-hostile-arguments (:suite sampling :claim "Every sampling operator, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (loop for call in (sampling-hostile-calls x)
          for which from 0
          do (expect-equal :fine
                           (handler-case (handler-bind ((method-substituted #'muffle-warning))
                                           (funcall call) :fine)
                             (photonic-error () :fine)
                             (error (c) (list :other-error (type-of c)
                                              (let ((*print-circle* t)) (princ-to-string c)))))
                           :description (let ((*print-circle* t)) (format nil "operator ~D with ~S" which x))))))

;;; ------------------------------------------------------------------

(deftest every-sampling-export-is-covered (:suite sampling :claim "Every symbol the sampling package exports is one this suite tests, and the layer imports only the matrices, permanents and photons symbols it needs")
  (let ((named '(sampling-methods boson-samples lossy-boson-samples sample-distribution)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/sampling))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (s named)
      (expect (fboundp s) (format nil "~S is a function" s))
      (expect (stringp (documentation s 'function)) (format nil "~S has a docstring" s))))
  (flet ((imported-from (layer)
           (sort (loop for s being the present-symbols of '#:cl-photonic/sampling
                       when (eq (symbol-package s) (find-package layer))
                         collect (symbol-name s))
                 #'string<)))
    (expect-equal (list "*UNITARITY-TOLERANCE*" "+CHUNK-TERMS+" "COMPLEX-MATRIX-P" "ENSURE-UNITARY" "MAKE-PARTS" "PARTS") (imported-from '#:cl-photonic/matrices))
    (expect-equal (list "*PHOTON-LIMIT*" "GRAY-CODE" "LOWEST-BIT") (imported-from '#:cl-photonic/permanents))
    (expect-equal (list "*DISTINGUISHABILITY-LIMIT*" "FOCK-STATE-P" "LOSS-DILATION"
                        "LOSSY-OUTPUT-DISTRIBUTION" "OUTPUT-DISTRIBUTION")
                  (imported-from '#:cl-photonic/photons))))
