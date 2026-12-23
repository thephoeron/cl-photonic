;;;; tests/hafnians.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the hafnians layer (ROADMAP.md, 0.3.0): both methods against an
;;; enumeration of the matchings in exact rational arithmetic, against the
;;; permanent, their symmetries, the size limit, and hostile arguments.  The
;;; enumeration shares no code with the library, so it is the reference the
;;; two methods, and the extension of Bjorklund's algorithm to loops, are
;;; judged by.  The helpers CM, SEEDS, RANDOM-MATRIX and EXPECT-ARGUMENT-ERROR
;;; come from tests/matrices.lisp, NAIVE-PERMANENT, TO-COMPLEX-DOUBLE,
;;; CLOSE-NUMBER-P, COMPLEX-DOUBLE-NUMBER-P and FACTORIAL from
;;; tests/permanents.lisp, HOSTILE-VALUES from tests/meshes.lisp.

;;; ------------------------------------------------------------------
;;; The enumeration, used only here

(defun exact-matrix (matrix)
  "The entries of MATRIX as exact numbers, in a fresh general array."
  (let* ((n (array-dimension matrix 0))
         (a (make-array (list n n))))
    (dotimes (i n a)
      (dotimes (j n)
        (setf (aref a i j) (exact-entry (aref matrix i j)))))))

(defun enumerate-matchings (a loops &optional (weight #'identity))
  "The sum over the matchings of the indices of the exact square array A,
with loops on the diagonal when LOOPS is true, of the product of WEIGHT of
the entries used: the first free index is either a loop or paired with a
later free one.  Only entries on and above the diagonal are read."
  (labels ((sum (free)
             (if (null free)
                 1
                 (let ((i (first free)) (rest (rest free)))
                   (+ (if loops (* (funcall weight (aref a i i)) (sum rest)) 0)
                      (loop for j in rest
                            sum (* (funcall weight (aref a i j)) (sum (remove j rest)))))))))
    (sum (loop for i below (array-dimension a 0) collect i))))

(defun naive-loop-hafnian (matrix loops)
  "The loop hafnian of MATRIX (the hafnian when LOOPS is false), exactly."
  (enumerate-matchings (exact-matrix matrix) loops))

(defun hafnian-scale (matrix loops)
  "A bound on the size of every term either method adds up, at least 1: the
sum over the matchings of the products of |re| + |im| of the entries."
  (max 1d0 (coerce (enumerate-matchings (exact-matrix matrix) loops
                                        (lambda (z) (+ (abs (realpart z)) (abs (imagpart z)))))
                   'double-float)))

(defun signs-scale (matrix loops)
  "A bound on |P(d)| for every sign vector d that the :SIGNS method sums,
at least 1: sum_k S^k/k! G^(M-2k)/(M-2k)!, with S the sum of |re| + |im| over
the pairs i < j and G the same over the loops (only the term k = M/2
without loops).  Like the product of row sums for Glynn's permanent, it can
be far larger than the hafnian, and rounding follows it."
  (let* ((a (exact-matrix matrix))
         (m (array-dimension a 0))
         (size (lambda (z) (+ (abs (realpart z)) (abs (imagpart z)))))
         (s (loop for i below m sum (loop for j from (1+ i) below m sum (funcall size (aref a i j)))))
         (g (if loops (loop for i below m sum (funcall size (aref a i i))) 0)))
    (max 1d0 (coerce (loop for k from 0 to (floor m 2)
                           sum (* (/ (expt s k) (factorial k))
                                  (/ (expt g (- m (* 2 k))) (factorial (- m (* 2 k))))))
                     'double-float))))

(defun hafnian-tolerance (matrix loops method)
  "The largest rounding error allowed in a (loop) hafnian of MATRIX by
METHOD: 2.2e-16 M^2 2^(M/2) times HAFNIAN-SCALE for :PAIRS, or times the
larger of HAFNIAN-SCALE and SIGNS-SCALE for :SIGNS, for M indices, by the
same reasoning as PERMANENT-TOLERANCE with M^2 roundings to a term.
Measured on SBCL over 1500 random matrices of 0 to 11 indices, half with
loops, the largest error was 0.65 of this tolerance for :PAIRS and 0.2 of
it for :SIGNS; against HAFNIAN-SCALE alone, :SIGNS reached 9.3 times it,
which is why its bound is larger."
  (let ((m (array-dimension matrix 0)))
    (* 2.2d-16 (max 1 (* m m)) (sqrt (expt 2d0 m))
       (if (eq method :signs)
           (max (hafnian-scale matrix loops) (signs-scale matrix loops))
           (hafnian-scale matrix loops)))))

(defun random-symmetric (seed n)
  "A random symmetric N x N complex matrix from the seed SEED: the entries on
and above the diagonal of RANDOM-MATRIX, mirrored below it."
  (let ((a (random-matrix (make-prng seed) n n)))
    (dotimes (i n a)
      (dotimes (j i)
        (setf (aref a i j) (aref a j i))))))

(defun ones-matrix (n)
  "The N x N matrix of ones."
  (make-complex-matrix n n :initial-element 1))

(defun matching-count (n loops)
  "The number of matchings of N indices: (N-1)!! perfect matchings for even
N without loops, the telephone numbers with them."
  (cond ((zerop n) 1)
        (loops (if (= n 1) 1 (+ (matching-count (1- n) t) (* (1- n) (matching-count (- n 2) t)))))
        ((oddp n) 0)
        (t (* (1- n) (matching-count (- n 2) nil)))))

;;; ------------------------------------------------------------------
;;; Known answers

(deftest naive-hafnian-known (:suite hafnians :claim "The tests' enumeration gives the known hafnians and loop hafnians of small matrices exactly")
  (expect-equal 1 (naive-loop-hafnian (make-complex-matrix 0 0) nil))
  (expect-equal 1 (naive-loop-hafnian (make-complex-matrix 0 0) t))
  (expect-equal #C(3 -2) (naive-loop-hafnian (cm '(#C(3 -2))) t) :description "one loop")
  (expect-equal 0 (naive-loop-hafnian (cm '(#C(3 -2))) nil) :description "no pairs of one index")
  (expect-equal 7 (naive-loop-hafnian (cm '(2 7) '(7 5)) nil) :description "one pair")
  (expect-equal 17 (naive-loop-hafnian (cm '(2 7) '(7 5)) t) :description "one pair or two loops")
  ;; a01 a23 + a02 a13 + a03 a12 = 1 6 + 2 5 + 3 4
  (expect-equal 28 (naive-loop-hafnian (cm '(0 1 2 3) '(1 0 4 5) '(2 4 0 6) '(3 5 6 0)) nil))
  (loop for n from 0 to 8
        do (expect-equal (matching-count n nil) (naive-loop-hafnian (ones-matrix n) nil)
                         :description (format nil "~D indices, (n-1)!! pairs" n))
           (expect-equal (matching-count n t) (naive-loop-hafnian (ones-matrix n) t)
                         :description (format nil "~D indices with loops" n))))

(deftest hafnian-known (:suite hafnians :claim "HAFNIAN and LOOP-HAFNIAN give the known values of small matrices by both methods, as complex double-floats: exactly for the empty matrix, an odd size and zeros, and otherwise within 1e-12 of the value, since the methods scale the entries and CCL and Clasp round differently from SBCL")
  (expect-equal '(:pairs :signs) (hafnian-methods))
  (expect (not (eq (hafnian-methods) (hafnian-methods))) "a fresh list each time")
  (dolist (method (hafnian-methods))
    (flet ((h (m) (hafnian m :method method))
           (lh (m) (loop-hafnian m :method method))
           (d (value) (complex (coerce value 'double-float) 0d0)))
      (expect-equal #C(1d0 0d0) (h (make-complex-matrix 0 0)) :description (format nil "~S: empty" method))
      (expect-equal #C(1d0 0d0) (lh (make-complex-matrix 0 0)) :description (format nil "~S: empty, loops" method))
      (expect-equal #C(0d0 0d0) (h (cm '(5))) :description (format nil "~S: odd size" method))
      (expect (close-number-p #C(3d0 -2d0) (lh (cm '(#C(3 -2)))) 1d-12) (format nil "~S: one loop" method))
      (expect (close-number-p #C(7d0 0d0) (h (cm '(2 7) '(7 5))) 1d-12) (format nil "~S: one pair" method))
      (expect (close-number-p #C(17d0 0d0) (lh (cm '(2 7) '(7 5))) 1d-12)
              (format nil "~S: one pair or two loops" method))
      (expect (close-number-p #C(28d0 0d0) (h (cm '(0 1 2 3) '(1 0 4 5) '(2 4 0 6) '(3 5 6 0))) 1d-12)
              (format nil "~S: three matchings of four" method))
      (expect-equal #C(0d0 0d0) (lh (make-complex-matrix 5 5)) :description (format nil "~S: zeros" method))
      (expect (close-number-p #C(-24d0 0d0) (lh (cm '(1 0 0 0) '(0 -2 0 0) '(0 0 3 0) '(0 0 0 4))) 1d-12)
              (format nil "~S: loops alone give the diagonal's product" method))
      (loop for n from 1 to 12
            do (expect (close-number-p (d (matching-count n nil)) (h (ones-matrix n)) (* 1d-12 (matching-count n nil)))
                       (format nil "~S: ~D ones" method n))
               (expect (close-number-p (d (matching-count n t)) (lh (ones-matrix n)) (* 1d-12 (matching-count n t)))
                       (format nil "~S: ~D ones, loops" method n)))
      (expect (complex-double-number-p (h (ones-matrix 4))) (format nil "~S: a complex double-float, no -0.0" method))
      (expect (complex-double-number-p (lh (cm '(#C(0 1))))))))
  (let ((a (random-symmetric 11 12)))
    (expect-equal (loop-hafnian a :method :pairs) (loop-hafnian a) :description ":PAIRS is the default")))

;;; ------------------------------------------------------------------
;;; Cross-checks on random matrices

(deftest methods-agree-with-the-enumeration
    (:suite hafnians :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Both methods agree with the exact enumeration of matchings, with and without loops, on random symmetric complex matrices of 0 to 10 indices, within HAFNIAN-TOLERANCE")
  (with-factors ((n (integers 0 10)) (seed (seeds)) (loops (booleans)))
    (let* ((a (random-symmetric seed n))
           (exact (naive-loop-hafnian a loops)))
      (dolist (method (hafnian-methods))
        (let ((value (if loops (loop-hafnian a :method method) (hafnian a :method method)))
              (tolerance (hafnian-tolerance a loops method)))
          (observe method (/ (abs (- value exact)) tolerance))
          (expect (close-number-p value exact tolerance)
                  (format nil "~S ~S, exact ~S" method value (to-complex-double exact)))
          (expect (complex-double-number-p value)))))))

(deftest hafnian-is-a-permanent
    (:suite hafnians :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "The hafnian of [[0, G], [G^T, 0]] is the permanent of G, for random complex G of 0 to 7 rows, by both methods")
  (with-factors ((n (integers 0 7)) (seed (seeds)))
    (let* ((g (random-matrix (make-prng seed) n n))
           (block (make-complex-matrix (* 2 n) (* 2 n)))
           (tolerance (* 16 (permanent-tolerance g))))
      (dotimes (i n)
        (dotimes (j n)
          (setf (aref block i (+ n j)) (aref g i j)
                (aref block (+ n j) i) (aref g i j))))
      (let ((permanent (permanent g)))
        (dolist (method (hafnian-methods))
          (let ((hafnian (hafnian block :method method)))
            (expect (close-number-p hafnian permanent tolerance)
                    (format nil "~S: hafnian ~S, permanent ~S" method hafnian permanent))))))))

(deftest methods-agree-at-larger-sizes
    (:suite hafnians :trials 40
     :claim "The two methods agree within 1e-11 of the larger modulus on matrices of 12 to 16 indices with entries of modulus at most 1, with loops")
  (with-factors ((n (integers 12 16)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (a (make-complex-matrix n n)))
      (dotimes (i n)
        (loop for j from i below n
              do (let ((z (complex (- (* 2 (prng-float prng)) 1) (- (* 2 (prng-float prng)) 1))))
                   (setf (aref a i j) (/ z 2) (aref a j i) (/ z 2)))))
      (let ((pairs (loop-hafnian a :method :pairs))
            (signs (loop-hafnian a :method :signs)))
        (expect (close-number-p pairs signs (* 1d-11 (max 1 (abs pairs) (abs signs))))
                (format nil "pairs ~S, signs ~S" pairs signs))))))

(deftest hafnian-symmetries
    (:suite hafnians :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Both (loop) hafnians are unchanged by relabelling the indices, ignore the entries below the diagonal, and the loop hafnian scales by c^M when the pairs are scaled by c^2 and the loops by c")
  (with-factors ((n (integers 1 9)) (seed (seeds)) (loops (booleans)) (method (one-of '(:pairs :signs))))
    (let* ((prng (make-prng seed))
           (a (random-symmetric seed n))
           (order (draw (permutations n) prng))
           (c (complex (- (* 2 (prng-float prng)) 1) (- (* 2 (prng-float prng)) 1)))
           (tolerance (* 8 (hafnian-tolerance a loops method)))
           (value (if loops (loop-hafnian a :method method) (hafnian a :method method))))
      (flet ((of (b) (if loops (loop-hafnian b :method method) (hafnian b :method method))))
        (let ((relabelled (make-complex-matrix n n)))
          (dotimes (i n)
            (dotimes (j n)
              (setf (aref relabelled (elt order i) (elt order j)) (aref a i j))))
          (expect (close-number-p (of relabelled) value tolerance) "relabelled"))
        (let ((lower (copy-matrix a)))
          (dotimes (i n)
            (dotimes (j i)
              (setf (aref lower i j) #C(9d0 9d0))))
          (expect (close-number-p (of lower) value tolerance) "the entries below the diagonal are not read"))
        (when loops
          (let ((scaled (copy-matrix a)))
            (dotimes (i n)
              (dotimes (j n)
                (setf (aref scaled i j) (* (aref scaled i j) (if (= i j) c (* c c))))))
            (expect (close-number-p (of scaled) (* value (expt c n)) (* tolerance (max 1 (expt (abs c) n))))
                    "scaled")))))))

;;; ------------------------------------------------------------------
;;; The size limit and hostile arguments

(deftest hafnians-in-chunks
    (:suite hafnians :trials 100 :evidence (:max-failure-rate 1/20)
     :claim "Both methods' sums can start at any term, and give the same bits whatever the order in which their chunks are computed, for random symmetric matrices of 1 to 10 indices, with and without loops")
  (with-factors ((n (integers 1 10)) (seed (seeds)) (loops (booleans)) (signs (booleans)))
    (let ((order (if signs n (* 2 (ceiling n 2)))))
      (multiple-value-bind (re im e)
          (cl-photonic/hafnians::scaled-entries (random-symmetric seed n) n order loops)
        (when e
          (if signs
              (check-chunks (lambda (first count) (cl-photonic/hafnians::signs-chunk re im n loops first count))
                            (ash 1 (1- n)) 16)
              (check-chunks (lambda (first count) (cl-photonic/hafnians::pairs-chunk re im order loops first count))
                            (ash 1 (floor order 2)) 8)))))))

;;; 0.3.0's rounding by :PAIRS follows the numbers it subtracts on the way,
;;; not the hafnian's terms: with a zero row every term is 0, and it can
;;; still return 1e-12 where the hafnian is 0.  So its share of the tolerance
;;; is the :SIGNS one, which follows the size of the entries.
(deftest hafnians-match-0.3.0
    (:suite hafnians :trials 60 :evidence (:max-failure-rate 1/20)
     :claim "The hafnians and loop hafnians of random symmetric matrices of 0 to 9 indices, by both methods, are those of 0.3.0 within HAFNIAN-TOLERANCE for this version and its :SIGNS bound for 0.3.0")
  (with-factors ((n (integers 0 9)) (seed (seeds)) (loops (booleans)) (method (one-of '(:pairs :signs))))
    (let ((a (random-symmetric seed n)))
      (expect (close-number-p (if loops (loop-hafnian a :method method) (hafnian a :method method))
                              (cl-photonic/tests/reference::hafnian-by a n method loops)
                              (+ (hafnian-tolerance a loops method) (hafnian-tolerance a loops :signs)))))))

(deftest hafnians-scale-exactly
    (:suite hafnians :trials 60 :evidence (:max-failure-rate 1/20)
     :claim "Scaling a matrix's pairs by 4^e and its loops by 2^e scales its hafnian of M indices by 2^(e M) exactly, since the kernels scale by powers of two")
  (with-factors ((n (integers 1 8)) (seed (seeds)) (e (integers -20 20)) (loops (booleans)) (method (one-of '(:pairs :signs))))
    (let ((a (random-symmetric seed n)) (b (make-complex-matrix n n)))
      (dotimes (i n)
        (dotimes (j n)
          (setf (aref b i j) (* (aref a i j) (scale-float 1d0 (if (= i j) e (* 2 e)))))))
      (flet ((value (m) (if loops (loop-hafnian m :method method) (hafnian m :method method))))
        (expect-equal (* (value a) (scale-float 1d0 (* e n))) (value b) :test #'=)))))

(deftest hafnian-limit (:suite hafnians :claim "HAFNIAN and LOOP-HAFNIAN refuse matrices larger than the limit with PHOTON-LIMIT-EXCEEDED, before any work, and compute those of the limit's size")
  (expect-equal 26 *hafnian-limit* :description "the default, from the timing table in docs/hafnians.md")
  (dolist (operator '(hafnian loop-hafnian))
    (dolist (method (hafnian-methods))
      (expect-equal (list operator 5 4)
                    (handler-case (funcall operator (ones-matrix 5) :limit 4 :method method)
                      (photon-limit-exceeded (c) (list (photonic-condition-operator c)
                                                       (photon-limit-exceeded-photons c)
                                                       (photon-limit-exceeded-limit c))))
                    :description (format nil "~S ~S: five indices past a limit of four" operator method))
      (expect (numberp (funcall operator (ones-matrix 4) :limit 4 :method method)) "at the limit it computes")))
  (let ((*hafnian-limit* 2))
    (expect (typep (nth-value 1 (ignore-errors (hafnian (ones-matrix 4)))) 'photon-limit-exceeded)
            "binding *HAFNIAN-LIMIT* lowers the default"))
  (expect (typep (nth-value 1 (ignore-errors (loop-hafnian (make-complex-matrix 63 63) :limit 62)))
                 'photon-limit-exceeded)
          "refused before any work: 63 indices with the limit at 62")
  (dolist (bad (list 63 -1 2.0 nil))
    (expect-argument-error (limit hafnian) (hafnian (ones-matrix 2) :limit bad))
    (expect-argument-error (limit loop-hafnian) (loop-hafnian (ones-matrix 2) :limit bad)))
  (let ((*hafnian-limit* :lots))
    (expect-argument-error (limit hafnian) (hafnian (ones-matrix 2)))))

(deftest hafnian-argument-errors (:suite hafnians :claim "HAFNIAN and LOOP-HAFNIAN reject what isn't a square complex matrix and an unknown method with ARGUMENT-ERROR")
  (dolist (operator '(hafnian loop-hafnian))
    (dolist (bad (list (make-complex-matrix 2 3) (make-array '(2 2) :initial-element 1) '((1 2) (2 1))
                       (make-array 4 :initial-element #C(1d0 0d0))))
      (expect-equal (list "MATRIX" operator)
                    (handler-case (progn (funcall operator bad) :no-error)
                      (argument-error (c) (list (symbol-name (argument-error-name c)) (photonic-condition-operator c))))))
    (dolist (bad (list :ryser nil "pairs"))
      (expect-equal (list "METHOD" operator)
                    (handler-case (progn (funcall operator (ones-matrix 2) :method bad) :no-error)
                      (argument-error (c) (list (symbol-name (argument-error-name c)) (photonic-condition-operator c))))))))

(deftest hafnian-strict-float-traps (:suite hafnians :claim "With underflow, overflow, invalid and divide-by-zero trapped, both methods give the hafnian and loop hafnian of a 4 x 4 matrix of entries 1e-100, 3e-200, and of a matrix of ones with one pair of entries 1e-200, 2 and 8, each within a relative 1e-12")
  (with-strict-float-traps
    (let ((tiny (make-complex-matrix 4 4 :initial-element 1d-100))
          (ones (make-complex-matrix 4 4 :initial-element 1d0)))
      (setf (aref ones 0 1) #C(1d-200 0d0) (aref ones 1 0) #C(1d-200 0d0))
      (dolist (method (hafnian-methods))
        (expect (close-number-p #C(3d-200 0d0) (hafnian tiny :method method) 3d-212) (format nil "~S: tiny" method))
        (expect (close-number-p #C(3d-200 0d0) (loop-hafnian tiny :method method) 3d-212)
                (format nil "~S: tiny, loops" method))
        (expect (close-number-p #C(2d0 0d0) (hafnian ones :method method) 2d-12) (format nil "~S: a tiny pair" method))
        (expect (close-number-p #C(8d0 0d0) (loop-hafnian ones :method method) 8d-12)
                (format nil "~S: a tiny pair, loops" method))))))

(deftest hafnian-hostile-arguments (:suite hafnians :claim "HAFNIAN and LOOP-HAFNIAN, given each hostile argument, return or signal a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (dolist (call (list (lambda () (hafnian x)) (lambda () (loop-hafnian x))
                        (lambda () (hafnian (ones-matrix 2) :method x)) (lambda () (loop-hafnian (ones-matrix 2) :limit x))))
      (expect-equal :fine
                    (handler-case (progn (funcall call) :fine)
                      (photonic-error () :fine)
                      (error (c) (list :other-error (type-of c))))
                    :description (let ((*print-circle* t)) (format nil "with ~S" x))))))

(deftest every-hafnians-export-is-covered (:suite hafnians :claim "Every symbol the hafnians package exports is one this suite tests, and the layer imports only COMPLEX-MATRIX-P and the kernels' arithmetic from the matrices and permanents layers")
  (let ((named '(hafnian loop-hafnian hafnian-methods *hafnian-limit*)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/hafnians))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (expect (stringp (documentation '*hafnian-limit* 'variable)))
    (expect (stringp (documentation 'loop-hafnian 'function))))
  (let ((imported (loop for s being the present-symbols of '#:cl-photonic/hafnians
                        unless (member (symbol-package s) (list (find-package '#:cl-photonic/hafnians)
                                                                (find-package '#:cl-photonic/conditions)
                                                                (find-package '#:common-lisp)))
                          collect (symbol-name s))))
    (expect-equal (kernel-imports "COMPLEX-MATRIX-P" "GRAY-CODE" "LOWEST-BIT") (sort imported #'string<))))
