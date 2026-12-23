;;;; src/hafnians.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Hafnians and loop hafnians (ROADMAP.md, 0.3.0).
;;;;
;;;; The loop hafnian of an M x M symmetric matrix A is the sum, over the
;;;; ways of splitting the indices 0 .. M-1 into pairs {i, j} and single
;;;; indices {i}, of the product of A[i, j] over the pairs and A[i, i] over
;;;; the singles: the singles are loops, weighted by the diagonal.  The
;;;; hafnian is the same sum over the splittings into pairs alone, so it
;;;; ignores the diagonal and is 0 for odd M.  Both read only the diagonal
;;;; and the entries above it.  Photon-counting probabilities of Gaussian
;;;; states are hafnians and loop hafnians (src/gaussian.lisp).
;;;;
;;;; Two methods, derived on docs/hafnians.md, each checked in the tests
;;;; against an enumeration of the splittings in exact rational arithmetic:
;;;;
;;;;   :PAIRS  Bjorklund's algorithm (A. Bjorklund, "Counting perfect
;;;;           matchings as fast as Ryser", SODA 2012, arXiv:1107.4466 v2,
;;;;           sections 3.2 to 3.5) in its polynomial-space form, extended
;;;;           here to loops.  The indices are removed two at a time, and
;;;;           each removal is either counted or not: one term per subset of
;;;;           the M/2 removals, 2^(M/2) terms.  The extension to loops is
;;;;           this library's own; the tests are its check.
;;;;   :SIGNS  The coefficient of z_0 ... z_(M-1) in exp(sum_{i<j} A[i,j]
;;;;           z_i z_j + sum_i A[i,i] z_i), taken by summing the degree-M part
;;;;           over the sign vectors d in {-1, 1}^M with the weight prod d /
;;;;           2^M, as Glynn's formula does for the permanent.  The sign
;;;;           vectors are visited in Gray-code order, so one sign changes a
;;;;           step, and d and -d give the same term: 2^(M-1) terms.
;;;;
;;;; Both scale the matrix first by powers of two, which is exact, the pairs by
;;;; 1/4^e and the loops by 1/2^e, and multiply the result by 2^(e M): every
;;;; term of the sum has M/2 factors of 4^e.  Parts below +NEGLIGIBLE+ are set
;;;; to zero before they are multiplied, as in the sampling layer, so that no
;;;; product reaches the subnormal range: CLISP and ABCL signal
;;;; FLOATING-POINT-UNDERFLOW there.  The sums are taken in chunks of a fixed
;;;; size, added along a fixed tree (SUM-TERMS), so a parallel run can give
;;;; the same bits.

(in-package #:cl-photonic/hafnians)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defconstant +largest-limit+ 62
  "The largest size limit allowed: the subset and Gray-code counters are
declared (UNSIGNED-BYTE 62).")

(defvar *hafnian-limit* 26
  "The largest matrix size for which the library computes a hafnian or loop
hafnian; past it HAFNIAN and LOOP-HAFNIAN signal PHOTON-LIMIT-EXCEEDED, with
the size as the number of photons.  An integer from 0 to 62.  The default
comes from the timing table in docs/hafnians.md.  A pure Gaussian state's
probability of N photons needs a loop hafnian of size N, a mixed state's one
of size 2N.")

(defun hafnian-methods ()
  "The methods HAFNIAN and LOOP-HAFNIAN offer, as a fresh list: :PAIRS, the
default, and :SIGNS."
  (list :pairs :signs))

(defun check-arguments (operator matrix method limit)
  "Check the arguments of HAFNIAN or LOOP-HAFNIAN, named OPERATOR; return the
size of MATRIX."
  (unless (and (complex-matrix-p matrix)
               (= (array-dimension matrix 0) (array-dimension matrix 1)))
    (argument-fail operator 'matrix matrix
                   "a square complex matrix (a two-dimensional array of complex double-floats)"))
  (unless (member method (hafnian-methods))
    (argument-fail operator 'method method "one of :PAIRS or :SIGNS"))
  (unless (typep limit `(integer 0 ,+largest-limit+))
    (argument-fail operator 'limit limit (format nil "an integer from 0 to ~D" +largest-limit+)))
  (let ((size (array-dimension matrix 0)))
    (when (> size limit)
      (error 'photon-limit-exceeded :operator operator :photons size :limit limit))
    size))

;;; ------------------------------------------------------------------
;;; Arithmetic that cannot underflow

(defconstant +negligible-exponent+ -399
  "Parts below 2 to this power, about 1e-120, are set to zero before they are
multiplied.")

(defconstant +negligible+ (scale-float 1d0 -399)
  "2 to the power +NEGLIGIBLE-EXPONENT+.")

(declaim (inline flush))
(defun flush (x)
  "The double-float X, or zero when it is below +NEGLIGIBLE+."
  (declare (type double-float x))
  (if (< (abs x) +negligible+) 0d0 x))

(defun scaled-entries (matrix size order loops)
  "The entries of MATRIX, SIZE x SIZE, scaled by powers of two, which is
exact: the parts of A[i,j]/4^e above the diagonal and below it, and, when
LOOPS is true, of A[i,i]/2^e on the diagonal (zero otherwise), in two
vectors of ORDER^2 at i ORDER + j.  The integer e, the third value, is the
smallest for which every part is below 1; NIL when the entries that count
are all zero.  With ORDER one more than SIZE, the last index is a loop of
weight 1 paired with nothing, which makes the loop hafnian of an odd-sized
matrix one of even size."
  (let ((pairs nil) (singles nil)
        (re (make-parts (* order order)))
        (im (make-parts (* order order))))
    (flet ((entry-exponent (z)
             (larger-exponent (part-exponent (realpart z)) (part-exponent (imagpart z)))))
      (dotimes (i size)
        (when loops
          (setf singles (larger-exponent singles (entry-exponent (aref matrix i i)))))
        (loop for j from (1+ i) below size
              do (setf pairs (larger-exponent pairs (entry-exponent (aref matrix i j)))))))
    (let ((e (larger-exponent (and pairs (ceiling pairs 2)) singles)))
      (when e
        (flet ((set-entry (i j z exponent)
                 (setf (aref re (+ (* i order) j)) (scaled-part (realpart z) exponent +negligible-exponent+)
                       (aref im (+ (* i order) j)) (scaled-part (imagpart z) exponent +negligible-exponent+))))
          (dotimes (i size)
            (when loops
              (set-entry i i (aref matrix i i) (- e)))
            (loop for j from (1+ i) below size
                  do (set-entry i j (aref matrix i j) (* -2 e))
                     (set-entry j i (aref matrix i j) (* -2 e)))))
        (when (> order size)
          (setf (aref re (1- (* order order))) 1d0)))
      (values re im e))))

;;; ------------------------------------------------------------------
;;; :SIGNS, by the sum over sign vectors

(defun signs-chunk (re im size loops first count)
  "The parts of the sum of the terms of the sign vectors d whose Gray-code
numbers are the COUNT from FIRST, without the factor 2^(1-SIZE), on
SCALED-ENTRIES A of size SIZE >= 1 (see the header); d_0 stays +1, since d
and -d give the same term.  For each d, the degree-SIZE part of exp(q + l) is
sum_k q^k/k! l^(SIZE-2k)/(SIZE-2k)!, with q = sum_{i<j} A[i,j] d_i d_j and l =
sum_i A[i,i] d_i.  The row sums v_i = sum_{j /= i} A[i,j] d_j give q = (1/2)
sum_i d_i v_i, and change by one column when one sign does."
  (declare (type parts re im) (type (integer 1 62) size) (type (unsigned-byte 62) first count)
           (optimize speed))
  (let ((v-re (make-parts size)) (v-im (make-parts size))
        ;; l^k/k! at k
        (powers-re (make-parts (1+ size))) (powers-im (make-parts (1+ size)))
        (l-re 0d0) (l-im 0d0)
        (total-re 0d0) (total-im 0d0)
        (code (* 2 (the (unsigned-byte 62) (gray-code first)))) ; bit i set: d_i is -1
        (half (floor size 2)))
    (declare (type parts v-re v-im powers-re powers-im) (type double-float l-re l-im total-re total-im)
             (type (unsigned-byte 62) code) (type (integer 0 31) half))
    (flet ((add-line (i factor)
             (declare (type (integer 0 61) i) (type double-float factor))
             (when loops
               (incf l-re (* factor (aref re (* i (1+ size)))))
               (incf l-im (* factor (aref im (* i (1+ size))))))
             (dotimes (j size)
               (unless (= i j)
                 (incf (aref v-re j) (flush (* factor (aref re (+ (* i size) j)))))
                 (incf (aref v-im j) (flush (* factor (aref im (+ (* i size) j))))))))
           (term ()
             (let ((q-re 0d0) (q-im 0d0) (sum-re 0d0) (sum-im 0d0) (p-re 1d0) (p-im 0d0))
               (declare (type double-float q-re q-im sum-re sum-im p-re p-im))
               (dotimes (i size)
                 (if (logbitp i code)
                     (setf q-re (- q-re (aref v-re i)) q-im (- q-im (aref v-im i)))
                     (setf q-re (+ q-re (aref v-re i)) q-im (+ q-im (aref v-im i)))))
               (setf q-re (flush (* q-re 0.5d0)) q-im (flush (* q-im 0.5d0)))
               (macrolet ((advance (x y factor-re factor-im k)
                            ;; x + i y becomes (x + i y) factor / k
                            `(psetf ,x (flush (/ (- (* ,x ,factor-re) (* ,y ,factor-im)) ,k))
                                    ,y (flush (/ (+ (* ,x ,factor-im) (* ,y ,factor-re)) ,k)))))
                 (cond (loops
                        (let ((x 1d0) (y 0d0) (f-re (flush l-re)) (f-im (flush l-im)))
                          (declare (type double-float x y f-re f-im))
                          (setf (aref powers-re 0) x (aref powers-im 0) y)
                          (loop for i of-type (integer 1 63) from 1 to size
                                do (advance x y f-re f-im (coerce i 'double-float))
                                   (setf (aref powers-re i) x (aref powers-im i) y)))
                        (loop for k of-type (integer 0 32) from 0 to half
                              do (let ((x (aref powers-re (- size (* 2 k)))) (y (aref powers-im (- size (* 2 k)))))
                                   (setf sum-re (+ sum-re (- (* p-re x) (* p-im y)))
                                         sum-im (+ sum-im (+ (* p-re y) (* p-im x)))))
                                 (advance p-re p-im q-re q-im (coerce (1+ k) 'double-float))))
                       ((evenp size)
                        (loop for k of-type (integer 1 32) from 1 to half
                              do (advance p-re p-im q-re q-im (coerce k 'double-float)))
                        (setf sum-re p-re sum-im p-im))))
               (values sum-re sum-im))))
      (declare (inline term))
      (dotimes (i size)
        (add-line i (if (logbitp i code) -1d0 1d0)))
      (loop for g of-type (unsigned-byte 62) from first below (+ first count)
            do (when (> g first)
                 (let ((i (1+ (the (integer 0 60) (lowest-bit g)))))
                   (declare (type (integer 1 61) i))
                   (setf code (logxor code (the (unsigned-byte 62) (ash 1 i))))
                   (add-line i (if (logbitp i code) -2d0 2d0))))
               (multiple-value-bind (x y) (term)
                 (declare (type double-float x y))
                 (if (evenp g)
                     (setf total-re (+ total-re x) total-im (+ total-im y))
                     (setf total-re (- total-re x) total-im (- total-im y))))))
    (values total-re total-im)))

;;; ------------------------------------------------------------------
;;; :PAIRS, by Bjorklund's removal of pairs
;;;
;;; A polynomial in r of degree at most N is N + 1 coefficients in a row of
;;; two vectors of parts, from an offset.  One subset's polynomials are in
;;; one workspace, used again for the next: the pair (i, j), i < j, at (i SIZE
;;; + j)(N + 1), the loop g_i on the diagonal, and then three more.

(declaim (inline add-shifted-product))
(defun add-shifted-product (re im target a b degree n)
  "Add r A B to the polynomial at TARGET, A and B the offsets of polynomials
of degree at most DEGREE in RE and IM, and drop the powers of r above N."
  (declare (type parts re im) (type fixnum target a b) (type (integer 0 31) degree n))
  (loop for i of-type fixnum from 0 to (min degree (1- n))
        do (let ((x (flush (aref re (+ a i)))) (y (flush (aref im (+ a i)))))
             (unless (and (zerop x) (zerop y))
               (loop for j of-type fixnum from 0 to (min degree (- n i 1))
                     do (let ((u (flush (aref re (+ b j)))) (v (flush (aref im (+ b j)))) (at (+ target i j 1)))
                          (declare (type fixnum at))
                          (incf (aref re at) (- (* x u) (* y v)))
                          (incf (aref im at) (+ (* x v) (* y u)))))))))

(defun pairs-term (re im size loops subset start-re start-im)
  "The parts of the term of SUBSET, a bit mask of the N = SIZE/2 removals, in
the polynomial-space form of Bjorklund's algorithm on SCALED-ENTRIES
START-RE and START-IM of even size SIZE: the coefficient of r^N of the
product of the removals' factors.  RE and IM are the workspace.  Removal k
takes the indices 2k and 2k+1 (p and q).  When k is in SUBSET, its factor is
1 + r (A[p,q] + g_p g_q), and every later pair and loop gains what passes
through p and q:
  A[j,k] += r (A[p,j] A[q,k] + A[p,k] A[q,j]),
  g_j    += r (g_p A[q,j] + g_q A[p,j]),
the second line being the extension to loops (docs/hafnians.md).  A
removal outside SUBSET leaves everything as it is."
  (declare (type parts re im start-re start-im) (type (integer 2 62) size)
           (type (unsigned-byte 31) subset) (optimize speed))
  (let* ((n (floor size 2))
         (width (1+ n))
         (extra (* size size width))
         (h extra)
         (factor (+ extra width))
         (product (+ factor width))
         (degree 0))             ; no polynomial of the workspace is of higher degree
    (declare (type (integer 1 31) n) (type (integer 2 32) width) (type fixnum extra h factor product)
             (type (integer 0 31) degree))
    (flet ((at (i j)
             (declare (type (integer 0 61) i j))
             (the fixnum (* (+ (* i size) j) width))))
      (declare (inline at))
      (fill re 0d0)
      (fill im 0d0)
      (dotimes (i (* size size))
        (setf (aref re (* i width)) (aref start-re i)
              (aref im (* i width)) (aref start-im i)))
      (setf (aref re h) 1d0)
      (dotimes (k n)
        (when (logbitp k subset)
          (let* ((p (* 2 k))
                 (q (1+ p))
                 (pq (at p q)))
            (declare (type (integer 0 61) p q))
            (fill re 0d0 :start factor)
            (fill im 0d0 :start factor)
            (setf (aref re factor) 1d0)
            (dotimes (i n)
              (setf (aref re (+ factor i 1)) (aref re (+ pq i))
                    (aref im (+ factor i 1)) (aref im (+ pq i))))
            (when loops
              (add-shifted-product re im factor (at p p) (at q q) degree n))
            ;; H becomes H times the factor.
            (dotimes (i width)
              (let ((x (flush (aref re (+ h i)))) (y (flush (aref im (+ h i)))))
                (unless (and (zerop x) (zerop y))
                  (loop for j of-type fixnum from 0 to (- n i)
                        do (let ((u (flush (aref re (+ factor j)))) (v (flush (aref im (+ factor j)))))
                             (incf (aref re (+ product i j)) (- (* x u) (* y v)))
                             (incf (aref im (+ product i j)) (+ (* x v) (* y u))))))))
            (dotimes (i width)
              (setf (aref re (+ h i)) (aref re (+ product i))
                    (aref im (+ h i)) (aref im (+ product i))))
            (loop for j of-type fixnum from (1+ q) below size
                  do (loop for l of-type fixnum from (1+ j) below size
                           do (add-shifted-product re im (at j l) (at p j) (at q l) degree n)
                              (add-shifted-product re im (at j l) (at p l) (at q j) degree n))
                     (when loops
                       (add-shifted-product re im (at j j) (at p p) (at q j) degree n)
                       (add-shifted-product re im (at j j) (at q q) (at p j) degree n)))
            (setf degree (min n (1+ (* 2 degree))))))))
    (values (aref re (+ h n)) (aref im (+ h n)))))

(defun pairs-chunk (re im size loops first count)
  "The parts of the sum of the terms (PAIRS-TERM) of the COUNT subsets of the
SIZE/2 removals from FIRST, each with its sign, on SCALED-ENTRIES RE and IM
of even size SIZE >= 2."
  (declare (type (integer 2 62) size) (type (unsigned-byte 31) first count))
  (let* ((n (floor size 2))
         (room (* (+ (* size size) 3) (1+ n)))
         (work-re (make-parts room))
         (work-im (make-parts room))
         (total-re 0d0)
         (total-im 0d0))
    (declare (type double-float total-re total-im))
    (loop for subset from first below (+ first count)
          do (multiple-value-bind (x y) (pairs-term work-re work-im size loops subset re im)
               (declare (type double-float x y))
               (if (evenp (- n (logcount subset)))
                   (setf total-re (+ total-re x) total-im (+ total-im y))
                   (setf total-re (- total-re x) total-im (- total-im y)))))
    (values total-re total-im)))

(defconstant +pairs-chunk+ 8
  "The subsets in a chunk of the :PAIRS sum.  A term of it costs about as
much as thousands of the other sums' terms.")

(defun pairs-work (size)
  "About how many steps (src/tasks.lisp) one term of the :PAIRS sum takes for
indices of even number SIZE: timed on SBCL from 12 to 24 indices."
  (floor (expt size 4) 12))

(defun pairs-chunks (size)
  "The chunks of the :PAIRS sum for SIZE indices."
  (ceiling (ash 1 (ceiling size 2)) +pairs-chunk+))

(defun compute (matrix size method loops)
  "The (loop) hafnian of MATRIX, checked and of size SIZE, by METHOD."
  (cond ((zerop size) #C(1d0 0d0))
        ((and (not loops) (oddp size)) #C(0d0 0d0))
        (t
         (let* ((signs (eq method :signs))
                (order (if (and (oddp size) (not signs)) (1+ size) size)))
           (multiple-value-bind (re im e) (scaled-entries matrix size order loops)
             (if (null e)
                 #C(0d0 0d0)
                 (multiple-value-bind (total-re total-im)
                     (if signs
                         (sum-terms (lambda (first count) (signs-chunk re im size loops first count))
                                    (ash 1 (1- size)) size)
                         (sum-terms (lambda (first count) (pairs-chunk re im order loops first count))
                                    (ash 1 (floor order 2)) (pairs-work order) +pairs-chunk+))
                   ;; Each term has SIZE/2 factors of 4^e.
                   (let ((exponent (- (* size e) (if signs (1- size) 0))))
                     (complex (scaled-back total-re exponent) (scaled-back total-im exponent))))))))))

(defun hafnian (matrix &key (method :pairs) (limit *hafnian-limit*))
  "The hafnian of the square complex matrix MATRIX, as a complex
double-float: the sum, over the ways of splitting its indices into pairs,
of the product of MATRIX[i, j] over the pairs {i < j}.  It reads only the
entries above the diagonal, so MATRIX is taken to be symmetric.  The
hafnian of the 0 x 0 matrix is 1, and of any matrix of odd size 0.
METHOD is :PAIRS (the default) or :SIGNS (see HAFNIAN-METHODS).  Past
LIMIT rows (an integer from 0 to 62, *HAFNIAN-LIMIT* by default) it signals
PHOTON-LIMIT-EXCEEDED, with the size as the number of photons."
  (let ((size (check-arguments 'hafnian matrix method limit)))
    (compute matrix size method nil)))

(defun loop-hafnian (matrix &key (method :pairs) (limit *hafnian-limit*))
  "The loop hafnian of the square complex matrix MATRIX, as a complex
double-float: the sum, over the ways of splitting its indices into pairs
and single indices, of the product of MATRIX[i, j] over the pairs {i < j}
and of MATRIX[i, i] over the single indices.  It reads the diagonal and the
entries above it, so MATRIX is taken to be symmetric.  The loop hafnian of
the 0 x 0 matrix is 1.  METHOD and LIMIT are as for HAFNIAN."
  (let ((size (check-arguments 'loop-hafnian matrix method limit)))
    (compute matrix size method t)))
