;;;; src/permanents.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Exact matrix permanents (notes/BUILD-PLAN.md, M4).
;;;;
;;;; The permanent of an N x N matrix A is the sum, over the permutations s
;;;; of 0 .. N-1, of the products a(0,s(0)) a(1,s(1)) ... a(N-1,s(N-1)):
;;;; the determinant without its signs.  The amplitude of N photons going
;;;; from N input modes to N output modes of a linear-optical network is
;;;; the permanent of an N x N submatrix of its unitary, which is why this
;;;; layer exists.
;;;;
;;;; F4.1  Two exact formulas, each visiting its subsets in Gray-code order
;;;;       so that one row or column changes per step and each term costs
;;;;       O(N) rather than O(N^2):
;;;;         Ryser (H. J. Ryser, Combinatorial Mathematics, 1963):
;;;;           perm A = (-1)^N  sum over subsets S of the columns of
;;;;                    (-1)^|S| prod_i sum_{j in S} a(i,j)
;;;;           2^N - 1 terms.
;;;;         Glynn (D. G. Glynn, European J. Combin. 31, 1887, 2010):
;;;;           perm A = 2^-(N-1)  sum over sign vectors d with d(0) = +1 of
;;;;                    (prod_k d(k)) prod_j sum_i d(i) a(i,j)
;;;;           2^(N-1) terms.
;;;;       The naive permanent, the sum over all N! permutations, is used
;;;;       only in the tests (tests/permanents.lisp), as an independent
;;;;       reference.
;;;; F4.2  The photon limit: past *PHOTON-LIMIT* photons the library
;;;;       refuses an exact permanent with PHOTON-LIMIT-EXCEEDED.  Its
;;;;       default comes from the timing table in docs/permanents.md.
;;;;
;;;; Both formulas copy the matrix into two arrays of double-floats, the
;;;; real and imaginary parts, laid out so that the row or column a step
;;;; changes is contiguous, and do all their arithmetic on double-floats:
;;;; that is portable, and fast where the implementation specialises
;;;; double-float arrays.  The Gray-code counter is declared
;;;; (UNSIGNED-BYTE 62), which is why the limit can't exceed 62; a
;;;; permanent of that size would take far longer than any run anyway.

(in-package #:cl-photonic/permanents)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defconstant +largest-limit+ 62
  "The largest photon limit allowed: the Gray-code counters are declared
(UNSIGNED-BYTE 62).")

(defun check-limit (operator value)
  "Signal ARGUMENT-ERROR unless VALUE is an integer from 0 to +LARGEST-LIMIT+."
  (unless (typep value `(integer 0 ,+largest-limit+))
    (argument-fail operator 'limit value
                   (format nil "an integer from 0 to ~D" +largest-limit+))))

(defun check-square (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a square complex matrix."
  (unless (and (complex-matrix-p value)
               (= (array-dimension value 0) (array-dimension value 1)))
    (argument-fail operator name value
                   "a square complex matrix (a two-dimensional array of complex double-floats)")))

;;; ------------------------------------------------------------------
;;; F4.1  Exact permanents
;;;
;;; A permanent is a sum of products with one factor for each row and each
;;; column, so scaling a row or a column scales the permanent.  In both
;;; formulas the product runs over one index (Glynn: the columns; Ryser:
;;; the rows) and each factor sums over the other.  The matrix is stored
;;; with the summed index first, A[s n + p], so that a Gray-code step adds
;;; one contiguous line.  Each product index is scaled by a power of two,
;;; which every rounding commutes with.  A line of the summed index is
;;; scaled, up to the size of the largest line, only when it is much
;;; smaller, since adding it to the others would lose its digits.

(defun matrix-parts (matrix n transpose)
  "The real and imaginary parts of the N x N complex matrix MATRIX, as two
fresh vectors of N^2 double-floats: row by row, or column by column when
TRANSPOSE is true."
  (let ((re (make-parts (* n n)))
        (im (make-parts (* n n))))
    (dotimes (i n)
      (dotimes (j n)
        (let ((e (aref matrix i j))
              (k (if transpose (+ (* j n) i) (+ (* i n) j))))
          (setf (aref re k) (realpart e)
                (aref im k) (imagpart e)))))
    (values re im)))

(defun line-exponent (re im n start stride)
  "The larger exponent (PART-EXPONENT) of the parts RE and IM of the N
entries from START, STRIDE apart; NIL when all are zero."
  (let ((largest nil))
    (dotimes (k n largest)
      (let ((at (+ start (* k stride))))
        (setf largest (larger-exponent largest (larger-exponent (part-exponent (aref re at))
                                                                (part-exponent (aref im at)))))))))

(defconstant +dark-line+ 8
  "A line of the summed index is scaled when its exponent is more than this
far below the largest line's.")

(defun scale-lines (re im n)
  "Scale the parts RE and IM of an N x N matrix, summed index first, in
place, as the comment above says, and set parts below the floor to zero.
Returns the exponent E for which the permanent is 2^E times that of the
scaled matrix, or NIL when a line is all zeros, and the permanent with it."
  (let* ((total 0)
         (exponents (loop for s below n collect (line-exponent re im n (* s n) 1)))
         (brightest (reduce #'larger-exponent exponents))
         (shifts (map 'vector
                      (lambda (e)
                        (cond ((null e) (return-from scale-lines nil))
                              ((< e (- brightest +dark-line+)) (- e brightest))
                              (t 0)))
                      exponents)))
    (incf total (reduce #'+ shifts))
    (dotimes (p n total)
      (let ((largest nil))
        (dotimes (s n)
          (let ((e (larger-exponent (part-exponent (aref re (+ (* s n) p)))
                                    (part-exponent (aref im (+ (* s n) p))))))
            (when e (setf largest (larger-exponent largest (- e (aref shifts s)))))))
        (when (null largest) (return nil))
        (incf total largest)
        (dotimes (s n)
          (let ((at (+ (* s n) p))
                (exponent (- (+ largest (aref shifts s)))))
            (setf (aref re at) (scaled-part (aref re at) exponent)
                  (aref im at) (scaled-part (aref im at) exponent))))))))

(defmacro lowest-bit (k)
  "The index of the lowest set bit of the positive integer K."
  `(1- (integer-length (logand ,k (- ,k)))))

(declaim (inline advance-product))
(defun advance-product (n sum-re sum-im re im base factor)
  "Add FACTOR times the N parts of RE and IM from BASE on to the sums
SUM-RE and SUM-IM, and return the parts of the product of the new sums: one
pass over the line, not two.  The running product is floored after every
fourth factor (see +PRODUCT-FLOOR+)."
  (declare (type parts sum-re sum-im re im) (type (integer 1 62) n) (type fixnum base)
           (type double-float factor))
  (let ((pr 1d0) (pq 0d0))
    (declare (type double-float pr pq))
    (dotimes (j n (values pr pq))
      (let ((a (+ (aref sum-re j) (* factor (aref re (+ base j)))))
            (b (+ (aref sum-im j) (* factor (aref im (+ base j))))))
        (setf (aref sum-re j) a (aref sum-im j) b)
        (psetf pr (- (* pr a) (* pq b))
               pq (+ (* pr b) (* pq a)))
        (when (= 3 (logand j 3))
          (setf pr (floored pr) pq (floored pq)))))))

(defun gray-code (k)
  "The Gray code of the non-negative integer K."
  (logxor k (ash k -1)))

(defun ryser-chunk (re im n first count)
  "The parts of the sum of COUNT terms of Ryser's formula with Gray-code
ordering, from term FIRST, on the parts RE and IM of an N x N matrix
stored column by column, for N >= 1.  Term k is the subset S of the
columns with the Gray code of k, and its sign (-1)^|S| is (-1)^k; term 0,
the empty subset, is zero.  The row sums r(i) of the columns in S start
from FIRST's subset and change by one column per step."
  (declare (type parts re im) (type (integer 1 62) n) (type (unsigned-byte 62) first count)
           (optimize speed))
  (let ((sum-re (make-parts n))
        (sum-im (make-parts n))
        (code (gray-code first))
        (total-re 0d0) (total-im 0d0)
        (sign (if (evenp first) 1d0 -1d0)))
    (declare (type parts sum-re sum-im) (type double-float total-re total-im sign)
             (type (unsigned-byte 62) code))
    (dotimes (j n)
      (when (logbitp j code)
        (dotimes (i n)
          (incf (aref sum-re i) (aref re (+ (* j n) i)))
          (incf (aref sum-im i) (aref im (+ (* j n) i))))))
    (flet ((term (base factor)
             (declare (type fixnum base) (type double-float factor))
             (multiple-value-bind (pr pq) (advance-product n sum-re sum-im re im base factor)
               (setf total-re (+ total-re (* sign pr))
                     total-im (+ total-im (* sign pq))))))
      (declare (inline term))
      (term 0 0d0)
      (loop for k of-type (unsigned-byte 62) from (1+ first) below (+ first count)
            do (let* ((j (lowest-bit k))
                      (base (* j n)))
                 (declare (type (integer 0 61) j) (type fixnum base))
                 (setf sign (- sign)
                       code (logxor code (the (unsigned-byte 62) (ash 1 j))))
                 (term base (if (logbitp j code) 1d0 -1d0)))))
    (values total-re total-im)))

(defun glynn-chunk (re im n first count)
  "The parts of the sum of COUNT terms of Glynn's formula with Gray-code
ordering, from term FIRST, on the parts RE and IM of an N x N matrix
stored row by row, for N >= 1, without the factor 2^(1-N).  Term k has
d(i) = -1 where bit i-1 of the Gray code of k is set, and prod d(k) is
(-1)^k.  The column sums sum_i d(i) a(i,j) start from FIRST's signs and
change by twice one row per step."
  (declare (type parts re im) (type (integer 1 62) n) (type (unsigned-byte 62) first count)
           (optimize speed))
  (let ((sum-re (make-parts n))
        (sum-im (make-parts n))
        (code (gray-code first))
        (total-re 0d0) (total-im 0d0)
        (sign (if (evenp first) 1d0 -1d0)))
    (declare (type parts sum-re sum-im) (type double-float total-re total-im sign)
             (type (unsigned-byte 62) code))
    (dotimes (i n)
      (let ((d (if (and (plusp i) (logbitp (1- i) code)) -1d0 1d0)))
        (dotimes (j n)
          (incf (aref sum-re j) (* d (aref re (+ (* i n) j))))
          (incf (aref sum-im j) (* d (aref im (+ (* i n) j)))))))
    (flet ((term (base factor)
             (declare (type fixnum base) (type double-float factor))
             (multiple-value-bind (pr pq) (advance-product n sum-re sum-im re im base factor)
               (setf total-re (+ total-re (* sign pr))
                     total-im (+ total-im (* sign pq))))))
      (declare (inline term))
      (term 0 0d0)
      (loop for k of-type (unsigned-byte 62) from (1+ first) below (+ first count)
            do (let* ((bit (lowest-bit k))
                      (base (* (1+ bit) n))
                      (twice (if (logbitp bit code) 2d0 -2d0)))
                 (declare (type (integer 0 61) bit) (type fixnum base) (type double-float twice))
                 (setf sign (- sign)
                       code (logxor code (the (unsigned-byte 62) (ash 1 bit))))
                 (term base twice))))
    (values total-re total-im)))

(defun exact-permanent (matrix n method)
  "The permanent of the N x N complex matrix MATRIX, N >= 1, by METHOD."
  (let ((ryser (eq method :ryser)))
    (multiple-value-bind (re im) (matrix-parts matrix n ryser)
      (let ((exponent (scale-lines re im n)))
        (if (null exponent)
            #C(0d0 0d0)
            (multiple-value-bind (total-re total-im)
                (if ryser
                    (sum-terms (lambda (first count) (ryser-chunk re im n first count)) (ash 1 n))
                    (sum-terms (lambda (first count) (glynn-chunk re im n first count)) (ash 1 (1- n))))
              (when (and ryser (oddp n))
                (setf total-re (- 0d0 total-re) total-im (- 0d0 total-im))) ; no -0.0 for a zero part
              (let ((exponent (if ryser exponent (- exponent (1- n)))))
                (complex (scaled-back total-re exponent) (scaled-back total-im exponent)))))))))

(defun permanent-methods ()
  "The methods PERMANENT offers, as a fresh list: :GLYNN, the default, and
:RYSER."
  (list :glynn :ryser))

(defvar *photon-limit* 25
  "The largest number of photons, that is the largest matrix size, for
which the library computes a permanent exactly; past it PERMANENT signals
PHOTON-LIMIT-EXCEEDED.  An integer from 0 to 62.  The default comes from
the timing table in docs/permanents.md: about a second for one permanent
by Glynn's formula on SBCL.  Bind it, or pass :LIMIT, to go further.")

(defun permanent (matrix &key (method :glynn) (limit *photon-limit*))
  "The permanent of the square complex matrix MATRIX, as a complex
double-float, computed exactly (up to rounding) by METHOD: :GLYNN
(Glynn's formula, the default) or :RYSER (Ryser's formula), both with
Gray-code ordering.  The permanent of the 0 x 0 matrix is 1.

When MATRIX is larger than LIMIT x LIMIT (LIMIT is an integer from 0 to
62, *PHOTON-LIMIT* by default), it signals PHOTON-LIMIT-EXCEEDED, with the
size as the number of photons, rather than start a computation of about
N 2^N steps."
  (check-square 'permanent 'matrix matrix)
  (unless (member method (permanent-methods))
    (argument-fail 'permanent 'method method "one of :GLYNN or :RYSER"))
  (check-limit 'permanent limit)
  (let ((n (array-dimension matrix 0)))
    (when (> n limit)
      (error 'photon-limit-exceeded :operator 'permanent :photons n :limit limit))
    (if (zerop n)
        #C(1d0 0d0)
        (exact-permanent matrix n method))))
