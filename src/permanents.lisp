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

(deftype parts () '(simple-array double-float (*)))

(defun matrix-parts (matrix n transpose)
  "The real and imaginary parts of the N x N complex matrix MATRIX, as two
fresh vectors of N^2 double-floats: row by row, or column by column when
TRANSPOSE is true."
  (let ((re (make-array (* n n) :element-type 'double-float))
        (im (make-array (* n n) :element-type 'double-float)))
    (dotimes (i n)
      (dotimes (j n)
        (let ((e (aref matrix i j))
              (k (if transpose (+ (* j n) i) (+ (* i n) j))))
          (setf (aref re k) (realpart e)
                (aref im k) (imagpart e)))))
    (values re im)))

(defmacro lowest-bit (k)
  "The index of the lowest set bit of the positive integer K."
  `(1- (integer-length (logand ,k (- ,k)))))

(defmacro accumulate-product (n sum-re sum-im total-re total-im sign)
  "Add SIGN times the product of the N complex numbers SUM-RE[j] + i
SUM-IM[j] to TOTAL-RE + i TOTAL-IM."
  `(let ((pr 1d0) (pq 0d0))
     (declare (type double-float pr pq))
     (dotimes (j ,n)
       (let ((a (aref ,sum-re j)) (b (aref ,sum-im j)))
         (psetf pr (- (* pr a) (* pq b))
                pq (+ (* pr b) (* pq a)))))
     (if (plusp ,sign)
         (setf ,total-re (+ ,total-re pr) ,total-im (+ ,total-im pq))
         (setf ,total-re (- ,total-re pr) ,total-im (- ,total-im pq)))))

(defun ryser (re im n)
  "Ryser's formula with Gray-code ordering, on the parts RE and IM of an
N x N matrix stored column by column, for N >= 1.  The row sums r(i) of
the columns in S change by one column per step, and |S| changes by one,
so the sign (-1)^|S| alternates."
  (declare (type parts re im) (type (integer 1 62) n) (optimize speed))
  (let ((sum-re (make-array n :element-type 'double-float :initial-element 0d0))
        (sum-im (make-array n :element-type 'double-float :initial-element 0d0))
        (in (make-array n :element-type 'bit :initial-element 0))
        (total-re 0d0) (total-im 0d0)
        (sign -1))
    (declare (type double-float total-re total-im) (type fixnum sign))
    (loop for k of-type (unsigned-byte 62) from 1 below (ash 1 n)
          do (let* ((j (lowest-bit k))
                    (base (* j n)))
               (declare (type fixnum j base))
               (if (zerop (aref in j))
                   (progn (setf (aref in j) 1)
                          (dotimes (i n)
                            (incf (aref sum-re i) (aref re (+ base i)))
                            (incf (aref sum-im i) (aref im (+ base i)))))
                   (progn (setf (aref in j) 0)
                          (dotimes (i n)
                            (decf (aref sum-re i) (aref re (+ base i)))
                            (decf (aref sum-im i) (aref im (+ base i))))))
               (accumulate-product n sum-re sum-im total-re total-im sign)
               (setf sign (- sign))))
    (if (oddp n)
        (complex (- 0d0 total-re) (- 0d0 total-im))  ; no -0.0 for a zero part
        (complex total-re total-im))))

(defun glynn (re im n)
  "Glynn's formula with Gray-code ordering, on the parts RE and IM of an
N x N matrix stored row by row, for N >= 1.  The signs d(1) .. d(N-1)
run through a Gray code, so one changes per step: the column sums
sum_i d(i) a(i,j) change by twice one row, and prod d(k) alternates."
  (declare (type parts re im) (type (integer 1 62) n) (optimize speed))
  (let ((sum-re (make-array n :element-type 'double-float :initial-element 0d0))
        (sum-im (make-array n :element-type 'double-float :initial-element 0d0))
        (minus (make-array n :element-type 'bit :initial-element 0))
        (total-re 0d0) (total-im 0d0)
        (sign 1))
    (declare (type double-float total-re total-im) (type fixnum sign))
    ;; Every d(i) = +1: the column sums.
    (dotimes (i n)
      (dotimes (j n)
        (incf (aref sum-re j) (aref re (+ (* i n) j)))
        (incf (aref sum-im j) (aref im (+ (* i n) j)))))
    (accumulate-product n sum-re sum-im total-re total-im sign)
    (loop for k of-type (unsigned-byte 62) from 1 below (ash 1 (1- n))
          do (let* ((i (1+ (lowest-bit k)))
                    (base (* i n)))
               (declare (type fixnum i base))
               (setf sign (- sign))
               (if (zerop (aref minus i))
                   (progn (setf (aref minus i) 1)
                          (dotimes (j n)
                            (decf (aref sum-re j) (* 2d0 (aref re (+ base j))))
                            (decf (aref sum-im j) (* 2d0 (aref im (+ base j))))))
                   (progn (setf (aref minus i) 0)
                          (dotimes (j n)
                            (incf (aref sum-re j) (* 2d0 (aref re (+ base j))))
                            (incf (aref sum-im j) (* 2d0 (aref im (+ base j)))))))
               (accumulate-product n sum-re sum-im total-re total-im sign)))
    (let ((scale (scale-float 1d0 (- 1 n))))
      (complex (* scale total-re) (* scale total-im)))))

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
        (multiple-value-bind (re im) (matrix-parts matrix n (eq method :ryser))
          (if (eq method :ryser)
              (ryser re im n)
              (glynn re im n))))))
