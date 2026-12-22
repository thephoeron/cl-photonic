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
;;;; Both scale the matrix first, the pairs by 1/s and the loops by
;;;; 1/sqrt(s), with s the largest |A[i,j]| or |A[i,i]|^2, and multiply the
;;;; result by s^(M/2): every term of the sum has M/2 such factors.  Parts
;;;; below +NEGLIGIBLE+ are set to zero before they are multiplied, as in
;;;; the sampling layer, so that no product reaches the subnormal range:
;;;; CLISP and ABCL signal FLOATING-POINT-UNDERFLOW there.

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

(defconstant +negligible+ 1d-120
  "Parts below this size are set to zero before they are multiplied.")

(declaim (inline flush))
(defun flush (z)
  "The complex double-float Z with each part below +NEGLIGIBLE+ set to zero."
  (declare (type (complex double-float) z))
  (let ((re (realpart z)) (im (imagpart z)))
    (if (or (< (abs re) +negligible+) (< (abs im) +negligible+))
        (complex (if (< (abs re) +negligible+) 0d0 re) (if (< (abs im) +negligible+) 0d0 im))
        z)))

(defun scaled-entries (matrix size loops)
  "The entries of MATRIX, scaled: a fresh SIZE x SIZE array of complex
double-floats holding A[i,j]/s above the diagonal and below it, and, when
LOOPS is true, A[i,i]/sqrt(s) on the diagonal (zero otherwise), with s the
largest |A[i,j]| for i < j, or |A[i,i]|^2 with LOOPS.  Returns the array and
s, which is 0 for a matrix whose entries that count are all zero."
  (let ((scale 0d0)
        (scaled (make-array (list size size) :element-type '(complex double-float)
                                             :initial-element #C(0d0 0d0))))
    (dotimes (i size)
      (when loops
        (setf scale (max scale (expt (abs (aref matrix i i)) 2))))
      (loop for j from (1+ i) below size
            do (setf scale (max scale (abs (aref matrix i j))))))
    (unless (zerop scale)
      (let ((root (sqrt scale)))
        (dotimes (i size)
          (when loops
            (setf (aref scaled i i) (flush (/ (aref matrix i i) root))))
          (loop for j from (1+ i) below size
                do (let ((e (flush (/ (aref matrix i j) scale))))
                     (setf (aref scaled i j) e (aref scaled j i) e))))))
    (values scaled scale)))

;;; ------------------------------------------------------------------
;;; :SIGNS, by the sum over sign vectors

(defun sign-sum (a size loops)
  "The loop hafnian (the hafnian when LOOPS is false) of the scaled SIZE x
SIZE array A, SIZE >= 1, by the sum over sign vectors (see the header).
For each d, the degree-SIZE part of exp(q + l) is sum_k q^k/k! l^(SIZE-2k)/
(SIZE-2k)!, with q = sum_{i<j} A[i,j] d_i d_j and l = sum_i A[i,i] d_i.
The row sums v_i = sum_{j /= i} A[i,j] d_j give q = (1/2) sum_i d_i v_i, and
change by one column when one sign does."
  (declare (type (simple-array (complex double-float) (* *)) a) (type (integer 1 62) size))
  (let ((d (make-array size :element-type 'fixnum :initial-element 1))
        (v (make-array size :element-type '(complex double-float) :initial-element #C(0d0 0d0)))
        (l-powers (make-array (1+ size) :element-type '(complex double-float) :initial-element #C(0d0 0d0)))
        (l #C(0d0 0d0))
        (total #C(0d0 0d0))
        (sign 1)
        (half (floor size 2)))
    (declare (type (complex double-float) l total) (type fixnum sign half))
    (dotimes (i size)
      (when loops (setf l (+ l (aref a i i))))
      (dotimes (j size)
        (unless (= i j)
          (setf (aref v i) (+ (aref v i) (aref a i j))))))
    (flet ((term ()
             (let ((q #C(0d0 0d0)))
               (declare (type (complex double-float) q))
               (dotimes (i size)
                 (setf q (if (plusp (aref d i)) (+ q (aref v i)) (- q (aref v i)))))
               (setf q (flush (/ q 2)))
               (if loops
                   ;; sum_k q^k/k! l^(size-2k)/(size-2k)!, from k = 0.
                   (let ((sum #C(0d0 0d0))
                         (power #C(1d0 0d0)))
                     (declare (type (complex double-float) sum power))
                     (setf (aref l-powers 0) #C(1d0 0d0))
                     (loop for i from 1 to size
                           do (setf (aref l-powers i) (flush (/ (* (aref l-powers (1- i)) l) i))))
                     (loop for k from 0 to half
                           do (setf sum (+ sum (flush (* power (aref l-powers (- size (* 2 k))))))
                                    power (flush (/ (* power q) (1+ k)))))
                     sum)
                   (if (oddp size)
                       #C(0d0 0d0)
                       (let ((term #C(1d0 0d0)))
                         (declare (type (complex double-float) term))
                         (loop for i from 1 to half
                               do (setf term (flush (/ (* term q) i))))
                         term))))))
      (setf total (term))
      ;; d(0) stays +1: d and -d give the same term.
      (loop for g of-type (unsigned-byte 62) from 1 below (ash 1 (1- size))
            do (let ((i (integer-length (logand g (- g)))))
                 (declare (type fixnum i))
                 (setf (aref d i) (- (aref d i))
                       sign (- sign))
                 (let ((twice (if (plusp (aref d i)) 2d0 -2d0)))
                   (when loops
                     (setf l (+ l (* twice (aref a i i)))))
                   (dotimes (j size)
                     (unless (= i j)
                       (setf (aref v j) (+ (aref v j) (flush (* twice (aref a j i))))))))
                 (setf total (if (plusp sign) (+ total (term)) (- total (term)))))))
    (/ total (scale-float 1d0 (1- size)))))

;;; ------------------------------------------------------------------
;;; :PAIRS, by Bjorklund's removal of pairs

(deftype polynomial () '(simple-array (complex double-float) (*)))

(defun polynomial (constant degree)
  "A fresh polynomial in r of degree at most DEGREE: CONSTANT r^0."
  (let ((p (make-array (1+ degree) :element-type '(complex double-float) :initial-element #C(0d0 0d0))))
    (setf (aref p 0) constant)
    p))

(defun add-shifted-product (target a b degree)
  "Add r A B to the polynomial TARGET, all three of degree at most DEGREE,
dropping powers of r above DEGREE."
  (declare (type polynomial target a b) (type fixnum degree))
  (dotimes (i degree target)
    (let ((x (aref a i)))
      (unless (zerop x)
        (loop for j from 0 below (- degree i)
              do (let ((y (aref b j)))
                   (unless (zerop y)
                     (setf (aref target (+ i j 1)) (+ (aref target (+ i j 1)) (flush (* x y)))))))))))

(defun multiply-polynomials (a b degree)
  "A fresh polynomial: A B with the powers of r above DEGREE dropped."
  (declare (type polynomial a b) (type fixnum degree))
  (let ((p (polynomial #C(0d0 0d0) degree)))
    (dotimes (i (1+ degree) p)
      (let ((x (aref a i)))
        (unless (zerop x)
          (loop for j from 0 to (- degree i)
                do (setf (aref p (+ i j)) (+ (aref p (+ i j)) (flush (* x (aref b j)))))))))))

(defun pairs-term (a size loops subset)
  "The term of SUBSET, a bit mask of the SIZE/2 removals, in the
polynomial-space form of Bjorklund's algorithm on the scaled SIZE x SIZE
array A, SIZE even: the coefficient of r^(SIZE/2) of the product of the
removals' factors.  Removal k takes the indices 2k and 2k+1 (p and q).
When k is in SUBSET, its factor is 1 + r (A[p,q] + g_p g_q), and every
later pair and loop gains what passes through p and q:
  A[j,k] += r (A[p,j] A[q,k] + A[p,k] A[q,j]),
  g_j    += r (g_p A[q,j] + g_q A[p,j]),
the second line being the extension to loops (docs/hafnians.md).  A
removal outside SUBSET leaves everything as it is."
  (let* ((n (floor size 2))
         (pairs (make-array (list size size) :initial-element nil))
         (g (make-array size))
         (h (polynomial #C(1d0 0d0) n)))
    (dotimes (i size)
      (setf (aref g i) (polynomial (if loops (aref a i i) #C(0d0 0d0)) n))
      (loop for j from (1+ i) below size
            do (setf (aref pairs i j) (polynomial (aref a i j) n))))
    (dotimes (k n)
      (when (logbitp k subset)
        (let* ((p (* 2 k))
               (q (1+ p))
               (factor (polynomial #C(1d0 0d0) n)))
          (add-shifted-product factor (aref pairs p q) (polynomial #C(1d0 0d0) n) n)
          (add-shifted-product factor (aref g p) (aref g q) n)
          (setf h (multiply-polynomials h factor n))
          (loop for j from (1+ q) below size
                do (loop for l from (1+ j) below size
                         do (let ((target (aref pairs j l)))
                              (add-shifted-product target (aref pairs p j) (aref pairs q l) n)
                              (add-shifted-product target (aref pairs p l) (aref pairs q j) n)))
                   (add-shifted-product (aref g j) (aref g p) (aref pairs q j) n)
                   (add-shifted-product (aref g j) (aref g q) (aref pairs p j) n)))))
    (aref h n)))

(defun pairs-sum (a size loops)
  "The loop hafnian (the hafnian when LOOPS is false) of the scaled SIZE x
SIZE array A, SIZE even and at least 2, by Bjorklund's inclusion and
exclusion over the subsets of the SIZE/2 removals."
  (let ((n (floor size 2))
        (total #C(0d0 0d0)))
    (dotimes (subset (ash 1 n) total)
      (let ((term (pairs-term a size loops subset)))
        (if (evenp (- n (logcount subset)))
            (setf total (+ total term))
            (setf total (- total term)))))))

(defun padded (a size)
  "A with one more index, a loop of weight 1 paired with nothing: the loop
hafnian of an odd-sized matrix, as one of even size."
  (let ((b (make-array (list (1+ size) (1+ size)) :element-type '(complex double-float)
                                                  :initial-element #C(0d0 0d0))))
    (dotimes (i size)
      (dotimes (j size)
        (setf (aref b i j) (aref a i j))))
    (setf (aref b size size) #C(1d0 0d0))
    b))

(defun compute (matrix size method loops)
  "The (loop) hafnian of MATRIX, checked and of size SIZE, by METHOD."
  (cond ((zerop size) #C(1d0 0d0))
        ((and (not loops) (oddp size)) #C(0d0 0d0))
        (t
         (multiple-value-bind (a scale) (scaled-entries matrix size loops)
           (if (zerop scale)
               #C(0d0 0d0)
               (let ((value (if (eq method :signs)
                                (sign-sum a size loops)
                                (if (oddp size)
                                    (pairs-sum (padded a size) (1+ size) loops)
                                    (pairs-sum a size loops)))))
                 ;; Each term has SIZE/2 factors of SCALE.
                 (let ((factor (expt scale (/ size 2d0))))
                   (complex (* (realpart value) factor) (* (imagpart value) factor)))))))))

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
