;;;; src/matrices.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Complex double-float matrices (notes/BUILD-PLAN.md, M2), in pure Common Lisp
;;;; with no foreign libraries (decision D2).
;;;;
;;;; A complex matrix is any two-dimensional array whose elements are all
;;;; of type (COMPLEX DOUBLE-FLOAT).  The matrices this layer makes are
;;;; specialised arrays, with element type (COMPLEX DOUBLE-FLOAT), wherever
;;;; the implementation offers that specialisation; elsewhere (CLISP, for
;;;; one) they are general arrays that hold only complex double-floats.
;;;; Every exported operator checks its arguments and signals ARGUMENT-ERROR
;;;; or DIMENSION-MISMATCH, naming itself as the operator.
;;;;
;;;; F2.1  the complex matrix core: construction, identity and permutation
;;;;       matrices, products, adjoints and Frobenius norms.
;;;; F2.2  Householder QR, and unitarity checks with a stated tolerance.
;;;; F2.3  Haar-random unitaries by Mezzadri's method, on top of the QR.

(in-package #:cl-photonic/matrices)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun check-size (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a non-negative integer."
  (unless (typep value '(integer 0))
    (argument-fail operator name value "a non-negative integer")))

(defun complex-double-p (object)
  "True when OBJECT is a complex number whose real and imaginary parts are
both double-floats.  The parts are checked one by one: TYPEP with
(COMPLEX DOUBLE-FLOAT) goes by UPGRADED-COMPLEX-PART-TYPE, which an
implementation may make DOUBLE-FLOAT for single-float parts too."
  (and (complexp object)
       (typep (realpart object) 'double-float)
       (typep (imagpart object) 'double-float)))

(defun complex-matrix-p (object)
  "True when OBJECT is a complex matrix: a two-dimensional array whose
elements are all complex double-floats."
  (and (arrayp object)
       (= (array-rank object) 2)
       (dotimes (i (array-total-size object) t)
         (unless (complex-double-p (row-major-aref object i))
           (return nil)))))

(deftype complex-matrix ()
  "A two-dimensional array whose elements are all complex double-floats."
  '(and array (satisfies complex-matrix-p)))

(defun check-matrix (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a complex matrix."
  (unless (complex-matrix-p value)
    (argument-fail operator name value
                   "a complex matrix (a two-dimensional array of complex double-floats)")))

(defun check-square (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a square complex matrix."
  (check-matrix operator name value)
  (unless (= (array-dimension value 0) (array-dimension value 1))
    (argument-fail operator name value "a square complex matrix")))

(defun check-tolerance (operator value)
  "Signal ARGUMENT-ERROR unless VALUE is a non-negative real."
  (unless (and (realp value) (>= value 0))
    (argument-fail operator 'tolerance value "a non-negative real")))

(defun finite-double (value)
  "VALUE, a real, as a double-float, or NIL when it is beyond the range of
double-floats.  Lisps differ there: some signal FLOATING-POINT-OVERFLOW,
ABCL a TYPE-ERROR, and where overflow isn't trapped COERCE returns an
infinity, so any error counts, and so does a result that isn't finite."
  (handler-case (let ((x (coerce value 'double-float)))
                  (and (<= (- most-positive-double-float) x most-positive-double-float) x))
    (error () nil)))

(defun to-complex-double (operator name value)
  "VALUE, a number, as a complex double-float; ARGUMENT-ERROR otherwise,
and for a number too large for one.  Unlike COERCE, this returns a complex
even when the imaginary part is zero."
  (unless (numberp value)
    (argument-fail operator name value "a number"))
  (flet ((part (x)
           (if (typep x 'double-float)
               x
               (or (finite-double x)
                   (argument-fail operator name value "a number of double-float range")))))
    (if (realp value)
        (complex (part value) 0d0)      ; IMAGPART of -3.5 may be -0.0
        (complex (part (realpart value)) (part (imagpart value))))))

;;; ------------------------------------------------------------------
;;; F2.1  The complex matrix core

(defun new-matrix (rows columns)
  "A fresh ROWS x COLUMNS complex matrix of zeros, specialised where the
implementation offers (COMPLEX DOUBLE-FLOAT) arrays."
  (make-array (list rows columns) :element-type '(complex double-float)
                                  :initial-element #C(0d0 0d0)))

(defun proper-sequence-p (object)
  "True when OBJECT is a vector or a proper list: one that ends in NIL,
not a dotted or circular list, which LENGTH, MAP and EVERY may reject
with an error of their own."
  (or (vectorp object)
      (loop for fast = object then (cddr fast)
            for slow = object then (cdr slow)
            for first = t then nil
            do (cond ((null fast) (return t))
                     ((atom fast) (return nil))
                     ((null (cdr fast)) (return t))
                     ((atom (cdr fast)) (return nil))
                     ((and (not first) (eq fast slow)) (return nil))))))

(defun contents-dimensions (operator contents columns)
  "The dimensions of CONTENTS, a two-dimensional array or a sequence of
sequences of equal length, as a list (rows columns).  An empty sequence
has no rows to show its columns, so it counts as COLUMNS wide."
  (cond ((and (arrayp contents) (= (array-rank contents) 2))
         (array-dimensions contents))
        ((and (proper-sequence-p contents)
              (every #'proper-sequence-p contents))
         (let ((lengths (map 'list #'length contents)))
           (unless (every (lambda (n) (= n (first lengths))) lengths)
             (argument-fail operator 'initial-contents contents
                            "a sequence of rows of equal length"))
           (list (length contents) (if lengths (first lengths) columns))))
        (t (argument-fail operator 'initial-contents contents
                          "a two-dimensional array or a sequence of sequences"))))

(defun make-complex-matrix (rows columns &key (initial-element 0) (initial-contents nil contents-p))
  "A fresh ROWS x COLUMNS complex matrix.  Its entries are INITIAL-ELEMENT,
any number, or, when INITIAL-CONTENTS is given, the numbers in it: a
two-dimensional array or a sequence of rows, of exactly ROWS x COLUMNS
(an empty sequence suits any COLUMNS when ROWS is 0).  Each entry becomes
a complex double-float.  Signals ARGUMENT-ERROR for a size that isn't a
non-negative integer, or an entry that isn't a number, and
DIMENSION-MISMATCH when INITIAL-CONTENTS has other dimensions."
  (check-size 'make-complex-matrix 'rows rows)
  (check-size 'make-complex-matrix 'columns columns)
  (let ((m (new-matrix rows columns)))
    (if contents-p
        (let ((dimensions (contents-dimensions 'make-complex-matrix initial-contents columns)))
          (unless (equal dimensions (list rows columns))
            (error 'dimension-mismatch :operator 'make-complex-matrix
                                       :expected (list rows columns) :actual dimensions))
          (dotimes (i rows)
            (dotimes (j columns)
              (setf (aref m i j)
                    (to-complex-double 'make-complex-matrix 'initial-contents
                                       (if (and (arrayp initial-contents) (= (array-rank initial-contents) 2))
                                           (aref initial-contents i j)
                                           (elt (elt initial-contents i) j)))))))
        (let ((value (to-complex-double 'make-complex-matrix 'initial-element initial-element)))
          (dotimes (i (* rows columns))
            (setf (row-major-aref m i) value))))
    m))

(defun matrix-rows (matrix)
  "The number of rows of the complex matrix MATRIX."
  (check-matrix 'matrix-rows 'matrix matrix)
  (array-dimension matrix 0))

(defun matrix-columns (matrix)
  "The number of columns of the complex matrix MATRIX."
  (check-matrix 'matrix-columns 'matrix matrix)
  (array-dimension matrix 1))

(defun copy-matrix (matrix)
  "A fresh complex matrix with the same entries as MATRIX, specialised
where the implementation offers it."
  (check-matrix 'copy-matrix 'matrix matrix)
  (let ((copy (new-matrix (array-dimension matrix 0) (array-dimension matrix 1))))
    (dotimes (i (array-total-size matrix) copy)
      (setf (row-major-aref copy i) (row-major-aref matrix i)))))

(defun identity-matrix (n)
  "The N x N identity matrix."
  (check-size 'identity-matrix 'n n)
  (let ((m (new-matrix n n)))
    (dotimes (i n m)
      (setf (aref m i i) #C(1d0 0d0)))))

(defun permutation-matrix (permutation)
  "The N x N permutation matrix P of PERMUTATION, a sequence holding each
of the integers 0 to N-1 once.  P sends the basis vector of mode J to the
basis vector of mode (ELT PERMUTATION J): P[p(j), j] = 1, and every other
entry is 0.  So a photon entering mode J leaves mode p(j), and the matrix
of p then q, (PERMUTATION-MATRIX r) with r(j) = q(p(j)), is the product
(MATRIX* (PERMUTATION-MATRIX q) (PERMUTATION-MATRIX p))."
  (let* ((n (if (proper-sequence-p permutation)
                (length permutation)
                (argument-fail 'permutation-matrix 'permutation permutation
                               "a sequence of the integers 0 to N-1, each once")))
         (seen (make-array n :initial-element nil)))
    (map nil (lambda (k)
               (unless (and (typep k 'integer) (< -1 k n) (not (aref seen k)))
                 (argument-fail 'permutation-matrix 'permutation permutation
                                "a sequence of the integers 0 to N-1, each once"))
               (setf (aref seen k) t))
         permutation)
    (let ((m (new-matrix n n)))
      (dotimes (j n m)
        (setf (aref m (elt permutation j) j) #C(1d0 0d0))))))

(defun multiply-two (a b)
  "The product of the complex matrices A and B, whose dimensions agree."
  (let* ((rows (array-dimension a 0))
         (inner (array-dimension a 1))
         (columns (array-dimension b 1))
         (c (new-matrix rows columns)))
    (dotimes (i rows c)
      (dotimes (j columns)
        (let ((sum #C(0d0 0d0)))
          (dotimes (k inner)
            (setf sum (+ sum (* (aref a i k) (aref b k j)))))
          (setf (aref c i j) sum))))))

(defun matrix* (matrix &rest more)
  "The product of the complex matrices MATRIX and MORE, from left to right,
as a fresh matrix; with no MORE, a copy of MATRIX.  Signals
DIMENSION-MISMATCH when a matrix's rows don't match the columns of the
product so far."
  (check-matrix 'matrix* 'matrix matrix)
  (let ((product (copy-matrix matrix)))
    (dolist (next more product)
      (check-matrix 'matrix* 'matrix next)
      (unless (= (array-dimension product 1) (array-dimension next 0))
        (error 'dimension-mismatch :operator 'matrix*
                                   :expected (list (array-dimension product 1) (array-dimension next 1))
                                   :actual (array-dimensions next)))
      (setf product (multiply-two product next)))))

(defun adjoint (matrix)
  "The conjugate transpose of the complex matrix MATRIX, as a fresh matrix."
  (check-matrix 'adjoint 'matrix matrix)
  (let* ((rows (array-dimension matrix 0))
         (columns (array-dimension matrix 1))
         (result (new-matrix columns rows)))
    (dotimes (i rows result)
      (dotimes (j columns)
        (setf (aref result j i) (conjugate (aref matrix i j)))))))

(defun scaled-norm (matrix &optional other)
  "The square root of the sum of |m_ij|^2 over MATRIX, or over MATRIX -
OTHER when OTHER is given, as a double-float.  The parts are divided by
the largest of them before they are squared, and a part below 1e-150 of
the largest, whose square cannot change the sum, is left out, so no square
overflows or underflows: CLISP and ABCL signal FLOATING-POINT-UNDERFLOW
when a product leaves the normal range."
  (flet ((entry (i)
           (if other
               (- (row-major-aref matrix i) (row-major-aref other i))
               (row-major-aref matrix i))))
    (let ((scale 0d0)
          (sum 0d0))
      (dotimes (i (array-total-size matrix))
        (let ((e (entry i)))
          (setf scale (max scale (abs (realpart e)) (abs (imagpart e))))))
      (if (zerop scale)
          0d0
          (dotimes (i (array-total-size matrix) (* scale (sqrt sum)))
            (let ((e (entry i)))
              (dolist (part (list (realpart e) (imagpart e)))
                (let ((ratio (/ (abs part) scale)))
                  (when (> ratio 1d-150)
                    (incf sum (* ratio ratio)))))))))))

(defun frobenius-norm (matrix)
  "The Frobenius norm of the complex matrix MATRIX: the square root of the
sum of the squared moduli of its entries, as a double-float."
  (check-matrix 'frobenius-norm 'matrix matrix)
  (scaled-norm matrix))

(defun frobenius-distance (a b)
  "The Frobenius norm of A - B, for complex matrices A and B of the same
dimensions, as a double-float.  Signals DIMENSION-MISMATCH otherwise."
  (check-matrix 'frobenius-distance 'a a)
  (check-matrix 'frobenius-distance 'b b)
  (unless (equal (array-dimensions a) (array-dimensions b))
    (error 'dimension-mismatch :operator 'frobenius-distance
                               :expected (array-dimensions a) :actual (array-dimensions b)))
  (scaled-norm a b))

;;; ------------------------------------------------------------------
;;; F2.2  Householder QR and unitarity checks

(defun phase-of (z)
  "Z / |Z| for a non-zero complex Z, and 1 for zero."
  (if (zerop z) #C(1d0 0d0) (/ z (abs z))))

(defun qr-decomposition (matrix)
  "The full QR decomposition of the M x N complex matrix MATRIX by
Householder reflections: returns Q, an M x M unitary matrix, and R, an
M x N upper-triangular matrix, with MATRIX = QR up to rounding.  Entries
of R below its diagonal are exactly zero.

Column K's reflection maps the column's part from row K down, x, onto
alpha e_1, with alpha = -(x_1/|x_1|) |x|, the sign that avoids
cancellation; a column that is already zero there is left alone.  So the
diagonal entries of R are complex in general, and the factorisation is
unique only up to the phases of R's diagonal: RANDOM-UNITARY fixes them."
  (check-matrix 'qr-decomposition 'matrix matrix)
  (let* ((m (array-dimension matrix 0))
         (n (array-dimension matrix 1))
         (r (copy-matrix matrix))
         (q (identity-matrix m))
         (v (make-array m :element-type '(complex double-float) :initial-element #C(0d0 0d0))))
    (dotimes (k (min (max 0 (1- m)) n))
      (let ((norm (let ((s 0d0))
                    (loop for i from k below m
                          do (let ((e (aref r i k)))
                               (incf s (+ (* (realpart e) (realpart e)) (* (imagpart e) (imagpart e))))))
                    (sqrt s))))
        (unless (zerop norm)
          (let* ((alpha (- (* (phase-of (aref r k k)) norm)))
                 (vv 0d0))
            ;; v = x - alpha e_1, stored in V[k..m-1]
            (loop for i from k below m do (setf (aref v i) (aref r i k)))
            (decf (aref v k) alpha)
            (loop for i from k below m
                  do (let ((e (aref v i)))
                       (incf vv (+ (* (realpart e) (realpart e)) (* (imagpart e) (imagpart e))))))
            ;; R <- H R on columns k+1 .. n-1, with H = I - 2 v v* / (v* v)
            (loop for j from (1+ k) below n
                  do (let ((s #C(0d0 0d0)))
                       (loop for i from k below m
                             do (setf s (+ s (* (conjugate (aref v i)) (aref r i j)))))
                       (let ((f (/ (* 2 s) vv)))
                         (loop for i from k below m
                               do (decf (aref r i j) (* f (aref v i)))))))
            ;; Column k becomes alpha e_1 exactly.
            (setf (aref r k k) alpha)
            (loop for i from (1+ k) below m do (setf (aref r i k) #C(0d0 0d0)))
            ;; Q <- Q H
            (dotimes (row m)
              (let ((s #C(0d0 0d0)))
                (loop for i from k below m
                      do (setf s (+ s (* (aref q row i) (aref v i)))))
                (let ((f (/ (* 2 s) vv)))
                  (loop for i from k below m
                        do (decf (aref q row i) (* f (conjugate (aref v i))))))))))))
    (values q r)))

(defvar *unitarity-tolerance* 1d-10
  "The default tolerance of the unitarity checks: the largest deviation,
as UNITARITY-DEVIATION measures it, that still counts as unitary.  The
rounding error of a product of N x N unitaries in double-floats is of the
order of N^2 times 1.1d-16, so 1d-10 leaves room for matrices of a few
hundred modes; bind or pass a larger tolerance for bigger ones.")

(defun unitarity-deviation (matrix)
  "How far the square complex matrix MATRIX is from unitary: the Frobenius
norm of U*U - I, where U* is the adjoint of MATRIX, as a double-float.  It
is 0 for a unitary matrix, up to rounding."
  (check-square 'unitarity-deviation 'matrix matrix)
  (let ((n (array-dimension matrix 0)))
    (frobenius-distance (multiply-two (adjoint matrix) matrix) (identity-matrix n))))

(defun unitaryp (matrix &key (tolerance *unitarity-tolerance*))
  "True when the square complex matrix MATRIX is unitary within TOLERANCE:
when its UNITARITY-DEVIATION is at most TOLERANCE, a non-negative real.
The deviation is the second value."
  (check-tolerance 'unitaryp tolerance)
  (let ((deviation (unitarity-deviation matrix)))
    (values (<= deviation tolerance) deviation)))

(defun ensure-unitary (matrix &key (tolerance *unitarity-tolerance*) (operator 'ensure-unitary))
  "Return MATRIX when it is unitary within TOLERANCE (as UNITARYP decides);
otherwise signal NOT-UNITARY, with the deviation and the tolerance, from
OPERATOR: an operator that needs a unitary names itself here."
  (check-tolerance 'ensure-unitary tolerance)
  (multiple-value-bind (unitary deviation) (unitaryp matrix :tolerance tolerance)
    (unless unitary
      (error 'not-unitary :operator operator :deviation deviation :tolerance tolerance))
    matrix))

;;; ------------------------------------------------------------------
;;; F2.3  Haar-random unitaries

(defun complex-gaussian (uniform)
  "A standard complex Gaussian, (g1 + i g2)/sqrt 2 with g1 and g2
independent standard normals, from two uniforms by the Box-Muller
transform (Box and Muller, Ann. Math. Statist. 29, 1958)."
  (let* ((u1 (- 1d0 (funcall uniform)))          ; in (0, 1], so its log is finite
         (u2 (funcall uniform))
         (radius (sqrt (- (log u1))))            ; sqrt(-2 ln u1) / sqrt 2
         (angle (* (load-time-value (* 2 (coerce pi 'double-float))) u2)))
    (complex (* radius (cos angle)) (* radius (sin angle)))))

(defun random-unitary (n &key (random-state *random-state*) uniform)
  "A random N x N unitary matrix, distributed by Haar measure on U(N), by
Mezzadri's method (F. Mezzadri, \"How to generate random matrices from the
classical compact groups\", Notices of the AMS 54, 2007): fill Z with
independent standard complex Gaussians, factor Z = QR, and return Q times
the diagonal matrix of the phases r_jj/|r_jj|.  Without that last step Q
would depend on the QR's phase convention and not be Haar-distributed.

Uniform numbers come from UNIFORM, a function of no arguments returning
reals in [0, 1), when it is given, and otherwise from RANDOM-STATE, a random
state or a random stream (MAKE-RANDOM-STREAM).  A stream's numbers are the
same on any implementation; a random state's differ between them."
  (check-size 'random-unitary 'n n)
  (let ((uniform (uniform-source 'random-unitary random-state uniform))
        (z (new-matrix n n)))
    (dotimes (i (* n n))
      (setf (row-major-aref z i) (complex-gaussian uniform)))
    (multiple-value-bind (q r) (qr-decomposition z)
      (dotimes (j n q)
        (let ((phase (phase-of (aref r j j))))
          (dotimes (i n)
            (setf (aref q i j) (* (aref q i j) phase))))))))

;;; ------------------------------------------------------------------
;;; Arithmetic shared by the kernels of the layers above
;;;
;;; The kernels (permanents, hafnians, probabilities of partly
;;; distinguishable photons) work on vectors of double-float parts.  They
;;; scale their input by powers of two, which is exact, so that the largest
;;; part along each index of a product lies in [1/2, 1), and set the parts
;;; below 2^-100 (+ENTRY-FLOOR-EXPONENT+) to zero.  A running product has its parts below
;;; +PRODUCT-FLOOR+ set to zero after every fourth factor.
;;;
;;; That keeps every number clear of 2^-1022, where CLISP and ABCL signal
;;; FLOATING-POINT-UNDERFLOW.  Take a number X that is a sum of parts of
;;; at least 2^-A: X is zero or at least 2^-(A+52), the last place of the
;;; smallest.  So a factor of a product, a sum of entries, is zero or at
;;; least 2^-152.  If the running product's parts are zero or at least
;;; 2^-B, their products with a factor's are zero or at least 2^-(B+152),
;;; and the difference or sum of two of those zero or at least
;;; 2^-(B+204).  Four factors after a floor, B is 150 + 4 x 204 = 966.
;;; What the floors drop is far below what rounding already costs: at most
;;; 2^-100 of the largest entry along its line, where one rounding costs
;;; 2^-53.

(defconstant +entry-floor-exponent+ -100
  "Scaled entries below 2 to this power count as zero.")

(defconstant +product-floor+ (scale-float 1d0 -150)
  "Parts of a running product below this size count as zero.")

(deftype parts ()
  "The real or the imaginary parts of a matrix or vector, for a kernel."
  '(simple-array double-float (*)))

(defun make-parts (size)
  "A fresh vector of SIZE double-float zeros."
  (make-array size :element-type 'double-float :initial-element 0d0))

(declaim (inline floored))
(defun floored (x)
  "The double-float X, or zero when it is below +PRODUCT-FLOOR+."
  (declare (type double-float x))
  (if (< (abs x) +product-floor+) 0d0 x))

(defun part-exponent (x)
  "The integer E with 2^(E-1) <= |X| < 2^E, for the double-float X; NIL when
X is zero."
  (if (zerop x) nil (nth-value 1 (decode-float x))))

(defun larger-exponent (a b)
  "The larger of the exponents A and B, each an integer or NIL for zero."
  (cond ((null a) b) ((null b) a) (t (max a b))))

(defun shifted (x exponent)
  "X times 2^EXPONENT, for a result the caller knows is in range.  A large
EXPONENT is applied in two steps, since SCALE-FLOAT may compute
2^EXPONENT first."
  (if (<= (abs exponent) 1000)
      (scale-float x exponent)
      (let ((half (truncate exponent 2)))
        (scale-float (scale-float x half) (- exponent half)))))

(defun scaled-part (x exponent &optional (floor +entry-floor-exponent+))
  "X times 2^EXPONENT, or zero when that is below 2 to the power FLOOR."
  (let ((e (part-exponent x)))
    (if (or (null e) (<= (+ e exponent) floor)) 0d0 (shifted x exponent))))

(defun scaled-back (x exponent)
  "X times 2^EXPONENT, or zero when that is below the smallest normalised
double-float, 2^-1022."
  (let ((e (part-exponent x)))
    (if (or (null e) (< (+ e exponent) -1021)) 0d0 (shifted x exponent))))

(defun sum-chunks (function count &optional (work 0))
  "The sum of the two values of FUNCTION, double-floats, over the chunk
numbers from 0 below COUNT, as two values.  The sums are added along the
binary tree that halves the range, so their rounding depends on COUNT
alone, and not on the order in which the chunks are computed.  A chunk is
about WORK steps (src/tasks.lisp)."
  (labels ((walk (low high)
             (if (= 1 (- high low))
                 (funcall function low)
                 (let ((middle (ash (+ low high) -1)))
                   (multiple-value-bind (a b) (walk low middle)
                     (multiple-value-bind (c d) (walk middle high)
                       (declare (type double-float a b c d))
                       (values (+ a c) (+ b d))))))))
    (if (spread-p count work)
        (let ((sum (fold-tasks (lambda (low high) (multiple-value-call #'cons (walk low high)))
                               (lambda (left right)
                                 (cons (+ (the double-float (car left)) (the double-float (car right)))
                                       (+ (the double-float (cdr left)) (the double-float (cdr right)))))
                               count)))
          (values (car sum) (cdr sum)))
        (walk 0 count))))

(defconstant +chunk-terms+ 4096
  "The terms in a chunk of a kernel's sum.  Starting a chunk costs a few
terms' work, so chunks of this size add little.")

(defun sum-terms (function terms work &optional (chunk +chunk-terms+))
  "The sum of the two values of FUNCTION, called with a first term and a count
of terms, over chunks of CHUNK terms that cover the terms from 0 below TERMS
(both powers of two), by SUM-CHUNKS.  The chunks depend on TERMS alone, so
any order of computing them gives the same bits.  A term is about WORK steps
(src/tasks.lisp)."
  (if (<= terms chunk)
      (funcall function 0 terms)
      (sum-chunks (lambda (i) (funcall function (* i chunk) chunk)) (floor terms chunk) (* work chunk))))
