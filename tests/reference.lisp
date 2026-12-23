;;;; tests/reference.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Version 0.3.0's kernels, as they were, for the tests that compare
;;;; 0.4.0's kernels with the ones they replace.  Each definition is a
;;;; copy from src/ at commit e0745ac, renamed where two layers used one name.
;;;; Don't improve them: their worth is that they don't change.

(in-package #:cl-user)

(defpackage #:cl-photonic/tests/reference
  (:use #:cl #:cl-photonic/conditions)
  (:import-from #:cl-photonic/matrices
                #:complex-matrix-p
                #:make-complex-matrix
                #:identity-matrix
                #:adjoint
                #:*unitarity-tolerance*)
  (:import-from #:cl-photonic/photons
                #:loss-dilation)
  (:import-from #:cl-photonic/hardware
                #:processor-modes
                #:processor-convention
                #:processor-coupler-errors
                #:processor-facet-loss
                #:processor-cell-modes
                ;; internal helpers that 0.4.0 left as they were
                #:+largest-drive+
                #:amplitude
                #:output-loss
                #:cell-entries
                #:heater-phases
                #:phases-from-heaters)
  (:documentation "The kernels of cl-photonic 0.3.0, for comparison."))

(in-package #:cl-photonic/tests/reference)

;;; ------------------------------------------------------------------
;;; Permanents (src/permanents.lisp)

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

(defun permanent (matrix &key (method :glynn) limit)
  "The permanent of MATRIX as 0.3.0 computed it, without its checks."
  (declare (ignore limit))
  (let ((n (array-dimension matrix 0)))
    (if (zerop n)
        #C(1d0 0d0)
        (multiple-value-bind (re im) (matrix-parts matrix n (eq method :ryser))
          (if (eq method :ryser) (ryser re im n) (glynn re im n))))))

;;; ------------------------------------------------------------------
;;; Partly distinguishable photons: the sum over N! permutations
;;; (src/photons.lisp)

(defun modes-of (state)
  "The occupied modes of STATE, each as many times as it has photons, in
increasing order."
  (loop for n in state
        for m from 0
        nconc (make-list n :initial-element m)))

(defun factorial-product (state)
  "The product of the factorials of the counts in STATE."
  (let ((product 1))
    (dolist (n state product)
      (loop for k from 2 to n do (setf product (* product k))))))

(defun transfer-matrix (unitary input output)
  "The N x N matrix U[t, s]: U's rows for the modes of OUTPUT and its
columns for the modes of INPUT, each repeated by its count."
  (let* ((rows (modes-of output))
         (columns (modes-of input))
         (n (length rows))
         (m (make-complex-matrix n n)))
    (loop for r in rows
          for l from 0
          do (loop for c in columns
                   for k from 0
                   do (setf (aref m l k) (aref unitary r c))))
    m))

(defun permutations-of (n)
  "Every permutation of 0 .. N-1, as a list of vectors."
  (if (zerop n)
      (list (vector))
      (mapcan (lambda (p)
                (loop for at from 0 to (1- n)
                      collect (let ((v (make-array n)))
                                (replace v p :end2 at)
                                (setf (aref v at) (1- n))
                                (replace v p :start1 (1+ at) :start2 at)
                                v)))
              (permutations-of (1- n)))))

(defun partially-distinguishable-probability (unitary input output gram)
  "The probability of OUTPUT from INPUT through UNITARY when the photons'
internal states have the Gram matrix GRAM (Tichy; Shchesnovich).  The
input state's squared norm is the sum, over the permutations that keep
each photon in its own input mode, of prod_k S[sigma(k), k]: prod s_i!
when the photons sharing a mode are identical, 1 when they are
orthogonal."
  (let* ((m (transfer-matrix unitary input output))
         (photon-modes (coerce (modes-of input) 'vector))
         (n (array-dimension m 0))
         (b (make-complex-matrix n n))
         (total #C(0d0 0d0))
         (norm 0d0))
    (dolist (sigma (permutations-of n))
      (let ((weight #C(1d0 0d0)))
        (dotimes (k n) (setf weight (* weight (aref gram (aref sigma k) k))))
        (unless (zerop weight)
          (when (every (lambda (k) (= (aref photon-modes k) (aref photon-modes (aref sigma k))))
                       (loop for k below n collect k))
            (incf norm (realpart weight)))
          (dotimes (l n)
            (dotimes (k n)
              (setf (aref b l k) (* (aref m l k) (conjugate (aref m l (aref sigma k)))))))
          (incf total (* weight (permanent b :limit n))))))
    (max 0d0 (/ (realpart total)
                (* norm (coerce (factorial-product output) 'double-float))))))

(defun patterns-with (modes photons)
  "Every pattern of exactly PHOTONS photons in MODES modes, in pattern order."
  (cond ((zerop modes) (if (zerop photons) (list '()) '()))
        ((= modes 1) (list (list photons)))
        (t (mapcan (lambda (first)
                     (mapcar (lambda (rest) (cons first rest))
                             (patterns-with (1- modes) (- photons first))))
                   (loop for first from photons downto 0 collect first)))))

(defun bounded-patterns (bounds count)
  "Every list of counts L, as long as BOUNDS, with 0 <= L[i] <= BOUNDS[i]
and COUNT in all."
  (if (null bounds)
      (if (zerop count) (list '()) '())
      (loop for here from (min count (first bounds)) downto 0
            nconc (mapcar (lambda (rest) (cons here rest))
                          (bounded-patterns (rest bounds) (- count here))))))

(defun uniform-dilation (unitary efficiency)
  "The dilation of sqrt(eta) U, [[sqrt(eta) U, sqrt(1 - eta) I],
[sqrt(1 - eta) I, -sqrt(eta) U+]]: the photons lost from input mode i
leave by extra mode M + i."
  (let* ((m (array-dimension unitary 0))
         (w (make-complex-matrix (* 2 m) (* 2 m)))
         (keep (sqrt efficiency))
         (lose (sqrt (- 1 efficiency))))
    (dotimes (i m w)
      (setf (aref w i (+ i m)) (complex lose 0d0)
            (aref w (+ i m) i) (complex lose 0d0))
      (dotimes (j m)
        (setf (aref w i j) (* keep (aref unitary i j))
              (aref w (+ i m) (+ j m)) (- (* keep (conjugate (aref unitary j i)))))))))

(defun lossy-probability (transmission input output gram)
  "The probability of OUTPUT from INPUT through the lossy TRANSMISSION with
the Gram matrix GRAM, as 0.3.0 computed it: summed over the patterns of the
lost photons in LOSS-DILATION's extra modes."
  (let* ((modes (length input))
         (lost (- (reduce #'+ input) (reduce #'+ output)))
         (w (loss-dilation transmission))
         (wide-input (append input (make-list modes :initial-element 0))))
    (if (minusp lost)
        0d0
        (loop for environment in (patterns-with modes lost)
              sum (partially-distinguishable-probability w wide-input (append output environment) gram)
                into total
              finally (return (+ 0d0 total))))))

(defun uniform-loss-probability (unitary input output efficiency gram)
  "The probability of OUTPUT from INPUT through UNITARY with every mode
transmitting EFFICIENCY, with the Gram matrix GRAM, as 0.3.0 computed it."
  (let ((n (reduce #'+ input))
        (k (reduce #'+ output)))
    (if (> k n)
        0d0
        (let ((w (uniform-dilation unitary efficiency))
              (dilated-input (append input (make-list (length input) :initial-element 0))))
          (loop for lost in (bounded-patterns input (- n k))
                sum (partially-distinguishable-probability w dilated-input (append output lost) gram)
                  into total
                finally (return (+ 0d0 total)))))))

;;; ------------------------------------------------------------------
;;; Arithmetic that sets negligible parts to zero (src/hardware.lisp; the
;;; hafnians and sampling layers had their own, with the same values)

(defconstant +negligible+ 1d-120
  "Parts of numbers below this size are set to zero before they are
multiplied, so that no product reaches the subnormal range.")

(defun flush (z)
  "Z, a real or complex double-float, with each part smaller than
+NEGLIGIBLE+ set to zero."
  (flet ((part (x) (if (< (abs x) +negligible+) 0d0 x)))
    (if (complexp z)
        (complex (part (realpart z)) (part (imagpart z)))
        (part z))))

;;; ------------------------------------------------------------------
;;; Hafnians (src/hafnians.lisp)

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

(defun hafnian-by (matrix size method loops)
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

;;; ------------------------------------------------------------------
;;; Clifford and Clifford's sampler (src/sampling.lisp)

(deftype matrix-parts-2d () '(simple-array double-float (* *)))

(defmacro multiply-into (re im xr xi)
  "Set the places RE and IM to the parts of (RE + i IM) (XR + i XI), with
all four parts flushed first and the results flushed after."
  (let ((ar (gensym)) (ai (gensym)) (br (gensym)) (bi (gensym)))
    `(let ((,ar (flush ,re)) (,ai (flush ,im)) (,br (flush ,xr)) (,bi (flush ,xi)))
       (setf ,re (flush (- (* ,ar ,br) (* ,ai ,bi)))
             ,im (flush (+ (* ,ar ,bi) (* ,ai ,br)))))))

(defun squared-modulus (re im)
  "|RE + i IM|^2, with both parts flushed before they are squared."
  (let ((r (flush re)) (i (flush im)))
    (+ (* r r) (* i i))))

(defun draw-index (weights uniform)
  "An index of the vector WEIGHTS of non-negative double-floats, drawn with
probability proportional to its weight, by one call of UNIFORM.  The
weights are first divided by the largest, so that no product with a
uniform number underflows."
  (let ((largest (reduce #'max weights :initial-value 0d0))
        (n (length weights)))
    ;; Rounding could in principle leave every weight zero; draw uniformly then.
    (unless (plusp largest)
      (return-from draw-index (min (1- n) (floor (* (funcall uniform) n)))))
    (let* ((scaled (map 'vector (lambda (w) (/ w largest)) weights))
           (target (* (funcall uniform) (reduce #'+ scaled)))
           (last 0))
      (dotimes (i n last)
        (let ((w (aref scaled i)))
          (when (plusp w)
            (setf last i)
            (if (< target w)
                (return i)
                (decf target w))))))))

(defun column-deleted-minors (re im rows k minor-re minor-im)
  "Set MINOR-RE and MINOR-IM [l], for l below K, to the parts of the
permanent of A[ROWS, (0 .. K-1) without l], where ROWS holds the first
K-1 rows drawn: one Gray-code pass of Ryser's formula over the subsets of
the K columns (see the header)."
  (declare (type matrix-parts-2d re im) (type fixnum k))
  (let* ((depth (1- k))
         (sum-re (make-array depth :element-type 'double-float :initial-element 0d0))
         (sum-im (make-array depth :element-type 'double-float :initial-element 0d0))
         (member (make-array k :element-type 'bit :initial-element 0))
         (size 0))
    (fill minor-re 0d0 :end k)
    (fill minor-im 0d0 :end k)
    (loop for g from 1 below (ash 1 k)
          do (let* ((j (1- (integer-length (logand g (- g)))))
                    (adding (zerop (aref member j)))
                    (step (if adding 1d0 -1d0)))
               (setf (aref member j) (if adding 1 0))
               (incf size (if adding 1 -1))
               (dotimes (i depth)
                 (let ((r (aref rows i)))
                   (incf (aref sum-re i) (* step (aref re r j)))
                   (incf (aref sum-im i) (* step (aref im r j)))))
               (let ((pr 1d0) (pi* 0d0))
                 (dotimes (i depth)
                   (multiply-into pr pi* (aref sum-re i) (aref sum-im i)))
                 (when (oddp size)
                   (setf pr (- pr) pi* (- pi*)))
                 (dotimes (l k)
                   (when (= 1 (aref member l))
                     (incf (aref minor-re l) pr)
                     (incf (aref minor-im l) pi*))))))
    (when (oddp k)
      (dotimes (l k)
        (setf (aref minor-re l) (- (aref minor-re l))
              (aref minor-im l) (- (aref minor-im l)))))))

(defun clifford-clifford (re im uniform)
  "One sample of the rows of the R x N matrix A, with orthonormal columns,
whose parts are RE and IM: the rows r_1 .. r_N, as a list, drawn by
Clifford and Clifford's algorithm B.  The columns are taken in the order
given, so the caller shuffles them."
  (let* ((r (array-dimension re 0))
         (n (array-dimension re 1))
         (rows (make-array n :element-type 'fixnum :initial-element 0))
         (minor-re (make-array n :element-type 'double-float :initial-element 0d0))
         (minor-im (make-array n :element-type 'double-float :initial-element 0d0))
         (weights (make-array r :element-type 'double-float :initial-element 0d0)))
    (loop for k from 1 to n
          do (column-deleted-minors re im rows k minor-re minor-im)
             (dotimes (i r)
               (let ((zr 0d0) (zi 0d0))
                 (dotimes (l k)
                   (let ((pr (aref re i l)) (pi* (aref im i l)))
                     (multiply-into pr pi* (aref minor-re l) (aref minor-im l))
                     (incf zr pr)
                     (incf zi pi*)))
                 (setf (aref weights i) (squared-modulus zr zi))))
             (setf (aref rows (1- k)) (draw-index weights uniform)))
    (coerce rows 'list)))

;;; ------------------------------------------------------------------
;;; Programming a processor (src/hardware.lisp)

(defun transfer-from-phases (processor phases)
  "The transfer matrix of PROCESSOR with its elements at PHASES."
  (let* ((n (processor-modes processor))
         (convention (processor-convention processor))
         (errors (processor-coupler-errors processor))
         (in (amplitude (processor-facet-loss processor)))
         (u (make-complex-matrix n n)))
    (dotimes (i n) (setf (aref u i i) (complex in 0d0)))
    (loop for m across (processor-cell-modes processor)
          for k from 0
          do (multiple-value-bind (a b c d)
                 (cell-entries (aref phases (* 2 k)) (aref phases (1+ (* 2 k)))
                               (if errors (aref errors (* 2 k)) 0d0)
                               (if errors (aref errors (1+ (* 2 k))) 0d0)
                               convention)
               (setf a (flush a) b (flush b) c (flush c) d (flush d))
               (dotimes (j n)
                 (let ((x (aref u m j)) (y (aref u (1+ m) j)))
                   (setf (aref u m j) (flush (+ (* a x) (* b y)))
                         (aref u (1+ m) j) (flush (+ (* c x) (* d y))))))))
    (dotimes (i n u)
      (let ((out (amplitude (output-loss processor i))))
        (dotimes (j n) (setf (aref u i j) (flush (* out (aref u i j)))))))))

(defun phase-fitted (processor transfer scaled)
  "SCALED with a phase on each column (:TBS-THEN-PS) or row (:PS-THEN-TBS)
chosen to bring it closest to TRANSFER: the phases a processor cannot set
and no counting experiment sees."
  (let* ((n (processor-modes processor))
         (columns (eq (processor-convention processor) :tbs-then-ps))
         (fitted (make-complex-matrix n n)))
    (dotimes (a n fitted)
      (let* ((overlap (loop for b below n
                            sum (if columns
                                    (* (conjugate (aref scaled b a)) (aref transfer b a))
                                    (* (conjugate (aref scaled a b)) (aref transfer a b)))
                              into s
                            finally (return (+ #C(0d0 0d0) s))))
             (e (if (zerop (flush overlap)) #C(1d0 0d0) (flush (/ overlap (abs (flush overlap)))))))
        (dotimes (b n)
          (if columns
              (setf (aref fitted b a) (flush (* e (aref scaled b a))))
              (setf (aref fitted a b) (flush (* e (aref scaled a b))))))))))

(defun residual (processor drives scaled)
  "The residual vector (real and imaginary parts of T - fitted target) of
PROCESSOR at DRIVES, and the cost, its squared norm."
  (let* ((transfer (transfer-from-phases processor (phases-from-heaters processor (heater-phases processor drives))))
         (fitted (phase-fitted processor transfer scaled))
         (size (array-total-size transfer))
         (r (make-array (* 2 size) :element-type 'double-float)))
    (dotimes (i size)
      (let ((z (flush (- (row-major-aref transfer i) (row-major-aref fitted i)))))
        (setf (aref r (* 2 i)) (realpart z) (aref r (1+ (* 2 i))) (imagpart z))))
    (values r (loop for x across r sum (* x x) into s finally (return (+ 0d0 s))))))

(defun solve-real (a b)
  "The solution x of A x = B, A an n x n array of double-floats and B a
vector, by Gaussian elimination with partial pivoting; NIL when A is
singular.  A and B are not changed."
  (let* ((n (length b))
         (m (make-array (list n (1+ n)) :element-type 'double-float)))
    (dotimes (i n)
      (dotimes (j n) (setf (aref m i j) (aref a i j)))
      (setf (aref m i n) (aref b i)))
    (dotimes (col n)
      (let ((pivot (loop with best = col
                         for r from col below n
                         when (> (abs (aref m r col)) (abs (aref m best col))) do (setf best r)
                         finally (return best))))
        (when (< (abs (aref m pivot col)) 1d-200) (return-from solve-real nil))
        (unless (= pivot col)
          (dotimes (j (1+ n)) (rotatef (aref m col j) (aref m pivot j))))
        (loop for r from (1+ col) below n
              do (let ((f (flush (/ (aref m r col) (aref m col col)))))
                   (unless (zerop f)
                     (loop for j from col to n
                           do (setf (aref m r j) (flush (- (aref m r j) (flush (* f (aref m col j))))))))))))
    (let ((x (make-array n :element-type 'double-float)))
      (loop for i from (1- n) downto 0
            do (setf (aref x i)
                     (flush (/ (- (aref m i n) (loop for j from (1+ i) below n sum (flush (* (aref m i j) (aref x j)))))
                               (aref m i i)))))
      x)))

(defun refine (processor drives scaled iterations)
  "Levenberg-Marquardt refinement of DRIVES toward SCALED, with a
forward-difference Jacobian; drives stay from 0 to the largest drive.
Returns the refined drives."
  (let* ((p (length drives))
         (lambda 1d-3)
         (step 1d-7))
    (multiple-value-bind (r cost) (residual processor drives scaled)
      (loop repeat iterations
            until (< cost 1d-26)
            do (let* ((m (length r))
                      (jac (make-array (list m p) :element-type 'double-float)))
                 (dotimes (k p)
                   (let* ((d (copy-seq drives))
                          (h (if (> (+ (aref d k) step) +largest-drive+) (- step) step)))
                     (incf (aref d k) h)
                     (let ((rk (residual processor d scaled)))
                       (dotimes (i m) (setf (aref jac i k) (flush (/ (- (aref rk i) (aref r i)) h)))))))
                 (let ((jtj (make-array (list p p) :element-type 'double-float))
                       (jtr (make-array p :element-type 'double-float)))
                   (dotimes (a p)
                     (setf (aref jtr a) (- (loop for i below m sum (* (aref jac i a) (aref r i)))))
                     (loop for b from a below p
                           do (let ((s (loop for i below m sum (* (aref jac i a) (aref jac i b)))))
                                (setf (aref jtj a b) s (aref jtj b a) s))))
                   (loop repeat 12
                         do (let ((damped (make-array (list p p) :element-type 'double-float)))
                              (dotimes (a p)
                                (dotimes (b p) (setf (aref damped a b) (aref jtj a b)))
                                (incf (aref damped a a) (* lambda (+ (aref jtj a a) 1d-12))))
                              (let ((delta (solve-real damped jtr)))
                                (when delta
                                  (let ((trial (make-array p :element-type 'double-float)))
                                    (dotimes (k p)
                                      (setf (aref trial k)
                                            (min (coerce +largest-drive+ 'double-float)
                                                 (max 0d0 (+ (aref drives k) (aref delta k))))))
                                    (multiple-value-bind (r2 cost2) (residual processor trial scaled)
                                      (when (< cost2 cost)
                                        (setf drives trial r r2 cost cost2
                                              lambda (max 1d-12 (/ lambda 10)))
                                        (return)))))
                                (setf lambda (* lambda 10))))
                         finally (return-from refine drives))))))
    drives))
