;;;; src/gaussian.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Gaussian states through linear optics, read by photon counters and
;;;; threshold detectors (ROADMAP.md, 0.3.0).  docs/gaussian.md derives every
;;;; formula here.
;;;;
;;;; A state of M modes is kept as its mean alpha_i = <a_i> and its normally
;;;; ordered second moments N[i,j] = <da_i+ da_j> (Hermitian) and K[i,j] =
;;;; <da_i da_j> (symmetric), with da = a - alpha.  These hold no hbar, and are
;;;; exactly zero for the vacuum.  A network T, with T[o,i] the amplitude from
;;;; input mode i to output mode o and singular values at most 1, sends them
;;;; to T alpha, conj(T) N T^T and T K T^T: the vacuum a lossy network adds
;;;; has no normally ordered moments.  Squeezing a mode, a -> c a + s a+ with
;;;; c = cosh r and s = e^(i phi) sinh r (A. Ferraro, S. Olivares and M. G. A.
;;;; Paris, arXiv:quant-ph/0503237, Eqs. 1.72 and 1.73), mixes them as
;;;; docs/gaussian.md works out.  Displacement moves the mean alone.
;;;;
;;;; Photon counting.  With Q = I + [[N^T, K], [conj K, N]], d = (alpha,
;;;; conj alpha) and X the matrix that swaps the two halves,
;;;;   P(n) = exp(-1/2 d+ Q^-1 d) / sqrt(det Q) lhaf(A_n) / prod n_i!,
;;;;   A = X (Q - I) Q^-1, and the loops F = d+ Q^-1, a row,
;;;; where A_n repeats the indices i and i + M n_i times and takes its
;;;; diagonal from the loop vector (C. S. Hamilton et al., PRL 119, 170501,
;;;; 2017, arXiv:1612.01199 v2, Eqs. 3 to 6; R. Kruse et al., PRA 100,
;;;; 032326, 2019, arXiv:1801.07488 v1, Eqs. 17 to 22, for the displacement).
;;;; A pure state has A = B (+) conj B, and the loop hafnian is |lhaf(B_n)|^2,
;;;; of half the size.
;;;;
;;;; Threshold detectors.  A dark detector is the projection on the vacuum
;;;; and a click everything else (Ferraro et al., section 5.3.2), so with
;;;; q(T) the probability that every mode of T is dark,
;;;;   P(S click, R dark) = sum over Z in S of (-1)^|Z| q(Z u R),
;;;; and q(T) = exp(-1/2 d_T+ Q_T^-1 d_T) / sqrt(det Q_T) on the modes of T.
;;;; The terms cancel, so the library returns a bound on the rounding error
;;;; with each such probability.
;;;;
;;;; Sampling, mode by mode, from the exact marginal probabilities: one
;;;; uniform number a mode, no cutoff.
;;;;
;;;; Underflow.  CLISP and ABCL trap floating-point underflow.  Every part
;;;; of a moment, a matrix entry or a parameter below 1e-120 in magnitude is
;;;; taken as zero (FLUSH), and products are flushed as they are formed, so
;;;; no product of two kept parts leaves the normal range; EXP of a number
;;;; below -500 is taken as zero; and the hafnians layer flushes its own
;;;; products.

(in-package #:cl-photonic/gaussian)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted or
circular list."
  (and (listp object) (handler-case (list-length object) (type-error () nil)) t))

(defun to-complex (operator name value)
  "VALUE, a number of double-float range, as a complex double-float;
ARGUMENT-ERROR from OPERATOR otherwise."
  (unless (numberp value)
    (argument-fail operator name value "a number"))
  (handler-case (flush (complex (coerce (realpart value) 'double-float)
                                (coerce (imagpart value) 'double-float)))
    (error () (argument-fail operator name value "a number of double-float range"))))

(defun to-real (operator name value &optional (low nil))
  "VALUE, a real of double-float range at least LOW when given, as a
double-float; ARGUMENT-ERROR from OPERATOR otherwise."
  (unless (and (realp value) (or (null low) (>= value low)))
    (argument-fail operator name value (if low (format nil "a real of at least ~A" low) "a real")))
  (handler-case (flush-real (coerce value 'double-float))
    (error () (argument-fail operator name value "a real of double-float range"))))

(defun check-mode (operator state mode)
  "Signal ARGUMENT-ERROR unless MODE is a mode of STATE."
  (unless (typep mode `(integer 0 (,(gaussian-modes state))))
    (argument-fail operator 'mode mode (format nil "a mode number below ~D" (gaussian-modes state)))))

(defconstant +negligible+ 1d-120
  "The magnitude below which a part of a number is taken as zero.")

(declaim (inline flush-real flush mul))
(defun flush-real (x)
  "The double-float X, or 0 when its magnitude is below +NEGLIGIBLE+."
  (if (< (abs x) +negligible+) 0d0 x))

(defun flush (z)
  "The number Z as a complex double-float, each part whose magnitude is
below +NEGLIGIBLE+ set to 0."
  (complex (flush-real (coerce (realpart z) 'double-float))
           (flush-real (coerce (imagpart z) 'double-float))))

(defun mul (a b)
  "The product of the numbers A and B, flushed, from their flushed parts:
no product of two parts can leave the normal range."
  (flush (* (flush a) (flush b))))

(defun safe-exp (x)
  "EXP of the double-float X, or 0 below -500.  Some Lisps trap the
underflow of EXP itself, and below -500 products with the result, of
factors down to 1e-16 or so, would underflow there too."
  (if (< x -500d0) 0d0 (exp x)))

;;; ------------------------------------------------------------------
;;; Matrices, as plain arrays of complex double-floats

(defun zeros (rows columns)
  "A fresh ROWS x COLUMNS array of complex double-float zeros."
  (make-array (list rows columns) :element-type '(complex double-float) :initial-element #C(0d0 0d0)))

(defun copy (matrix)
  "A fresh copy of MATRIX."
  (let ((result (zeros (array-dimension matrix 0) (array-dimension matrix 1))))
    (dotimes (i (array-total-size matrix) result)
      (setf (row-major-aref result i) (row-major-aref matrix i)))))

(defun product (a b)
  "The product of the arrays A and B."
  (let* ((rows (array-dimension a 0)) (inner (array-dimension a 1)) (columns (array-dimension b 1))
         (c (zeros rows columns)))
    (dotimes (i rows c)
      (dotimes (j columns)
        (let ((sum #C(0d0 0d0)))
          (dotimes (k inner)
            (setf sum (+ sum (mul (aref a i k) (aref b k j)))))
          (setf (aref c i j) (flush sum)))))))

(defun transform (matrix f)
  "A fresh array: the transpose of MATRIX with F applied to each entry."
  (let ((result (zeros (array-dimension matrix 1) (array-dimension matrix 0))))
    (dotimes (i (array-dimension matrix 0) result)
      (dotimes (j (array-dimension matrix 1))
        (setf (aref result j i) (funcall f (aref matrix i j)))))))

(defun transpose (matrix) "The transpose of MATRIX." (transform matrix #'identity))
(defun adjoint* (matrix) "The conjugate transpose of MATRIX." (transform matrix #'conjugate))

(defun conjugated (matrix)
  "MATRIX with every entry conjugated, fresh."
  (let ((result (copy matrix)))
    (dotimes (i (array-total-size result) result)
      (setf (row-major-aref result i) (conjugate (row-major-aref result i))))))

(defun largest-entry (matrix)
  "The largest |entry| of MATRIX, 0 for an empty one."
  (let ((largest 0d0))
    (dotimes (i (array-total-size matrix) largest)
      (setf largest (max largest (abs (row-major-aref matrix i)))))))

(defun cholesky (h)
  "The lower-triangular L with H = L L+, for the Hermitian positive definite
array H, and the logarithm of det H; NIL when a pivot is not positive."
  (let* ((n (array-dimension h 0))
         (l (zeros n n))
         (log-det 0d0))
    (dotimes (j n (values l log-det))
      (let ((d (flush-real (realpart (aref h j j)))))
        (dotimes (k j)
          (decf d (expt (abs (aref l j k)) 2)))
        (unless (plusp d)
          (return-from cholesky nil))
        (let ((root (sqrt d)))
          (setf (aref l j j) (complex root 0d0))
          (incf log-det (* 2 (log root)))
          (loop for i from (1+ j) below n
                do (let ((sum (flush (aref h i j))))
                     (dotimes (k j)
                       (setf sum (- sum (mul (aref l i k) (conjugate (aref l j k))))))
                     (setf (aref l i j) (flush (/ sum root))))))))))

(defun cholesky-inverse (l)
  "The inverse of L L+, for the lower-triangular L of CHOLESKY."
  (let* ((n (array-dimension l 0))
         (inverse (zeros n n))
         (y (make-array n :element-type '(complex double-float))))
    (dotimes (column n inverse)
      ;; L y = e_column, then L+ x = y.
      (dotimes (i n)
        (let ((sum (if (= i column) #C(1d0 0d0) #C(0d0 0d0))))
          (dotimes (k i)
            (setf sum (- sum (mul (aref l i k) (aref y k)))))
          (setf (aref y i) (flush (/ sum (aref l i i))))))
      (loop for i from (1- n) downto 0
            do (let ((sum (aref y i)))
                 (loop for k from (1+ i) below n
                       do (setf sum (- sum (mul (conjugate (aref l k i)) (aref inverse k column)))))
                 (setf (aref inverse i column) (flush (/ sum (aref l i i)))))))))

(defun positive-semidefinite-p (h tolerance)
  "True when the Hermitian array H is positive semidefinite within
TOLERANCE: a pivoted Cholesky factorisation leaves no diagonal entry below
-TOLERANCE and no residual entry above 2 TOLERANCE."
  (let* ((n (array-dimension h 0))
         (r (copy h)))
    (dotimes (i (array-total-size r))
      (setf (row-major-aref r i) (flush (row-major-aref r i))))
    (loop repeat n
          do (let ((p 0))
               (dotimes (i n)
                 (when (> (realpart (aref r i i)) (realpart (aref r p p)))
                   (setf p i)))
               (let ((d (realpart (aref r p p))))
                 (when (<= d tolerance)
                   (loop-finish))
                 (let ((column (make-array n)))
                   (dotimes (i n)
                     (setf (aref column i) (flush (/ (aref r i p) (sqrt d)))))
                   (dotimes (i n)
                     (dotimes (j n)
                       (setf (aref r i j) (flush (- (aref r i j) (mul (aref column i) (conjugate (aref column j))))))))))))
    (dotimes (i n t)
      (when (< (realpart (aref r i i)) (- tolerance))
        (return nil))
      (dotimes (j n)
        (when (> (abs (aref r i j)) (* 2 tolerance))
          (return-from positive-semidefinite-p nil))))))

;;; ------------------------------------------------------------------
;;; The state

(defclass gaussian-state ()
  ((modes :initarg :modes :reader gaussian-modes
          :documentation "The number of modes.")
   (mean :initarg :mean :reader %mean
         :documentation "The vector of the means <a_i>.")
   (number-matrix :initarg :number-matrix :reader %number-matrix
                  :documentation "N[i,j] = <da_i+ da_j>.")
   (pair-matrix :initarg :pair-matrix :reader %pair-matrix
                :documentation "K[i,j] = <da_i da_j>."))
  (:documentation "A Gaussian state of a number of modes: its mean and its
normally ordered second moments.  It never changes: every operation on it
returns a new state.  See MAKE-GAUSSIAN-STATE."))

(setf (documentation 'gaussian-modes 'function) "The number of modes of a Gaussian state.")

(defmethod print-object ((state gaussian-state) stream)
  (print-unreadable-object (state stream :type t :identity t)
    (format stream "~D mode~:P, ~,4F photons" (gaussian-modes state) (mean-photon-number state))))

(defun gaussian-state-p (object)
  "True when OBJECT is a Gaussian state."
  (typep object 'gaussian-state))

(defun check-state (operator state)
  "Signal ARGUMENT-ERROR from OPERATOR unless STATE is a Gaussian state."
  (unless (gaussian-state-p state)
    (argument-fail operator 'state state "a Gaussian state")))

(defun gaussian-mean (state)
  "The means <a_i> of the Gaussian state STATE, as a fresh vector of complex
double-floats."
  (check-state 'gaussian-mean state)
  (copy-seq (%mean state)))

(defun gaussian-number-matrix (state)
  "The matrix N[i,j] = <da_i+ da_j> of the Gaussian state STATE, with da_i =
a_i - <a_i>, as a fresh complex matrix.  Its diagonal holds each mode's mean
photon number less |<a_i>|^2."
  (check-state 'gaussian-number-matrix state)
  (copy (%number-matrix state)))

(defun gaussian-pair-matrix (state)
  "The matrix K[i,j] = <da_i da_j> of the Gaussian state STATE, as a fresh
complex matrix."
  (check-state 'gaussian-pair-matrix state)
  (copy (%pair-matrix state)))

(defun moment-matrix (n k)
  "G = [[I + N^T, K], [conj K, N]], the Gram matrix of (da, da+): positive
semidefinite exactly for a physical state."
  (let* ((m (array-dimension n 0))
         (g (zeros (* 2 m) (* 2 m))))
    (dotimes (i m g)
      (dotimes (j m)
        (setf (aref g i j) (+ (if (= i j) 1 0) (aref n j i))
              (aref g i (+ m j)) (aref k i j)
              (aref g (+ m i) j) (conjugate (aref k i j))
              (aref g (+ m i) (+ m j)) (aref n i j))))))

(defun physicality-tolerance (n k)
  "The tolerance of the checks on N and K: *UNITARITY-TOLERANCE* times one
plus their largest entry."
  (* *unitarity-tolerance* (+ 1 (max (largest-entry n) (largest-entry k)))))

(defun make-state (mean n k)
  "A Gaussian state from fresh, checked parts, each part of each moment
flushed."
  (dotimes (i (length mean))
    (setf (aref mean i) (flush (aref mean i))))
  (dolist (matrix (list n k))
    (dotimes (i (array-total-size matrix))
      (setf (row-major-aref matrix i) (flush (row-major-aref matrix i)))))
  (make-instance 'gaussian-state :modes (length mean) :mean mean :number-matrix n :pair-matrix k))

(defun make-gaussian-state (modes &key mean number-matrix pair-matrix)
  "A Gaussian state of MODES modes from its moments: MEAN, a sequence of
MODES numbers <a_i> (zeros by default); NUMBER-MATRIX, the MODES x MODES
complex matrix N[i,j] = <da_i+ da_j>, which must be Hermitian (zeros by
default); and PAIR-MATRIX, K[i,j] = <da_i da_j>, which must be symmetric
(zeros by default); da_i = a_i - <a_i>.  The three must describe a state:
[[I + N^T, K], [conj K, N]] must be positive semidefinite.  Each check is
made within *UNITARITY-TOLERANCE* times one plus the largest entry, and a
failed one signals ARGUMENT-ERROR."
  (unless (typep modes `(integer 0 (,array-dimension-limit)))
    (argument-fail 'make-gaussian-state 'modes modes "a non-negative integer"))
  (let ((mean (cond ((null mean) (make-array modes :initial-element #C(0d0 0d0)))
                    ((and (or (vectorp mean) (proper-list-p mean)) (= (length mean) modes))
                     (map 'simple-vector (lambda (x) (to-complex 'make-gaussian-state 'mean x)) mean))
                    (t (argument-fail 'make-gaussian-state 'mean mean
                                      (format nil "a sequence of ~D numbers" modes)))))
        (n (or number-matrix (zeros modes modes)))
        (k (or pair-matrix (zeros modes modes))))
    (dolist (part (list (list 'number-matrix n) (list 'pair-matrix k)))
      (unless (and (complex-matrix-p (second part))
                   (equal (array-dimensions (second part)) (list modes modes)))
        (argument-fail 'make-gaussian-state (first part) (second part)
                       (format nil "a ~D x ~:*~D complex matrix" modes))))
    (let ((tolerance (physicality-tolerance n k)))
      (dotimes (i modes)
        (dotimes (j modes)
          (unless (<= (abs (- (aref n i j) (conjugate (aref n j i)))) tolerance)
            (argument-fail 'make-gaussian-state 'number-matrix n "a Hermitian matrix"))
          (unless (<= (abs (- (aref k i j) (aref k j i))) tolerance)
            (argument-fail 'make-gaussian-state 'pair-matrix k "a symmetric matrix"))))
      (unless (positive-semidefinite-p (moment-matrix n k) tolerance)
        (argument-fail 'make-gaussian-state 'number-matrix n
                       "moments of a state: [[I + N^T, K], [conj K, N]] positive semidefinite")))
    (make-state mean (copy n) (copy k))))

(defun vacuum-state (modes)
  "The vacuum of MODES modes, as a Gaussian state."
  (unless (typep modes `(integer 0 (,array-dimension-limit)))
    (argument-fail 'vacuum-state 'modes modes "a non-negative integer"))
  (make-state (make-array modes :initial-element #C(0d0 0d0)) (zeros modes modes) (zeros modes modes)))

(defun reals (operator name values low)
  "VALUES, a proper list or vector of reals of at least LOW, as a list of
double-floats."
  (unless (or (vectorp values) (proper-list-p values))
    (argument-fail operator name values "a sequence of reals"))
  (map 'list (lambda (x) (to-real operator name x low)) values))

(defun thermal-state (photons)
  "The thermal state with the mean photon number (ELT PHOTONS i), a
non-negative real, in mode i: N = diag(PHOTONS), no mean and no K."
  (let* ((values (reals 'thermal-state 'photons photons 0))
         (modes (length values))
         (state (vacuum-state modes)))
    (loop for n in values
          for i from 0
          do (setf (aref (%number-matrix state) i i) (complex n 0d0)))
    state))

(defun squeeze (state mode squeezing &key (phase 0))
  "A new Gaussian state: STATE with its mode MODE squeezed by SQUEEZING, a
real r, at PHASE phi, which sends a to cosh r a + e^(i phi) sinh r a+.  With
phi = 0 and r > 0 the quadrature q = (a + a+)/sqrt 2 spreads by e^r and p
narrows by it."
  (check-state 'squeeze state)
  (check-mode 'squeeze state mode)
  (let* ((r (to-real 'squeeze 'squeezing squeezing))
         (phi (to-real 'squeeze 'phase phase))
         (m (gaussian-modes state))
         (c (make-array m :initial-element #C(1d0 0d0)))
         (s (make-array m :initial-element #C(0d0 0d0)))
         (n (%number-matrix state))
         (k (%pair-matrix state))
         (alpha (%mean state))
         (n2 (zeros m m))
         (k2 (zeros m m)))
    (setf (aref c mode) (complex (cosh r) 0d0)
          (aref s mode) (flush (* (sinh r) (cis phi))))
    (dotimes (i m)
      (dotimes (j m)
        (let ((ci (aref c i)) (cj (aref c j)) (si (aref s i)) (sj (aref s j))
              (delta (if (= i j) 1 0)))
          (setf (aref n2 i j) (+ (mul (mul ci cj) (aref n i j))
                                 (mul (mul (conjugate si) sj) (+ delta (aref n j i)))
                                 (mul (mul ci sj) (conjugate (aref k i j)))
                                 (mul (mul (conjugate si) cj) (aref k i j)))
                (aref k2 i j) (+ (mul (mul ci cj) (aref k i j))
                                 (mul (mul si sj) (conjugate (aref k i j)))
                                 (mul (mul ci sj) (+ delta (aref n j i)))
                                 (mul (mul si cj) (aref n i j)))))))
    (make-state (map 'simple-vector (lambda (a ci si) (+ (mul ci a) (mul si (conjugate a)))) alpha c s) n2 k2)))

(defun displace (state mode amount)
  "A new Gaussian state: STATE with the mean of its mode MODE moved by
AMOUNT, a number: the displacement a -> a + AMOUNT."
  (check-state 'displace state)
  (check-mode 'displace state mode)
  (let ((mean (copy-seq (%mean state))))
    (setf (aref mean mode) (+ (aref mean mode) (to-complex 'displace 'amount amount)))
    (make-state mean (copy (%number-matrix state)) (copy (%pair-matrix state)))))

(defun squeezed-vacuum (squeezings &key phases)
  "The vacuum of as many modes as SQUEEZINGS, a sequence of reals, with mode
i squeezed by (ELT SQUEEZINGS i) at the phase (ELT PHASES i), 0 by default."
  (let* ((rs (reals 'squeezed-vacuum 'squeezings squeezings nil))
         (phis (if phases (reals 'squeezed-vacuum 'phases phases nil) (make-list (length rs) :initial-element 0d0))))
    (unless (= (length phis) (length rs))
      (argument-fail 'squeezed-vacuum 'phases phases (format nil "a sequence of ~D reals" (length rs))))
    (let ((state (vacuum-state (length rs))))
      (loop for r in rs
            for phi in phis
            for mode from 0
            unless (zerop r)
              do (setf state (squeeze state mode r :phase phi)))
      state)))

(defun apply-network (state transmission)
  "A new Gaussian state: STATE through the network TRANSMISSION, a square
complex matrix of STATE's modes with TRANSMISSION[o, i] the amplitude from
input mode i to output mode o and singular values at most 1 (within
*UNITARITY-TOLERANCE*): a unitary, or a lossy network, whose lost light
leaves the modes."
  (check-state 'apply-network state)
  (let ((m (gaussian-modes state)))
    (unless (and (complex-matrix-p transmission) (equal (array-dimensions transmission) (list m m)))
      (argument-fail 'apply-network 'transmission transmission (format nil "a ~D x ~:*~D complex matrix" m)))
    ;; I - T+ T must be positive semidefinite.
    (let ((defect (product (adjoint* transmission) transmission)))
      (dotimes (i (array-total-size defect))
        (setf (row-major-aref defect i) (- (row-major-aref defect i))))
      (dotimes (i m)
        (incf (aref defect i i) 1))
      (unless (positive-semidefinite-p defect *unitarity-tolerance*)
        (argument-fail 'apply-network 'transmission transmission
                       "a transmission matrix: square, with singular values at most 1")))
    (let ((alpha (%mean state))
          (mean (make-array m :initial-element #C(0d0 0d0))))
      (dotimes (o m)
        (dotimes (i m)
          (setf (aref mean o) (+ (aref mean o) (mul (aref transmission o i) (aref alpha i))))))
      (make-state mean
                  (product (product (conjugated transmission) (%number-matrix state)) (transpose transmission))
                  (product (product transmission (%pair-matrix state)) (transpose transmission))))))

(defun gaussian-marginal (state modes)
  "The Gaussian state of the modes MODES of STATE, a list of distinct mode
numbers, in the order MODES lists them: the other modes traced out."
  (check-state 'gaussian-marginal state)
  (unless (and (proper-list-p modes)
               (every (lambda (m) (typep m `(integer 0 (,(gaussian-modes state))))) modes)
               (= (length modes) (length (remove-duplicates modes))))
    (argument-fail 'gaussian-marginal 'modes modes
                   (format nil "a list of distinct mode numbers below ~D" (gaussian-modes state))))
  (let* ((k (length modes))
         (index (coerce modes 'vector))
         (n (zeros k k))
         (pairs (zeros k k)))
    (dotimes (i k)
      (dotimes (j k)
        (setf (aref n i j) (aref (%number-matrix state) (aref index i) (aref index j))
              (aref pairs i j) (aref (%pair-matrix state) (aref index i) (aref index j)))))
    (make-state (map 'simple-vector (lambda (m) (aref (%mean state) m)) index) n pairs)))

(defun mean-photon-number (state)
  "The mean number of photons of the Gaussian state STATE, a double-float:
the sum over the modes of N[i,i] + |<a_i>|^2."
  (check-state 'mean-photon-number state)
  (loop for i below (gaussian-modes state)
        sum (+ (realpart (aref (%number-matrix state) i i)) (expt (abs (aref (%mean state) i)) 2))
          into total
        finally (return (+ 0d0 total))))

;;; ------------------------------------------------------------------
;;; Quadratures: q = (a + a+)/sqrt 2, p = (a - a+)/(i sqrt 2), [q, p] = i

(defun quadrature-means (state)
  "The means of the quadratures of STATE in the order (q_0, p_0, q_1, p_1,
...), with q = (a + a+)/sqrt 2 and p = (a - a+)/(i sqrt 2), so that [q, p] =
i (hbar = 1): a fresh vector of double-floats, sqrt 2 times the real and
imaginary parts of each <a_i>."
  (check-state 'quadrature-means state)
  (let* ((m (gaussian-modes state))
         (means (make-array (* 2 m) :element-type 'double-float :initial-element 0d0)))
    (dotimes (i m means)
      (let ((a (aref (%mean state) i)))
        (setf (aref means (* 2 i)) (* (sqrt 2d0) (realpart a))
              (aref means (1+ (* 2 i))) (* (sqrt 2d0) (imagpart a)))))))

(defun quadrature-covariance (state)
  "The covariance matrix of the quadratures of STATE, in the order of
QUADRATURE-MEANS, with the convention in which the vacuum's is the
identity: sigma[i,j] = <{dR_i, dR_j}>, twice the statistical covariance.  A
fresh 2M x 2M array of double-floats."
  (check-state 'quadrature-covariance state)
  (let* ((m (gaussian-modes state))
         (n (%number-matrix state))
         (k (%pair-matrix state))
         (sigma (make-array (list (* 2 m) (* 2 m)) :element-type 'double-float :initial-element 0d0)))
    (dotimes (i m sigma)
      (dotimes (j m)
        (let ((delta (if (= i j) 1d0 0d0))
              (nij (aref n i j)) (kij (aref k i j)) (nji (aref n j i)) (kji (aref k j i)))
          (setf (aref sigma (* 2 i) (* 2 j)) (+ delta (* 2 (realpart nij)) (* 2 (realpart kij)))
                (aref sigma (1+ (* 2 i)) (1+ (* 2 j))) (+ delta (* 2 (realpart nij)) (* -2 (realpart kij)))
                (aref sigma (* 2 i) (1+ (* 2 j))) (+ (* 2 (imagpart nij)) (* 2 (imagpart kij)))
                (aref sigma (1+ (* 2 i)) (* 2 j)) (+ (* 2 (imagpart kji)) (* 2 (imagpart nji)))))))))

(defun gaussian-from-quadratures (means covariance)
  "The Gaussian state whose quadratures have the means MEANS, a sequence of
2M reals, and the covariance COVARIANCE, a symmetric 2M x 2M array of reals,
both in the order and the convention of QUADRATURE-MEANS and
QUADRATURE-COVARIANCE (the vacuum's covariance is the identity).
ARGUMENT-ERROR when they don't describe a state."
  (let* ((values (reals 'gaussian-from-quadratures 'means means nil))
         (size (length values)))
    (unless (evenp size)
      (argument-fail 'gaussian-from-quadratures 'means means "a sequence of an even number of reals"))
    (unless (and (arrayp covariance) (equal (array-dimensions covariance) (list size size))
                 (dotimes (i (array-total-size covariance) t)
                   (unless (realp (row-major-aref covariance i)) (return nil))))
      (argument-fail 'gaussian-from-quadratures 'covariance covariance
                     (format nil "a ~D x ~:*~D array of reals" size)))
    (let* ((m (/ size 2))
           (s (lambda (i j) (to-real 'gaussian-from-quadratures 'covariance (aref covariance i j))))
           (n (zeros m m))
           (k (zeros m m))
           (tolerance (* *unitarity-tolerance* (+ 1 (loop for i below size maximize (abs (funcall s i i)))))))
      (dotimes (i size)
        (dotimes (j i)
          (unless (<= (abs (- (funcall s i j) (funcall s j i))) tolerance)
            (argument-fail 'gaussian-from-quadratures 'covariance covariance "a symmetric array"))))
      (dotimes (i m)
        (dotimes (j m)
          (let ((qq (funcall s (* 2 i) (* 2 j)))
                (pp (funcall s (1+ (* 2 i)) (1+ (* 2 j))))
                (qp (funcall s (* 2 i) (1+ (* 2 j))))
                (pq (funcall s (1+ (* 2 i)) (* 2 j)))
                (delta (if (= i j) 1 0)))
            (setf (aref n i j) (complex (- (/ (+ qq pp) 4) (/ delta 2)) (/ (- qp pq) 4))
                  (aref k i j) (complex (/ (- qq pp) 4) (/ (+ qp pq) 4))))))
      (handler-case
          (make-gaussian-state m :mean (loop for i below m
                                             collect (complex (/ (nth (* 2 i) values) (sqrt 2d0))
                                                              (/ (nth (1+ (* 2 i)) values) (sqrt 2d0))))
                                 :number-matrix n :pair-matrix k)
        (argument-error ()
          (argument-fail 'gaussian-from-quadratures 'covariance covariance
                         "the covariance of a state: sigma + i Omega positive semidefinite"))))))

;;; ------------------------------------------------------------------
;;; What photon counting needs: Q, its inverse, A and the loops

(defstruct (counting (:constructor %make-counting))
  "What every photon-counting probability of one state shares."
  (modes 0)
  (log-prefactor 0d0)
  (a nil)
  (loops nil)
  (pure nil))

(defun q-minus-identity (state)
  "[[N^T, K], [conj K, N]] of STATE: Q - I, computed without subtracting."
  (let* ((m (gaussian-modes state))
         (n (%number-matrix state))
         (k (%pair-matrix state))
         (h (zeros (* 2 m) (* 2 m))))
    (dotimes (i m h)
      (dotimes (j m)
        (setf (aref h i j) (aref n j i)
              (aref h i (+ m j)) (aref k i j)
              (aref h (+ m i) j) (conjugate (aref k i j))
              (aref h (+ m i) (+ m j)) (aref n i j))))))

(defvar *purity-tolerance* 1d-12
  "The largest entry, relative to the largest entry of A, that the block of
A pairing a mode's a with another's a+ may have for the state to count as
pure.")

(defun counting (state)
  "The quantities shared by the photon-counting probabilities of STATE: the
logarithm of exp(-1/2 d+ Q^-1 d)/sqrt(det Q), the matrix A = X (Q - I) Q^-1,
the loop vector F = d+ Q^-1, and whether the state is pure (see the
header and docs/gaussian.md)."
  (let* ((m (gaussian-modes state))
         (h (q-minus-identity state))
         (q (copy h)))
    (dotimes (i (* 2 m))
      (incf (aref q i i) 1))
    (multiple-value-bind (l log-det) (cholesky q)
      (unless l
        (error 'argument-error :operator 'counting :name 'state :value state :expected "a physical state"))
      (let* ((inverse (cholesky-inverse l))
             (d (make-array (* 2 m) :element-type '(complex double-float)))
             (a (zeros (* 2 m) (* 2 m)))
             (loops (make-array (* 2 m) :element-type '(complex double-float) :initial-element #C(0d0 0d0)))
             (quadratic #C(0d0 0d0)))
        (dotimes (i m)
          (setf (aref d i) (aref (%mean state) i)
                (aref d (+ m i)) (conjugate (aref (%mean state) i))))
        ;; d+ Q^-1 d, and the loop vector F = d+ Q^-1 (a row), F_i for index i.
        (dotimes (j (* 2 m))
          (let ((sum #C(0d0 0d0)))
            (dotimes (i (* 2 m))
              (setf sum (+ sum (mul (conjugate (aref d i)) (aref inverse i j)))))
            (setf (aref loops j) (flush sum)
                  quadratic (+ quadratic (mul sum (aref d j))))))
        ;; A = X (Q - I) Q^-1: row i of A is row (i + M) mod 2M of (Q - I) Q^-1.
        (let ((hq (product h inverse)))
          (dotimes (i (* 2 m))
            (dotimes (j (* 2 m))
              (setf (aref a i j) (aref hq (mod (+ i m) (* 2 m)) j)))))
        (let ((cross 0d0))
          (dotimes (i m)
            (dotimes (j m)
              (setf cross (max cross (abs (aref a i (+ m j))) (abs (aref a (+ m i) j))))))
          (%make-counting :modes m
                          :log-prefactor (- (* -1/2 (realpart quadratic)) (/ log-det 2))
                          :a a
                          :loops loops
                          :pure (<= cross (* *purity-tolerance* (max 1d0 (largest-entry a))))))))))

(defun gaussian-pure-p (state)
  "True when the Gaussian state STATE is pure, within a relative tolerance of
1e-12: when the photon-counting probabilities need loop hafnians of only as
many indices as photons."
  (check-state 'gaussian-pure-p state)
  (counting-pure (counting state)))

(defun factorial-product (pattern)
  "The product of the factorials of the counts of PATTERN, as a double-float."
  (let ((product 1))
    (dolist (n pattern (coerce product 'double-float))
      (loop for k from 2 to n do (setf product (* product k))))))

(defun photon-limit (operator counting photons)
  "Signal PHOTON-LIMIT-EXCEEDED from OPERATOR when PHOTONS photons need a
loop hafnian past *HAFNIAN-LIMIT*: PHOTONS indices for a pure state, twice
as many for a mixed one."
  (unless (typep *hafnian-limit* '(integer 0 62))
    (argument-fail operator '*hafnian-limit* *hafnian-limit* "an integer from 0 to 62"))
  (let ((limit (if (counting-pure counting) *hafnian-limit* (floor *hafnian-limit* 2))))
    (when (> photons limit)
      (error 'photon-limit-exceeded :operator operator :photons photons :limit limit))))

(defun counting-probability (operator counting pattern)
  "The probability that photon counters report PATTERN, from COUNTING."
  (let* ((m (counting-modes counting))
         (photons (reduce #'+ pattern))
         (pure (counting-pure counting))
         (a (counting-a counting))
         (loops (counting-loops counting)))
    (photon-limit operator counting photons)
    ;; The indices: each mode i, n_i times, then (for a mixed state) i + M.
    (let* ((first-half (loop for n in pattern for i from 0 nconc (make-list n :initial-element i)))
           (indices (if pure first-half (append first-half (mapcar (lambda (i) (+ i m)) first-half))))
           (size (length indices))
           (an (zeros size size)))
      (loop for i in indices
            for r from 0
            do (loop for j in indices
                     for c from 0
                     do (setf (aref an r c) (if (= r c) (aref loops i) (aref a i j)))))
      (let* ((lhaf (loop-hafnian an :limit size))
             (weight (cond ((< (abs lhaf) +negligible+) 0d0)
                           (pure (expt (abs lhaf) 2))
                           (t (max 0d0 (realpart lhaf))))))
        (if (zerop weight)
            0d0
            (max 0d0 (* (safe-exp (+ (counting-log-prefactor counting) (log weight)))
                        (/ 1 (factorial-product pattern)))))))))

;;; ------------------------------------------------------------------
;;; Threshold detection: probabilities that sets of modes are dark

(defconstant +mode-work+ 1000
  "About how many steps (src/tasks.lisp) each mode costs in the probability that
a few modes are dark.")

(defun dark-probability (state modes)
  "q(T), the probability that every mode in the list MODES of STATE is dark:
exp(-1/2 d_T+ Q_T^-1 d_T) / sqrt(det Q_T)."
  (if (null modes)
      1d0
      (let ((counting (counting (gaussian-marginal state modes))))
        (safe-exp (counting-log-prefactor counting)))))

(defun modes-of-mask (mask)
  "The mode numbers whose bits are set in the non-negative integer MASK."
  (loop for i from 0 below (integer-length mask)
        when (logbitp i mask) collect i))

(defun dark-values (state)
  "A function of a bit mask of modes returning q of that set, computed for every
set beforehand."
  (let* ((modes (gaussian-modes state))
         (values (map-tasks (lambda (mask) (dark-probability state (modes-of-mask mask)))
                            (ash 1 modes) (* +mode-work+ modes))))
    (lambda (mask) (svref values mask))))

(defun dark-table (state)
  "A function of a bit mask of modes returning q of that set, computed when it
is first asked for and kept.  For one thread."
  (let ((cache (make-hash-table)))
    (lambda (mask)
      (or (gethash mask cache)
          (setf (gethash mask cache) (dark-probability state (modes-of-mask mask)))))))

(defun map-dark-sets (function clicks silent)
  "Call FUNCTION with the bit mask of the modes of SILENT and of each subset of
CLICKS, and the size of that subset: the terms of CLICK-PROBABILITY, in order."
  (let ((modes (modes-of-mask clicks)))
    (dotimes (z (ash 1 (length modes)))
      (let ((mask silent))
        (loop for i in modes
              for bit from 0
              when (logbitp bit z) do (setf mask (logior mask (ash 1 i))))
        (funcall function mask (logcount z))))))

(defun click-probability (dark clicks silent)
  "P(the modes of the bit mask CLICKS click and those of SILENT are dark),
by inclusion and exclusion over the subsets of CLICKS, from DARK, a function
from the mask of a set of modes to its q.  The second value bounds its rounding
error."
  (let ((total 0d0) (size 0d0))
    (map-dark-sets (lambda (mask clicking)
                     (let ((q (funcall dark mask)))
                       (incf size q)
                       (if (evenp clicking) (incf total q) (decf total q))))
                   clicks silent)
    (values (max 0d0 total)
            (* size 2.2d-16 (+ 10 (logcount clicks) (* 10 (integer-length (logior clicks silent))))))))

;;; ------------------------------------------------------------------
;;; Probabilities, distributions and samples

(defun check-pattern (operator state pattern detection)
  "Signal ARGUMENT-ERROR unless PATTERN is a list of counts, one for each mode
of STATE, each 0 or 1 for threshold DETECTION."
  (unless (and (fock-state-p pattern) (= (length pattern) (gaussian-modes state)))
    (argument-fail operator 'pattern pattern
                   (format nil "a list of ~D non-negative integers" (gaussian-modes state))))
  (when (and (eq detection :threshold) (notevery (lambda (n) (<= n 1)) pattern))
    (argument-fail operator 'pattern pattern "a list of 0s and 1s, for threshold detection")))

(defun check-detection (operator detection)
  "Signal ARGUMENT-ERROR unless DETECTION is a detection type."
  (unless (member detection (detection-types))
    (argument-fail operator 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD")))

(defun mask-of (pattern)
  "The bit mask of the modes where PATTERN is not 0."
  (loop for n in pattern for i from 0 when (plusp n) sum (ash 1 i)))

(defun check-clicks (operator clicks)
  "Signal PHOTON-LIMIT-EXCEEDED when CLICKS clicks, 2^CLICKS dark
probabilities, pass *HAFNIAN-LIMIT*."
  (unless (typep *hafnian-limit* '(integer 0 62))
    (argument-fail operator '*hafnian-limit* *hafnian-limit* "an integer from 0 to 62"))
  (when (> clicks *hafnian-limit*)
    (error 'photon-limit-exceeded :operator operator :photons clicks :limit *hafnian-limit*)))

(defun gaussian-probability (state pattern &key (detection :number-resolving))
  "The probability that detectors of the type DETECTION report PATTERN for
the Gaussian state STATE, a double-float.  For :NUMBER-RESOLVING (the
default) PATTERN is a list of photon counts, one for each mode; for
:THRESHOLD a list of 1 for each mode that clicks and 0 for each that is
dark, and the second value is a bound on the rounding error, which can
exceed a very small probability.  Signals PHOTON-LIMIT-EXCEEDED past
*HAFNIAN-LIMIT* photons from a pure state, half as many from a mixed one, or
*HAFNIAN-LIMIT* clicks."
  (check-state 'gaussian-probability state)
  (check-detection 'gaussian-probability detection)
  (check-pattern 'gaussian-probability state pattern detection)
  (if (eq detection :threshold)
      (let ((clicks (mask-of pattern)))
        (check-clicks 'gaussian-probability (logcount clicks))
        (click-probability (dark-table state) clicks
                           (logandc2 (1- (ash 1 (gaussian-modes state))) clicks)))
      (counting-probability 'gaussian-probability (counting state) pattern)))

(defun pattern< (a b)
  "True when the pattern A comes before the pattern B of as many modes: fewer
photons first, then the larger count in the earliest mode where they differ."
  (let ((na (reduce #'+ a)) (nb (reduce #'+ b)))
    (if (/= na nb)
        (< na nb)
        (loop for x in a for y in b when (/= x y) return (> x y)))))

(defun gaussian-distribution (state &key (detection :number-resolving) photons)
  "The distribution of what detectors of the type DETECTION report for the
Gaussian state STATE: a fresh list of (pattern . probability) in pattern
order.  For :THRESHOLD, every one of the 2^M click patterns, and as the
second value the sum of their rounding bounds.  For :NUMBER-RESOLVING,
whose patterns never end, PHOTONS is required: every pattern of at most
PHOTONS photons, and as the second value the probability left out, 1 minus
their sum (at least 0)."
  (check-state 'gaussian-distribution state)
  (check-detection 'gaussian-distribution detection)
  (let ((m (gaussian-modes state)))
    (if (eq detection :threshold)
        (progn
          (check-clicks 'gaussian-distribution m)
          (let* ((dark (dark-values state))
                 (all (1- (ash 1 m)))
                 (results (list-tasks (lambda (clicks)
                                        (multiple-value-bind (p error)
                                            (click-probability dark clicks (logandc2 all clicks))
                                          (cons error (cons (loop for i below m collect (if (logbitp i clicks) 1 0))
                                                            p))))
                                      (ash 1 m)
                                      ;; 3^M terms over 2^M patterns
                                      (* 20 (ceiling (expt 3 m) (ash 1 m))))))
            (values (sort (mapcar #'cdr results) #'pattern< :key #'car)
                    (reduce #'+ results :key #'car :initial-value 0d0))))
        (progn
          (unless (typep photons '(integer 0))
            (argument-fail 'gaussian-distribution 'photons photons
                           "a non-negative integer, the most photons to list"))
          (let* ((counting (counting state))
                 (indices (min 62 (if (counting-pure counting) photons (* 2 photons))))
                 (entries (mapcar-tasks (lambda (pattern)
                                          (cons pattern
                                                (counting-probability 'gaussian-distribution counting pattern)))
                                        (output-patterns m photons :at-most t)
                                        (+ +mode-work+ (* (ash 1 (ceiling indices 2)) (pairs-work indices)))
                                        :inner (pairs-chunks indices))))
            (values entries (max 0d0 (- 1 (reduce #'+ entries :key #'cdr :initial-value 0d0)))))))))

(defparameter +remainder+ 1d-12
  "A count is chosen once what is left of the prefix's probability falls
below this fraction of it, so that rounding can't keep a sample drawing.")

(defun count-sample (countings uniform)
  "One sample of photon counts, mode by mode, from COUNTINGS, the COUNTING
of the marginal of the first k + 1 modes for each mode k."
  (let ((prefix '())
        (previous 1d0))
    (dolist (counting countings (nreverse prefix))
      (let ((target (* (funcall uniform) previous))
            (cumulative 0d0))
        (loop for n from 0
              do (let ((p (counting-probability 'gaussian-samples counting (reverse (cons n prefix)))))
                   (incf cumulative p)
                   (when (or (> cumulative target) (<= (- previous cumulative) (* +remainder+ previous)))
                     (push n prefix)
                     (setf previous p)
                     (return))))))))

(defun drawn-numbers (count modes source)
  "A vector of COUNT vectors, one for each sample, of MODES uniform numbers,
drawn sample after sample from SOURCE, the function of SAMPLE-SOURCES."
  (let ((numbers (make-array count)))
    (dotimes (i count numbers)
      (let ((uniform (funcall source i)) (row (make-array modes)))
        (dotimes (k modes) (setf (svref row k) (funcall uniform)))
        (setf (svref numbers i) row)))))

(defun dark-here-table (state table mode seen)
  "For each bit mask of clicks in the vector SEEN, among the modes below MODE of
which the others were dark, the probability of that and of MODE dark too, as a
hash table.  TABLE, a hash table from masks to their q, gets those it lacks, as
tasks."
  (flet ((silent (clicks) (logior (logandc2 (1- (ash 1 mode)) clicks) (ash 1 mode))))
    (let* ((result (make-hash-table))
           (distinct (loop for clicks across seen
                           unless (gethash clicks result)
                             do (setf (gethash clicks result) t)
                             and collect clicks))
           (missing '()))
      (dolist (clicks distinct)
        (map-dark-sets (lambda (mask clicking)
                         (declare (ignore clicking))
                         (unless (gethash mask table)
                           (setf (gethash mask table) t)
                           (push mask missing)))
                       clicks (silent clicks)))
      (let ((missing (coerce missing 'simple-vector)))
        (map nil (lambda (mask q) (setf (gethash mask table) q))
             missing
             (map-tasks (lambda (j) (dark-probability state (modes-of-mask (svref missing j))))
                        (length missing) (* +mode-work+ (1+ mode)))))
      (dolist (clicks distinct result)
        (setf (gethash clicks result)
              (values (click-probability (lambda (mask) (gethash mask table)) clicks (silent clicks))))))))

(defun click-samples (state count source)
  "COUNT samples of clicks from STATE, with the numbers of SOURCE, the function
of SAMPLE-SOURCES.  The samples go through the modes together, so that they
share every probability that a set of modes is dark, and those a mode still
needs can be computed at the same time."
  (let* ((modes (gaussian-modes state))
         (numbers (drawn-numbers count modes source))
         (clicks (make-array count :initial-element 0)) ; a bit mask for each sample
         (previous (make-array count :initial-element 1d0))
         (table (make-hash-table)))
    (dotimes (k modes)
      (map nil (lambda (c) (check-clicks 'gaussian-samples (logcount c))) clicks)
      (let ((dark-here (dark-here-table state table k clicks)))
        (dotimes (i count)
          (let ((dark (gethash (aref clicks i) dark-here)) (before (aref previous i)))
            (if (< (* (svref (svref numbers i) k) before) dark)
                (setf (aref previous i) dark)
                (setf (aref clicks i) (logior (aref clicks i) (ash 1 k))
                      (aref previous i) (max 0d0 (- before dark))))))))
    (loop for c across clicks
          collect (loop for i below modes collect (if (logbitp i c) 1 0)))))

(defun gaussian-samples (state count &key (detection :number-resolving) (random-state *random-state*) uniform)
  "COUNT samples, as a fresh list of patterns, of what detectors of the type
DETECTION report for the Gaussian state STATE, drawn exactly, mode by mode,
from the exact marginal probabilities, with one uniform number a mode.
Uniform numbers come from UNIFORM, a function of no arguments returning
reals in [0, 1), when given, and otherwise from RANDOM-STATE, a random state
or a random stream; with a stream, each sample has a SUBSTREAM of its own.  A
sample that needs more photons, or clicks, than GAUSSIAN-PROBABILITY allows
signals PHOTON-LIMIT-EXCEEDED rather than being cut short."
  (check-state 'gaussian-samples state)
  (check-detection 'gaussian-samples detection)
  (unless (typep count `(integer 0 (,array-dimension-limit)))
    (argument-fail 'gaussian-samples 'count count "a non-negative integer"))
  (multiple-value-bind (source any-order) (sample-sources 'gaussian-samples random-state uniform)
    (let ((m (gaussian-modes state)))
      (if (eq detection :threshold)
          (click-samples state count source)
          (let ((countings (loop for k from 1 to m
                                 collect (counting (gaussian-marginal state (loop for i below k collect i))))))
            (list-tasks (lambda (i) (count-sample countings (funcall source i)))
                        count (* 10 +mode-work+ m) :in-order (not any-order)))))))
