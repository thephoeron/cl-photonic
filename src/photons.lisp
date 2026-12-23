;;;; src/photons.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Photons through a linear-optical network (notes/BUILD-PLAN.md, M5).
;;;;
;;;; Conventions.  A network on M modes is an M x M unitary U, with U[o, i]
;;;; the amplitude for a photon in input mode i to leave by output mode o
;;;; (the matrices layer's convention: PERMUTATION-MATRIX puts a 1 at
;;;; [p(j), j]).  A Fock state, an input or an output pattern, is a list of
;;;; M non-negative integers, the number of photons in each mode.  The
;;;; photons of a state are numbered in the order of OCCUPIED-MODES: by
;;;; mode, so the photons of mode 0 come first.  A distribution is a list
;;;; of (pattern . probability) entries, the probabilities double-floats,
;;;; in pattern order: fewer photons first, then the larger count in the
;;;; earlier mode first, so (2 0) (1 1) (0 2).
;;;;
;;;; The physics references below were checked in M10 (notes/BUILD-PLAN.md,
;;;; F10.1); docs/photons.md, Sources, says what was read for each.
;;;; The probability of F5.3 is Tichy's Eq. 22.
;;;;
;;;; F5.1  Output probabilities by permanents (S. Scheel, "Permanents in
;;;;       linear optical networks", arXiv:quant-ph/0406127, 2004): for
;;;;       an input s and an output t with N photons each, the amplitude
;;;;       is perm(U[t, s]) / sqrt(prod s_i! prod t_j!), where U[t, s] is
;;;;       the N x N matrix whose rows are U's rows for the output modes,
;;;;       each repeated t_j times, and whose columns are U's columns for
;;;;       the input modes, each repeated s_i times.  Number-resolving
;;;;       detection reports the pattern; threshold detection reports, per
;;;;       mode, only whether any photon arrived.
;;;; F5.2  Loss.  A lossy network is a transmission matrix T whose
;;;;       singular values are at most 1.  Exactly: T is the top-left block
;;;;       of Halmos's unitary dilation on 2M modes,
;;;;         W = [ T                sqrt(I - T T+) ]
;;;;             [ sqrt(I - T+ T)   -T+            ],
;;;;       the lost photons leave by the M extra modes, and the output is
;;;;       the marginal on the first M.  Both square roots come from one
;;;;       eigensystem of T+ T: sqrt(I - T+ T) = g(T+ T) with g(x) =
;;;;       sqrt(1 - x), and sqrt(I - T T+) = I - T k(T+ T) T+ with k(x) =
;;;;       1 / (1 + g(x)), which needs no division by a singular value.
;;;;       So sqrt(I - T T+) T = T sqrt(I - T+ T) holds to rounding, where
;;;;       two separate eigensystems would put errors of sqrt(epsilon),
;;;;       about 1e-8, into W wherever a singular value is 0 or 1.
;;;;       The uniform-loss shortcut: when every mode transmits with the
;;;;       same probability eta, T = sqrt(eta) U, loss commutes with U,
;;;;       and each photon survives independently with probability eta
;;;;       before the lossless network.  With a Gram matrix, photons that
;;;;       share an input mode and are partially distinguishable leave a
;;;;       lost photon in a superposition of internal states, so the
;;;;       shortcut isn't used there; the sum of F5.3 covers loss itself.
;;;; F5.3  Partial distinguishability (M. C. Tichy, "Sampling of partially
;;;;       distinguishable bosons and the relation to the multidimensional
;;;;       permanent", Phys. Rev. A 91, 022316, 2015; V. S. Shchesnovich,
;;;;       "Partial indistinguishability theory for multiphoton experiments
;;;;       in multiport devices", Phys. Rev. A 91, 013844, 2015).  The
;;;;       photons' internal states psi_k enter only through their Gram
;;;;       matrix S[j, k] = <psi_j | psi_k>.  With M = U[t, s],
;;;;         P(t) = sum over permutations sigma of the N photons of
;;;;                (prod_k S[sigma(k), k]) perm(M o conj(M_sigma)) / mu,
;;;;       where (M_sigma)[l, k] = M[l, sigma(k)], o is the entrywise
;;;;       product and mu = prod t_j! times the input state's squared
;;;;       norm, the same sum of prod_k S[sigma(k), k] over just the
;;;;       sigma that keep each photon in its own input mode (prod s_i!
;;;;       when the photons sharing a mode are identical).  S of all ones
;;;;       gives |perm M|^2 / (prod s_i! prod t_j!); S = I gives
;;;;       perm(|M|^2) / prod t_j!, the classical answer, in which photons
;;;;       sharing a mode are told apart.  The sum is computed as a double
;;;;       sum over sign vectors, by inclusion-exclusion over both of its
;;;;       permutations (M. C. Tichy, arXiv:1410.7687v3, Eqs. 29-30): about
;;;;       N 4^N steps in place of N! 2^N, and lost photons cost no more.
;;;;       It has a photon limit of its own, *DISTINGUISHABILITY-LIMIT*.
;;;; F5.4  Ancilla modes are ordinary modes of the network: EMBED-UNITARY
;;;;       places a network on some modes of a larger one, and HERALD,
;;;;       POSTSELECT and MARGINAL-DISTRIBUTION condition a distribution
;;;;       on, or restrict it to, chosen modes, with the success
;;;;       probability.
;;;;
;;;; Square roots of the Hermitian matrices I - T T+ and I - T+ T, and the
;;;; check that a Gram matrix is positive semidefinite, use the cyclic
;;;; Jacobi eigenvalue method with complex rotations: each pivot is first
;;;; made real by a phase, then zeroed by a real rotation.  Every function
;;;; of one matrix comes from one unitary eigenbasis V, as V f(D) V+.

(in-package #:cl-photonic/photons)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted
or circular list."
  (loop for fast = object then (cddr fast)
        for slow = object then (cdr slow)
        for first = t then nil
        do (cond ((null fast) (return t))
                 ((atom fast) (return nil))
                 ((null (cdr fast)) (return t))
                 ((atom (cdr fast)) (return nil))
                 ((and (not first) (eq fast slow)) (return nil)))))

(defun fock-state-p (object)
  "True when OBJECT is a Fock state: a proper list of non-negative
integers, the number of photons in each mode."
  (and (proper-list-p object)
       (every (lambda (n) (typep n '(integer 0))) object)))

(defun check-state (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a Fock state."
  (unless (fock-state-p value)
    (argument-fail operator name value "a Fock state (a list of non-negative integers)")))

(defun check-size (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a non-negative integer below
ARRAY-DIMENSION-LIMIT, a number of modes or photons that can be held."
  (unless (typep value `(integer 0 (,array-dimension-limit)))
    (argument-fail operator name value
                   (format nil "a non-negative integer below ~D" array-dimension-limit))))

(defun check-unitary (operator name unitary)
  "Signal ARGUMENT-ERROR unless UNITARY is a square complex matrix, and
NOT-UNITARY, from OPERATOR, unless it is unitary within
*UNITARITY-TOLERANCE*."
  (unless (and (complex-matrix-p unitary)
               (= (array-dimension unitary 0) (array-dimension unitary 1)))
    (argument-fail operator name unitary "a square complex matrix"))
  (ensure-unitary unitary :operator operator))

(defun check-modes (operator state modes)
  "Signal DIMENSION-MISMATCH unless the Fock state STATE has MODES modes."
  (unless (= (length state) modes)
    (error 'dimension-mismatch :operator operator
                               :expected (list modes) :actual (list (length state)))))

(defun check-photons (operator photons &optional (limit *photon-limit*) (name '*photon-limit*) (largest 62))
  "Signal PHOTON-LIMIT-EXCEEDED, from OPERATOR, when PHOTONS is past LIMIT,
and ARGUMENT-ERROR when LIMIT, the value of the variable NAME, isn't an
integer from 0 to LARGEST."
  (unless (typep limit `(integer 0 ,largest))
    (argument-fail operator name limit (format nil "an integer from 0 to ~D" largest)))
  (when (> photons limit)
    (error 'photon-limit-exceeded :operator operator :photons photons :limit limit)))

;;; ------------------------------------------------------------------
;;; F5.1  Fock states and patterns

(defun photon-count (state)
  "The number of photons in the Fock state STATE."
  (check-state 'photon-count 'state state)
  (reduce #'+ state))

(defun make-fock-state (modes &optional (occupied '()))
  "The Fock state on MODES modes with one photon in each mode listed in
OCCUPIED, a list of mode numbers from 0 below MODES; a mode listed k
times holds k photons.  (MAKE-FOCK-STATE 4 '(0 0 2)) is (2 0 1 0)."
  (check-size 'make-fock-state 'modes modes)
  (unless (and (proper-list-p occupied)
               (every (lambda (m) (typep m `(integer 0 (,modes)))) occupied))
    (argument-fail 'make-fock-state 'occupied occupied
                   (format nil "a list of mode numbers from 0 below ~D" modes)))
  (let ((state (make-list modes :initial-element 0)))
    (dolist (m occupied state)
      (incf (nth m state)))))

(defun modes-of (state)
  "The occupied modes of STATE, each as many times as it has photons, in
increasing order."
  (loop for n in state
        for m from 0
        nconc (make-list n :initial-element m)))

(defun occupied-modes (state)
  "The modes the Fock state STATE occupies, each listed once per photon,
in increasing order: the inverse of MAKE-FOCK-STATE.  This is the order
in which the photons of STATE are numbered, for a Gram matrix."
  (check-state 'occupied-modes 'state state)
  (modes-of state))

(defun pattern< (a b)
  "True when the pattern A comes before the pattern B of as many modes:
fewer photons first, then the larger count in the earliest mode where
they differ."
  (let ((na (reduce #'+ a)) (nb (reduce #'+ b)))
    (if (/= na nb)
        (< na nb)
        (loop for x in a
              for y in b
              when (/= x y) return (> x y)))))

(defun patterns-with (modes photons)
  "Every pattern of exactly PHOTONS photons in MODES modes, in pattern order."
  (cond ((zerop modes) (if (zerop photons) (list '()) '()))
        ((= modes 1) (list (list photons)))
        (t (mapcan (lambda (first)
                     (mapcar (lambda (rest) (cons first rest))
                             (patterns-with (1- modes) (- photons first))))
                   (loop for first from photons downto 0 collect first)))))

(defun output-patterns (modes photons &key at-most)
  "Every pattern of PHOTONS photons in MODES modes, as a fresh list in
pattern order (fewer photons first, then the larger count in the earliest
mode first).  When AT-MOST is true, every pattern of 0 to PHOTONS photons,
the outputs of a lossy network."
  (check-size 'output-patterns 'modes modes)
  (check-size 'output-patterns 'photons photons)
  (if at-most
      (loop for k from 0 to photons nconc (patterns-with modes k))
      (patterns-with modes photons)))

;;; ------------------------------------------------------------------
;;; Hermitian matrices, by the cyclic Jacobi method

(defun hermitian-eigensystem (h)
  "The eigenvalues and eigenvectors of the Hermitian matrix H, by the
cyclic Jacobi method with complex rotations: a vector of N real
double-floats, and a unitary complex matrix V whose column k is an
eigenvector for eigenvalue k, so that H = V diag(eigenvalues) V+ to
rounding.  H's anti-Hermitian part is ignored: the method works on
(H + H+)/2."
  (let* ((n (array-dimension h 0))
         (a (make-complex-matrix n n))
         (v (identity-matrix n)))
    (dotimes (i n)
      (dotimes (j n)
        (setf (aref a i j) (/ (+ (aref h i j) (conjugate (aref h j i))) 2))))
    (dotimes (i n) (setf (aref a i i) (complex (realpart (aref a i i)) 0d0)))
    ;; Sizes are measured without squaring (SIZE below), and a pivot that is
    ;; negligible beside its two diagonal entries, at most 1e-17 of their
    ;; sum, is set to zero rather than rotated away.  Its true effect on the
    ;; eigenvalues is far below rounding, and a rotation for it would
    ;; multiply two tiny numbers: on ABCL, whose floating-point underflow
    ;; trap is on, that signals FLOATING-POINT-UNDERFLOW.  It also bounds
    ;; |theta| by 5e16, so theta^2 cannot overflow.
    (flet ((size (z) (max (abs (realpart z)) (abs (imagpart z)))))
      (dotimes (sweep 100)
        (let ((off 0d0) (scale 0d0))
          (dotimes (i n)
            (dotimes (j n)
              (if (= i j)
                  (setf scale (max scale (size (aref a i i))))
                  (setf off (max off (size (aref a i j)))))))
          (when (<= off (* 1d-17 scale))
            (return)))
        (loop for p from 0 below n
              do (loop for q from (1+ p) below n
                       do (let ((apq (aref a p q))
                                (app (realpart (aref a p p)))
                                (aqq (realpart (aref a q q))))
                            (if (<= (size apq) (* 1d-17 (+ (abs app) (abs aqq))))
                                (setf (aref a p q) #C(0d0 0d0)
                                      (aref a q p) #C(0d0 0d0))
                                ;; First the phase D = diag(1, conj e) on (p, q), which makes
                                ;; the pivot the real r = |apq|; then the real rotation that
                                ;; zeroes it.  V collects D and the rotation.
                                (let* ((r (abs apq))
                                       (e (/ apq r))
                                       (theta (/ (- aqq app) (* 2 r)))
                                       (tan (/ (float-sign theta 1d0)
                                               (+ (abs theta) (sqrt (+ 1 (* theta theta))))))
                                       (c (/ 1 (sqrt (+ 1 (* tan tan)))))
                                       (s (* tan c)))
                                  (dotimes (k n)
                                    (setf (aref v k q) (* (aref v k q) (conjugate e)))
                                    (unless (or (= k p) (= k q))
                                      (let ((akp (aref a k p))
                                            (akq (* (aref a k q) (conjugate e))))
                                        (setf (aref a k p) (- (* c akp) (* s akq))
                                              (aref a p k) (conjugate (aref a k p))
                                              (aref a k q) (+ (* s akp) (* c akq))
                                              (aref a q k) (conjugate (aref a k q))))))
                                  (setf (aref a p p) (complex (- app (* tan r)) 0d0)
                                        (aref a q q) (complex (+ aqq (* tan r)) 0d0)
                                        (aref a p q) #C(0d0 0d0)
                                        (aref a q p) #C(0d0 0d0))
                                  (dotimes (k n)
                                    (let ((vkp (aref v k p)) (vkq (aref v k q)))
                                      (setf (aref v k p) (- (* c vkp) (* s vkq))
                                            (aref v k q) (+ (* s vkp) (* c vkq))))))))))))
    (let ((eigenvalues (make-array n :element-type 'double-float)))
      (dotimes (i n) (setf (aref eigenvalues i) (realpart (aref a i i))))
      (values eigenvalues v))))

(defun hermitian-functions (h &rest functions)
  "Each of FUNCTIONS, of one double-float, applied to the Hermitian matrix
H through one eigensystem of it, V f(D) V+, as a list of fresh complex
matrices: one V for them all, so identities between the functions hold
to rounding even where eigenvalues nearly coincide.  The second and third
values are H's smallest and largest eigenvalues (0 for the empty
matrix)."
  (let ((n (array-dimension h 0)))
    (multiple-value-bind (eigenvalues v) (hermitian-eigensystem h)
      (values
       (mapcar (lambda (function)
                 (let ((result (make-complex-matrix n n))
                       (f (map 'vector function eigenvalues)))
                   (dotimes (i n result)
                     (dotimes (j n)
                       (let ((sum #C(0d0 0d0)))
                         (dotimes (k n)
                           (incf sum (* (aref v i k) (aref f k) (conjugate (aref v j k)))))
                         (setf (aref result i j) sum))))))
               functions)
       (if (zerop n) 0d0 (reduce #'min eigenvalues))
       (if (zerop n) 0d0 (reduce #'max eigenvalues))))))

(defun hermitian-function (h function)
  "FUNCTION, of one double-float, applied to the Hermitian matrix H through
its eigenvalues: V f(D) V+, as a fresh complex matrix.  The second value
is H's smallest eigenvalue."
  (multiple-value-bind (results smallest) (hermitian-functions h function)
    (values (first results) smallest)))

;;; ------------------------------------------------------------------
;;; F5.1  Amplitudes and probabilities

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

(defun amplitude (unitary input output)
  "The amplitude for INPUT to go to OUTPUT, both with the same number of
photons, through UNITARY."
  (let ((m (transfer-matrix unitary input output)))
    (/ (permanent m :limit (array-dimension m 0))
       (sqrt (coerce (* (factorial-product input) (factorial-product output)) 'double-float)))))

;;; ------------------------------------------------------------------
;;; F5.3  Partly distinguishable photons, by a sum over pairs of sign vectors
;;;
;;; With the photons' amplitudes A[j, k] = T[t_j, i_k] from the input mode
;;; of photon k to the output mode of detector event j, the sum over
;;; permutations of F5.3 is the three-way permanent
;;;   sum over s, r in S_N of prod_j W_j[s(j), r(j)],
;;;   W_j[k, l] = A[j, k] conj(A[j, l]) S[l, k],
;;; and equals
;;;   4^(1-N) sum over d, e of prod_k d_k prod_l e_l prod_j f_j(d, e),
;;;   f_j(d, e) = sum_kl d_k e_l W_j[k, l],
;;; over the sign vectors d and e with first sign +1 (docs/photons.md).
;;; Swapping d and e conjugates a term, so the pairs with e at or before d
;;; in Gray-code order are enough.
;;;
;;; Every photon lost adds one more factor, the same for each: a slice E in
;;; place of W_j, with A[j, k] conj(A[j, l]) summed over the modes the lost
;;; light goes to.  So no pattern of lost photons is ever listed.

(defun column-exponent (matrix rows column)
  "The larger exponent (PART-EXPONENT) of the parts of MATRIX's entries in
the rows ROWS, a list, and the column COLUMN; NIL when all are zero."
  (let ((largest nil))
    (dolist (r rows largest)
      (let ((z (aref matrix r column)))
        (setf largest (larger-exponent largest (larger-exponent (part-exponent (realpart z))
                                                                (part-exponent (imagpart z)))))))))

(defun scaled-entry (z exponent)
  "The complex number Z times 2^EXPONENT, small parts zero (SCALED-PART)."
  (complex (scaled-part (realpart z) exponent) (scaled-part (imagpart z) exponent)))

(defun scaled-block (matrix rows columns row-shifts column-shifts)
  "The entries of MATRIX in the rows ROWS and the columns COLUMNS, lists,
each times 2 to minus its row's shift and minus its column's."
  (let ((block (make-complex-matrix (length rows) (length columns))))
    (loop for r in rows
          for u in row-shifts
          for a from 0
          do (loop for c in columns
                   for v in column-shifts
                   for b from 0
                   do (setf (aref block a b) (scaled-entry (aref matrix r c) (- (+ u v))))))
    block))

(defun set-slice (re im n j amplitudes rows gram)
  "Set slice J of RE and IM, the parts of N slices with entry (k, l) of
slice j at (k N + l) N + j, to the sum over the rows ROWS of AMPLITUDES of
A[r, k] conj(A[r, l]), times GRAM[l, k].  The slice is Hermitian: the
entries below the diagonal are set from those above."
  (dotimes (k n)
    (loop for l from k below n
          do (let ((sum #C(0d0 0d0)))
               (dolist (r rows)
                 (incf sum (* (aref amplitudes r k) (conjugate (aref amplitudes r l)))))
               (let ((w (scaled-entry (* (scaled-entry sum 0) (scaled-entry (aref gram l k) 0)) 0))
                     (above (+ (* (+ (* k n) l) n) j))
                     (below (+ (* (+ (* l n) k) n) j)))
                 (setf (aref re above) (realpart w)
                       (aref im above) (if (= k l) 0d0 (imagpart w))
                       (aref re below) (realpart w)
                       (aref im below) (if (= k l) 0d0 (- (imagpart w)))))))))

(defun interference-slices (transmission lost-light input-modes output-modes gram)
  "The parts of the N slices for the photons in INPUT-MODES, one slice for
each photon detected in OUTPUT-MODES and then one for each photon lost,
through TRANSMISSION and LOST-LIGHT, the amplitudes to the modes the lost
light goes to; and the exponent E for which the three-way permanent is 2^E
times that of these slices.  Rows and columns are scaled by powers of two,
as a permanent's are.  NIL when the permanent is zero."
  (let* ((n (length input-modes))
         (lost (- n (length output-modes)))
         (sinks (and (plusp lost) lost-light
                     (loop for r below (array-dimension lost-light 0) collect r)))
         (rows (loop for r in output-modes
                     collect (or (loop with largest = nil
                                       for c in input-modes
                                       do (setf largest (larger-exponent largest (column-exponent transmission (list r) c)))
                                       finally (return largest))
                                 (return-from interference-slices nil))))
         (sink-columns (loop for c in input-modes
                             collect (and sinks (column-exponent lost-light sinks c))))
         (sink (reduce #'larger-exponent sink-columns))
         (columns (loop for c in input-modes
                        for s in sink-columns
                        collect (or (larger-exponent
                                     (and s (- s sink))
                                     (loop with largest = nil
                                           for r in output-modes
                                           for u in rows
                                           for e = (column-exponent transmission (list r) c)
                                           when e do (setf largest (larger-exponent largest (- e u)))
                                           finally (return largest)))
                                    (return-from interference-slices nil))))
         (re (make-parts (* n n n)))
         (im (make-parts (* n n n))))
    (when (and (plusp lost) (null sink))
      (return-from interference-slices nil))
    (let ((amplitudes (scaled-block transmission output-modes input-modes rows columns)))
      (dotimes (j (- n lost))
        (set-slice re im n j amplitudes (list j) gram)))
    (when (plusp lost)
      (let ((amplitudes (scaled-block lost-light sinks input-modes (mapcar (constantly sink) sinks) columns)))
        (set-slice re im n (- n lost) amplitudes sinks gram)
        ;; every lost photon has the same slice
        (dotimes (kl (* n n))
          (loop with from = (+ (* kl n) (- n lost))
                for to from (1+ from) below (* (1+ kl) n)
                do (setf (aref re to) (aref re from) (aref im to) (aref im from))))))
    (values re im (* 2 (+ (reduce #'+ rows) (reduce #'+ columns) (if sink (* lost sink) 0))))))

(defun sign-pairs-chunk (re im n first count)
  "The sum of the terms of the sign vectors d whose Gray-code numbers are the
COUNT from FIRST, each with every e at or before it, on the parts RE and IM
of N Hermitian slices (INTERFERENCE-SLICES), N >= 1, without the factor
4^(1-N).  A pair of two different vectors counts twice, for itself and its
swap.  The second value is 0d0, for SUM-CHUNKS."
  (declare (type parts re im) (type (integer 1 20) n) (type (unsigned-byte 20) first count)
           (optimize speed))
  (let* ((n2 (* n n))
         ;; sum_k d_k W_j[k, l] at l n + j, and then sum_l e_l of it at j
         (row-re (make-parts n2)) (row-im (make-parts n2))
         (sum-re (make-parts n)) (sum-im (make-parts n))
         (code (gray-code first))
         (total 0d0))
    (declare (type parts row-re row-im sum-re sum-im) (type double-float total)
             (type (unsigned-byte 20) code))
    (flet ((add-line (k factor)
             (declare (type (integer 0 20) k) (type double-float factor))
             (let ((base (* k n2)))
               (dotimes (i n2)
                 (incf (aref row-re i) (* factor (aref re (+ base i))))
                 (incf (aref row-im i) (* factor (aref im (+ base i)))))))
           (inner-sum (g)
             (declare (type (unsigned-byte 20) g))
             (let ((sum 0d0) (sign 1d0) (inner-code 0))
               (declare (type double-float sum sign) (type (unsigned-byte 20) inner-code))
               (fill sum-re 0d0)
               (fill sum-im 0d0)
               (dotimes (l n)
                 (dotimes (j n)
                   (incf (aref sum-re j) (aref row-re (+ (* l n) j)))
                   (incf (aref sum-im j) (aref row-im (+ (* l n) j)))))
               (let ((product (advance-product n sum-re sum-im row-re row-im 0 0d0)))
                 (declare (type double-float product))
                 (loop for h of-type (unsigned-byte 20) from 1 to g
                       do (let* ((bit (lowest-bit h))
                                 (factor (if (logbitp bit inner-code) 2d0 -2d0)))
                            (declare (type (integer 0 19) bit))
                            (setf sum (+ sum (* 2d0 sign product))
                                  sign (- sign)
                                  inner-code (logxor inner-code (ash 1 bit))
                                  product (advance-product n sum-re sum-im row-re row-im
                                                           (* (1+ bit) n) factor))))
                 (+ sum (* sign product))))))
      (declare (inline add-line inner-sum))
      (dotimes (k n)
        (add-line k (if (and (plusp k) (logbitp (1- k) code)) -1d0 1d0)))
      (loop for g of-type (unsigned-byte 20) from first below (+ first count)
            do (when (> g first)
                 (let* ((bit (lowest-bit g))
                        (factor (if (logbitp bit code) 2d0 -2d0)))
                   (declare (type (integer 0 19) bit))
                   (setf code (logxor code (ash 1 bit)))
                   (add-line (1+ bit) factor)))
               (let ((sum (inner-sum g)))
                 (declare (type double-float sum))
                 (setf total (if (evenp g) (+ total sum) (- total sum))))))
    (values total 0d0)))

(defun sign-pairs-sum (re im n)
  "The sum over pairs of sign vectors, SIGN-PAIRS-CHUNK's, in chunks of about
+CHUNK-TERMS+ pairs: a fixed number of vectors d for each N.  The terms of
one vector d are half as many pairs as there are vectors, on average."
  (let ((vectors (ash 1 (1- n))))
    (values (sum-terms (lambda (first count) (sign-pairs-chunk re im n first count))
                       vectors (* n (ceiling vectors 2)) (max 1 (floor +chunk-terms+ vectors))))))

(defun input-norm (input gram)
  "The squared norm of the input state: for each mode of INPUT, the
permanent of its photons' block of GRAM."
  (let ((first 0) (norm 1d0))
    (dolist (count input norm)
      (when (> count 1)
        (let ((block (make-complex-matrix count count)))
          (dotimes (j count)
            (dotimes (k count)
              (setf (aref block j k) (aref gram (+ first j) (+ first k)))))
          (setf norm (* norm (realpart (permanent block :limit count))))))
      (incf first count))))

(defun interference-probability (transmission lost-light input output gram norm)
  "The probability of OUTPUT from INPUT through TRANSMISSION, a square matrix
of singular values at most 1, when the photons' internal states have the
Gram matrix GRAM.  LOST-LIGHT, NIL without loss, holds the amplitudes from
each mode to the modes its lost light goes to, a matrix V with T+ T + V+ V =
I.  NORM is the INPUT-NORM."
  (let* ((input-modes (modes-of input))
         (output-modes (modes-of output))
         (n (length input-modes))
         (lost (- n (length output-modes))))
    (cond ((or (minusp lost) (and (plusp lost) (null lost-light))) 0d0)
          ((zerop n) 1d0)
          (t (multiple-value-bind (re im exponent)
                 (interference-slices transmission lost-light input-modes output-modes gram)
               (if (null re)
                   0d0
                   (let ((sum (sign-pairs-sum re im n)))
                     (max 0d0 (/ (scaled-back sum (- exponent (* 2 (1- n))))
                                 (* norm (coerce (* (factorial-product output) (factorial-product (list lost)))
                                                 'double-float)))))))))))

(defun probability (unitary input output)
  "The probability of OUTPUT from INPUT through UNITARY, for
indistinguishable photons; zero when the photon counts differ.
A part of the amplitude below 1e-150 counts as zero, so that its square
never reaches the subnormal range."
  (cond ((/= (reduce #'+ input) (reduce #'+ output)) 0d0)
        (t (flet ((square (x) (if (< (abs x) 1d-150) 0d0 (* x x))))
             (let ((a (amplitude unitary input output)))
               (+ (square (realpart a)) (square (imagpart a))))))))

(defun check-input (operator unitary input &optional (name 'input))
  "Check the Fock state INPUT against the square matrix UNITARY and the
photon limit; return its photon count."
  (check-state operator name input)
  (check-modes operator input (array-dimension unitary 0))
  (let ((photons (reduce #'+ input)))
    (check-photons operator photons)
    photons))

(defun transition-amplitude (unitary input output)
  "The amplitude, a complex double-float, for the Fock state INPUT to go to
the Fock state OUTPUT through the network UNITARY, with indistinguishable
photons: perm(U[t, s]) / sqrt(prod s_i! prod t_j!).  Zero when the two
hold different numbers of photons.  Signals PHOTON-LIMIT-EXCEEDED past
*PHOTON-LIMIT* photons."
  (check-unitary 'transition-amplitude 'unitary unitary)
  (check-input 'transition-amplitude unitary input)
  (check-input 'transition-amplitude unitary output 'output)
  (if (/= (reduce #'+ input) (reduce #'+ output))
      #C(0d0 0d0)
      (amplitude unitary input output)))

;;; ------------------------------------------------------------------
;;; F5.3  Gram matrices

(defvar *distinguishability-limit* 13
  "The largest number of partially distinguishable photons for which the
library computes a probability; past it the probability functions signal
PHOTON-LIMIT-EXCEEDED.  An integer from 0 to 20.  The sum over
pairs of sign vectors costs about N 4^N steps; the default comes from the
timing table in docs/photons.md: about a second for one probability on
SBCL.")

(defun check-gram (operator gram photons)
  "Signal ARGUMENT-ERROR unless GRAM is NIL or a Gram matrix of PHOTONS
photons: square, Hermitian, with ones on its diagonal and positive
semidefinite, each within *UNITARITY-TOLERANCE*; DIMENSION-MISMATCH when
it has the wrong size; PHOTON-LIMIT-EXCEEDED past
*DISTINGUISHABILITY-LIMIT* photons."
  (when gram
    (unless (and (complex-matrix-p gram)
                 (= (array-dimension gram 0) (array-dimension gram 1)))
      (argument-fail operator 'gram gram "a square complex matrix"))
    (unless (= (array-dimension gram 0) photons)
      (error 'dimension-mismatch :operator operator
                                 :expected (list photons photons) :actual (array-dimensions gram)))
    (let ((tolerance *unitarity-tolerance*))
      (dotimes (i photons)
        (unless (<= (abs (- (aref gram i i) 1)) tolerance)
          (argument-fail operator 'gram gram "a Gram matrix, with ones on its diagonal"))
        (dotimes (j i)
          (unless (<= (abs (- (aref gram i j) (conjugate (aref gram j i)))) tolerance)
            (argument-fail operator 'gram gram "a Gram matrix, which is Hermitian"))))
      (unless (>= (nth-value 1 (hermitian-function gram #'identity)) (- tolerance))
        (argument-fail operator 'gram gram "a Gram matrix, which is positive semidefinite")))
    (check-photons operator photons *distinguishability-limit* '*distinguishability-limit* 20))
  gram)

(defun normalised-state (state states)
  "The vector STATE, one of STATES, divided by its norm, as a vector of
complex double-floats; ARGUMENT-ERROR from GRAM-MATRIX when an entry is
beyond double-float range or all are zero.  The entries are first scaled by
a power of two, which rounds nothing, so that no square leaves the range,
and parts below 2^-500 of the largest count as zero."
  (let* ((entries (map 'vector
                       (lambda (x)
                         (let ((re (finite-double (realpart x)))
                               (im (finite-double (imagpart x))))
                           (unless (and re im)
                             (argument-fail 'gram-matrix 'states states "vectors of numbers of double-float range"))
                           (complex re im)))
                       state))
         (largest (reduce #'max entries :key (lambda (x) (max (abs (realpart x)) (abs (imagpart x)))))))
    (when (zerop largest)
      (argument-fail 'gram-matrix 'states states "vectors that are not zero"))
    (flet ((exponent (x) (nth-value 1 (decode-float x))))
      (let ((scale (- (exponent largest))))
        (flet ((scaled (x)
                 (if (or (zerop x) (< (+ (exponent x) scale) -500))
                     0d0
                     (scale-float x scale))))
          (let* ((v (map 'vector (lambda (x) (complex (scaled (realpart x)) (scaled (imagpart x)))) entries))
                 (norm (sqrt (reduce #'+ (map 'list (lambda (x) (expt (abs x) 2)) v)))))
            (map 'vector (lambda (x) (/ x norm)) v)))))))

(defun gram-matrix (states)
  "The Gram matrix S[j, k] = <psi_j | psi_k> of the photons' internal
states STATES, a list of N vectors (sequences of numbers) of the same
length, each normalised first.  Photon k is the k-th photon of the input
in the order of OCCUPIED-MODES."
  (unless (and (proper-list-p states)
               (every (lambda (s) (and (typep s 'sequence)
                                       (or (vectorp s) (proper-list-p s))
                                       (plusp (length s))
                                       (every #'numberp s)))
                      states)
               (every (lambda (s) (= (length s) (length (first states)))) states))
    (argument-fail 'gram-matrix 'states states
                   "a list of non-empty sequences of numbers, all of the same length"))
  (let* ((vectors (mapcar (lambda (s) (normalised-state s states)) states))
         (n (length vectors))
         (gram (make-complex-matrix n n)))
    (loop for a in vectors
          for j from 0
          do (loop for b in vectors
                   for k from 0
                   do (setf (aref gram j k)
                            (if (= j k)
                                #C(1d0 0d0)
                                (reduce #'+ (map 'list (lambda (x y) (* (conjugate x) y)) a b))))))
    gram))

(defun uniform-gram-matrix (photons overlap)
  "The Gram matrix of PHOTONS photons whose internal states all overlap
pairwise by OVERLAP, a real from 0 (distinguishable) to 1
(indistinguishable): ones on the diagonal and OVERLAP elsewhere.  A
Hong-Ou-Mandel dip made with two such photons has visibility OVERLAP^2."
  (check-size 'uniform-gram-matrix 'photons photons)
  (unless (and (realp overlap) (<= 0 overlap 1))
    (argument-fail 'uniform-gram-matrix 'overlap overlap "a real from 0 to 1"))
  (let ((gram (make-complex-matrix photons photons :initial-element overlap)))
    (dotimes (i photons gram)
      (setf (aref gram i i) #C(1d0 0d0)))))

;;; ------------------------------------------------------------------
;;; F5.1, F5.3  Probabilities and distributions

(defun output-probability (unitary input output &key gram)
  "The probability of detecting the Fock state OUTPUT, by number-resolving
detection, when the Fock state INPUT enters the network UNITARY: |perm
U[t, s]|^2 / (prod s_i! prod t_j!) for indistinguishable photons, or,
with GRAM, the Gram matrix of the photons' internal states (photon k the
k-th of OCCUPIED-MODES of INPUT), the partially distinguishable
probability.  Zero when the photon counts differ."
  (check-unitary 'output-probability 'unitary unitary)
  (let ((photons (check-input 'output-probability unitary input)))
    (check-input 'output-probability unitary output 'output)
    (check-gram 'output-probability gram photons)
    (if gram
        (cdr (first (interference-distribution unitary nil input (list output) gram)))
        (probability unitary input output))))

(defconstant +pattern-work+ 1000
  "The steps (src/tasks.lisp) one output pattern takes besides its sum.")

(defun probability-work (photons)
  "About how many steps one PROBABILITY of PHOTONS photons takes, and the chunks
of its sum; for more than 62 photons, which no limit allows, those of 62."
  (let ((terms (ash 1 (max 0 (1- (min photons 62))))))
    (values (+ +pattern-work+ (* 2 (min photons 62) terms))
            (ceiling terms +chunk-terms+))))

(defun interference-distribution (transmission lost-light input patterns gram)
  "The distribution over PATTERNS from INPUT through TRANSMISSION and
LOST-LIGHT, as for INTERFERENCE-PROBABILITY."
  (let* ((norm (input-norm input gram))
         (n (reduce #'+ input))
         (pairs (ash 1 (* 2 (max 0 (1- n))))))
    (mapcar-tasks (lambda (p) (cons p (interference-probability transmission lost-light input p gram norm)))
                  patterns (+ +pattern-work+ (* n pairs)) :inner (ceiling pairs +chunk-terms+))))

(defun distribution (unitary input patterns gram)
  "The distribution over PATTERNS from INPUT through UNITARY."
  (if gram
      (interference-distribution unitary nil input patterns gram)
      (multiple-value-bind (work chunks) (probability-work (reduce #'+ input))
        (mapcar-tasks (lambda (p) (cons p (probability unitary input p))) patterns work :inner chunks))))

(defun output-distribution (unitary input &key gram)
  "Every output pattern of the Fock state INPUT through the network
UNITARY, with its probability, as a distribution: a fresh list of
(pattern . probability) in pattern order.  GRAM is as for
OUTPUT-PROBABILITY."
  (check-unitary 'output-distribution 'unitary unitary)
  (let ((photons (check-input 'output-distribution unitary input)))
    (check-gram 'output-distribution gram photons)
    (distribution unitary input (patterns-with (length input) photons) gram)))

;;; ------------------------------------------------------------------
;;; Distributions: detection, marginals, heralding and postselection

(defun check-distribution (operator distribution)
  "Signal ARGUMENT-ERROR unless DISTRIBUTION is a proper list of
(pattern . probability), the patterns Fock states of one length and the
probabilities non-negative reals of double-float range; return the number of modes, or NIL for
an empty distribution."
  (unless (and (proper-list-p distribution)
               (every (lambda (e) (and (consp e) (fock-state-p (car e))
                                       (realp (cdr e)) (<= 0 (cdr e) most-positive-double-float)))
                      distribution)
               (every (lambda (e) (= (length (car e)) (length (car (first distribution)))))
                      distribution))
    (argument-fail operator 'distribution distribution
                   "a distribution: a list of (pattern . probability), the patterns of one length"))
  (and distribution (length (car (first distribution)))))

(defun merge-entries (entries)
  "ENTRIES, a list of (pattern . probability), with equal patterns merged
by adding their probabilities, as double-floats, in pattern order."
  (let ((table (make-hash-table :test #'equal)))
    (dolist (e entries)
      (incf (gethash (car e) table 0d0) (coerce (cdr e) 'double-float)))
    (let ((merged '()))
      (maphash (lambda (p q) (push (cons p q) merged)) table)
      (sort merged #'pattern< :key #'car))))

(defun detection-types ()
  "The detection types, as a fresh list: :NUMBER-RESOLVING, which reports
the number of photons in each mode, and :THRESHOLD, which reports only
whether each mode's detector clicked."
  (list :number-resolving :threshold))

(defun check-detection (operator detection)
  "Signal ARGUMENT-ERROR unless DETECTION is a detection type."
  (unless (member detection (detection-types))
    (argument-fail operator 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD")))

(defun detect-pattern (pattern detection)
  "What detectors of the type DETECTION report for the photons PATTERN,
as a fresh list: the pattern itself for :NUMBER-RESOLVING, and 1 for each
mode with a photon and 0 for each without for :THRESHOLD."
  (check-state 'detect-pattern 'pattern pattern)
  (check-detection 'detect-pattern detection)
  (if (eq detection :threshold)
      (mapcar (lambda (n) (min n 1)) pattern)
      (copy-list pattern)))

(defun detect-distribution (distribution detection)
  "The distribution of what detectors of the type DETECTION report, from
the distribution of photons DISTRIBUTION: patterns that detect alike are
merged, adding their probabilities."
  (check-distribution 'detect-distribution distribution)
  (check-detection 'detect-distribution detection)
  (merge-entries (mapcar (lambda (e)
                           (cons (if (eq detection :threshold)
                                     (mapcar (lambda (n) (min n 1)) (car e))
                                     (car e))
                                 (cdr e)))
                         distribution)))

(defun check-mode-list (operator name modes size)
  "Signal ARGUMENT-ERROR unless MODES is a list of distinct mode numbers
below SIZE (any distinct non-negative integers when SIZE is NIL)."
  (unless (and (proper-list-p modes)
               (every (lambda (m) (and (typep m '(integer 0)) (or (null size) (< m size)))) modes)
               (= (length modes) (length (remove-duplicates modes))))
    (argument-fail operator name modes
                   (if size
                       (format nil "a list of distinct mode numbers below ~D" size)
                       "a list of distinct mode numbers"))))

(defun restrict (pattern modes)
  "The counts of PATTERN in the modes MODES, in their order."
  (mapcar (lambda (m) (nth m pattern)) modes))

(defun marginal-distribution (distribution modes)
  "The distribution DISTRIBUTION restricted to the modes MODES, a list of
distinct mode numbers: each pattern keeps only the counts of MODES, in
the order MODES lists them, and patterns that become equal are merged."
  (let ((size (check-distribution 'marginal-distribution distribution)))
    (check-mode-list 'marginal-distribution 'modes modes size)
    (merge-entries (mapcar (lambda (e) (cons (restrict (car e) modes) (cdr e))) distribution))))

(defun normalise (entries)
  "ENTRIES merged, divided by their total probability, and that total; NIL
and 0d0 when the total is zero."
  (let* ((merged (merge-entries entries))
         (total (reduce #'+ merged :key #'cdr :initial-value 0d0)))
    (if (zerop total)
        (values '() 0d0)
        (values (mapcar (lambda (e) (cons (car e) (/ (cdr e) total))) merged) total))))

(defun herald (distribution modes pattern)
  "Condition DISTRIBUTION on the herald: the modes MODES (ancilla modes,
say) reporting PATTERN, a list of counts in the order of MODES.  Returns
the conditional distribution of the other modes, in increasing order,
and the success probability, the probability of the herald.  When that
is zero the distribution is NIL.  Apply DETECT-DISTRIBUTION first to
herald on threshold detectors."
  (let ((size (check-distribution 'herald distribution)))
    (check-mode-list 'herald 'modes modes size)
    (check-state 'herald 'pattern pattern)
    (unless (= (length pattern) (length modes))
      (error 'dimension-mismatch :operator 'herald
                                 :expected (list (length modes)) :actual (list (length pattern))))
    (let ((rest (loop for m below (or size 0) unless (member m modes) collect m)))
      (normalise (loop for e in distribution
                       when (equal (restrict (car e) modes) pattern)
                         collect (cons (restrict (car e) rest) (cdr e)))))))

(defun postselect (distribution predicate)
  "Condition DISTRIBUTION on the patterns for which PREDICATE, a function
of one pattern, returns true.  Returns the conditional distribution and
the success probability; when that is zero the distribution is NIL."
  (check-distribution 'postselect distribution)
  (unless (functionp predicate)
    (argument-fail 'postselect 'predicate predicate "a function of one pattern"))
  (normalise (remove-if-not (lambda (e) (funcall predicate (copy-list (car e)))) distribution)))

(defun pattern-probability (distribution pattern)
  "The probability DISTRIBUTION gives the pattern PATTERN, a double-float:
zero when it isn't there."
  (check-distribution 'pattern-probability distribution)
  (check-state 'pattern-probability 'pattern pattern)
  (loop for e in distribution
        when (equal (car e) pattern) sum (coerce (cdr e) 'double-float) into total
        finally (return (+ 0d0 total))))

(defun embed-unitary (unitary modes total-modes)
  "The TOTAL-MODES x TOTAL-MODES unitary that acts as the K x K unitary
UNITARY on the K modes MODES, a list of distinct mode numbers below
TOTAL-MODES, with MODES[a] playing UNITARY's mode a, and as the identity
on the other modes: how a network on signal modes is placed beside
ancilla modes."
  (check-unitary 'embed-unitary 'unitary unitary)
  (check-size 'embed-unitary 'total-modes total-modes)
  (check-mode-list 'embed-unitary 'modes modes total-modes)
  (unless (= (length modes) (array-dimension unitary 0))
    (error 'dimension-mismatch :operator 'embed-unitary
                               :expected (list (array-dimension unitary 0)) :actual (list (length modes))))
  (let ((result (identity-matrix total-modes)))
    (loop for r in modes
          for a from 0
          do (loop for c in modes
                   for b from 0
                   do (setf (aref result r c) (aref unitary a b))))
    result))

;;; ------------------------------------------------------------------
;;; F5.2  Loss

(defun check-transmission-matrix (operator transmission)
  "Signal ARGUMENT-ERROR unless TRANSMISSION is a square complex matrix."
  (unless (and (complex-matrix-p transmission)
               (= (array-dimension transmission 0) (array-dimension transmission 1)))
    (argument-fail operator 'transmission transmission "a square complex matrix")))

(defun dilation (operator transmission)
  "Halmos's unitary dilation of TRANSMISSION, or ARGUMENT-ERROR from
OPERATOR when it is not a contraction within *UNITARITY-TOLERANCE*.  Both
square roots come from one eigensystem of T+ T, as the header explains."
  (let ((n (array-dimension transmission 0))
        (tolerance *unitarity-tolerance*))
    (flet ((defect-root (x) (sqrt (max (- 1d0 x) 0d0))))
      (multiple-value-bind (roots smallest largest)
          (hermitian-functions (matrix* (adjoint transmission) transmission)
                               #'defect-root
                               (lambda (x) (/ 1d0 (+ 1d0 (defect-root x)))))
        (declare (ignore smallest))
        (when (> largest (+ 1d0 tolerance))
          (argument-fail operator 'transmission transmission
                         "a transmission matrix: square, with singular values at most 1"))
        (let ((top (matrix* transmission (second roots) (adjoint transmission)))
              (bottom (first roots))
              (w (make-complex-matrix (* 2 n) (* 2 n))))
          (dotimes (i n)
            (dotimes (j n)
              (setf (aref top i j) (- (if (= i j) 1 0) (aref top i j)))))
          (dotimes (i n)
            (dotimes (j n)
              (setf (aref w i j) (aref transmission i j)
                    (aref w i (+ j n)) (aref top i j)
                    (aref w (+ i n) j) (aref bottom i j)
                    (aref w (+ i n) (+ j n)) (- (conjugate (aref transmission j i))))))
          ;; Parts below 1e-120 are set to zero, so that checking W's
          ;; unitarity multiplies no two of them into the subnormal range.
          (dotimes (i (* 2 n))
            (dotimes (j (* 2 n))
              (let ((z (aref w i j)))
                (flet ((flush (x) (if (< (abs x) 1d-120) (float-sign x 0d0) x)))
                  (setf (aref w i j) (complex (flush (realpart z)) (flush (imagpart z))))))))
          (ensure-unitary w :operator operator))))))

(defun loss-dilation (transmission)
  "The 2M x 2M unitary dilation of the M x M transmission matrix
TRANSMISSION, whose singular values must be at most 1 (within
*UNITARITY-TOLERANCE*): [[T, sqrt(I - T T+)], [sqrt(I - T+ T), -T+]]
(P. R. Halmos, 1950).  Modes M to 2M-1 are where the lost photons go."
  (check-transmission-matrix 'loss-dilation transmission)
  (dilation 'loss-dilation transmission))

(defun lost-light (dilation modes)
  "The amplitudes from each of the MODES modes to the modes the lost light
goes to: the block sqrt(I - T+ T) of DILATION, below T."
  (let ((v (make-complex-matrix modes modes)))
    (dotimes (i modes v)
      (dotimes (j modes)
        (setf (aref v i j) (aref dilation (+ modes i) j))))))

(defun lossy-output-probability (transmission input output &key gram)
  "The probability of detecting OUTPUT, by number-resolving detection,
when INPUT enters the lossy network TRANSMISSION, exactly: the sum over
the patterns of the lost photons of the probability through
LOSS-DILATION.  OUTPUT holds at most as many photons as INPUT.  GRAM is as
for OUTPUT-PROBABILITY; with it the lost photons are summed over in one
step, whatever their number."
  (check-transmission-matrix 'lossy-output-probability transmission)
  (let* ((photons (check-input 'lossy-output-probability transmission input))
         (modes (length input)))
    (check-input 'lossy-output-probability transmission output 'output)
    (check-gram 'lossy-output-probability gram photons)
    (let ((lost (- photons (reduce #'+ output)))
          (w (dilation 'lossy-output-probability transmission))
          (wide-input (append input (make-list modes :initial-element 0))))
      (cond ((minusp lost) 0d0)
            (gram (cdr (first (interference-distribution transmission (lost-light w modes)
                                                         input (list output) gram))))
            (t (multiple-value-bind (work chunks) (probability-work photons)
                 (reduce #'+ (mapcar-tasks (lambda (environment)
                                             (probability w wide-input (append output environment)))
                                           (patterns-with modes lost) work :inner chunks)
                         :initial-value 0d0)))))))

(defun lossy-output-distribution (transmission input &key gram)
  "Every output pattern of INPUT through the lossy network TRANSMISSION,
with 0 to as many photons as INPUT, with its exact probability, as a
distribution in pattern order: the marginal of the distribution through
LOSS-DILATION on the first M modes."
  (check-transmission-matrix 'lossy-output-distribution transmission)
  (let* ((photons (check-input 'lossy-output-distribution transmission input))
         (modes (length input)))
    (check-gram 'lossy-output-distribution gram photons)
    (let ((w (dilation 'lossy-output-distribution transmission))
          (wide-input (append input (make-list modes :initial-element 0))))
      (if gram
          (interference-distribution transmission (lost-light w modes) input
                                     (output-patterns modes photons :at-most t) gram)
          (merge-entries (mapcar (lambda (e) (cons (subseq (car e) 0 modes) (cdr e)))
                                 (distribution w wide-input (patterns-with (* 2 modes) photons) nil)))))))

(defun check-efficiency (operator value)
  "VALUE, a real from 0 to 1, as a double-float; ARGUMENT-ERROR otherwise."
  (unless (and (realp value) (<= 0 value 1))
    (argument-fail operator 'transmission value "a real from 0 to 1, the probability each photon survives"))
  (coerce value 'double-float))

(defun subsets (n k)
  "Every K-element subset of 0 .. N-1, as an increasing list."
  (cond ((zerop k) (list '()))
        ((< n k) '())
        (t (nconc (mapcar (lambda (s) (append s (list (1- n)))) (subsets (1- n) (1- k)))
                  (subsets (1- n) k)))))

(defun uniform-loss-amplitudes (unitary efficiency)
  "The transmission sqrt(eta) U of the uniform loss EFFICIENCY, eta, before
UNITARY, U, and the amplitudes sqrt(1 - eta) I of the light it loses."
  (let* ((modes (array-dimension unitary 0))
         (transmission (make-complex-matrix modes modes))
         (lost-light (make-complex-matrix modes modes))
         (keep (sqrt efficiency))
         (lose (complex (sqrt (- 1 efficiency)) 0d0)))
    (dotimes (i modes (values transmission lost-light))
      (setf (aref lost-light i i) lose)
      (dotimes (j modes)
        (setf (aref transmission i j) (* keep (aref unitary i j)))))))

(defun uniform-loss-probability (unitary input output efficiency)
  "The uniform-loss shortcut for indistinguishable photons: the sum over
the sets K of surviving photons, as many as OUTPUT holds, of eta^|K| (1 -
eta)^(N - |K|) times the probability of OUTPUT from the photons of K
alone."
  (let* ((photon-modes (modes-of input))
         (n (length photon-modes))
         (k (reduce #'+ output))
         (cache (make-hash-table :test #'equal)))
    (if (> k n)
        0d0
        (* (expt efficiency k) (expt (- 1 efficiency) (- n k))
           (loop for set in (subsets n k)
                 sum (let ((sub-input (make-list (length input) :initial-element 0)))
                       (dolist (photon set) (incf (nth (nth photon photon-modes) sub-input)))
                       (or (gethash sub-input cache)
                           (setf (gethash sub-input cache)
                                 (probability unitary sub-input output))))
                   into total
                 finally (return (+ 0d0 total)))))))

(defun uniform-loss-distribution (unitary input patterns efficiency gram)
  "The distribution over PATTERNS from INPUT through UNITARY with the
uniform loss EFFICIENCY.  With GRAM, photons that share an input mode and
are neither identical nor orthogonal leave a lost photon in a superposition
of their internal states, so the sets of UNIFORM-LOSS-PROBABILITY interfere
and its plain sum is wrong; the loss is then summed over inside
INTERFERENCE-PROBABILITY, which is exact."
  (if gram
      (multiple-value-bind (transmission lost-light) (uniform-loss-amplitudes unitary efficiency)
        (interference-distribution transmission lost-light input patterns gram))
      (mapcar-tasks (lambda (p) (cons p (uniform-loss-probability unitary input p efficiency)))
                    patterns (* +pattern-work+ (ash 1 (min 62 (reduce #'+ input)))))))

(defun uniform-loss-output-probability (unitary input output transmission &key gram)
  "The probability of detecting OUTPUT when INPUT enters the network
UNITARY and every mode transmits each photon with the same probability
TRANSMISSION, a real from 0 to 1: the lossy network sqrt(TRANSMISSION) U,
computed by the uniform-loss shortcut, with each photon lost or kept
independently before UNITARY.  GRAM is as for OUTPUT-PROBABILITY."
  (check-unitary 'uniform-loss-output-probability 'unitary unitary)
  (let ((photons (check-input 'uniform-loss-output-probability unitary input))
        (efficiency (check-efficiency 'uniform-loss-output-probability transmission)))
    (check-input 'uniform-loss-output-probability unitary output 'output)
    (check-gram 'uniform-loss-output-probability gram photons)
    (cdr (first (uniform-loss-distribution unitary input (list output) efficiency gram)))))

(defun uniform-loss-output-distribution (unitary input transmission &key gram)
  "Every output pattern, with 0 to as many photons as INPUT, of INPUT
through UNITARY with uniform loss TRANSMISSION, with its probability, as
a distribution in pattern order (UNIFORM-LOSS-OUTPUT-PROBABILITY)."
  (check-unitary 'uniform-loss-output-distribution 'unitary unitary)
  (let ((photons (check-input 'uniform-loss-output-distribution unitary input))
        (efficiency (check-efficiency 'uniform-loss-output-distribution transmission)))
    (check-gram 'uniform-loss-output-distribution gram photons)
    (uniform-loss-distribution unitary input (output-patterns (length input) photons :at-most t)
                               efficiency gram)))
