;;;; src/sampling.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Boson sampling (notes/BUILD-PLAN.md, M6).
;;;;
;;;; Conventions are the photons layer's: a network on M modes is an M x M
;;;; unitary U with U[o, i] the amplitude from input mode i to output mode
;;;; o, a Fock state or a sample is a list of M photon counts, and the
;;;; photons of an input are numbered in the order of OCCUPIED-MODES.  A
;;;; sampler returns a list of samples, each a fresh list.
;;;;
;;;; The references below were checked in M10 (notes/BUILD-PLAN.md, F10.1);
;;;; docs/sampling.md, Sources, says what was read for each.  Clifford
;;;; and Clifford's algorithm B was read and matches the description
;;;; below.
;;;;
;;;; F6.1  Exact boson sampling: Clifford and Clifford's algorithm B
;;;;       (P. Clifford and R. Clifford, "The classical complexity of boson
;;;;       sampling", arXiv:1706.01260, v1 2017-06-05, v2 2017-10-17; Proc.
;;;;       SODA 2018, 146-155: O(n 2^n + poly(m, n)) time).  For N
;;;;       photons in distinct input modes, let A be the M x N matrix of
;;;;       U's columns for the occupied input modes, in a uniformly random
;;;;       order.  Draw the output modes r_1 .. r_N one at a time: r_k from
;;;;       the weights w_i = |perm A[(r_1 .. r_k-1, i), (1 .. k)]|^2, by
;;;;       Laplace expansion along the last row
;;;;         perm A[(r, i), (1 .. k)] = sum_l A[i, l] c_l,
;;;;         c_l = perm A[(r), (1 .. k) without l].
;;;;       All k minors c_l come from one pass of Ryser's formula over the
;;;;       subsets S of the k columns: the permanent of [B; x] is
;;;;       (-1)^k sum_S (-1)^|S| (sum_{l in S} x_l) prod_i (sum_{l in S}
;;;;       B[i, l]), which is linear in x, so c_l = (-1)^k sum_{S contains
;;;;       l} (-1)^|S| prod_i (sum_{j in S} B[i, j]).  With a Gray code
;;;;       that is O(k 2^k) for step k, and O(N 2^N + M N^2) for a sample.
;;;;       Several photons in one mode (0.5.0) give A equal columns, and the
;;;;       algorithm holds unchanged.  For occupations q of orthonormal
;;;;       modes, k in all, let F(r | q) = |perm A[r, columns of q]|^2 /
;;;;       (k! prod_i q_i!) be the probability of the sequence r of k output
;;;;       modes.  Taking one particle out of that symmetric state leaves
;;;;       the state with occupations q - e_i with probability q_i / k, so
;;;;         sum_{r_k} F(r_1 .. r_k | q)
;;;;           = sum_i (q_i / k) F(r_1 .. r_k-1 | q - e_i).
;;;;       A uniformly random order of the columns puts one of mode i's last
;;;;       with probability q_i / k, so if steps 1 .. k-1 draw from F, then
;;;;       averaged over that last column they draw from the right side; step
;;;;       k multiplies by F(r_1 .. r_k | q) over the left side, the factor
;;;;       1 / (k! prod q_i!) being the same for every r_k.  So by induction
;;;;       r_1 .. r_N has the distribution F.  The paper takes at most one
;;;;       photon a mode; this extension is the library's, and
;;;;       ALGORITHM-B-IS-EXACT in tests/sampling.lisp checks it without
;;;;       drawing a sample.
;;;; F6.2  Lossy and partially distinguishable sampling.  A photon k in
;;;;       input mode i_k with the internal state psi_k is one photon in
;;;;       the mode e_{i_k} (x) psi_k of the larger space of M spatial
;;;;       modes times the internal states, and the network acts there as
;;;;       U (x) I.  With one photon in each input mode these N modes are
;;;;       orthonormal, whatever the Gram matrix S[j, k] = <psi_j | psi_k>,
;;;;       so the input is N photons in N orthonormal modes, and Clifford-
;;;;       Clifford samples it exactly from the N columns
;;;;         A[(j, l), k] = U[j, i_k] psi_k[l]
;;;;       of a unitary on M r modes; the detectors see only the spatial
;;;;       mode j of each row (j, l) drawn.  Internal states with Gram
;;;;       matrix S come from a pivoted Cholesky factorisation S = L L+ of
;;;;       rank r: psi_k[l] = conj(L[k, l]).  The cost is that of N
;;;;       identical photons with M r rows in place of M, so sampling is
;;;;       not bound by *DISTINGUISHABILITY-LIMIT*, which applies only to
;;;;       the :TABLE method.  Treating internal states as further modes is
;;;;       the usual device for partial distinguishability; this library
;;;;       states and tests it rather than citing it.
;;;;       An earlier draft used "label sampling" instead: measure each
;;;;       photon's internal state in a basis, then sample each group of
;;;;       photons with one label on its own.  That is how A. E. Moylett,
;;;;       R. Garcia-Patron, J. J. Renema and P. S. Turner treat the
;;;;       one-parameter model S[j, k] = x + (1 - x) delta_jk ("Classically
;;;;       simulating near-term partially-distinguishable and lossy boson
;;;;       sampling", Quantum Sci. Technol. 5, 015001, 2020;
;;;;       arXiv:1907.00022, v1 only; abstract checked, and their Sec. III
;;;;       read as far as the mixture of Eq. 26, whose weights were not
;;;;       checked), where each photon's private state e_k makes every
;;;;       assignment of labels distinguishable from every other.  With
;;;;       the shared labels of a Cholesky basis, two assignments that
;;;;       differ by a swap give the same output states and interfere, so
;;;;       the groups are not independent; the chi-squared tests rejected
;;;;       that draft for three or more photons.
;;;;       Loss: a transmission matrix T is sampled exactly on its Halmos
;;;;       dilation (LOSS-DILATION, M5), with the M loss modes dropped.
;;;;       Two photons in one input mode sit in one mode of the larger space
;;;;       when their internal states are identical, and in two orthogonal
;;;;       ones when those are orthogonal: F6.1 covers both.  If the states
;;;;       only partly overlap, the columns are neither equal nor
;;;;       orthonormal, and the samplers draw from the exact distribution
;;;;       instead (the :TABLE method) and signal METHOD-SUBSTITUTED.
;;;;
;;;; Underflow.  CLISP has no subnormal doubles and signals
;;;; FLOATING-POINT-UNDERFLOW, as ABCL does, where SBCL returns zero (M5
;;;; met this in CI).  So every real part below +NEGLIGIBLE+ (1e-120) is
;;;; set to zero before it is multiplied: a product of two such parts is
;;;; then zero or at least 1e-240, and no sum of them reaches the
;;;; subnormal range.  Terms of that size change no weight a sample is
;;;; drawn by.

(in-package #:cl-photonic/sampling)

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

(defun check-square-matrix (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a square complex matrix."
  (unless (and (complex-matrix-p value)
               (= (array-dimension value 0) (array-dimension value 1)))
    (argument-fail operator name value "a square complex matrix")))

(defun check-input (operator input modes)
  "Check that INPUT is a Fock state of MODES modes; return its photon count."
  (unless (fock-state-p input)
    (argument-fail operator 'input input "a Fock state (a list of non-negative integers)"))
  (unless (= (length input) modes)
    (error 'dimension-mismatch :operator operator :expected (list modes) :actual (list (length input))))
  (reduce #'+ input))

(defun check-limit (operator photons limit name largest)
  "Signal ARGUMENT-ERROR unless LIMIT, the value of the variable NAME, is an
integer from 0 to LARGEST, and PHOTON-LIMIT-EXCEEDED when PHOTONS is past it."
  (unless (typep limit `(integer 0 ,largest))
    (argument-fail operator name limit (format nil "an integer from 0 to ~D" largest)))
  (when (> photons limit)
    (error 'photon-limit-exceeded :operator operator :photons photons :limit limit)))

(defun sampling-methods ()
  "The methods the samplers offer, as a fresh list: :CLIFFORD-CLIFFORD,
the default, which needs any photons that share an input mode to have
identical or orthogonal internal states, and :TABLE, which draws from the
exact output distribution."
  (list :clifford-clifford :table))

;;; ------------------------------------------------------------------
;;; Arithmetic that cannot underflow (see the header)

(defconstant +negligible+ 1d-120
  "Real parts below this size are set to zero before they are multiplied.")

(declaim (inline flush squared-modulus))
(defun flush (x)
  "The double-float X, or zero when it is smaller than +NEGLIGIBLE+."
  (declare (double-float x))
  (if (< (abs x) +negligible+) 0d0 x))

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

;;; ------------------------------------------------------------------
;;; F6.1  Clifford and Clifford's algorithm B

(deftype part-rows ()
  "The real, or the imaginary, parts of a matrix, row by row."
  '(simple-array double-float (* *)))

(defun shuffled (items uniform)
  "A fresh vector of the elements of the vector ITEMS in a uniformly random
order (Fisher-Yates)."
  (let ((v (copy-seq items)))
    (loop for i from (1- (length v)) downto 1
          do (rotatef (aref v i) (aref v (min i (floor (* (funcall uniform) (1+ i)))))))
    v))

(defun column-parts (unitary input-modes states uniform)
  "The real and imaginary parts, flushed, of the R x N matrix A whose
columns are the photons' modes after UNITARY, in a uniformly random order:
A[(j, l), k] = U[j, i_k] psi_k[l], row j R/M + l, for the photon k in the
input mode i_k (INPUT-MODES, a vector) with the internal state psi_k, a
vector of STATES.  With no STATES every photon has the one internal state
(1), and A is the columns of UNITARY for INPUT-MODES.  Returns the two
arrays and the number of internal states, R/M."
  (let* ((m (array-dimension unitary 0))
         (n (length input-modes))
         (d (if (and states (plusp n)) (length (aref states 0)) 1))
         (order (shuffled (let ((v (make-array n))) (dotimes (k n v) (setf (aref v k) k))) uniform))
         (re (make-array (list (* m d) n) :element-type 'double-float :initial-element 0d0))
         (im (make-array (list (* m d) n) :element-type 'double-float :initial-element 0d0)))
    (dotimes (c n)
      (let* ((k (aref order c))
             (i (aref input-modes k)))
        (dotimes (j m)
          (let ((z (aref unitary j i)))
            (dotimes (l d)
              (let ((xr (realpart z)) (xi (imagpart z)))
                (when states
                  (let ((w (aref (aref states k) l)))
                    (multiply-into xr xi (realpart w) (imagpart w))))
                (setf (aref re (+ (* j d) l) c) (flush xr)
                      (aref im (+ (* j d) l) c) (flush xi))))))))
    (values re im d)))

(defun rows-of (re im rows depth k)
  "The parts of the block A[ROWS, 0 .. K-1], ROWS the first DEPTH rows drawn,
column by column: entry (i, l) at l DEPTH + i of two fresh vectors, so that
the loop over the subsets of the columns reads one line after another."
  (declare (type part-rows re im) (type (simple-array fixnum (*)) rows)
           (type (integer 0 61) depth) (type (integer 1 62) k))
  (let ((block-re (make-parts (* depth k)))
        (block-im (make-parts (* depth k))))
    (dotimes (l k (values block-re block-im))
      (dotimes (i depth)
        (let ((r (aref rows i)))
          (setf (aref block-re (+ (* l depth) i)) (aref re r l)
                (aref block-im (+ (* l depth) i)) (aref im r l)))))))

(defun minors-chunk (block-re block-im k first count minor-re minor-im)
  "Set the first K entries of MINOR-RE and MINOR-IM to the parts of the terms
of the K minors c_l from the subsets whose Gray-code numbers are the COUNT
from FIRST, without the factor (-1)^K (see the header); BLOCK-RE and
BLOCK-IM are ROWS-OF's.  The subset itself is the Gray code."
  (declare (type parts block-re block-im minor-re minor-im) (type (integer 1 62) k)
           (type (unsigned-byte 62) first count) (optimize speed))
  (let* ((depth (1- k))
         (sum-re (make-parts depth))
         (sum-im (make-parts depth))
         (code (gray-code first)))
    (declare (type (integer 0 61) depth) (type parts sum-re sum-im) (type (unsigned-byte 62) code))
    (fill minor-re 0d0 :end k)
    (fill minor-im 0d0 :end k)
    (flet ((add-column (l step)
             (declare (type (integer 0 61) l) (type double-float step))
             (let ((base (* l depth)))
               (dotimes (i depth)
                 (incf (aref sum-re i) (* step (aref block-re (+ base i))))
                 (incf (aref sum-im i) (* step (aref block-im (+ base i)))))))
           (add-term (g)
             (declare (type (unsigned-byte 62) g))
             (let ((pr 1d0) (pq 0d0))
               (declare (type double-float pr pq))
               (dotimes (i depth)
                 (let ((a (flush (aref sum-re i))) (b (flush (aref sum-im i))))
                   (psetf pr (flush (- (* pr a) (* pq b)))
                          pq (flush (+ (* pr b) (* pq a))))))
               ;; the subset has as many columns as G has set bits, modulo 2
               (when (oddp g)
                 (setf pr (- pr) pq (- pq)))
               (dotimes (l k)
                 (when (logbitp l code)
                   (incf (aref minor-re l) pr)
                   (incf (aref minor-im l) pq))))))
      (declare (inline add-term))
      (dotimes (l k)
        (when (logbitp l code) (add-column l 1d0)))
      (add-term first)
      (loop for g of-type (unsigned-byte 62) from (1+ first) below (+ first count)
            do (let ((l (lowest-bit g)))
                 (declare (type (integer 0 61) l))
                 (setf code (logxor code (the (unsigned-byte 62) (ash 1 l))))
                 (add-column l (if (logbitp l code) 1d0 -1d0))
                 (add-term g))))))

(defun minors-chunks (k)
  "The chunks of the sum over the subsets of K columns."
  (max 1 (floor (ash 1 (min k 62)) +chunk-terms+)))

(defconstant +subset-work+ 5
  "The steps (src/tasks.lisp) one subset takes for each of its columns.")

(defun column-deleted-minors (re im rows k minor-re minor-im)
  "Set MINOR-RE and MINOR-IM [l], for l below K, to the parts of the
permanent of A[ROWS, (0 .. K-1) without l], where ROWS holds the first
K-1 rows drawn: one Gray-code pass of Ryser's formula over the subsets of
the K columns (see the header), in
chunks of +CHUNK-TERMS+ subsets."
  (declare (type part-rows re im) (type (simple-array fixnum (*)) rows) (type (integer 1 62) k)
           (type parts minor-re minor-im))
  (multiple-value-bind (block-re block-im) (rows-of re im rows (1- k) k)
    (labels ((add (re im right-re right-im)
               (declare (type parts re im right-re right-im))
               (dotimes (l k)
                 (incf (aref re l) (aref right-re l))
                 (incf (aref im l) (aref right-im l))))
             (walk (low high re im)
               ;; the chunks' sums, added along the tree of SUM-CHUNKS
               (if (= 1 (- high low))
                   (minors-chunk block-re block-im k (* low +chunk-terms+) (min +chunk-terms+ (ash 1 k)) re im)
                   (let ((middle (ash (+ low high) -1))
                         (right-re (make-parts k))
                         (right-im (make-parts k)))
                     (walk low middle re im)
                     (walk middle high right-re right-im)
                     (add re im right-re right-im)))))
      (let ((chunks (minors-chunks k)))
        (if (spread-p chunks (* +subset-work+ k +chunk-terms+))
            (let ((sum (fold-tasks (lambda (low high)
                                     (let ((re (make-parts k)) (im (make-parts k)))
                                       (walk low high re im)
                                       (cons re im)))
                                   (lambda (left right)
                                     (add (car left) (cdr left) (car right) (cdr right))
                                     left)
                                   chunks)))
              (replace minor-re (the parts (car sum)))
              (replace minor-im (the parts (cdr sum))))
            (walk 0 chunks minor-re minor-im)))))
  (when (oddp k)
    (dotimes (l k)
      (setf (aref minor-re l) (- (aref minor-re l))
            (aref minor-im l) (- (aref minor-im l))))))

(defun outcome-weights (re im k minor-re minor-im weights)
  "Set WEIGHTS [i], for every row i of RE and IM, to the squared modulus of
the sum over l below K of A[i, l] times minor l."
  (declare (type part-rows re im) (type (integer 1 62) k) (type parts minor-re minor-im weights)
           (optimize speed))
  (dotimes (i (length weights))
    (let ((zr 0d0) (zi 0d0))
      (declare (type double-float zr zi))
      (dotimes (l k)
        (let ((pr (aref re i l)) (pq (aref im i l)))
          (multiply-into pr pq (aref minor-re l) (aref minor-im l))
          (incf zr pr)
          (incf zi pq)))
      (setf (aref weights i) (squared-modulus zr zi)))))

(defun clifford-clifford (re im uniform)
  "One sample of the rows of the R x N matrix A, with orthonormal columns,
whose parts are RE and IM: the rows r_1 .. r_N, as a list, drawn by
Clifford and Clifford's algorithm B.  The columns are taken in the order
given, so the caller shuffles them."
  (let* ((r (array-dimension re 0))
         (n (array-dimension re 1))
         (rows (make-array n :element-type 'fixnum :initial-element 0))
         (minor-re (make-parts n))
         (minor-im (make-parts n))
         (weights (make-parts r)))
    (loop for k from 1 to n
          do (column-deleted-minors re im rows k minor-re minor-im)
             (outcome-weights re im k minor-re minor-im weights)
             (setf (aref rows (1- k)) (draw-index weights uniform)))
    (coerce rows 'list)))

;;; ------------------------------------------------------------------
;;; F6.2  Internal states from a Gram matrix

(defun internal-states (operator gram photons)
  "Check that GRAM is a Gram matrix of PHOTONS photons, and return internal
states with that Gram matrix: a vector of PHOTONS vectors of complex
double-floats, psi_k[l] = conj(L[k, l]) for a pivoted Cholesky
factorisation GRAM = L L+ of rank r, so each holds r components and
<psi_j | psi_k> = GRAM[j, k].  ARGUMENT-ERROR unless GRAM is square,
Hermitian, with ones on its diagonal and positive semidefinite, each
within *UNITARITY-TOLERANCE*; DIMENSION-MISMATCH when it has the wrong
size."
  (check-square-matrix operator 'gram gram)
  (unless (= (array-dimension gram 0) photons)
    (error 'dimension-mismatch :operator operator
                               :expected (list photons photons) :actual (array-dimensions gram)))
  (let ((tolerance *unitarity-tolerance*)
        (n photons))
    (dotimes (i n)
      (unless (<= (abs (- (aref gram i i) 1)) tolerance)
        (argument-fail operator 'gram gram "a Gram matrix, with ones on its diagonal"))
      (dotimes (j i)
        (unless (<= (abs (- (aref gram i j) (conjugate (aref gram j i)))) tolerance)
          (argument-fail operator 'gram gram "a Gram matrix, which is Hermitian"))))
    ;; Outer-product Cholesky with diagonal pivoting on the residual R.
    (let ((r-re (make-array (list n n) :element-type 'double-float :initial-element 0d0))
          (r-im (make-array (list n n) :element-type 'double-float :initial-element 0d0))
          (columns '()))
      (dotimes (i n)
        (dotimes (j n)
          (setf (aref r-re i j) (flush (realpart (aref gram i j)))
                (aref r-im i j) (flush (imagpart (aref gram i j))))))
      (loop repeat n
            do (let ((p 0))
                 (dotimes (i n)
                   (when (> (aref r-re i i) (aref r-re p p)) (setf p i)))
                 (let ((d (aref r-re p p)))
                   (when (<= d tolerance) (loop-finish))
                   (let ((root (sqrt d))
                         (c-re (make-array n :element-type 'double-float))
                         (c-im (make-array n :element-type 'double-float)))
                     (dotimes (i n)
                       (setf (aref c-re i) (flush (/ (aref r-re i p) root))
                             (aref c-im i) (flush (/ (aref r-im i p) root))))
                     (dotimes (i n)
                       (dotimes (j n)
                         ;; R[i, j] -= c[i] conj(c[j])
                         (let ((xr (aref c-re i)) (xi (aref c-im i)))
                           (multiply-into xr xi (aref c-re j) (- (aref c-im j)))
                           (setf (aref r-re i j) (flush (- (aref r-re i j) xr))
                                 (aref r-im i j) (flush (- (aref r-im i j) xi))))))
                     (push (cons c-re c-im) columns)))))
      ;; What is left must vanish: a negative or unexplained residual means
      ;; GRAM is not positive semidefinite.
      (dotimes (i n)
        (dotimes (j n)
          (unless (<= (sqrt (squared-modulus (aref r-re i j) (aref r-im i j))) (* 2 tolerance))
            (argument-fail operator 'gram gram "a Gram matrix, which is positive semidefinite"))))
      (let ((columns (coerce (nreverse columns) 'vector))
            (states (make-array n)))
        (dotimes (k n states)
          (setf (aref states k)
                (map 'vector (lambda (c) (complex (aref (car c) k) (- (aref (cdr c) k)))) columns)))))))

;;; ------------------------------------------------------------------
;;; Samplers

(defconstant +overlap-tolerance+ 1d-12
  "How far from 0 or 1 the overlap of two internal states may be and still
count as that of orthogonal or identical states.")

(defun photon-modes (input)
  "The input mode of each photon of the Fock state INPUT, as a vector: modes
in increasing order, each as often as it has photons."
  (coerce (loop for n in input
                for i from 0
                nconc (make-list n :initial-element i))
          'vector))

(defun orthonormal-modes-p (input-modes gram)
  "True when photons in INPUT-MODES, as PHOTON-MODES gives them, whose internal
states have the Gram matrix GRAM (NIL when they are all identical) occupy
orthonormal modes: any two in one input mode are in identical or in
orthogonal internal states, within +OVERLAP-TOLERANCE+."
  (or (null gram)
      (loop for k from 0 below (length input-modes)
            always (loop for j from (1- k) downto 0
                         while (= (aref input-modes j) (aref input-modes k))
                         always (let ((overlap (sqrt (squared-modulus (realpart (aref gram j k))
                                                                      (imagpart (aref gram j k))))))
                                  (or (<= overlap +overlap-tolerance+)
                                      (<= (- 1 overlap) +overlap-tolerance+)))))))

(defun table-sampler (distribution)
  "A function that draws a pattern from DISTRIBUTION with the uniform source it
is given."
  (let ((patterns (map 'vector #'car distribution))
        (weights (map 'vector (lambda (e) (coerce (cdr e) 'double-float)) distribution)))
    (lambda (uniform) (copy-list (aref patterns (draw-index weights uniform))))))

(defun clifford-clifford-sample (unitary input-modes states uniform modes)
  "One pattern of MODES modes: the photons in INPUT-MODES with the internal
STATES (or none) through UNITARY by CLIFFORD-CLIFFORD, each counted in its
output mode if that is below MODES."
  (multiple-value-bind (re im d) (column-parts unitary input-modes states uniform)
    (let ((pattern (make-list modes :initial-element 0)))
      (dolist (row (clifford-clifford re im uniform) pattern)
        (let ((mode (floor row d)))
          (when (< mode modes)
            (incf (nth mode pattern))))))))

(defun sample-work (photons)
  "About how many steps (src/tasks.lisp) one sample of PHOTONS photons takes:
the steps of the algorithm double, so their sum is twice the last."
  (* 2 +subset-work+ photons (ash 1 (min photons 62))))

(defun samples (operator unitary input count gram method random-state uniform table modes)
  "The common part of BOSON-SAMPLES and LOSSY-BOSON-SAMPLES: COUNT samples
of INPUT through UNITARY, each cut to its first MODES modes, by METHOD.
TABLE is a function of no arguments that returns the exact distribution,
for the :TABLE method."
  (let ((photons (check-input operator input (array-dimension unitary 0))))
    (unless (typep count `(integer 0 (,array-dimension-limit)))
      (argument-fail operator 'count count
                     (format nil "a non-negative integer below ~D" array-dimension-limit)))
    (unless (member method (sampling-methods))
      (argument-fail operator 'method method "one of :CLIFFORD-CLIFFORD or :TABLE"))
    (check-limit operator photons *photon-limit* '*photon-limit* 62)
    (let ((states (and gram (internal-states operator gram photons)))
          (input-modes (photon-modes input)))
      (multiple-value-bind (source any-order) (sample-sources operator random-state uniform)
        (when (and (eq method :clifford-clifford) (not (orthonormal-modes-p input-modes gram)))
          (warn 'method-substituted
                :operator operator :requested :clifford-clifford :used :table
                :reason "Clifford-Clifford sampling needs photons that share an input mode to have identical or orthogonal internal states")
          (setf method :table))
        (when (and gram (eq method :table))
          (check-limit operator photons *distinguishability-limit* '*distinguishability-limit* 20))
        (if (eq method :table)
            (let ((draw (table-sampler (funcall table))))
              (loop for i below count collect (funcall draw (funcall source i))))
            (list-tasks (lambda (i)
                          (clifford-clifford-sample unitary input-modes states (funcall source i) modes))
                        count (sample-work photons)
                        :inner (minors-chunks photons) :in-order (not any-order)))))))

(defun boson-samples (unitary input count &key gram (method :clifford-clifford)
                                                (random-state *random-state*) uniform)
  "COUNT samples, as a fresh list of output patterns, of the Fock state
INPUT through the network UNITARY, with number-resolving detection.

METHOD :CLIFFORD-CLIFFORD (the default) is Clifford and Clifford's exact
algorithm, about N 2^N steps a sample for N photons.  An input mode may hold
several photons, in identical or in orthogonal internal states; if two in
one mode partly overlap, the sampler signals METHOD-SUBSTITUTED and uses
:TABLE.  METHOD :TABLE computes the exact OUTPUT-DISTRIBUTION once and draws
from it, which costs a probability for every output pattern.

GRAM, the Gram matrix of the photons' internal states as for
OUTPUT-PROBABILITY, makes them partially distinguishable: each photon is
treated as photons in further modes, one for each of their internal
states, and sampled by Clifford and Clifford's algorithm all the same.
That is exact, and not bound by *DISTINGUISHABILITY-LIMIT*, which applies
only to :TABLE.

Uniform numbers come from UNIFORM, a function of no arguments returning
reals in [0, 1), when given, and otherwise from RANDOM-STATE, a random state
or a random stream (MAKE-RANDOM-STREAM); with a stream, each sample has a
SUBSTREAM of its own, so sample i depends on the stream and on i alone.
Signals PHOTON-LIMIT-EXCEEDED past *PHOTON-LIMIT* photons."
  (check-square-matrix 'boson-samples 'unitary unitary)
  (ensure-unitary unitary :operator 'boson-samples)
  (samples 'boson-samples unitary input count gram method random-state uniform
           (lambda () (output-distribution unitary input :gram gram))
           (array-dimension unitary 0)))

(defun lossy-boson-samples (transmission input count &key gram (method :clifford-clifford)
                                                       (random-state *random-state*) uniform)
  "COUNT samples, as a fresh list of output patterns, of the Fock state
INPUT through the lossy network TRANSMISSION, a square matrix with
singular values at most 1 (within *UNITARITY-TOLERANCE*): the samples of
INPUT through its LOSS-DILATION on twice as many modes, with the loss
modes dropped, so a sample holds at most as many photons as INPUT.  The
keywords are as for BOSON-SAMPLES; :TABLE draws from
LOSSY-OUTPUT-DISTRIBUTION."
  (check-square-matrix 'lossy-boson-samples 'transmission transmission)
  (let* ((modes (array-dimension transmission 0))
         (wide (and (fock-state-p input) (= (length input) modes)
                    (append input (make-list modes :initial-element 0)))))
    (check-input 'lossy-boson-samples input modes)
    (let ((dilation (handler-case (loss-dilation transmission)
                      (argument-error (c)
                        (argument-fail 'lossy-boson-samples 'transmission transmission
                                       (argument-error-expected c))))))
      (samples 'lossy-boson-samples dilation wide count gram method random-state uniform
               (lambda () (lossy-output-distribution transmission input :gram gram))
               modes))))

;;; ------------------------------------------------------------------
;;; Frequencies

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

(defun sample-distribution (samples)
  "The empirical distribution of SAMPLES, a list of output patterns of one
length: each pattern that occurs, with the fraction of the samples that
are that pattern as a double-float, in pattern order, as a fresh list.
NIL for no samples."
  (unless (and (proper-list-p samples)
               (every #'fock-state-p samples)
               (every (lambda (s) (= (length s) (length (first samples)))) samples))
    (argument-fail 'sample-distribution 'samples samples
                   "a list of output patterns (Fock states) of one length"))
  (let ((table (make-hash-table :test #'equal))
        (total (length samples))
        (entries '()))
    (dolist (s samples)
      (incf (gethash s table 0)))
    (maphash (lambda (p n) (push (cons (copy-list p) (/ (coerce n 'double-float) total)) entries)) table)
    (sort entries #'pattern< :key #'car)))
