;;;; src/reports.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Experiments and reports (notes/BUILD-PLAN.md, M9).
;;;;
;;;; F9.1  Ready-made experiments: a Hong-Ou-Mandel dip on any 2 x 2
;;;;       matrix, such as a processor cell's; multi-photon interference
;;;;       across a unitary programmed on a processor, against the ideal
;;;;       unitary and distinguishable photons; and continuous-time quantum
;;;;       walks on a graph, ideal or programmed on a processor.
;;;; F9.2  Reports: every experiment returns a report, and so do the
;;;;       functions that turn a probability table, a list of samples or
;;;;       sample records, a fidelity and a phase setting into one.  A
;;;;       report is plain data: a list that starts with a keyword naming
;;;;       its kind, holding only lists, reals, strings, keywords, T and NIL.
;;;;       A complex number appears as the list (real imaginary).  Reports
;;;;       are written and read as s-expressions, so they can be saved,
;;;;       compared and plotted elsewhere.

(in-package #:cl-photonic/reports)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted
or circular list."
  (and (listp object) (handler-case (list-length object) (type-error () nil)) t))

(defmacro as-operator ((operator) &body body)
  "Run BODY with the ARGUMENT-ERROR, DIMENSION-MISMATCH, NOT-UNITARY and
PHOTON-LIMIT-EXCEEDED errors of the layers below signalled again as
OPERATOR's, with the same details."
  (let ((op (gensym "OPERATOR")))
    `(let ((,op ,operator))
       (handler-case (progn ,@body)
         (argument-error (c)
           (argument-fail ,op (argument-error-name c) (argument-error-value c)
                          (argument-error-expected c)))
         (dimension-mismatch (c)
           (error 'dimension-mismatch :operator ,op :expected (dimension-mismatch-expected c)
                                      :actual (dimension-mismatch-actual c)))
         (not-unitary (c)
           (error 'not-unitary :operator ,op :deviation (not-unitary-deviation c)
                               :tolerance (not-unitary-tolerance c)))
         (photon-limit-exceeded (c)
           (error 'photon-limit-exceeded :operator ,op :photons (photon-limit-exceeded-photons c)
                                         :limit (photon-limit-exceeded-limit c)))))))

(defun check-processor (operator processor)
  "Signal ARGUMENT-ERROR unless PROCESSOR is a processor of the hardware layer."
  (unless (processor-p processor)
    (argument-fail operator 'processor processor "a processor of the hardware layer")))

(defun check-real (operator name value low high expected)
  "Signal ARGUMENT-ERROR unless VALUE is a real from LOW to HIGH."
  (unless (and (realp value) (<= low value high))
    (argument-fail operator name value expected)))

;;; ------------------------------------------------------------------
;;; Plain data

(defun plain-real (x)
  "X as plain data: an integer as it is, any other real as a double-float."
  (if (integerp x) x (coerce x 'double-float)))

(defun plain-matrix (matrix)
  "The complex matrix MATRIX as plain data: a list of rows, each a list of
(real imaginary) entries."
  (loop for i below (array-dimension matrix 0)
        collect (loop for j below (array-dimension matrix 1)
                      collect (let ((z (aref matrix i j)))
                                (list (plain-real (realpart z)) (plain-real (imagpart z)))))))

(defun plain-reals (sequence)
  "The reals of SEQUENCE as a fresh list of plain reals."
  (map 'list #'plain-real sequence))

(defun plain-table (distribution)
  "DISTRIBUTION, a list of (pattern . probability), as plain data: a list
of (pattern probability)."
  (mapcar (lambda (e) (list (copy-list (car e)) (plain-real (cdr e)))) distribution))

(defun probability-of (pattern distribution)
  "The probability DISTRIBUTION gives PATTERN, 0 when it has none."
  (let ((e (assoc pattern distribution :test #'equal)))
    (if e (cdr e) 0d0)))

(defun total-variation (p q)
  "The total variation distance between the distributions P and Q: half
the sum of the differences of their probabilities, over every pattern
either gives."
  (/ (+ (loop for (pattern . x) in p sum (abs (- x (probability-of pattern q))))
        (loop for (pattern . y) in q unless (assoc pattern p :test #'equal) sum (abs y)))
     2))

(defun full-count-postselected (distribution photons)
  "DISTRIBUTION restricted to the patterns of PHOTONS photons, renormalised,
and the probability of those patterns.  The distribution is NIL when that
probability is 0."
  (let* ((kept (remove-if-not (lambda (e) (= (reduce #'+ (car e)) photons)) distribution))
         (survival (reduce #'+ kept :key #'cdr)))
    (values (when (plusp survival)
              (mapcar (lambda (e) (cons (car e) (/ (cdr e) survival))) kept))
            survival)))

;;; ------------------------------------------------------------------
;;; F9.1  The Hong-Ou-Mandel dip

(defun default-delays (coherence-time)
  "25 delays from -3 to 3 coherence times."
  (loop for k from -12 to 12 collect (* k (/ coherence-time 4))))

(defun delay-overlap (delay coherence-time overlap)
  "The overlap of the two photons' internal states at DELAY: OVERLAP times
exp(-(DELAY / COHERENCE-TIME)^2 / 2), as a double-float; 0 below 1e-60."
  (let ((overlap (coerce overlap 'double-float)))
    (if (or (< overlap 1d-60) (> (abs delay) (* 16 coherence-time)))
        0d0
        (let* ((r (/ (coerce delay 'double-float) coherence-time))
               (gauss (if (< (abs r) 1d-100) 1d0 (exp (- (/ (* r r) 2))))))
          (if (< gauss (/ 1d-60 overlap)) 0d0 (* overlap gauss))))))

(defun flushed-part (x)
  "X, a real, as a double-float, or 0 when it is below 1e-75 in size, so
that a product of two such parts is 0 or at least 1e-150."
  (if (< (abs x) 1d-75) 0d0 (coerce x 'double-float)))

(defun flushed (z)
  "The complex number Z with each part flushed as by FLUSHED-PART."
  (complex (flushed-part (realpart z)) (flushed-part (imagpart z))))

(defun entries-of (matrix)
  "The entries of the 2 x 2 MATRIX as a vector in row-major order."
  (vector (aref matrix 0 0) (aref matrix 0 1) (aref matrix 1 0) (aref matrix 1 1)))

(defun contraction-p (matrix)
  "True when the 2 x 2 complex MATRIX is a contraction, its largest
singular value at most 1 within *UNITARITY-TOLERANCE*."
  (let ((limit (+ 1d0 *unitarity-tolerance*)))
    (and (every (lambda (z) (and (<= (abs (realpart z)) limit) (<= (abs (imagpart z)) limit)))
                (entries-of matrix))
         (let* ((m (map 'vector #'flushed (entries-of matrix)))
                (h00 (+ (norm2 (aref m 0)) (norm2 (aref m 2))))
                (h11 (+ (norm2 (aref m 1)) (norm2 (aref m 3))))
                (h01 (flushed (+ (* (conjugate (aref m 0)) (aref m 1)) (* (conjugate (aref m 2)) (aref m 3)))))
                (half-gap (/ (- h00 h11) 2)))
           ;; The largest eigenvalue of M+ M, (h00 + h11) / 2 + sqrt(((h00 - h11) / 2)^2 + |h01|^2).
           (<= (+ (/ (+ h00 h11) 2) (sqrt (+ (* half-gap half-gap) (norm2 h01))))
               (+ 1d0 (* 2 *unitarity-tolerance*)))))))

(defun norm2 (z)
  "|Z|^2 for a complex Z whose parts are flushed as by FLUSHED-PART."
  (+ (* (realpart z) (realpart z)) (* (imagpart z) (imagpart z))))

(defun hom-terms (matrix)
  "For one photon in each input of the 2 x 2 MATRIX, with a = M00 M11 and
b = M01 M10, the parts of the coincidence probability |a|^2 + |b|^2 + 2
Re(a conj(b)) g^2 at overlap g, from the permanent of M: the direct part
|a|^2 + |b|^2 and the interfering part 2 Re(a conj(b)).  Parts below 1e-75 are
flushed first, changing the probability by less than 1e-70."
  (let* ((m (map 'vector #'flushed (entries-of matrix)))
         (a (flushed (* (aref m 0) (aref m 3))))
         (b (flushed (* (aref m 1) (aref m 2)))))
    (values (+ (norm2 a) (norm2 b))
            (* 2 (+ (* (realpart a) (realpart b)) (* (imagpart a) (imagpart b)))))))

(defun hom-dip (matrix &key (delays nil delays-p) (coherence-time 1) (overlap 1))
  "The Hong-Ou-Mandel dip of MATRIX, a 2 x 2 complex matrix (a unitary,
such as CELL-TRANSFER-MATRIX of a processor cell or a mesh cell's
CELL-MATRIX, or a lossy contraction): one photon enters each input, and
the report gives the probability of one photon at each output for each
delay of DELAYS (reals; by default 25 from -3 to 3 coherence times).  The
photons' internal states overlap by OVERLAP (a real from 0 to 1, the
photons layer's sense) at zero delay, falling as exp(-(delay /
COHERENCE-TIME)^2 / 2), a Gaussian; an overlap below 1e-60 counts as 0.
The coincidence probability is computed in closed form from the permanent
weighted by the Gram matrix, |a|^2 + |b|^2 + 2 Re(a b*) g^2 with a = M00
M11, b = M01 M10 and g the overlap; parts of a and b below 1e-75 count
as 0, so that nothing underflows.  The visibility is (P_d - P_0) / P_d, P_d the coincidence probability of
distinguishable photons and P_0 that at zero delay, or NIL when P_d is 0.
On a lossless, balanced matrix it is OVERLAP^2.  Returns the report
(:HOM-DIP :MATRIX rows :COHERENCE-TIME tau :OVERLAP o
:DISTINGUISHABLE-COINCIDENCE P_d :COINCIDENCE P_0 :VISIBILITY V :POINTS
((delay P) ...))."
  (unless (and (complex-matrix-p matrix) (equal (array-dimensions matrix) '(2 2)))
    (argument-fail 'hom-dip 'matrix matrix "a 2 x 2 complex matrix"))
  (unless (contraction-p matrix)
    (argument-fail 'hom-dip 'matrix matrix "a 2 x 2 unitary or lossy contraction: singular values at most 1"))
  (unless (and (realp coherence-time) (< 0 coherence-time 1d100))
    (argument-fail 'hom-dip 'coherence-time coherence-time "a positive real below 1e100"))
  (check-real 'hom-dip 'overlap overlap 0 1 "a real from 0 to 1")
  (let ((delays (if delays-p delays (default-delays coherence-time))))
    (unless (and (proper-list-p delays) (every (lambda (d) (and (realp d) (<= (abs d) 1d100))) delays))
      (argument-fail 'hom-dip 'delays delays "a list of reals of magnitude at most 1e100"))
    (multiple-value-bind (direct interfering) (hom-terms matrix)
     (flet ((coincidence (g)
              ;; At least (|a| - |b|)^2, so a negative value is rounding.
              (max 0d0 (+ direct (if (zerop g) 0d0 (* interfering g g))))))
      (let* ((distinguishable (coincidence 0))
             (dip (coincidence (delay-overlap 0 coherence-time overlap))))
        (list :hom-dip
              :matrix (plain-matrix matrix)
              :coherence-time (plain-real coherence-time)
              :overlap (plain-real overlap)
              :distinguishable-coincidence distinguishable
              :coincidence dip
              :visibility (when (plusp distinguishable) (/ (- distinguishable dip) distinguishable))
              :points (mapcar (lambda (d) (list (plain-real d)
                                                (coincidence (delay-overlap d coherence-time overlap))))
                              delays)))))))

;;; ------------------------------------------------------------------
;;; F9.1  Multi-photon interference across a programmed unitary

(defun interference-experiment (processor target input &key gram (iterations 20))
  "Multi-photon interference of the Fock state INPUT across the unitary
TARGET programmed on PROCESSOR by PROGRAM-UNITARY with ITERATIONS steps.
GRAM, the Gram matrix of the photons' internal states, applies to the
ideal and the programmed runs.  The programmed distribution is the
processor's, loss included, postselected on every photon arriving, as a
coincidence measurement keeps; its survival is the probability of that.
Returns the report (:INTERFERENCE :INPUT state :MODES n :DRIVES drives
:PROGRAMMING-DISTANCE d :SURVIVAL s :TOTAL-VARIATION tv
:DISTINGUISHABLE-TOTAL-VARIATION tvd :PATTERNS ((pattern ideal programmed
distinguishable) ...)): TV is the total variation distance of the
programmed distribution from the ideal one (NIL when nothing survives),
TVD that of distinguishable photons through TARGET, the size of the
interference."
  (check-processor 'interference-experiment processor)
  (multiple-value-bind (drives distance)
      (as-operator ('interference-experiment) (program-unitary processor target :iterations iterations))
    (as-operator ('interference-experiment)
      (let* ((ideal (output-distribution target input :gram gram))
             (photons (photon-count input))
             (distinguishable (output-distribution target input
                                                   :gram (when (> photons 1) (identity-matrix photons))))
             (lossy (lossy-output-distribution (transfer-matrix processor drives) input :gram gram)))
        (multiple-value-bind (programmed survival) (full-count-postselected lossy photons)
          (list :interference
                :input (copy-list input)
                :modes (processor-modes processor)
                :drives (plain-reals drives)
                :programming-distance distance
                :survival survival
                :total-variation (when programmed (total-variation programmed ideal))
                :distinguishable-total-variation (total-variation distinguishable ideal)
                :patterns (mapcar (lambda (e)
                                    (list (copy-list (car e)) (cdr e)
                                          (when programmed (probability-of (car e) programmed))
                                          (probability-of (car e) distinguishable)))
                                  ideal)))))))

;;; ------------------------------------------------------------------
;;; F9.1  Continuous-time quantum walks

(defun line-graph (modes)
  "The adjacency matrix of the line of MODES sites, 2 or more: a list of
rows, 1 between neighbours and 0 elsewhere."
  (unless (and (integerp modes) (<= 2 modes 1000))
    (argument-fail 'line-graph 'modes modes "an integer from 2 to 1000"))
  (loop for i below modes
        collect (loop for j below modes collect (if (= (abs (- i j)) 1) 1 0))))

(defun cycle-graph (modes)
  "The adjacency matrix of the cycle of MODES sites, 3 or more: a list of
rows, 1 between neighbours (the last site neighbouring the first) and 0
elsewhere."
  (unless (and (integerp modes) (<= 3 modes 1000))
    (argument-fail 'cycle-graph 'modes modes "an integer from 3 to 1000"))
  (loop for i below modes
        collect (loop for j below modes
                      collect (if (member (mod (- i j) modes) (list 1 (1- modes))) 1 0))))

(defun symmetric-p (a)
  "True when the square array A equals its transpose."
  (let ((n (array-dimension a 0)))
    (loop for i below n always (loop for j below i always (= (aref a i j) (aref a j i))))))

(defun graph-matrix (operator graph)
  "GRAPH, a list of rows or a two-dimensional array of reals from -1000 to
1000, square, symmetric and of at least one site, as a fresh array of
double-floats; entries below 1e-150 become 0."
  (let* ((rows (cond ((and (arrayp graph) (= (array-rank graph) 2)
                           (= (array-dimension graph 0) (array-dimension graph 1)))
                      (loop for i below (array-dimension graph 0)
                            collect (loop for j below (array-dimension graph 1) collect (aref graph i j))))
                     ((and (proper-list-p graph) (every #'proper-list-p graph)) graph)))
         (n (length rows))
         (a (when (and rows (every (lambda (row) (= (length row) n)) rows)
                       (every (lambda (row) (every (lambda (x) (and (realp x) (<= -1000 x 1000))) row)) rows))
              (make-array (list n n) :element-type 'double-float))))
    (when a
      (loop for i from 0 for row in rows
            do (loop for j from 0 for x in row
                     do (setf (aref a i j) (if (< (abs x) 1d-150) 0d0 (coerce x 'double-float))))))
    (unless (and a (symmetric-p a))
      (argument-fail operator 'graph graph
                     "a symmetric adjacency matrix of reals from -1000 to 1000, a list of rows or an array"))
    a))

(defun tiny-p (x)
  "True when the double-float X is below 1e-150 in magnitude."
  (< (abs x) 1d-150))

(defun symmetric-eigensystem (a)
  "The eigenvalues and eigenvectors of the real symmetric matrix A, a
fresh copy of which the cyclic Jacobi method diagonalises: a vector of
eigenvalues and a matrix whose column k is the eigenvector of eigenvalue
k.  Entries below 1e-150 are set to 0 as they arise, so no rotation
reaches the subnormal range."
  (let* ((n (array-dimension a 0))
         (a (let ((c (make-array (list n n) :element-type 'double-float)))
              (dotimes (i n c) (dotimes (j n) (setf (aref c i j) (aref a i j))))))
         (v (make-array (list n n) :element-type 'double-float :initial-element 0d0)))
    (dotimes (i n) (setf (aref v i i) 1d0))
    (flet ((clean (m i j) (when (tiny-p (aref m i j)) (setf (aref m i j) 0d0))))
      (loop repeat 100
            for scale = (loop for i below n maximize (loop for j below n sum (abs (aref a i j))))
            while (loop for p below n
                        thereis (loop for q from (1+ p) below n
                                      thereis (> (abs (aref a p q)) (* 1d-17 scale))))
            do (dotimes (p n)
                 (loop for q from (1+ p) below n
                       for apq = (aref a p q)
                       unless (or (zerop apq) (<= (abs apq) (* 1d-17 scale)))
                         ;; |APQ| is above 1e-17 of the scale, so |THETA| is below
                         ;; 5e16 and THETA^2 cannot overflow.
                         do (let* ((theta (/ (- (aref a q q) (aref a p p)) (* 2 apq)))
                                   (tn (/ (float-sign theta 1d0) (+ (abs theta) (sqrt (1+ (* theta theta))))))
                                   (c (/ 1 (sqrt (1+ (* tn tn)))))
                                   (s (* tn c)))
                              ;; A <- J^T A J and V <- V J, J the rotation in the (p, q) plane.
                              (dotimes (k n)
                                (let ((akp (aref a k p)) (akq (aref a k q)))
                                  (setf (aref a k p) (- (* c akp) (* s akq))
                                        (aref a k q) (+ (* s akp) (* c akq)))))
                              (dotimes (k n)
                                (let ((apk (aref a p k)) (aqk (aref a q k)))
                                  (setf (aref a p k) (- (* c apk) (* s aqk))
                                        (aref a q k) (+ (* s apk) (* c aqk)))))
                              (dotimes (k n)
                                (let ((vkp (aref v k p)) (vkq (aref v k q)))
                                  (setf (aref v k p) (- (* c vkp) (* s vkq))
                                        (aref v k q) (+ (* s vkp) (* c vkq)))))
                              (setf (aref a p q) 0d0 (aref a q p) 0d0)
                              (dotimes (k n)
                                (clean a k p) (clean a k q) (clean a p k) (clean a q k)
                                (clean v k p) (clean v k q)))))))
    (values (let ((eigenvalues (make-array n :element-type 'double-float)))
              (dotimes (i n eigenvalues) (setf (aref eigenvalues i) (aref a i i))))
            v)))

(defun flushed-120 (z)
  "The complex number Z with each part below 1e-120 in size made 0."
  (complex (if (< (abs (realpart z)) 1d-120) 0d0 (realpart z))
           (if (< (abs (imagpart z)) 1d-120) 0d0 (imagpart z))))

(defun walk-unitary (graph time &key (coupling 1))
  "The unitary exp(-i COUPLING TIME A) of the continuous-time quantum walk
on GRAPH, whose adjacency matrix A is a list of rows or an array of reals
from -1000 to 1000, square and symmetric (LINE-GRAPH and CYCLE-GRAPH make
two): the evolution of one photon hopping between waveguides coupled as A
says, at coupling rate COUPLING (a real from -1000 to 1000) for TIME (a
real from -1e6 to 1e6).  Computed from A's eigenvectors by the Jacobi
method, so it is unitary to rounding at any time; a phase of order
COUPLING TIME times A's largest eigenvalue loses that many digits of its
16."
  (let ((a (graph-matrix 'walk-unitary graph)))
    (check-real 'walk-unitary 'time time -1d6 1d6 "a real from -1e6 to 1e6")
    (check-real 'walk-unitary 'coupling coupling -1000 1000 "a real from -1000 to 1000")
    (multiple-value-bind (eigenvalues vectors) (symmetric-eigensystem a)
      (let* ((n (length eigenvalues))
             (rate (* (coerce coupling 'double-float) (coerce time 'double-float)))
             (phases (map 'vector (lambda (l) (flushed-120 (cis (- (* rate l))))) eigenvalues))
             (u (make-complex-matrix n n)))
        (dotimes (j n)
          (dotimes (k n)
            ;; Each weight and phase part is 0 or at least 1e-120, so no
            ;; product or sum below underflows.
            (let ((z #C(0d0 0d0)))
              (dotimes (m n)
                (let ((weight (* (aref vectors j m) (aref vectors k m))))
                  (unless (< (abs weight) 1d-120)
                    (incf z (* weight (aref phases m))))))
              (setf (aref u j k) (flushed-120 z)))))
        (ensure-unitary u :operator 'walk-unitary)))))

(defconstant +point-work+ (ash 1 18)
  "The steps (src/tasks.lisp) one point of a walk is taken to need: programming
a processor, or a table of probabilities.")

(defun quantum-walk (graph input times &key (coupling 1) gram processor (iterations 20))
  "The continuous-time quantum walk of the Fock state INPUT on GRAPH (as
for WALK-UNITARY, at coupling rate COUPLING) at each time of TIMES, a list
of reals, with GRAM the Gram matrix of the photons' internal states.  With
PROCESSOR, a processor of the hardware layer of as many modes as GRAPH
has sites, each time's unitary is also programmed on it (PROGRAM-UNITARY,
ITERATIONS steps) and run with its loss, postselected on every photon
arriving.  Returns the report (:QUANTUM-WALK :GRAPH rows :COUPLING c
:INPUT state :POINTS (point ...)), each point (:TIME t :DISTRIBUTION
((pattern p) ...)) and, with PROCESSOR, also :PROGRAMMING-DISTANCE d
:SURVIVAL s :TOTAL-VARIATION tv (NIL when nothing survives) :PROGRAMMED
((pattern p) ...)."
  (let ((a (graph-matrix 'quantum-walk graph)))
    (unless (and (proper-list-p times) (every (lambda (x) (and (realp x) (<= -1d6 x 1d6))) times))
      (argument-fail 'quantum-walk 'times times "a list of reals from -1e6 to 1e6"))
    (when processor
      (check-processor 'quantum-walk processor)
      (unless (= (processor-modes processor) (array-dimension a 0))
        (error 'dimension-mismatch :operator 'quantum-walk :expected (array-dimensions a)
                                   :actual (list (processor-modes processor) (processor-modes processor)))))
    (check-real 'quantum-walk 'coupling coupling -1000 1000 "a real from -1000 to 1000")
    (unless (and (fock-state-p input) (= (length input) (array-dimension a 0)))
      (argument-fail 'quantum-walk 'input input
                     (format nil "a Fock state of ~D modes, one per site" (array-dimension a 0))))
    (list :quantum-walk
          :graph (loop for i below (array-dimension a 0)
                       collect (loop for j below (array-dimension a 1) collect (plain-real (aref a i j))))
          :coupling (plain-real coupling)
          :input (copy-list input)
          :points
          (mapcar-tasks
                  (lambda (time)
                    (let* ((u (walk-unitary a time :coupling coupling))
                           (ideal (as-operator ('quantum-walk) (output-distribution u input :gram gram))))
                      (append (list :time (plain-real time) :distribution (plain-table ideal))
                              (when processor
                                (multiple-value-bind (drives distance)
                                    (as-operator ('quantum-walk)
                                      (program-unitary processor u :iterations iterations))
                                  (multiple-value-bind (programmed survival)
                                      (full-count-postselected
                                       (as-operator ('quantum-walk)
                                         (lossy-output-distribution (transfer-matrix processor drives)
                                                                    input :gram gram))
                                       (photon-count input))
                                    (list :programming-distance distance
                                          :survival survival
                                          :total-variation (when programmed (total-variation programmed ideal))
                                          :programmed (plain-table programmed))))))))
                  times
                  +point-work+))))

;;; ------------------------------------------------------------------
;;; F9.2  Reports

(defun distribution-p (object)
  "True when OBJECT is a non-empty list of (pattern . probability), the
patterns Fock states of one length and the probabilities non-negative reals."
  (and (consp object) (proper-list-p object)
       (every (lambda (e) (and (consp e) (fock-state-p (car e)) (realp (cdr e)) (>= (cdr e) 0)
                               (= (length (car e)) (length (car (first object))))))
              object)))

(defun probability-report (distribution)
  "The probability table DISTRIBUTION, a non-empty list of (pattern .
probability) as the photons, sampling and devices layers give it, as the
report (:PROBABILITY-TABLE :MODES n :TOTAL sum :ENTRIES ((pattern p)
...)), in its order."
  (unless (distribution-p distribution)
    (argument-fail 'probability-report 'distribution distribution
                   "a non-empty list of (pattern . probability), the patterns of one length"))
  (list :probability-table
        :modes (length (car (first distribution)))
        :total (plain-real (reduce #'+ distribution :key #'cdr))
        :entries (plain-table distribution)))

(defun record-plist (record)
  "The sample record RECORD as a property list of plain data."
  (list :pattern (copy-list (sample-record-pattern record))
        :detection (sample-record-detection record)
        :device (copy-seq (sample-record-device record))
        :phases (plain-reals (sample-record-phases record))
        :calibration (copy-tree (sample-record-calibration record))
        :timestamp (sample-record-timestamp record)
        :input (let ((input (sample-record-input record)))
                 (cond ((gaussian-state-p input) (export-gaussian-state input))
                       ((photon-source-p input) (export-photon-source input))
                       ((bin-light-p input) (export-bin-light input))
                       (t (copy-list input))))
        :simulated-p (and (sample-record-simulated-p record) t)))

(defun sample-report (samples)
  "The list SAMPLES as a report: samples of the sampling layer, patterns of
one length, as (:SAMPLE-LIST :COUNT n :SAMPLES (pattern ...)); sample
records of the devices layer as (:SAMPLE-LIST :COUNT n :RECORDS (record
...)), each record a property list of its :PATTERN, :DETECTION, :DEVICE,
:PHASES, :CALIBRATION, :TIMESTAMP, :INPUT and :SIMULATED-P.  An empty list
gives (:SAMPLE-LIST :COUNT 0 :SAMPLES ()).  A Gaussian input is written as
EXPORT-GAUSSIAN-STATE writes it, and IMPORT-GAUSSIAN-STATE reads it back; a
photon source likewise by EXPORT-PHOTON-SOURCE and IMPORT-PHOTON-SOURCE, and
light described bin by bin by EXPORT-BIN-LIGHT and IMPORT-BIN-LIGHT."
  (cond ((and (proper-list-p samples) (every #'sample-record-p samples) samples
              (plain-data-p (mapcar #'sample-record-calibration samples) 100))
         (list :sample-list :count (length samples) :records (mapcar #'record-plist samples)))
        ((and (proper-list-p samples) (every #'fock-state-p samples)
              (every (lambda (s) (= (length s) (length (first samples)))) samples))
         (list :sample-list :count (length samples) :samples (mapcar #'copy-list samples)))
        (t (argument-fail 'sample-report 'samples samples
                          "a list of patterns of one length, or of sample records with plain calibrations"))))

(defun fidelity-report (target measured &key (normalise :columns))
  "QuiX's amplitude fidelity of MEASURED against the unitary TARGET (as the
hardware layer's AMPLITUDE-FIDELITY computes it, with NORMALISE) as the
report (:FIDELITY :FIDELITY F :NORMALISE normalise :MODES n
:TARGET-MODULI rows :MEASURED-MODULI rows), the moduli as they are,
before any normalisation."
  (let ((fidelity (as-operator ('fidelity-report) (amplitude-fidelity target measured :normalise normalise))))
    (flet ((moduli (m)
             (loop for i below (array-dimension m 0)
                   collect (loop for j below (array-dimension m 1)
                                 collect (let ((z (aref m i j)))
                                           (if (and (< (abs (realpart z)) 1d-120) (< (abs (imagpart z)) 1d-120))
                                               0d0
                                               (abs z)))))))
      (list :fidelity
            :fidelity fidelity
            :normalise normalise
            :modes (array-dimension target 0)
            :target-moduli (moduli target)
            :measured-moduli (moduli measured)))))

(defun export-phase-setting (processor drives)
  "The phase setting DRIVES of PROCESSOR (one drive per element) as the
report (:PHASE-SETTING :PROCESSOR name :MODES n :LAYOUT layout :CONVENTION
convention :DRIVES (drive ...) :ELEMENT-PHASES (phase ...)), the element
phases in radians as ELEMENT-PHASES gives them.  IMPORT-PHASE-SETTING
reads the drives back."
  (check-processor 'export-phase-setting processor)
  (let ((phases (as-operator ('export-phase-setting) (element-phases processor drives))))
    (list :phase-setting
          :processor (copy-seq (processor-name processor))
          :modes (processor-modes processor)
          :layout (processor-layout processor)
          :convention (processor-convention processor)
          :drives (plain-reals drives)
          :element-phases (plain-reals phases))))

(defun import-phase-setting (setting processor)
  "The drives of SETTING, a report EXPORT-PHASE-SETTING made, as a fresh
vector of double-floats for PROCESSOR, which must have the setting's
modes, layout and convention and one element per drive.  The processor's
name may differ; its phase responses and crosstalk decide the phases the
drives give."
  (check-processor 'import-phase-setting processor)
  (unless (and (report-p setting) (eq (first setting) :phase-setting) (evenp (length (rest setting)))
               (let ((plist (rest setting)))
                 (and (eql (getf plist :modes) (processor-modes processor))
                      (eq (getf plist :layout) (processor-layout processor))
                      (eq (getf plist :convention) (processor-convention processor)))))
    (argument-fail 'import-phase-setting 'setting setting
                   (format nil "a phase setting of a ~D-mode ~(~A~) processor in the ~(~A~) convention"
                           (processor-modes processor) (processor-layout processor)
                           (processor-convention processor))))
  (let ((drives (getf (rest setting) :drives)))
    (as-operator ('import-phase-setting) (element-phases processor drives))
    (map 'vector (lambda (d) (coerce d 'double-float)) drives)))

(defun export-gaussian-state (state)
  "The Gaussian state STATE as the report (:GAUSSIAN-STATE :MODES n :MEAN
means :NUMBER-MATRIX rows :PAIR-MATRIX rows), each complex number a list
(real imaginary): the means <a_i>, N[i,j] = <da_i+ da_j> and K[i,j] =
<da_i da_j> as the gaussian layer keeps them.  IMPORT-GAUSSIAN-STATE reads
the state back."
  (unless (gaussian-state-p state)
    (argument-fail 'export-gaussian-state 'state state "a Gaussian state"))
  (list :gaussian-state
        :modes (gaussian-modes state)
        :mean (map 'list (lambda (z) (list (plain-real (realpart z)) (plain-real (imagpart z))))
                   (gaussian-mean state))
        :number-matrix (plain-matrix (gaussian-number-matrix state))
        :pair-matrix (plain-matrix (gaussian-pair-matrix state))))

(defun plain-complex-p (object)
  "True when OBJECT, part of a report and so a proper list if a list, is a
complex number as plain data: a list of two reals of double-float range."
  (and (consp object) (= (length object) 2)
       (every (lambda (x) (and (realp x) (<= (- most-positive-double-float) x most-positive-double-float)))
              object)))

(defun plain-rows-p (object modes)
  "True when OBJECT, part of a report and so a proper list if a list, is a
MODES x MODES complex matrix as plain data."
  (and (listp object) (= (length object) modes)
       (every (lambda (row) (and (listp row) (= (length row) modes)
                                 (every #'plain-complex-p row)))
              object)))

(defun import-gaussian-state (report)
  "The Gaussian state that REPORT, as EXPORT-GAUSSIAN-STATE writes it,
describes, made by the gaussian layer's MAKE-GAUSSIAN-STATE, which checks
that the moments describe a state."
  (let* ((plist (and (report-p report) (eq (first report) :gaussian-state)
                     (evenp (length (rest report))) (rest report)))
         (modes (getf plist :modes)))
    (unless (and plist (typep modes '(integer 1))
                 (listp (getf plist :mean)) (= (length (getf plist :mean)) modes)
                 (every #'plain-complex-p (getf plist :mean))
                 (plain-rows-p (getf plist :number-matrix) modes)
                 (plain-rows-p (getf plist :pair-matrix) modes))
      (argument-fail 'import-gaussian-state 'report report
                     "a Gaussian state report, as EXPORT-GAUSSIAN-STATE writes it"))
    (labels ((z (pair) (complex (coerce (first pair) 'double-float) (coerce (second pair) 'double-float)))
             (matrix (rows)
               (let ((m (make-array (list modes modes) :element-type '(complex double-float))))
                 (loop for row in rows for i from 0
                       do (loop for pair in row for j from 0
                                do (setf (aref m i j) (z pair))))
                 m)))
      (as-operator ('import-gaussian-state)
        (make-gaussian-state modes :mean (mapcar #'z (getf plist :mean))
                                   :number-matrix (matrix (getf plist :number-matrix))
                                   :pair-matrix (matrix (getf plist :pair-matrix)))))))

(defun export-photon-source (source)
  "The photon source SOURCE as the report (:PHOTON-SOURCE :MODES n :INPUTS
modes :MEAN-PHOTONS m :G2 g :OVERLAP o :EXTRA-PHOTON kind :FEWEST-PHOTONS
f), the arguments of MAKE-PHOTON-SOURCE.  IMPORT-PHOTON-SOURCE reads the
source back."
  (unless (photon-source-p source)
    (argument-fail 'export-photon-source 'source source "a photon source"))
  (list :photon-source
        :modes (photon-source-modes source)
        :inputs (photon-source-inputs source)
        :mean-photons (photon-source-mean-photons source)
        :g2 (photon-source-g2 source)
        :overlap (photon-source-overlap source)
        :extra-photon (photon-source-extra-photon source)
        :fewest-photons (photon-source-fewest-photons source)))

(defun import-photon-source (report)
  "The photon source that REPORT, as EXPORT-PHOTON-SOURCE writes it,
describes, made by the sources layer's MAKE-PHOTON-SOURCE, which checks its
figures."
  (let ((figures '(:mean-photons :g2 :overlap :extra-photon :fewest-photons)))
    (unless (and (report-p report) (eq (first report) :photon-source)
                 (= (length report) 15)
                 (loop for name in (rest report) by #'cddr
                       always (member name (list* :modes :inputs figures)))
                 (loop for name in (list* :modes :inputs figures)
                       always (member name (rest report))))
      (argument-fail 'import-photon-source 'report report
                     "a photon source report, as EXPORT-PHOTON-SOURCE writes it"))
    (let ((plist (rest report)))
      (as-operator ('import-photon-source)
        (apply #'make-photon-source (getf plist :modes) (getf plist :inputs)
               (loop for name in figures
                     collect name
                     collect (getf plist name)))))))

(defun export-bin-light (light)
  "LIGHT, described bin by bin, as the report (:BIN-LIGHT :CUT c :BINS (bin
...)), the arguments of MAKE-BIN-LIGHT, with each complex number a list (real
imaginary).  IMPORT-BIN-LIGHT reads the light back."
  (unless (bin-light-p light)
    (argument-fail 'export-bin-light 'light light "light described bin by bin"))
  (flet ((plain (z) (list (plain-real (realpart z)) (plain-real (imagpart z)))))
    (list :bin-light
          :cut (plain-real (bin-light-cut light))
          :bins (loop for bin in (bin-light-descriptions light)
                      collect (if (integerp bin)
                                  bin
                                  (loop for (key value) on bin by #'cddr
                                        collect key
                                        collect (case key
                                                  (:displacement (plain value))
                                                  (:amplitudes (mapcar #'plain value))
                                                  (:subtracted value)
                                                  (t (plain-real value)))))))))

(defun import-bin-light (report)
  "The light that REPORT, as EXPORT-BIN-LIGHT writes it, describes, made by the
time-bins layer's MAKE-BIN-LIGHT, which checks its figures."
  (flet ((fail ()
           (argument-fail 'import-bin-light 'report report "a bin light report, as EXPORT-BIN-LIGHT writes it"))
         (number-from (pair) (complex (coerce (first pair) 'double-float) (coerce (second pair) 'double-float))))
    (unless (and (report-p report) (eq (first report) :bin-light) (= (length report) 5)
                 (eq (second report) :cut) (eq (fourth report) :bins) (listp (fifth report)))
      (fail))
    (let ((bins (loop for bin in (fifth report)
                      collect (cond ((atom bin) bin)
                                    ((oddp (length bin)) (fail))
                                    (t (loop for (key value) on bin by #'cddr
                                             collect key
                                             collect (case key
                                                       (:displacement
                                                        (if (plain-complex-p value) (number-from value) (fail)))
                                                       (:amplitudes
                                                        (if (and (listp value) (every #'plain-complex-p value))
                                                            (mapcar #'number-from value)
                                                            (fail)))
                                                       (t value))))))))
      (as-operator ('import-bin-light)
        (make-bin-light bins :cut (third report))))))

(defun plain-data-p (object depth)
  "True when OBJECT is plain data no deeper than DEPTH: a real, a string, a
keyword, T, NIL, or a proper list of plain data."
  (typecase object
    (null t)
    (cons (and (plusp depth) (proper-list-p object)
               (every (lambda (x) (plain-data-p x (1- depth))) object)))
    (string t)
    (real t)
    (symbol (or (keywordp object) (eq object t)))
    (t nil)))

(defun report-p (object)
  "True when OBJECT is a report: a proper list that starts with a keyword
and holds only plain data, lists, reals, strings, keywords, T and NIL, no
deeper than 100 lists."
  (and (consp object) (keywordp (first object)) (plain-data-p object 100)))

(defun write-report (report &optional (stream *standard-output*))
  "Write REPORT to STREAM as one s-expression and a newline, readably, in
the standard syntax with double-floats as the default float format, so
that READ-REPORT, or another reader, reads it back as it was.  Returns
REPORT."
  (unless (report-p report)
    (argument-fail 'write-report 'report report "a report: a list of plain data starting with a keyword"))
  (unless (and (streamp stream) (output-stream-p stream))
    (argument-fail 'write-report 'stream stream "an output stream"))
  (with-standard-io-syntax
    (let ((*read-default-float-format* 'double-float))
      (prin1 report stream)
      (terpri stream)))
  report)

(defun read-report (&optional (stream *standard-input*))
  "Read one report from STREAM, as WRITE-REPORT wrote it, without
evaluating anything (*READ-EVAL* is false); a symbol it reads without a
package prefix goes to a temporary package, deleted afterwards.  Signals
ARGUMENT-ERROR when STREAM holds no report."
  (unless (and (streamp stream) (input-stream-p stream))
    (argument-fail 'read-report 'stream stream "an input stream"))
  (let ((package (make-package (symbol-name (gensym "CL-PHOTONIC-READ-REPORT")) :use '(#:common-lisp))))
    (unwind-protect
         (let ((report (handler-case
                           (with-standard-io-syntax
                             (let ((*read-eval* nil)
                                   (*read-default-float-format* 'double-float)
                                   (*package* package))
                               (read stream)))
                         (error () stream))))
           (unless (report-p report)
             (argument-fail 'read-report 'stream stream "a stream holding a report"))
           report)
      (delete-package package))))
