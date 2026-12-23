;;;; tests/photons.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the photons layer (notes/BUILD-PLAN.md, M5): Fock states and
;;; patterns, amplitudes and probabilities, detection, loss, partial
;;; distinguishability, ancillas, heralding and postselection.  Known
;;; answers come first for each feature, then properties over seeded
;;; Haar-random unitaries, random inputs and random internal states, so
;;; every failure replays from its seed.
;;;
;;; The probabilities are checked against references that share no code
;;; with the library and use no permanent:
;;;   - FOCK-SPACE-PROBABILITIES expands the product of creation operators
;;;     prod_k (sum_{j,r} U[j, i_k] psi_k[r] b+_{j,r}) as a polynomial in
;;;     the operators b+ of every mode and internal state, and reads the
;;;     probabilities off its coefficients (b+^n |0> = sqrt(n!) |n>): it
;;;     covers indistinguishable photons (one internal state), partially
;;;     distinguishable photons and bunched inputs alike.
;;;   - Loss is checked against loss on its own: T = U D is each photon
;;;     surviving before U with the probability of its input mode, and
;;;     T = D U is binomial thinning of the lossless outputs.
;;; The helpers CM, SEEDS, UNIFORM-FROM and EXPECT-ARGUMENT-ERROR come from
;;; tests/matrices.lisp, HOSTILE-VALUES from tests/meshes.lisp and
;;; FACTORIAL from tests/permanents.lisp.

;;; ------------------------------------------------------------------
;;; Helpers

(defun binomial (n k)
  "The binomial coefficient C(N, K), 0 when K is out of range."
  (if (or (minusp k) (> k n)) 0 (/ (factorial n) (* (factorial k) (factorial (- n k))))))

(defun random-input (prng modes photons)
  "A Fock state of PHOTONS photons in MODES modes, each photon in a mode
drawn uniformly from PRNG, so bunched inputs occur."
  (let ((state (make-list modes :initial-element 0)))
    (dotimes (k photons state)
      (incf (nth (prng-below prng modes) state)))))

(defun random-complex (prng)
  "A complex double-float with parts uniform in [-1, 1)."
  (complex (- (* 2 (prng-float prng)) 1) (- (* 2 (prng-float prng)) 1)))

(defun random-states (prng photons dimension)
  "PHOTONS random internal states, unit vectors of DIMENSION complex
numbers, as lists.  A third of the time two of them are made equal, so
exactly indistinguishable pairs occur."
  (let ((states (loop repeat photons
                      collect (let* ((v (loop repeat dimension collect (random-complex prng)))
                                     (norm (sqrt (reduce #'+ (mapcar (lambda (z) (expt (abs z) 2)) v)))))
                                (if (zerop norm)
                                    (cons 1d0 (rest (mapcar (constantly 0d0) v)))
                                    (mapcar (lambda (z) (/ z norm)) v))))))
    (when (and (>= photons 2) (zerop (prng-below prng 3)))
      (setf (nth 1 states) (copy-list (nth 0 states))))
    states))

(defun haar (seed n)
  "The Haar-random N x N unitary of the seed SEED."
  (random-unitary n :uniform (uniform-from seed)))

(defun scaled (matrix factor)
  "MATRIX times the number FACTOR, as a fresh complex matrix."
  (let* ((r (array-dimension matrix 0)) (c (array-dimension matrix 1)) (m (make-complex-matrix r c)))
    (dotimes (i r m) (dotimes (j c) (setf (aref m i j) (* factor (aref matrix i j)))))))

(defun diagonal (entries)
  "The diagonal complex matrix with ENTRIES on its diagonal."
  (let* ((n (length entries)) (m (make-complex-matrix n n)))
    (loop for e in entries for i from 0 do (setf (aref m i i) (complex (coerce e 'double-float) 0d0)))
    m))

(defun close-distributions-p (a b tolerance)
  "True when the distributions A and B list the same patterns in the same
order, with probabilities that differ by at most TOLERANCE."
  (and (= (length a) (length b))
       (every (lambda (x y) (and (equal (car x) (car y)) (<= (abs (- (cdr x) (cdr y))) tolerance))) a b)))

(defun support (distribution tolerance)
  "DISTRIBUTION without the entries of probability at most TOLERANCE."
  (remove-if (lambda (e) (<= (cdr e) tolerance)) distribution))

(defun close-supports-p (a b tolerance)
  "True when A and B, without their entries of probability at most
TOLERANCE, are close within TOLERANCE: equal up to patterns that never
occur."
  (close-distributions-p (support a tolerance) (support b tolerance) tolerance))

(defun total-probability (distribution)
  (reduce #'+ distribution :key #'cdr :initial-value 0d0))

(defun sorted-by-pattern-p (distribution)
  "True when DISTRIBUTION's patterns come in pattern order: fewer photons
first, then the larger count in the earliest mode where two differ."
  (loop for (a b) on (mapcar #'car distribution)
        always (or (null b)
                   (let ((na (reduce #'+ a)) (nb (reduce #'+ b)))
                     (or (< na nb)
                         (and (= na nb)
                              (let ((at (mismatch a b))) (and at (> (nth at a) (nth at b))))))))))

;;; The Fock-space reference.

(defun add-term (table key coefficient)
  (setf (gethash key table) (+ (gethash key table #C(0d0 0d0)) coefficient)))

(defun fock-space-probabilities (unitary input states)
  "The probability of each output pattern of INPUT through UNITARY, with
photon k (in the order of the input's occupied modes) in the internal
state (NTH k STATES), a list of numbers; STATES NIL makes the photons
indistinguishable.  A hash table from pattern to probability, built by
expanding the creation operators as a polynomial; it shares no code with
the library and uses no permanent."
  (let* ((m (array-dimension unitary 0))
         (photon-modes (loop for n in input for i from 0 nconc (make-list n :initial-element i)))
         (states (or states (mapcar (constantly '(1)) photon-modes)))
         (d (if states (length (first states)) 1)))
    (labels ((expand (matrix)
               ;; The polynomial prod_k sum_{j,r} matrix[j, i_k] psi_k[r] b+_{j*d+r}.
               (let ((poly (make-hash-table :test #'equal)))
                 (setf (gethash (make-list (* m d) :initial-element 0) poly) #C(1d0 0d0))
                 (loop for i in photon-modes
                       for psi in states
                       do (let ((next (make-hash-table :test #'equal)))
                            (maphash (lambda (key c)
                                       (dotimes (j m)
                                         (loop for r from 0 for amplitude in psi
                                               do (let ((factor (* (aref matrix j i) amplitude)))
                                                    (unless (zerop factor)
                                                      (let ((k (copy-list key)))
                                                        (incf (nth (+ (* j d) r) k))
                                                        (add-term next k (* c factor))))))))
                                     poly)
                            (setf poly next)))
                 poly))
             (weight (key c)
               ;; |c|^2 times prod n! of the monomial: its squared norm.
               (* (expt (abs c) 2) (reduce #'* (mapcar #'factorial key)))))
      (let ((norm 0d0)
            (result (make-hash-table :test #'equal)))
        (maphash (lambda (key c) (incf norm (weight key c)))
                 (expand (identity-matrix m)))
        (maphash (lambda (key c)
                   (let ((pattern (loop for j below m
                                        collect (loop for r below d sum (nth (+ (* j d) r) key)))))
                     (incf (gethash pattern result 0d0) (/ (weight key c) norm))))
                 (expand unitary))
        result))))

(defun fock-space-amplitude (unitary input output)
  "The amplitude <OUTPUT| U |INPUT> for indistinguishable photons, from the
polynomial expansion: the coefficient c of the monomial OUTPUT times
sqrt(prod t_j!) / sqrt(prod s_i!)."
  (let* ((m (array-dimension unitary 0))
         (poly (make-hash-table :test #'equal)))
    (setf (gethash (make-list m :initial-element 0) poly) #C(1d0 0d0))
    (loop for n in input for i from 0
          do (loop repeat n
                   do (let ((next (make-hash-table :test #'equal)))
                        (maphash (lambda (key c)
                                   (dotimes (j m)
                                     (let ((k (copy-list key)))
                                       (incf (nth j k))
                                       (add-term next k (* c (aref unitary j i))))))
                                 poly)
                        (setf poly next))))
    (* (gethash output poly #C(0d0 0d0))
       (sqrt (/ (coerce (reduce #'* (mapcar #'factorial output)) 'double-float)
                (reduce #'* (mapcar #'factorial input)))))))

(defun classical-probability (unitary input output)
  "The probability of OUTPUT when the photons of INPUT are fully
distinguishable: each photon independently goes from its mode i to mode
j with probability |U[j, i]|^2.  Sums over every assignment of output
modes to photons."
  (let ((m (array-dimension unitary 0))
        (photon-modes (loop for n in input for i from 0 nconc (make-list n :initial-element i))))
    (labels ((walk (photons counts p)
               (if (null photons)
                   (if (equal counts output) p 0d0)
                   (loop for j below m
                         sum (let ((c (copy-list counts)))
                               (incf (nth j c))
                               (walk (rest photons) c (* p (expt (abs (aref unitary j (first photons))) 2))))))))
      (walk photon-modes (make-list m :initial-element 0) 1d0))))

(defun lossless-mixture (unitary input efficiencies gram)
  "The distribution of the outputs (0 to N photons) when each photon of
INPUT survives with the efficiency of its input mode, independently,
before the lossless UNITARY: a mixture, over the sets of surviving
photons, of OUTPUT-DISTRIBUTION with the Gram submatrix of the survivors."
  (let* ((photon-modes (loop for n in input for i from 0 nconc (make-list n :initial-element i)))
         (n (length photon-modes))
         (table (make-hash-table :test #'equal)))
    (dotimes (mask (expt 2 n))
      (let* ((kept (loop for k below n when (logbitp k mask) collect k))
             (weight (loop with w = 1d0
                           for k below n
                           for e = (nth (nth k photon-modes) efficiencies)
                           do (setf w (* w (if (logbitp k mask) e (- 1 e))))
                           finally (return w)))
             (sub (make-list (length input) :initial-element 0)))
        (dolist (k kept) (incf (nth (nth k photon-modes) sub)))
        (unless (zerop weight)
          (dolist (e (output-distribution unitary sub
                                          :gram (and gram (let* ((s (length kept)) (g (make-complex-matrix s s)))
                                                            (loop for a in kept for i from 0
                                                                  do (loop for b in kept for j from 0
                                                                           do (setf (aref g i j) (aref gram a b))))
                                                            g))))
            (incf (gethash (car e) table 0d0) (* weight (cdr e)))))))
    table))

(defun thinned (distribution efficiencies)
  "The distribution of the outputs when each photon of each pattern of
DISTRIBUTION is detected with the efficiency of its mode, independently:
binomial thinning, as a hash table."
  (let ((table (make-hash-table :test #'equal)))
    (dolist (e distribution table)
      (labels ((walk (counts effs kept p)
                 (if (null counts)
                     (incf (gethash (reverse kept) table 0d0) p)
                     (let ((n (first counts)) (eta (first effs)))
                       (loop for k from 0 to n
                             do (walk (rest counts) (rest effs) (cons k kept)
                                      (* p (binomial n k) (expt eta k) (expt (- 1 eta) (- n k)))))))))
        (walk (car e) efficiencies '() (cdr e))))))

(defun matches-table-p (distribution table tolerance)
  "True when DISTRIBUTION gives every pattern the probability TABLE does
(zero when TABLE lacks it), and TABLE has no pattern with more than
TOLERANCE that DISTRIBUTION lacks."
  (and (every (lambda (e) (<= (abs (- (cdr e) (gethash (car e) table 0d0))) tolerance)) distribution)
       (loop for pattern being the hash-keys of table using (hash-value p)
             always (or (<= p tolerance) (assoc pattern distribution :test #'equal)))))

(defun beam-splitter (reflectivity)
  "The real beam splitter [[sqrt(1-R), sqrt(R)], [sqrt(R), -sqrt(1-R)]]."
  (let ((r (sqrt (coerce reflectivity 'double-float)))
        (s (sqrt (- 1 (coerce reflectivity 'double-float)))))
    (cm (list s r) (list r (- s)))))

(defun balanced () (beam-splitter 1/2))

;;; ------------------------------------------------------------------
;;; F5.1  Fock states and patterns

(deftest fock-states-known (:suite photons :claim "Fock states are lists of counts: MAKE-FOCK-STATE, OCCUPIED-MODES and PHOTON-COUNT give the known answers, and OUTPUT-PATTERNS lists the known patterns in pattern order")
  (expect-equal '(2 0 1 0) (make-fock-state 4 '(0 0 2)))
  (expect-equal '(0 0 0) (make-fock-state 3))
  (expect-equal '() (make-fock-state 0))
  (expect-equal '(0 0 2) (occupied-modes '(2 0 1 0)))
  (expect-equal '() (occupied-modes '(0 0)))
  (expect-equal 3 (photon-count '(2 0 1 0)))
  (expect-equal 0 (photon-count '()))
  (expect (fock-state-p '(0 1 2)))
  (expect (fock-state-p '()))
  (expect (not (fock-state-p '(1 -1))))
  (expect (not (fock-state-p #(1 0))) "a vector is not a Fock state")
  (expect (not (fock-state-p '(1 . 0))))
  (expect (not (fock-state-p '(1.0 0))))
  (expect-equal '((2 0 0) (1 1 0) (1 0 1) (0 2 0) (0 1 1) (0 0 2)) (output-patterns 3 2))
  (expect-equal '(()) (output-patterns 0 0) :description "the one pattern of nothing")
  (expect-equal '() (output-patterns 0 2) :description "photons can't be in no modes")
  (expect-equal '((3)) (output-patterns 1 3))
  (expect-equal '((0 0) (1 0) (0 1) (2 0) (1 1) (0 2)) (output-patterns 2 2 :at-most t))
  (expect-argument-error (modes make-fock-state) (make-fock-state -1))
  (expect-argument-error (occupied make-fock-state) (make-fock-state 2 '(2)))
  (expect-argument-error (occupied make-fock-state) (make-fock-state 2 '(0 . 1)))
  (expect-argument-error (state occupied-modes) (occupied-modes '(1 -2)))
  (expect-argument-error (state photon-count) (photon-count 3))
  (expect-argument-error (modes output-patterns) (output-patterns 1.5 2))
  (expect-argument-error (photons output-patterns) (output-patterns 2 -1)))

(deftest fock-state-properties
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For 0 to 5 modes and 0 to 4 photons, OUTPUT-PATTERNS lists C(M+N-1, N) distinct Fock states of N photons, in pattern order, and MAKE-FOCK-STATE inverts OCCUPIED-MODES")
  (with-factors ((m (integers 0 5)) (n (integers 0 4)) (seed (seeds)))
    (let ((patterns (output-patterns m n))
          (all (output-patterns m n :at-most t)))
      (expect-equal (if (zerop m) (if (zerop n) 1 0) (binomial (+ m n -1) n)) (length patterns))
      (expect-equal (length patterns) (length (remove-duplicates patterns :test #'equal)) :description "distinct")
      (expect (every (lambda (p) (and (fock-state-p p) (= (length p) m) (= (photon-count p) n))) patterns))
      (expect (sorted-by-pattern-p (mapcar (lambda (p) (cons p 0)) all)) "pattern order")
      (expect-equal (loop for k from 0 to n sum (length (output-patterns m k))) (length all))
      (when (plusp m)
        (let ((s (random-input (make-prng seed) m n)))
          (expect-equal s (make-fock-state m (occupied-modes s)))
          (expect-equal n (photon-count s))
          (expect (member s patterns :test #'equal) "every state is among the patterns"))))))

;;; ------------------------------------------------------------------
;;; F5.1  Amplitudes and probabilities

(deftest two-photon-known (:suite photons :claim "Two photons on a balanced beam splitter give the known amplitudes and probabilities: the Hong-Ou-Mandel effect, and photon pairs from one input")
  (let* ((bs (balanced)) (h (sqrt 0.5d0)))
    (flet ((near (a b) (< (abs (- a b)) 1d-15)))
      (expect (near h (transition-amplitude bs '(1 1) '(2 0))) "(1 1) to (2 0): 1/sqrt 2")
      (expect (near 0 (transition-amplitude bs '(1 1) '(1 1))) "(1 1) to (1 1): 0")
      (expect (near (- h) (transition-amplitude bs '(1 1) '(0 2))) "(1 1) to (0 2): -1/sqrt 2")
      (expect (near h (transition-amplitude bs '(2 0) '(1 1))) "(2 0) to (1 1): 1/sqrt 2")
      (expect (near 0.5d0 (transition-amplitude bs '(2 0) '(2 0))))
      (expect (near 0.5d0 (output-probability bs '(1 1) '(2 0))))
      (expect (near 0d0 (output-probability bs '(1 1) '(1 1))) "Hong-Ou-Mandel: no coincidences")
      (expect (near 0.25d0 (output-probability bs '(2 0) '(0 2))))
      (expect (near 0.5d0 (output-probability bs '(2 0) '(1 1))))))
  (expect-equal #C(0d0 0d0) (transition-amplitude (balanced) '(1 1) '(1 0)) :description "zero across photon numbers")
  (expect-equal 0d0 (output-probability (balanced) '(1 0) '(1 1)))
  (expect-equal #C(1d0 0d0) (transition-amplitude (identity-matrix 0) '() '()) :description "the vacuum on no modes")
  (expect-equal #C(1d0 0d0) (transition-amplitude (identity-matrix 3) '(0 0 0) '(0 0 0)) :description "the vacuum stays the vacuum")
  (expect-equal 1d0 (output-probability (identity-matrix 3) '(2 0 1) '(2 0 1)))
  (expect-equal 1d0 (output-probability (permutation-matrix '(2 0 1)) '(3 1 0) '(1 0 3))
                :description "a permutation moves the photons of mode j to mode p(j)")
  (let ((d (output-distribution (balanced) '(1 1))))
    (expect-equal '((2 0) (1 1) (0 2)) (mapcar #'car d))
    (expect (< (abs (- 1 (total-probability d))) 1d-15)))
  (expect-equal '((() . 1d0)) (output-distribution (identity-matrix 0) '())))

(deftest amplitudes-match-fock-space
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "TRANSITION-AMPLITUDE equals, within 1e-12, the amplitude from expanding the creation operators, for Haar-random unitaries of 1 to 4 modes and every output of 0 to 4 photons")
  (with-factors ((m (integers 1 4)) (n (integers 0 4)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (s (random-input prng m n)))
      (dolist (tpattern (output-patterns m n))
        (let ((library (transition-amplitude u s tpattern))
              (reference (fock-space-amplitude u s tpattern)))
          (expect (< (abs (- library reference)) 1d-12) (format nil "~S to ~S: ~S, reference ~S" s tpattern library reference))
          (expect (< (abs (- (output-probability u s tpattern) (expt (abs library) 2))) 1d-12)
                  "the probability is the amplitude's squared modulus"))))))

(deftest distributions-are-complete
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "OUTPUT-DISTRIBUTION lists every output pattern once, in pattern order, with non-negative probabilities summing to 1 within 1e-12, for indistinguishable and partially distinguishable photons, and agrees with OUTPUT-PROBABILITY")
  (with-factors ((m (integers 1 4)) (n (integers 0 4)) (d (integers 0 3)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (s (random-input prng m n))
           (gram (and (plusp d) (gram-matrix (random-states prng n d))))
           (dist (output-distribution u s :gram gram)))
      (when (and (plusp d) (zerop n))
        (setf gram (make-complex-matrix 0 0)))
      (expect-equal (output-patterns m n) (mapcar #'car dist))
      (expect (every (lambda (e) (and (typep (cdr e) 'double-float) (>= (cdr e) 0))) dist))
      (expect (< (abs (- 1 (total-probability dist))) 1d-12) (format nil "total ~S" (total-probability dist)))
      (let ((e (nth (prng-below prng (length dist)) dist)))
        (expect-equal (cdr e) (output-probability u s (car e) :gram gram))))))

;;; ------------------------------------------------------------------
;;; F5.1  Detection

(deftest detection-known (:suite photons :claim "Number-resolving detection reports the pattern; threshold detection reports a click for each mode with any photon, and merges the patterns that click alike")
  (expect-equal '(:number-resolving :threshold) (detection-types))
  (expect (not (eq (detection-types) (detection-types))) "a fresh list each time")
  (expect-equal '(2 0 1) (detect-pattern '(2 0 1) :number-resolving))
  (expect-equal '(1 0 1) (detect-pattern '(2 0 1) :threshold))
  (expect-equal '() (detect-pattern '() :threshold))
  (let ((p (list 3 0)))
    (expect (not (eq p (detect-pattern p :number-resolving))) "a fresh list"))
  (let ((clicks (detect-distribution (output-distribution (balanced) '(1 1)) :threshold)))
    (expect-equal '((1 0) (0 1) (1 1)) (mapcar #'car clicks) :description "pattern order")
    (expect (< (abs (- 0.5d0 (cdr (first clicks)))) 1d-15))
    (expect (< (abs (- 0.5d0 (cdr (second clicks)))) 1d-15))
    (expect (< (cdr (third clicks)) 1d-15) "no coincidences"))
  (expect-equal '(((1 0) . 1d0)) (detect-distribution '(((3 0) . 1/2) ((1 0) . 0.5d0)) :threshold))
  (expect-equal '() (detect-distribution '() :threshold))
  (expect-argument-error (detection detect-pattern) (detect-pattern '(1) :photon-counting))
  (expect-argument-error (pattern detect-pattern) (detect-pattern '(-1) :threshold))
  (expect-argument-error (detection detect-distribution) (detect-distribution '(((1) . 1)) nil))
  (expect-argument-error (distribution detect-distribution) (detect-distribution '(((1) . 1) ((1 0) . 0)) :threshold)))

(deftest threshold-detection-merges
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Threshold detection of an output distribution gives each click pattern the total probability of the patterns that produce it, and keeps the total; number-resolving detection changes nothing")
  (with-factors ((m (integers 1 4)) (n (integers 0 4)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (dist (output-distribution u (random-input prng m n)))
           (clicks (detect-distribution dist :threshold)))
      (expect (close-distributions-p dist (detect-distribution dist :number-resolving) 0))
      (expect (sorted-by-pattern-p clicks))
      (expect (< (abs (- (total-probability dist) (total-probability clicks))) 1d-14))
      (dolist (c clicks)
        (expect (every (lambda (x) (<= x 1)) (car c)))
        (expect (< (abs (- (cdr c) (loop for e in dist
                                         when (equal (detect-pattern (car e) :threshold) (car c)) sum (cdr e))))
                   1d-14))))))

;;; ------------------------------------------------------------------
;;; F5.3  Partial distinguishability

(deftest gram-matrices-known (:suite photons :claim "GRAM-MATRIX gives the overlaps of normalised internal states, and UNIFORM-GRAM-MATRIX the matrix of one overlap")
  (let ((g (gram-matrix '((1 0) (0 1) (3 4) (#C(0 1) 0)))))
    (expect-equal '(4 4) (array-dimensions g))
    (expect-equal #C(1d0 0d0) (aref g 0 0))
    (expect-equal #C(0d0 0d0) (aref g 0 1) :description "orthogonal states")
    (expect (< (abs (- (aref g 0 2) 0.6d0)) 1d-15) "(3 4) is normalised to (0.6 0.8)")
    (expect (< (abs (- (aref g 1 2) 0.8d0)) 1d-15))
    (expect (< (abs (- (aref g 0 3) #C(0 1))) 1d-15) "<psi_0|psi_3> = i")
    (expect (< (abs (- (aref g 3 0) #C(0 -1))) 1d-15) "and its conjugate below the diagonal"))
  (expect-equal '(0 0) (array-dimensions (gram-matrix '())))
  (expect (complex-matrix-p (gram-matrix (list #(1) #(#C(0 1))))) "vectors serve as states as well as lists")
  (expect-argument-error (states gram-matrix) (gram-matrix #(#(1))))
  (let ((g (uniform-gram-matrix 3 1/4)))
    (expect-equal #C(1d0 0d0) (aref g 1 1))
    (expect-equal #C(0.25d0 0d0) (aref g 0 2)))
  (expect-equal '(0 0) (array-dimensions (uniform-gram-matrix 0 1)))
  (expect-argument-error (states gram-matrix) (gram-matrix '((0 0))))
  (expect-argument-error (states gram-matrix) (gram-matrix '((1 0) (1))))
  (expect-argument-error (states gram-matrix) (gram-matrix '(())))
  (expect-argument-error (states gram-matrix) (gram-matrix '((a))))
  (expect-range-error (states gram-matrix) (x) (gram-matrix (list (list x))))
  (expect-range-error (states gram-matrix) (x) (gram-matrix (list (list 1 (complex 0 x)))))
  (expect-argument-error (photons uniform-gram-matrix) (uniform-gram-matrix -1 0))
  (expect-argument-error (overlap uniform-gram-matrix) (uniform-gram-matrix 2 1.5))
  (expect-argument-error (overlap uniform-gram-matrix) (uniform-gram-matrix 2 #C(0 1))))

(deftest gram-matrix-any-size (:suite photons :claim "GRAM-MATRIX normalises states whose entries' squares leave double-float range, up or down, or are far apart, with floating-point errors trapped or not: the overlaps of (1 0), (1 1) and (1 i) times any size are 1/sqrt 2, 1/sqrt 2 and (1 + i)/2")
  (let ((rows (list (list 1d0 0d0) (list 1d0 1d0) (list 1d0 #C(0d0 1d0))))
        (expected (let ((h (sqrt 0.5d0))) (list h h #C(0.5d0 0.5d0)))))
    (flet ((overlaps (sizes)
             (let ((g (gram-matrix (loop for row in rows for size in sizes
                                         collect (mapcar (lambda (x) (* size x)) row)))))
               (list (aref g 0 1) (aref g 0 2) (aref g 1 2)))))
      (dolist (sizes '((1d0 1d0 1d0) (1d200 1d200 1d200) (1d300 1d300 1d300) (1d-200 1d-200 1d-200) (1d-300 1d200 1d0)))
        (dolist (found (list (overlaps sizes) (with-strict-float-traps (overlaps sizes)) (with-quiet-float-traps (overlaps sizes))))
          (expect (every (lambda (x y) (< (abs (- x y)) 1d-15)) expected found)
                  (format nil "the overlaps of states of sizes ~S" sizes))))))
  (expect-equal #C(0d0 0d0) (with-strict-float-traps (aref (gram-matrix '((1 0) (1d-300 1))) 0 1))
                :description "a part below 2^-500 of the largest counts as zero"))

(deftest gram-matrix-checks (:suite photons :claim "The probability functions accept only Gram matrices: square, Hermitian, with ones on the diagonal, positive semidefinite and of the input's photon count")
  (let ((bs (balanced)))
    (expect-argument-error (gram output-probability) (output-probability bs '(1 1) '(2 0) :gram (cm '(1 0.5) '(0.4 1))))
    (expect-argument-error (gram output-probability) (output-probability bs '(1 1) '(2 0) :gram (cm '(1 0) '(0 0.9))))
    (expect-argument-error (gram output-probability) (output-probability bs '(1 1) '(2 0) :gram (cm '(1 2) '(2 1)))
                           )
    (expect-argument-error (gram output-distribution) (output-distribution bs '(1 1) :gram (make-array '(2 2) :initial-element 1)))
    (expect-argument-error (gram output-distribution) (output-distribution bs '(1 1) :gram (make-complex-matrix 2 3)))
    (expect-equal '((2 2) (3 3))
                  (handler-case (output-probability bs '(1 1) '(2 0) :gram (uniform-gram-matrix 3 0))
                    (dimension-mismatch (c) (list (dimension-mismatch-expected c) (dimension-mismatch-actual c))))
                  :description "a Gram matrix of three photons for two")
    (expect (output-probability bs '(1 1) '(2 0) :gram (cm '(1 #C(0 1)) '(#C(0 -1) 1)))
            "a complex Hermitian Gram matrix is accepted"))
  (let ((three (cm '(1 -0.9 -0.9) '(-0.9 1 -0.9) '(-0.9 -0.9 1))))
    (expect-argument-error (gram output-probability)
                           (output-probability (identity-matrix 3) '(1 1 1) '(1 1 1) :gram three)
                           )))

(deftest gram-extremes-known
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "A Gram matrix of ones gives the indistinguishable probabilities and the identity gives the classical ones, of independently routed photons, within 1e-12, for unitaries of 1 to 4 modes and inputs of 1 to 4 photons, bunched or not")
  (with-factors ((m (integers 1 4)) (n (integers 1 4)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (s (random-input prng m n))
           (ones (uniform-gram-matrix n 1))
           (identity (uniform-gram-matrix n 0)))
      (dolist (tpattern (output-patterns m n))
        (expect (< (abs (- (output-probability u s tpattern :gram ones) (output-probability u s tpattern))) 1d-12)
                (format nil "ones: ~S to ~S" s tpattern))
        (expect (< (abs (- (output-probability u s tpattern :gram identity) (classical-probability u s tpattern))) 1d-12)
                (format nil "identity: ~S to ~S" s tpattern))))))

(deftest partial-distinguishability-matches-fock-space
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "With random internal states of 1 to 3 dimensions, OUTPUT-PROBABILITY with their GRAM-MATRIX equals, within 1e-12, the probability from expanding the creation operators over every mode and internal state, for unitaries of 1 to 3 modes and inputs of 1 to 3 photons, bunched or not")
  (with-factors ((m (integers 1 3)) (n (integers 1 3)) (d (integers 1 3)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (s (random-input prng m n))
           (states (random-states prng n d))
           (reference (fock-space-probabilities u s states))
           (dist (output-distribution u s :gram (gram-matrix states))))
      (expect (matches-table-p dist reference 1d-12)
              (format nil "~S with states ~S: ~S, reference ~S" s states dist
                      (loop for k being the hash-keys of reference using (hash-value v) collect (cons k v)))))))

(deftest hom-dip-visibility
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "A Hong-Ou-Mandel dip's visibility comes out of the model: for two photons with overlap x on a beam splitter of reflectivity R, it is 2R(1-R)|x|^2 / (R^2 + (1-R)^2) within 1e-12, |x|^2 on a balanced one, and below 1 whenever |x| < 1")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (r (if (zerop (prng-below prng 3)) 0.5d0 (prng-float prng)))
           (x (* (prng-float prng) (exp (complex 0 (* 2 pi (prng-float prng))))))
           (bs (beam-splitter r))
           (gram (cm (list 1 x) (list (conjugate x) 1)))
           (coincidences (output-probability bs '(1 1) '(1 1) :gram gram))
           (distinguishable (output-probability bs '(1 1) '(1 1) :gram (uniform-gram-matrix 2 0)))
           (visibility (- 1 (/ coincidences distinguishable)))
           (expected (/ (* 2 r (- 1 r) (expt (abs x) 2)) (+ (* r r) (expt (- 1 r) 2)))))
      (expect (< (abs (- distinguishable (+ (* r r) (expt (- 1 r) 2)))) 1d-12) "distinguishable: R^2 + T^2")
      (expect (< (abs (- visibility expected)) 1d-12) (format nil "R ~S, x ~S: visibility ~S, expected ~S" r x visibility expected))
      (when (= r 0.5d0)
        (expect (< (abs (- visibility (expt (abs x) 2))) 1d-12) "|x|^2 on a balanced beam splitter"))
      (expect (< visibility 1) "below 1, since |x| < 1")
      (let ((uniform (- 1 (/ (output-probability (balanced) '(1 1) '(1 1) :gram (uniform-gram-matrix 2 (abs x)))
                             0.5d0))))
        (expect (< (abs (- uniform (expt (abs x) 2))) 1d-12) "UNIFORM-GRAM-MATRIX's overlap^2")))))

;;; ------------------------------------------------------------------
;;; F5.2  Loss

(deftest loss-dilation-known (:suite photons :claim "LOSS-DILATION gives the known dilations of no loss and total loss, and refuses a matrix that amplifies")
  (let ((w (loss-dilation (identity-matrix 2))))
    (expect (< (frobenius-distance w (diagonal '(1 1 -1 -1))) 1d-15) "no loss: [[I, 0], [0, -I]]"))
  (let ((w (loss-dilation (make-complex-matrix 2 2))))
    (expect (< (frobenius-distance w (permutation-matrix '(2 3 0 1))) 1d-15) "total loss: [[0, I], [I, 0]]"))
  (let ((w (loss-dilation (cm (list (sqrt 0.36d0))))))
    (expect (< (frobenius-distance w (cm '(0.6d0 0.8d0) '(0.8d0 -0.6d0))) 1d-15) "one mode with transmission 0.36"))
  (expect-equal '(0 0) (array-dimensions (loss-dilation (make-complex-matrix 0 0))))
  (expect-argument-error (transmission loss-dilation) (loss-dilation (cm '(1.1 0) '(0 1))))
  (expect-argument-error (transmission loss-dilation) (loss-dilation (cm '(1 1) '(0 1))))
  (expect-argument-error (transmission loss-dilation) (loss-dilation (make-complex-matrix 2 3)))
  (let ((*unitarity-tolerance* 0.5d0))
    (expect (unitaryp (loss-dilation (cm '(1.1d0))) :tolerance 0.5d0) "within a looser tolerance a slight gain passes")))

(deftest loss-dilation-tiny-pivot (:suite photons :claim "The eigenvalue method sets a pivot negligible beside its diagonal entries to zero rather than rotating it: for an off-diagonal entry of 1e-170 beside 0.25 and 0.5, in a matrix that still needs a rotation elsewhere, nothing overflows, and LOSS-DILATION stays exact when T+ T has an entry of 1e-152 beside entries near 1")
  ;; Rotating the pivot 1e-170 of H = [[0.25, 1e-170, 0], [1e-170, 0.5,
  ;; 0.1], [0, 0.1, 0.6]] would need theta ~ 1e169, whose square overflows;
  ;; the entry 0.1 keeps the method from stopping before it reaches that
  ;; pivot.  The internal HERMITIAN-FUNCTIONS is called directly, because
  ;; LOSS-DILATION would first form T+ T, whose products of entries near
  ;; 1e-170 leave the normal range and signal FLOATING-POINT-UNDERFLOW on
  ;; CLISP and ABCL.
  (let ((h (cm (list 0.25d0 1d-170 0) (list 1d-170 0.5d0 0.1d0) (list 0 0.1d0 0.6d0))))
    (multiple-value-bind (roots smallest largest)
        (with-strict-float-traps (cl-photonic/photons::hermitian-functions h #'sqrt))
      (expect (< (frobenius-distance (matrix* (first roots) (first roots)) h) 1d-15)
              (format nil "square root ~S" (first roots)))
      (expect (and (= smallest 0.25d0) (< (abs (- largest (/ (+ 1.1d0 (sqrt 0.05d0)) 2))) 1d-15))
              (format nil "eigenvalues ~S ~S" smallest largest))))
  ;; T is the Cholesky factor of H = [[0.25, 1e-152, 0], [1e-152, 0.5, 0.1],
  ;; [0, 0.1, 0.6]], so T+ T = H, with a pivot of 1e-152 that is negligible
  ;; too.  At 1e-152, T+ T and the unitarity check stay within the normal
  ;; range, so this runs on Lisps that trap underflow.
  (let* ((r11 (sqrt 0.5d0))
         (r12 (/ 0.1d0 r11))
         (tr (cm (list 0.5d0 2d-152 0)
                 (list 0 r11 r12)
                 (list 0 0 (sqrt (- 0.6d0 (* r12 r12))))))
         (w (with-strict-float-traps (loss-dilation tr))))
    (expect (< (unitarity-deviation w) 1d-14) (format nil "deviation ~S" (unitarity-deviation w)))
    (expect (< (abs (- (aref w 3 0) (sqrt 0.75d0))) 1d-15) "sqrt(1 - 0.25) where the tiny entry barely matters")))

(deftest loss-dilation-flushes-negligible-parts (:suite photons :claim "For a transmission matrix as dark as a processor of the largest losses gives, entries near 1e-66, 1e-82 and 1e-98, LOSS-DILATION and the lossy distribution run with underflow trapped: the dilation's parts below 1e-120 are 0, its top left block is T, it is unitary within 1e-14, and every photon is lost")
  ;; The block sqrt(I - T T+) differs from I by products near 1e-164, which
  ;; the unitarity check would square into the subnormal range (found by
  ;; the devices layer's tests, M8); and amplitudes near 1e-198 would square
  ;; into it in the lossy distribution.
  (let* ((tr (cm (list #C(5d-66 9d-66) #C(-8d-82 -9d-82) #C(4d-98 2d-99))
                 (list #C(3d-82 -1d-81) #C(5d-67 -1d-65) #C(5d-82 3d-82))
                 (list #C(-2d-98 3d-98) #C(-1d-83 6d-82) #C(6d-66 -2d-66))))
         (w (with-strict-float-traps (loss-dilation tr))))
    (dotimes (i 6)
      (dotimes (j 6)
        (let ((z (aref w i j)))
          (expect (and (or (zerop (realpart z)) (>= (abs (realpart z)) 1d-120))
                       (or (zerop (imagpart z)) (>= (abs (imagpart z)) 1d-120)))
                  (format nil "entry ~D ~D is ~S" i j z)))))
    (dotimes (i 3)
      (dotimes (j 3)
        (expect-equal (aref tr i j) (aref w i j) :description (format nil "T at ~D ~D" i j))))
    (expect (< (unitarity-deviation w) 1d-14) (format nil "deviation ~S" (unitarity-deviation w)))
    (let ((d (with-strict-float-traps (lossy-output-distribution tr '(1 1 1)))))
      (expect (< (abs (- 1 (pattern-probability d '(0 0 0)))) 1d-15) "every photon lost"))))

(defun random-contraction (prng m)
  "A random M x M transmission matrix U1 D U2, D diagonal with entries
sqrt(eta), eta uniform in [0, 1] or, a quarter of the time each, exactly 0
or 1."
  (let ((u1 (haar (prng-below prng (expt 2 40)) m))
        (u2 (haar (prng-below prng (expt 2 40)) m)))
    (matrix* u1 (diagonal (loop repeat m collect (sqrt (case (prng-below prng 4) (0 0d0) (1 1d0) (t (prng-float prng)))))) u2)))

(deftest loss-dilation-properties
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For random transmission matrices of 1 to 5 modes, LOSS-DILATION is unitary within 1e-12, and its blocks are T and -T+ exactly")
  (with-factors ((m (integers 1 5)) (seed (seeds)))
    (let* ((tr (random-contraction (make-prng seed) m))
           (w (loss-dilation tr)))
      (expect (< (unitarity-deviation w) 1d-12) (format nil "deviation ~S" (unitarity-deviation w)))
      (dotimes (i m)
        (dotimes (j m)
          (expect-equal (aref tr i j) (aref w i j))
          (expect-equal (- (conjugate (aref tr j i))) (aref w (+ i m) (+ j m))))))))

(defun input-loss-reference (unitary efficiencies input states)
  "The distribution on the first M modes of INPUT through T = U diag(sqrt
eta), from the Fock-space expansion over its dilation, built here without
the library's square roots: T T+ = U D^2 U+, so the dilation is
[[U D, U E U+], [E, -D U+]] with D = diag(sqrt eta) and E = diag(sqrt(1 -
eta)).  A hash table from pattern to probability."
  (let* ((m (array-dimension unitary 0))
         (d (diagonal (mapcar #'sqrt efficiencies)))
         (e (diagonal (mapcar (lambda (eta) (sqrt (- 1 eta))) efficiencies)))
         (top-left (matrix* unitary d))
         (top-right (matrix* unitary e (adjoint unitary)))
         (bottom-right (matrix* d (adjoint unitary)))
         (w (make-complex-matrix (* 2 m) (* 2 m)))
         (marginal (make-hash-table :test #'equal)))
    (dotimes (i m)
      (dotimes (j m)
        (setf (aref w i j) (aref top-left i j)
              (aref w i (+ j m)) (aref top-right i j)
              (aref w (+ i m) j) (aref e i j)
              (aref w (+ i m) (+ j m)) (- (aref bottom-right i j)))))
    (maphash (lambda (pattern p) (incf (gethash (subseq pattern 0 m) marginal 0d0) p))
             (fock-space-probabilities w (append input (make-list m :initial-element 0)) states))
    marginal))

(defun random-lossy-case (prng m n d)
  "Loss before a network, drawn from PRNG: a Haar-random unitary of M modes,
the transmission of each mode (0, 1 or between), an input of N photons, and
their internal states of D dimensions, NIL for D = 0, as four values."
  (let* ((u (haar (prng-below prng (expt 2 40)) m))
         (etas (loop repeat m collect (case (prng-below prng 4) (0 0d0) (1 1d0) (t (prng-float prng)))))
         (s (random-input prng m n))
         (states (and (plusp d) (random-states prng n d))))
    (values u etas s states)))

(deftest lossy-input-loss-matches-fock-space
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Loss before a network, T = U diag(sqrt eta), gives within 1e-12 the distribution from expanding the creation operators over its dilation, with indistinguishable or partially distinguishable photons; and the mixture over the photons that survive, each with its mode's eta, of the lossless distributions, whenever no two photons that share an input mode are partially distinguishable")
  (with-factors ((m (integers 1 3)) (n (integers 0 3)) (d (integers 0 2)) (seed (seeds)))
    (multiple-value-bind (u etas s states) (random-lossy-case (make-prng seed) m n d)
     (let* ((gram (and states (gram-matrix states)))
           (dist (lossy-output-distribution (matrix* u (diagonal (mapcar #'sqrt etas))) s :gram gram)))
      (expect-equal (output-patterns m n :at-most t) (mapcar #'car dist))
      (expect (< (abs (- 1 (total-probability dist))) 1d-12))
      (expect (matches-table-p dist (input-loss-reference u etas s states) 1d-12)
              (format nil "etas ~S, input ~S, states ~S" etas s states))
      (when (or (null gram) (every (lambda (count) (<= count 1)) s))
        (expect (matches-table-p dist (lossless-mixture u s etas gram) 1d-12)
                (format nil "mixture: etas ~S, input ~S" etas s)))))))

(deftest bunched-loss-interferes (:suite photons :claim "Two partially distinguishable photons that share an input mode do not lose photons independently of each other's internal state: with overlap 1/2, the lossy distribution differs from the mixture over which photon survived, and matches the Fock-space expansion")
  (let* ((u (cm (list (sqrt 0.5d0) (sqrt 0.5d0) 0)
                (list (sqrt 0.5d0) (- (sqrt 0.5d0)) 0)
                (list 0 0 1)))
         (bs3 (matrix* (embed-unitary (balanced) '(1 2) 3) u))
         (states (list (list 1 0) (list (sqrt 0.5d0) (sqrt 0.5d0)) (list 1 0)))
         (gram (gram-matrix states))
         (etas '(0.5d0 1d0 1d0))
         (dist (lossy-output-distribution (matrix* bs3 (diagonal (mapcar #'sqrt etas))) '(2 1 0) :gram gram))
         (mixture (lossless-mixture bs3 '(2 1 0) etas gram)))
    (expect (matches-table-p dist (input-loss-reference bs3 etas '(2 1 0) states) 1d-12))
    (expect (not (matches-table-p dist mixture 1d-6)) "the naive mixture is wrong here")
    (expect (close-distributions-p (uniform-loss-output-distribution bs3 '(2 1 0) 0.5d0 :gram gram)
                                   (lossy-output-distribution (scaled bs3 (sqrt 0.5d0)) '(2 1 0) :gram gram)
                                   1d-12)
            "the uniform-loss shortcut is exact here too")))

(deftest lossy-output-loss-matches-thinning
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Loss after a network, T = diag(sqrt eta) U, gives the lossless distribution with each detected photon kept with its output mode's eta, binomially, within 1e-12, with indistinguishable or partially distinguishable photons")
  (with-factors ((m (integers 1 3)) (n (integers 0 3)) (d (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (etas (loop repeat m collect (case (prng-below prng 4) (0 0d0) (1 1d0) (t (prng-float prng)))))
           (s (random-input prng m n))
           (gram (and (plusp d) (gram-matrix (random-states prng n d))))
           (dist (lossy-output-distribution (matrix* (diagonal (mapcar #'sqrt etas)) u) s :gram gram)))
      (expect (matches-table-p dist (thinned (output-distribution u s :gram gram) etas) 1d-12)
              (format nil "etas ~S, input ~S" etas s))
      (let ((e (nth (prng-below prng (length dist)) dist)))
        (expect (< (abs (- (cdr e) (lossy-output-probability (matrix* (diagonal (mapcar #'sqrt etas)) u) s (car e) :gram gram)))
                   1d-14)
                "LOSSY-OUTPUT-PROBABILITY agrees with the distribution")))))

(deftest lossy-known (:suite photons :claim "Known lossy answers: one photon through transmission eta survives with probability eta, a HOM pair keeps its bunching, outputs with more photons than the input have probability zero, and total loss leaves the vacuum")
  (let ((half (scaled (balanced) (sqrt 0.5d0))))
    (expect (< (abs (- 0.5d0 (lossy-output-probability half '(1 1) '(0 0)) 0.25d0)) 1d-15)
            "both photons lost: 1/4")
    (expect (< (lossy-output-probability half '(1 1) '(1 1)) 1d-15) "no coincidences with loss either")
    (expect (< (abs (- 0.125d0 (lossy-output-probability half '(1 1) '(2 0)))) 1d-15))
    (expect (< (abs (- 0.25d0 (lossy-output-probability half '(1 1) '(1 0)))) 1d-15)))
  (expect (< (abs (- 0.3d0 (lossy-output-probability (cm (list (sqrt 0.3d0))) '(1) '(1)))) 1d-15))
  (expect-equal 0d0 (lossy-output-probability (cm '(0.5d0)) '(1) '(2)) :description "no more photons out than in")
  (expect-equal '(((0 0) . 1d0) ((1 0) . 0d0) ((0 1) . 0d0))
                (mapcar (lambda (e) (cons (car e) (+ 0d0 (cdr e))))
                        (lossy-output-distribution (make-complex-matrix 2 2) '(1 0)))
                :description "total loss")
  (expect-equal '((() . 1d0)) (lossy-output-distribution (make-complex-matrix 0 0) '()))
  (expect-argument-error (transmission lossy-output-probability) (lossy-output-probability (cm '(2)) '(1) '(1)))
  (expect-argument-error (transmission lossy-output-distribution) (lossy-output-distribution '((1)) '(1)))
  (expect-argument-error (output lossy-output-probability) (lossy-output-probability (cm '(0.5)) '(1) '(-1))))

(deftest uniform-loss-matches-dilation
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "The uniform-loss shortcut with transmission eta gives the dilation's exact distribution for sqrt(eta) U within 1e-12, with indistinguishable or partially distinguishable photons, and agrees with UNIFORM-LOSS-OUTPUT-PROBABILITY")
  (with-factors ((m (integers 1 3)) (n (integers 0 4)) (d (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (eta (case (prng-below prng 4) (0 0d0) (1 1d0) (t (prng-float prng))))
           (s (random-input prng m n))
           (gram (and (plusp d) (gram-matrix (random-states prng n d))))
           (shortcut (uniform-loss-output-distribution u s eta :gram gram)))
      (expect (close-distributions-p shortcut (lossy-output-distribution (scaled u (sqrt eta)) s :gram gram) 1d-12)
              (format nil "eta ~S" eta))
      (let ((e (nth (prng-below prng (length shortcut)) shortcut)))
        (expect (< (abs (- (cdr e) (uniform-loss-output-probability u s (car e) eta :gram gram))) 1d-14)))
      (when (= eta 1)
        (expect (close-distributions-p (remove-if-not (lambda (e) (= (photon-count (car e)) n)) shortcut)
                                       (output-distribution u s :gram gram) 1d-14)
                "no loss gives the lossless distribution")))))

;;; ------------------------------------------------------------------
;;; F5.3  The double sum over sign vectors, against other ways to the same
;;; numbers: 0.3.0's sum over permutations (tests/reference.lisp), exact
;;; integer arithmetic, and the two limits where a permanent is enough.

(deftest sign-pairs-match-the-permutation-sum
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Partially distinguishable probabilities by the double sum over sign vectors equal the sum over all permutations of 0.3.0 within 1e-13: without loss, with the same loss in every mode, and with loss between two networks, for 1 to 5 photons in 1 to 4 modes, bunched or not, with internal states of 1 to 5 dimensions")
  (with-factors ((m (integers 1 4)) (n (integers 1 5)) (d (integers 1 5)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (transmission (random-contraction prng m))
           (eta (prng-float prng))
           (s (random-input prng m n))
           (gram (gram-matrix (random-states prng n d)))
           (patterns (output-patterns m n :at-most t))
           (tpattern (nth (prng-below prng (length patterns)) patterns)))
      (flet ((agree (what value reference)
               (expect (< (abs (- value reference)) 1d-13)
                       (format nil "~A, ~S to ~S: ~S, reference ~S" what s tpattern value reference))))
        (when (= n (photon-count tpattern))
          (agree "no loss" (output-probability u s tpattern :gram gram)
                 (cl-photonic/tests/reference::partially-distinguishable-probability u s tpattern gram)))
        (agree "uniform loss" (uniform-loss-output-probability u s tpattern eta :gram gram)
               (cl-photonic/tests/reference::uniform-loss-probability u s tpattern eta gram))
        (when (<= n 4)
          (agree "general loss" (lossy-output-probability transmission s tpattern :gram gram)
                 (cl-photonic/tests/reference::lossy-probability transmission s tpattern gram)))))))

(defun exact-number (z)
  "The complex double-float Z times 2^50, rounded to whole parts."
  (flet ((whole (x) (round (* (rational x) (expt 2 50)))))
    (complex (whole (realpart z)) (whole (imagpart z)))))

(defun exact-interference (unitary input-modes output-modes gram)
  "The sum over pairs of permutations s, r of prod_j A[j, s(j)]
conj(A[j, r(j)]) S[r(j), s(j)], for the photons in INPUT-MODES to be
detected in OUTPUT-MODES, in exact integer arithmetic on entries rounded to
50 bits: detector by detector, the partial sums kept by which photons s and
r have used, so that no term is ever cancelled by a sign."
  (let* ((n (length input-modes))
         (a (make-array (list n n)))
         (s (make-array (list n n)))
         (sums (make-hash-table :test #'eql)))
    (loop for r in output-modes
          for j from 0
          do (loop for c in input-modes
                   for k from 0
                   do (setf (aref a j k) (exact-number (aref unitary r c)))))
    (dotimes (j n) (dotimes (k n) (setf (aref s j k) (exact-number (aref gram j k)))))
    (setf (gethash 0 sums) 1)
    (dotimes (j n)
      (let ((next (make-hash-table :test #'eql)))
        (maphash (lambda (key sum)
                   (multiple-value-bind (used-s used-r) (floor key (ash 1 n))
                     (dotimes (k n)
                       (unless (logbitp k used-s)
                         (let ((left (* sum (aref a j k))))
                           (dotimes (l n)
                             (unless (logbitp l used-r)
                               (incf (gethash (+ (* (logior used-s (ash 1 k)) (ash 1 n)) (logior used-r (ash 1 l))) next 0)
                                     (* left (conjugate (aref a j l)) (aref s l k))))))))))
                 sums)
        (setf sums next)))
    (coerce (/ (realpart (gethash (1- (ash 1 (* 2 n))) sums)) (expt 2 (* 150 n))) 'double-float)))

(deftest sign-pairs-match-exact-arithmetic
    (:suite photons :trials 12 :evidence (:max-failure-rate 1/4)
     :claim "Partially distinguishable probabilities equal, within 1e-13, the same sum in exact integer arithmetic, for 2 to 6 photons in 1 to 6 modes, bunched or not")
  (with-factors ((m (integers 1 6)) (n (integers 2 6)) (d (integers 1 6)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (s (random-input prng m n))
           (tpattern (random-input prng m n))
           (gram (gram-matrix (random-states prng n d)))
           (norm (exact-interference (identity-matrix m) (occupied-modes s) (occupied-modes s) gram))
           (exact (/ (exact-interference u (occupied-modes s) (occupied-modes tpattern) gram)
                     (* (/ norm (reduce #'* (mapcar #'factorial s))) (reduce #'* (mapcar #'factorial tpattern))))))
      (expect (< (abs (- exact (output-probability u s tpattern :gram gram))) 1d-13)
              (format nil "~S to ~S: exact ~S" s tpattern exact)))))

(deftest gram-photon-counts-known (:suite photons :claim "With a Gram matrix, a lossless network never changes the photon number, a lossy one never raises it, and no photons go to no photons")
  (let ((gram (uniform-gram-matrix 2 1/2)) (half (scaled (balanced) (sqrt 0.5d0))))
    (expect-equal 0d0 (output-probability (balanced) '(1 1) '(1 0) :gram gram))
    (expect-equal 0d0 (output-probability (balanced) '(1 1) '(2 1) :gram gram))
    (expect-equal 0d0 (lossy-output-probability half '(1 1) '(2 1) :gram gram))
    (expect-equal 0d0 (uniform-loss-output-probability (balanced) '(1 1) '(2 1) 1/2 :gram gram))
    (expect-equal 1d0 (output-probability (balanced) '(0 0) '(0 0) :gram (make-complex-matrix 0 0)))))

(deftest sign-pairs-in-chunks
    (:suite photons :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "The double sum over sign vectors can start at any vector, and gives the same bits whatever the order in which its chunks are computed, for 1 to 8 photons with and without loss")
  (with-factors ((n (integers 1 8)) (lost (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (lost (min n lost))
           (m (max 2 n))
           (w (loss-dilation (random-contraction prng m)))
           (transmission (make-complex-matrix m m))
           (lost-light (make-complex-matrix m m)))
      (dotimes (i m)
        (dotimes (j m)
          (setf (aref transmission i j) (aref w i j)
                (aref lost-light i j) (aref w (+ i m) j))))
      (multiple-value-bind (re im exponent)
          (cl-photonic/photons::interference-slices
           transmission lost-light (occupied-modes (random-input prng m n))
           (occupied-modes (random-input prng m (- n lost))) (gram-matrix (random-states prng n 3)))
        (declare (ignore exponent))
        (when re
          (check-chunks (lambda (first count) (cl-photonic/photons::sign-pairs-chunk re im n first count))
                        (ash 1 (1- n)) 4))))))

(deftest sign-pairs-reach-the-limits
    (:suite photons :trials 5 :evidence (:max-failure-rate 1/2)
     :claim "Past the reach of the permutation sum, the double sum gives the two known limits: a Gram matrix of ones the indistinguishable probability, by one permanent, and the identity the classical one, the permanent of the squared moduli, both within 1e-13, for 6 to 9 photons")
  (with-factors ((n (integers 6 9)) (seed (seeds)))
    (sign-pairs-limits n seed)))

(defun sign-pairs-limits (photons seed)
  "Expect the double sum's two limits, for PHOTONS photons one to a mode
through a Haar-random network from SEED with two modes to spare."
  (let* ((m (+ photons 2))
         (u (haar seed m))
         (s (append (make-list photons :initial-element 1) '(0 0)))
         (tpattern (append '(0 0) (make-list photons :initial-element 1)))
         (moduli (make-complex-matrix photons photons)))
    (dotimes (j photons)
      (dotimes (k photons)
        (setf (aref moduli j k) (complex (expt (abs (aref u (+ j 2) k)) 2) 0d0))))
    (expect (< (abs (- (output-probability u s tpattern) (output-probability u s tpattern :gram (uniform-gram-matrix photons 1)))) 1d-13)
            "identical photons")
    (expect (< (abs (- (realpart (permanent moduli)) (output-probability u s tpattern :gram (uniform-gram-matrix photons 0)))) 1d-13)
            "photons told apart")))

(deftest sign-pairs-do-not-underflow (:suite photons :claim "With underflow trapped, the cases that stopped 0.3.0's continuous integration on CLISP, and two more that trap on SBCL, give their distributions; and through a network of amplitudes near 1e-65, one of three partially distinguishable photons survives with a right, tiny probability")
  (flet ((replay (prng m n d)
           (multiple-value-bind (u etas s states) (random-lossy-case prng m n d)
             (let ((dist (with-strict-float-traps
                           (lossy-output-distribution (matrix* u (diagonal (mapcar #'sqrt etas))) s :gram (and states (gram-matrix states))))))
               (expect (matches-table-p dist (input-loss-reference u etas s states) 1d-12) (format nil "~D modes, ~S" m s))))))
    ;; the failing trial of LOSSY-INPUT-LOSS-MATCHES-FOCK-SPACE
    (replay (make-prng 1069989597870170130) 3 3 1)
    (dolist (seed '(12646235506084915210 6924417584057760695))
      (let* ((prng (make-prng seed))
             (m (1+ (prng-below prng 3)))
             (n (prng-below prng 4)))
        (replay prng m n (prng-below prng 3)))))
  (let* ((dark (scaled (haar 5 3) 1d-65))
         (gram (uniform-gram-matrix 3 1/2))
         (p (with-strict-float-traps (lossy-output-probability dark '(1 1 1) '(1 0 0) :gram gram)))
         (exact (loop for k below 3 sum (expt (abs (aref (haar 5 3) 0 k)) 2))))
    (expect (< (abs (- 1 (/ p (* exact 1d-130)))) 1d-12) (format nil "~S" p))
    (expect-equal 0d0 (with-strict-float-traps (lossy-output-probability dark '(1 1 1) '(1 1 1) :gram gram))
                  :description "1e-390 is below every double-float")))

(deftest uniform-loss-known (:suite photons :claim "The uniform-loss shortcut gives the known answers, accepts transmissions from 0 to 1 and refuses others")
  (expect (< (abs (- 0.09d0 (uniform-loss-output-probability (identity-matrix 2) '(1 1) '(1 1) 0.3d0))) 1d-15))
  (expect (< (abs (- 0.21d0 (uniform-loss-output-probability (identity-matrix 2) '(1 1) '(1 0) 0.3d0))) 1d-15))
  (expect (< (abs (- 0.42d0 (uniform-loss-output-probability (identity-matrix 1) '(2) '(1) 0.3d0))) 1d-15) "2 eta (1 - eta)")
  (expect-equal 1d0 (uniform-loss-output-probability (balanced) '(1 1) '(0 0) 0))
  (expect-equal 0d0 (uniform-loss-output-probability (balanced) '(1 0) '(1 1) 1/2))
  (expect-argument-error (transmission uniform-loss-output-probability) (uniform-loss-output-probability (balanced) '(1 0) '(1 0) 1.5))
  (expect-argument-error (transmission uniform-loss-output-distribution) (uniform-loss-output-distribution (balanced) '(1 0) -0.1))
  (expect-argument-error (transmission uniform-loss-output-distribution) (uniform-loss-output-distribution (balanced) '(1 0) #C(0.5 0.1)))
  (expect-argument-error (unitary uniform-loss-output-distribution) (uniform-loss-output-distribution (make-complex-matrix 2 3) '(1 0) 1))
  (expect (typep (nth-value 1 (ignore-errors (uniform-loss-output-distribution (cm '(1 1) '(0 1)) '(1 0) 1)))
                 'not-unitary)))

;;; ------------------------------------------------------------------
;;; F5.4  Ancillas, heralding and postselection

(deftest ancillas-known (:suite photons :claim "EMBED-UNITARY places a network on chosen modes; heralding the Hong-Ou-Mandel pair on an empty mode leaves two photons in the other with success 1/2; postselection, marginals and pattern probabilities give the known answers")
  (let* ((bs (balanced))
         (e (embed-unitary bs '(3 1) 4))
         (h (sqrt 0.5d0)))
    (expect (unitaryp e))
    (expect-equal (list #C(1d0 0d0) #C(1d0 0d0)) (list (aref e 0 0) (aref e 2 2)) :description "the identity on modes 0 and 2")
    (expect (< (abs (- (aref e 3 3) h)) 1d-16) "mode 3 plays the network's mode 0")
    (expect (< (abs (- (aref e 1 1) (- h))) 1d-16) "mode 1 plays its mode 1")
    (expect (< (abs (- (aref e 1 3) h)) 1d-16))
    (expect-equal #C(0d0 0d0) (aref e 0 3)))
  (expect (< (frobenius-distance (embed-unitary (balanced) '(0 1) 2) (balanced)) 1d-16) "on every mode it is the network")
  (expect-equal '(0 0) (array-dimensions (embed-unitary (identity-matrix 0) '() 0)))
  (let ((dist (output-distribution (balanced) '(1 1))))
    (multiple-value-bind (conditional success) (herald dist '(1) '(0))
      (expect-equal '((2)) (mapcar #'car conditional))
      (expect (< (abs (- 1 (cdr (first conditional)))) 1d-15))
      (expect (< (abs (- 0.5d0 success)) 1d-15)))
    (expect-equal (list nil 0d0) (multiple-value-list (herald dist '(1) '(1))) :description "a herald that never fires")
    (multiple-value-bind (conditional success) (postselect dist (lambda (p) (= (first p) 2)))
      (expect-equal '((2 0)) (mapcar #'car conditional))
      (expect (< (abs (- 0.5d0 success)) 1d-15)))
    (expect-equal (list nil 0d0) (multiple-value-list (postselect dist (lambda (p) (equal p '(1 1)))))
                  :description "no coincidences to postselect")
    (expect-equal '((0) (1) (2)) (mapcar #'car (marginal-distribution dist '(1)))
                  :description "fewer photons first")
    (expect (< (abs (- 0.5d0 (pattern-probability dist '(0 2)))) 1d-15))
    (expect-equal 0d0 (pattern-probability dist '(3 0)))
    (expect-equal 0d0 (pattern-probability '() '(1))))
  (multiple-value-bind (conditional success) (herald '(((1 0 2) . 1/4) ((0 1 2) . 1/4) ((1 1 0) . 1/2)) '(2) '(2))
    (expect-equal '(((1 0) . 0.5d0) ((0 1) . 0.5d0)) conditional)
    (expect-equal 0.5d0 success))
  (expect-equal '(((0 1) . 1d0)) (marginal-distribution '(((1 0 1) . 1)) '(1 2)))
  (expect-equal '(((2 1) . 1d0)) (marginal-distribution '(((1 0 2) . 1)) '(2 0)) :description "in the order of MODES")
  (expect-equal '((() . 1d0)) (marginal-distribution '(((1 0 1) . 1)) '()))
  (expect-equal (list '() 0d0) (multiple-value-list (herald '() '(0) '(1))))
  (expect-argument-error (modes embed-unitary) (embed-unitary (balanced) '(0 0) 3))
  (expect-argument-error (modes embed-unitary) (embed-unitary (balanced) '(0 3) 3))
  (expect-argument-error (total-modes embed-unitary) (embed-unitary (balanced) '(0 1) -2))
  (expect (typep (nth-value 1 (ignore-errors (embed-unitary (cm '(1 1) '(1 1)) '(0 1) 2))) 'not-unitary))
  (expect-argument-error (unitary embed-unitary) (embed-unitary (make-complex-matrix 2 3) '(0 1) 2))
  (expect (typep (nth-value 1 (ignore-errors (embed-unitary (balanced) '(0 1 2) 3))) 'dimension-mismatch))
  (expect-argument-error (modes herald) (herald '(((1 0) . 1)) '(2) '(0)))
  (expect-argument-error (modes herald) (herald '(((1 0) . 1)) '(a) '(0)))
  (expect-argument-error (modes marginal-distribution) (marginal-distribution '(((1 0) . 1)) '(-1)))
  (expect-argument-error (pattern herald) (herald '(((1 0) . 1)) '(1) '(x)))
  (expect (typep (nth-value 1 (ignore-errors (herald '(((1 0) . 1)) '(1) '(0 0)))) 'dimension-mismatch))
  (expect-argument-error (distribution herald) (herald '(((1 0) . -1)) '(1) '(0)))
  (expect-argument-error (predicate postselect) (postselect '(((1 0) . 1)) 'car))
  (expect-argument-error (distribution postselect) (postselect '(((1 0) . 1) . x) #'identity))
  (expect-argument-error (modes marginal-distribution) (marginal-distribution '(((1 0) . 1)) '(0 0)))
  (expect-argument-error (pattern pattern-probability) (pattern-probability '(((1 0) . 1)) 'p))
  (expect-argument-error (distribution pattern-probability) (pattern-probability '((1 0)) '(1 0))))

(deftest heralding-is-postselection-and-marginal
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Heralding on ancilla modes equals postselecting on their pattern and taking the marginal on the other modes: its success probability is the herald's marginal probability, its distribution sums to 1, and every one of these keeps pattern order")
  (with-factors ((m (integers 2 4)) (n (integers 0 4)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (u (haar (prng-below prng (expt 2 40)) m))
           (dist (detect-distribution (output-distribution u (random-input prng m n))
                                      (if (zerop (prng-below prng 3)) :threshold :number-resolving)))
           (ancillas (loop for k below m when (zerop (prng-below prng 2)) collect k))
           (others (loop for k below m unless (member k ancillas) collect k))
           (herald-pattern (restrict-pattern (car (nth (prng-below prng (length dist)) dist)) ancillas)))
      (multiple-value-bind (conditional success) (herald dist ancillas herald-pattern)
        (multiple-value-bind (selected selected-success)
            (postselect dist (lambda (p) (equal (restrict-pattern p ancillas) herald-pattern)))
          (expect (< (abs (- success selected-success)) 1d-15))
          (expect (< (abs (- success (pattern-probability (marginal-distribution dist ancillas) herald-pattern))) 1d-14))
          (if (zerop success)
              (expect (null conditional))
              (progn
                (expect (< (abs (- 1 (total-probability conditional))) 1d-12))
                (expect (sorted-by-pattern-p conditional))
                (expect (close-distributions-p conditional (marginal-distribution selected others) 1d-15)))))))))

(defun restrict-pattern (pattern modes)
  "The counts of PATTERN in MODES, in their order."
  (mapcar (lambda (m) (nth m pattern)) modes))

(deftest ancilla-photons-pass-untouched
    (:suite photons :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "A network embedded beside ancilla modes leaves the ancilla photons where they are: heralding on their input pattern succeeds with probability 1 and gives the network's own distribution, and the marginal on the signal modes is that distribution too")
  (with-factors ((k (integers 1 3)) (extra (integers 1 2)) (n (integers 0 3)) (a (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (total (+ k extra))
           (u (haar (prng-below prng (expt 2 40)) k))
           ;; The signal modes, in a random order, and the ancilla modes.
           (signal (let ((modes (loop for i below total collect i)) (chosen '()))
                     (dotimes (i k (nreverse chosen))
                       (let ((pick (nth (prng-below prng (length modes)) modes)))
                         (push pick chosen)
                         (setf modes (remove pick modes))))))
           (ancillas (loop for i below total unless (member i signal) collect i))
           (signal-input (random-input prng k n))
           (ancilla-input (random-input prng extra a))
           (input (make-list total :initial-element 0)))
      (loop for mode in signal for c in signal-input do (setf (nth mode input) c))
      (loop for mode in ancillas for c in ancilla-input do (setf (nth mode input) c))
      (let ((dist (output-distribution (embed-unitary u signal total) input))
            (own (output-distribution u signal-input)))
        (multiple-value-bind (conditional success) (herald dist ancillas ancilla-input)
          (expect (< (abs (- 1 success)) 1d-12))
          ;; HERALD lists the other modes in increasing order; reorder to SIGNAL's.
          (let* ((sorted (sort (copy-list signal) #'<))
                 (reordered (marginal-distribution (mapcar (lambda (e) (cons (car e) (cdr e))) conditional)
                                                   (mapcar (lambda (m) (position m sorted)) signal))))
            (expect (close-supports-p reordered own 1d-12))))
        (expect (close-supports-p (marginal-distribution dist signal) own 1d-12))))))

(deftest postselect-passes-a-copy (:suite photons :claim "POSTSELECT's predicate gets a copy of each pattern, so changing it leaves the distribution alone; always true keeps the merged distribution, with success its total")
  (let ((dist (list (cons (list 1 0) 0.25d0) (cons (list 0 1) 0.75d0))))
    (postselect dist (lambda (p) (setf (first p) 9) t))
    (expect-equal '(((1 0) . 0.25d0) ((0 1) . 0.75d0)) dist)
    (multiple-value-bind (kept success) (postselect dist (constantly t))
      (expect-equal dist kept)
      (expect-equal 1d0 success)))
  (multiple-value-bind (kept success) (postselect '(((1) . 1/4) ((1) . 1/4)) (constantly t))
    (expect-equal '(((1) . 1d0)) kept :description "merged and normalised")
    (expect-equal 0.5d0 success)))

;;; ------------------------------------------------------------------
;;; Limits

(deftest photons-limits (:suite photons :claim "The probability functions refuse more photons than *PHOTON-LIMIT*, and more partially distinguishable photons than *DISTINGUISHABILITY-LIMIT*, with PHOTON-LIMIT-EXCEEDED from the function called, and reject limits out of range")
  (expect-equal 13 *distinguishability-limit* :description "the default, from the timing table in docs/photons.md")
  (flet ((refusal (thunk)
           (handler-case (progn (funcall thunk) :no-error)
             (photon-limit-exceeded (c) (list (photonic-condition-operator c)
                                              (photon-limit-exceeded-photons c)
                                              (photon-limit-exceeded-limit c))))))
    (let ((*photon-limit* 2))
      (expect-equal '(output-probability 3 2) (refusal (lambda () (output-probability (identity-matrix 3) '(1 1 1) '(1 1 1)))))
      (expect-equal '(transition-amplitude 3 2) (refusal (lambda () (transition-amplitude (identity-matrix 3) '(1 1 1) '(1 1 1)))))
      (expect-equal '(output-distribution 3 2) (refusal (lambda () (output-distribution (identity-matrix 1) '(3)))))
      (expect-equal '(lossy-output-distribution 3 2) (refusal (lambda () (lossy-output-distribution (identity-matrix 1) '(3)))))
      (expect-equal '(uniform-loss-output-probability 3 2)
                    (refusal (lambda () (uniform-loss-output-probability (identity-matrix 1) '(3) '(1) 1/2))))
      (expect-equal 1d0 (output-probability (identity-matrix 2) '(1 1) '(1 1)) :description "at the limit it computes"))
    (let ((*distinguishability-limit* 2))
      (expect-equal '(output-probability 3 2)
                    (refusal (lambda () (output-probability (identity-matrix 3) '(1 1 1) '(1 1 1) :gram (uniform-gram-matrix 3 0)))))
      (expect-equal :no-error (refusal (lambda () (output-probability (identity-matrix 3) '(1 1 1) '(1 1 1))))
                    :description "without a Gram matrix only *PHOTON-LIMIT* applies"))
    (let ((*distinguishability-limit* 21))
      (expect-argument-error (*distinguishability-limit* output-probability)
                             (output-probability (balanced) '(1 1) '(1 1) :gram (uniform-gram-matrix 2 0))))
    (let ((*photon-limit* :many))
      (expect-argument-error (*photon-limit* output-distribution) (output-distribution (balanced) '(1 0))))))

;;; ------------------------------------------------------------------
;;; Hostile arguments

(deftest photons-argument-errors (:suite photons :claim "The photons functions reject wrong unitaries, inputs and outputs: ARGUMENT-ERROR for what isn't one, NOT-UNITARY for a matrix that isn't unitary and DIMENSION-MISMATCH for the wrong number of modes")
  (expect-argument-error (unitary output-probability) (output-probability (make-complex-matrix 2 3) '(1 0) '(1 0)))
  (expect-argument-error (input output-probability) (output-probability (balanced) '(1 . 0) '(1 0)))
  (expect-argument-error (output output-probability) (output-probability (balanced) '(1 0) '(1.0 0)))
  (expect-argument-error (input transition-amplitude) (transition-amplitude (balanced) #(1 0) '(1 0)))
  (expect-argument-error (input output-distribution) (output-distribution (balanced) '(a 0)))
  (expect (typep (nth-value 1 (ignore-errors (output-probability (cm '(1 1) '(0 1)) '(1 0) '(1 0)))) 'not-unitary))
  (expect-equal '(output-distribution (2) (3))
                (handler-case (output-distribution (balanced) '(1 0 0))
                  (dimension-mismatch (c) (list (photonic-condition-operator c)
                                                (dimension-mismatch-expected c) (dimension-mismatch-actual c)))))
  (expect (typep (nth-value 1 (ignore-errors (transition-amplitude (balanced) '(1 0) '(1)))) 'dimension-mismatch))
  (expect (typep (nth-value 1 (ignore-errors (lossy-output-probability (cm '(0.5)) '(1 0) '(1)))) 'dimension-mismatch)))

(defun photons-hostile-calls (x)
  "One call of each photons operator with X in a place that wants
something else."
  (let ((bs (balanced))
        (size (if (integerp x) (min x 4) x)))
    (list (lambda () (fock-state-p x))
          (lambda () (make-fock-state size))
          (lambda () (make-fock-state 2 x))
          (lambda () (occupied-modes x))
          (lambda () (photon-count x))
          (lambda () (output-patterns size 2))
          (lambda () (output-patterns 2 size))
          (lambda () (transition-amplitude x '(1 0) '(1 0)))
          (lambda () (transition-amplitude bs x '(1 0)))
          (lambda () (transition-amplitude bs '(1 0) x))
          (lambda () (output-probability bs '(1 1) '(2 0) :gram x))
          (lambda () (output-distribution x '(1 0)))
          (lambda () (output-distribution bs x))
          (lambda () (detect-pattern x :threshold))
          (lambda () (detect-pattern '(1) x))
          (lambda () (detect-distribution x :threshold))
          (lambda () (detect-distribution '(((1) . 1)) x))
          (lambda () (loss-dilation x))
          (lambda () (lossy-output-probability x '(1) '(1)))
          (lambda () (lossy-output-distribution bs x))
          (lambda () (uniform-loss-output-probability bs '(1 0) '(1 0) x))
          (lambda () (uniform-loss-output-distribution x '(1 0) 1))
          (lambda () (gram-matrix x))
          (lambda () (gram-matrix (list x)))
          (lambda () (uniform-gram-matrix size 0))
          (lambda () (uniform-gram-matrix 2 x))
          (lambda () (embed-unitary x '(0) 1))
          (lambda () (embed-unitary bs x 3))
          (lambda () (embed-unitary bs '(0 1) size))
          (lambda () (marginal-distribution x '(0)))
          (lambda () (marginal-distribution '(((1 0) . 1)) x))
          (lambda () (herald x '(0) '(1)))
          (lambda () (herald '(((1 0) . 1)) x '(1)))
          (lambda () (herald '(((1 0) . 1)) '(0) x))
          (lambda () (postselect x #'identity))
          (lambda () (postselect '(((1 0) . 1)) x))
          (lambda () (pattern-probability x '(1)))
          (lambda () (pattern-probability '(((1 0) . 1)) x)))))

(deftest photons-hostile-arguments (:suite photons :claim "Every photons operator, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (loop for call in (photons-hostile-calls x)
          for which from 0
          do (expect-equal :fine
                           (handler-case (progn (funcall call) :fine)
                             (photonic-error () :fine)
                             (error (c) (list :other-error (type-of c)
                                              (let ((*print-circle* t)) (princ-to-string c)))))
                           :description (let ((*print-circle* t)) (format nil "operator ~D with ~S" which x))))))

;;; ------------------------------------------------------------------

(deftest every-photons-export-is-covered (:suite photons :claim "Every symbol the photons package exports is one this suite tests, and the layer imports only the matrices and permanents symbols it needs")
  (let ((named '(fock-state-p make-fock-state occupied-modes photon-count output-patterns
                 transition-amplitude output-probability output-distribution
                 detection-types detect-pattern detect-distribution
                 loss-dilation lossy-output-probability lossy-output-distribution
                 uniform-loss-output-probability uniform-loss-output-distribution
                 gram-matrix uniform-gram-matrix *distinguishability-limit*
                 embed-unitary marginal-distribution herald postselect pattern-probability)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/photons))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (s named)
      (expect (or (fboundp s) (boundp s)) (format nil "~S is a function or a variable" s)))
    (expect (stringp (documentation '*distinguishability-limit* 'variable))))
  (flet ((imported-from (layer)
           (sort (loop for s being the present-symbols of '#:cl-photonic/photons
                       when (eq (symbol-package s) (find-package layer))
                         collect (symbol-name s))
                 #'string<)))
    (expect-equal (kernel-imports "+CHUNK-TERMS+" "COMPLEX-MATRIX-P" "MAKE-COMPLEX-MATRIX" "IDENTITY-MATRIX" "MATRIX*"
                                  "ADJOINT" "ENSURE-UNITARY" "*UNITARITY-TOLERANCE*" "FINITE-DOUBLE")
                  (imported-from '#:cl-photonic/matrices))
    (expect-equal (list "*PHOTON-LIMIT*" "ADVANCE-PRODUCT" "GRAY-CODE" "LOWEST-BIT" "PERMANENT") (imported-from '#:cl-photonic/permanents))))
