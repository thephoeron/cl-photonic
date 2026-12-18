;;;; tests/permanents.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the permanents layer (notes/BUILD-PLAN.md, M4): Ryser's and Glynn's
;;; formulas, the naive permanent they are checked against, the photon
;;; limit, and hostile arguments.  Known answers come first, then
;;; properties over seeded random matrices and Haar-random unitaries, so
;;; every failure replays from its seed.  The helpers CM, SEEDS,
;;; RANDOM-MATRIX, UNIFORM-FROM, PERMUTATIONS and EXPECT-ARGUMENT-ERROR
;;; come from tests/matrices.lisp, HOSTILE-VALUES from tests/meshes.lisp.

;;; ------------------------------------------------------------------
;;; The naive permanent (F4.1), used only here

(defun exact-entry (z)
  "The number Z with its parts as exact rationals."
  (complex (rational (realpart z)) (rational (imagpart z))))

(defun naive-permanent (matrix)
  "The permanent of the square matrix MATRIX by its definition, the sum
over all N! permutations s of prod_i a(i, s(i)), in exact rational
arithmetic on the entries' exact values (RATIONAL of each double-float),
by expansion along the rows without signs.  It shares no code with the
library, and has no rounding error of its own: the only rounding is the
final conversion, so it is the reference the two formulas are judged by."
  (let* ((n (array-dimension matrix 0))
         (a (make-array (list n n))))
    (dotimes (i n)
      (dotimes (j n)
        (setf (aref a i j) (exact-entry (aref matrix i j)))))
    (labels ((expand (row used)
               (if (= row n)
                   1
                   (loop for j below n
                         unless (logbitp j used)
                           sum (* (aref a row j) (expand (1+ row) (logior used (ash 1 j))))))))
      (expand 0 0))))

(defun to-complex-double (z)
  "The exact number Z as a complex double-float."
  (complex (coerce (realpart z) 'double-float) (coerce (imagpart z) 'double-float)))

(defun permanent-scale (matrix)
  "A bound on the size of every term either formula adds up: the larger of
the products of the matrix's row sums and of its column sums of
|re| + |im|, at least 1.  Rounding errors are measured against it."
  (let ((n (array-dimension matrix 0)))
    (flet ((size (i j) (let ((e (aref matrix i j))) (+ (abs (realpart e)) (abs (imagpart e))))))
      (max 1d0
           (loop with p = 1d0 for i below n do (setf p (* p (loop for j below n sum (size i j)))) finally (return p))
           (loop with p = 1d0 for j below n do (setf p (* p (loop for i below n sum (size i j)))) finally (return p))))))

(defun permanent-tolerance (matrix)
  "The largest rounding error allowed in a permanent of MATRIX, relative to
PERMANENT-SCALE: each of the 2^N terms carries about N roundings of 1.1e-16,
and the errors of the terms add up like a random walk, about 2^(N/2) of
them: 2.2e-16 N 2^(N/2) times the scale.  Measured on SBCL over 800
random matrices of 1 to 8 rows, the largest error was 7.3e-17 times the
scale, and at most 0.08 of this tolerance."
  (let ((n (array-dimension matrix 0)))
    (* 2.2d-16 (max 1 n) (sqrt (expt 2d0 n)) (permanent-scale matrix))))

(defun close-number-p (a b tolerance)
  "True when the numbers A and B differ by at most TOLERANCE."
  (<= (abs (- a b)) tolerance))

(defun complex-double-number-p (z)
  "True when Z is a complex number with double-float parts, neither of
them negative zero."
  (and (complexp z)
       (typep (realpart z) 'double-float)
       (typep (imagpart z) 'double-float)
       (not (and (zerop (realpart z)) (minusp (float-sign (realpart z)))))
       (not (and (zerop (imagpart z)) (minusp (float-sign (imagpart z)))))))

(defun ones (n)
  "The N x N matrix of ones."
  (make-complex-matrix n n :initial-element 1))

(defun factorial (n) (if (< n 2) 1 (* n (factorial (1- n)))))

(defun permute-rows (matrix permutation)
  "MATRIX with row i moved to row PERMUTATION[i]."
  (let* ((n (array-dimension matrix 0)) (b (make-complex-matrix n n)))
    (dotimes (i n b)
      (dotimes (j n)
        (setf (aref b (elt permutation i) j) (aref matrix i j))))))

(defun transpose-matrix (matrix)
  "The transpose of the square MATRIX."
  (let* ((n (array-dimension matrix 0)) (b (make-complex-matrix n n)))
    (dotimes (i n b)
      (dotimes (j n)
        (setf (aref b j i) (aref matrix i j))))))

(defun random-square (seed n)
  "A random N x N complex matrix from the seed SEED (tests/matrices.lisp's
RANDOM-MATRIX: integers, zeros and double-floats in [-2, 2), sometimes a
zero column)."
  (random-matrix (make-prng seed) n n))

;;; ------------------------------------------------------------------
;;; F4.1  Known answers

(deftest naive-permanent-known (:suite permanents :claim "The tests' naive permanent gives the known permanents of small matrices exactly")
  (expect-equal 1 (naive-permanent (make-complex-matrix 0 0)) :description "the empty matrix")
  (expect-equal #C(3 -2) (naive-permanent (cm '(#C(3 -2)))))
  (expect-equal 10 (naive-permanent (cm '(1 2) '(3 4))) :description "ad + bc")
  (expect-equal 450 (naive-permanent (cm '(1 2 3) '(4 5 6) '(7 8 9))))
  (expect-equal 0 (naive-permanent (cm '(#C(0 1) 1) '(1 #C(0 1)))) :description "i i + 1 1 = 0")
  (dotimes (n 7)
    (expect-equal (factorial n) (naive-permanent (ones n)) :description (format nil "perm of the ~D x ~:*~D ones is ~:*~D!" n)))
  (expect-equal 1/4 (naive-permanent (cm '(0.5d0 0) '(0 0.5d0))) :description "exact on the entries' values"))

(deftest permanent-known (:suite permanents :claim "PERMANENT gives the known permanents of small matrices by both methods, as complex double-floats")
  (expect-equal '(:glynn :ryser) (permanent-methods))
  (expect (not (eq (permanent-methods) (permanent-methods))) "a fresh list each time")
  (dolist (method (permanent-methods))
    (flet ((p (m) (permanent m :method method)))
      (expect-equal #C(1d0 0d0) (p (make-complex-matrix 0 0)) :description (format nil "~S: the empty matrix" method))
      (expect-equal #C(3d0 -2d0) (p (cm '(#C(3 -2)))) :description (format nil "~S: a 1 x 1 matrix" method))
      (expect-equal #C(10d0 0d0) (p (cm '(1 2) '(3 4))) :description (format nil "~S: ad + bc" method))
      (expect-equal #C(450d0 0d0) (p (cm '(1 2 3) '(4 5 6) '(7 8 9))) :description (format nil "~S: 3 x 3" method))
      (expect-equal #C(0d0 0d0) (p (cm '(#C(0 1) 1) '(1 #C(0 1)))) :description (format nil "~S: i i + 1 1" method))
      (loop for n from 1 to 12
            do (expect-equal (complex (coerce (factorial n) 'double-float) 0d0) (p (ones n))
                             :description (format nil "~S: the ~D x ~:*~D ones give ~:*~D!" method n)))
      (dotimes (n 9)
        (expect-equal #C(1d0 0d0) (p (identity-matrix n)) :description (format nil "~S: identity ~D" method n)))
      (expect-equal #C(1d0 0d0) (p (permutation-matrix '(2 0 3 1))) :description (format nil "~S: a permutation" method))
      (expect-equal #C(0d0 0d0) (p (make-complex-matrix 5 5)) :description (format nil "~S: zeros" method))
      (let ((h (sqrt 0.5d0)))
        (expect (< (abs (p (cm (list h h) (list h (- h))))) 1d-16)
                (format nil "~S: the balanced beam splitter's permanent is 0 (Hong-Ou-Mandel)" method)))
      (expect (complex-double-number-p (p (ones 3))) (format nil "~S: a complex double-float, no -0.0" method))
      (expect (complex-double-number-p (p (cm '(#C(0 1))))))))
  ;; The two methods round differently on a 6-mode unitary, so its
  ;; permanent shows which method ran.
  (let ((u (random-unitary 6 :uniform (uniform-from 1))))
    (expect (/= (permanent u :method :glynn) (permanent u :method :ryser)) "the methods round differently here")
    (expect-equal (permanent u :method :glynn) (permanent u) :description "Glynn is the default")))

;;; ------------------------------------------------------------------
;;; F4.2  Cross-checks on random matrices

(deftest methods-agree-on-random-matrices
    (:suite permanents :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Ryser, Glynn and the naive permanent agree on random complex matrices of 0 to 8 rows, within the rounding bound of PERMANENT-TOLERANCE")
  (with-factors ((n (integers 0 8)) (seed (seeds)))
    (let* ((a (random-square seed n))
           (exact (naive-permanent a))
           (tolerance (permanent-tolerance a))
           (glynn (permanent a :method :glynn))
           (ryser (permanent a :method :ryser)))
      (expect (close-number-p glynn exact tolerance) (format nil "Glynn ~S, exact ~S" glynn (to-complex-double exact)))
      (expect (close-number-p ryser exact tolerance) (format nil "Ryser ~S, exact ~S" ryser (to-complex-double exact)))
      (expect (complex-double-number-p glynn))
      (expect (complex-double-number-p ryser)))))

(deftest methods-agree-on-unitaries
    (:suite permanents :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Ryser and Glynn agree within 1e-14 on Haar-random unitaries of 1 to 14 modes, whose permanents are at most 1 in modulus; to 7 modes both also agree with the naive permanent")
  (with-factors ((n (integers 1 14)) (seed (seeds)))
    (let* ((u (random-unitary n :uniform (uniform-from seed)))
           (glynn (permanent u))
           (ryser (permanent u :method :ryser)))
      (expect (close-number-p glynn ryser 1d-14) (format nil "Glynn ~S, Ryser ~S" glynn ryser))
      (expect (<= (abs glynn) (+ 1 1d-14)) "|perm U| <= 1 for a unitary U")
      (when (<= n 7)
        (let ((exact (to-complex-double (naive-permanent u))))
          (expect (close-number-p glynn exact 1d-14) (format nil "Glynn ~S, exact ~S" glynn exact))
          (expect (close-number-p ryser exact 1d-14) (format nil "Ryser ~S, exact ~S" ryser exact)))))))

(deftest permanent-symmetries
    (:suite permanents :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "The permanent is unchanged by permuting rows or columns and by transposing, and is linear in each row, by both methods")
  (with-factors ((n (integers 1 9)) (seed (seeds)) (method (one-of '(:glynn :ryser))))
    (let* ((prng (make-prng seed))
           (a (random-matrix prng n n))
           (p (draw (permutations n) prng))
           (row (prng-below prng n))
           (c (complex (- (* 4 (prng-float prng)) 2) (- (* 4 (prng-float prng)) 2)))
           (tolerance (* 4 (permanent-tolerance a)))
           (value (permanent a :method method)))
      (flet ((check (b description)
               (expect (close-number-p (permanent b :method method) value tolerance) description)))
        (check (permute-rows a p) "rows permuted")
        (check (transpose-matrix (permute-rows (transpose-matrix a) p)) "columns permuted")
        (check (transpose-matrix a) "transposed"))
      (let ((b (copy-matrix a)))
        (dotimes (j n) (setf (aref b row j) (* c (aref b row j))))
        (expect (close-number-p (permanent b :method method) (* c value) tolerance)
                "a row times c gives the permanent times c"))
      (let ((b (copy-matrix a)) (d (copy-matrix a)) (e (copy-matrix a)) (r (random-matrix prng 1 n)))
        ;; b = a with ROW replaced by r; e = a with ROW replaced by a's row + r.
        (dotimes (j n)
          (setf (aref b row j) (aref r 0 j)
                (aref e row j) (+ (aref d row j) (aref r 0 j))))
        (expect (close-number-p (permanent e :method method)
                                (+ value (permanent b :method method))
                                (* 4 (+ (permanent-tolerance e) (permanent-tolerance b))))
                "additive in a row")))))

;;; ------------------------------------------------------------------
;;; F4.2  The photon limit

(deftest photon-limit (:suite permanents :claim "PERMANENT refuses matrices larger than the photon limit with PHOTON-LIMIT-EXCEEDED, and computes those of the limit's size")
  (expect-equal 25 *photon-limit* :description "the default, from the timing table in docs/permanents.md")
  (dolist (method (permanent-methods))
    (expect-equal '(permanent 4 3)
                  (handler-case (permanent (ones 4) :limit 3 :method method)
                    (photon-limit-exceeded (c) (list (photonic-condition-operator c)
                                                     (photon-limit-exceeded-photons c)
                                                     (photon-limit-exceeded-limit c))))
                  :description (format nil "~S: four photons past a limit of three" method))
    (expect-equal #C(6d0 0d0) (permanent (ones 3) :limit 3 :method method) :description "at the limit it computes")
    (expect-equal #C(1d0 0d0) (permanent (make-complex-matrix 0 0) :limit 0 :method method) :description "a limit of 0 allows only the empty matrix")
    (expect (typep (nth-value 1 (ignore-errors (permanent (ones 1) :limit 0 :method method))) 'photon-limit-exceeded)))
  (let ((*photon-limit* 2))
    (expect (typep (nth-value 1 (ignore-errors (permanent (ones 3)))) 'photon-limit-exceeded)
            "binding *PHOTON-LIMIT* lowers the default")
    (expect-equal #C(6d0 0d0) (permanent (ones 3) :limit 3) :description ":LIMIT overrides it"))
  (let ((*photon-limit* 26))
    (expect-equal '(permanent 27 26)
                  (handler-case (permanent (make-complex-matrix 27 27))
                    (photon-limit-exceeded (c) (list (photonic-condition-operator c)
                                                     (photon-limit-exceeded-photons c)
                                                     (photon-limit-exceeded-limit c))))
                  :description "refused before any work: 27 photons with the limit at 26"))
  (expect (typep (nth-value 1 (ignore-errors (permanent (make-complex-matrix 63 63) :limit 62))) 'photon-limit-exceeded)
          "62 is the largest limit")
  (expect-argument-error (limit permanent) (permanent (ones 2) :limit 63))
  (expect-argument-error (limit permanent) (permanent (ones 2) :limit -1))
  (expect-argument-error (limit permanent) (permanent (ones 2) :limit 2.0))
  (expect-argument-error (limit permanent) (permanent (ones 2) :limit nil))
  (let ((*photon-limit* :lots))
    (expect-argument-error (limit permanent) (permanent (ones 2)))))

;;; ------------------------------------------------------------------
;;; Hostile arguments

(deftest permanent-argument-errors (:suite permanents :claim "PERMANENT rejects what isn't a square complex matrix, an unknown method and a bad limit with ARGUMENT-ERROR")
  (expect-argument-error (matrix permanent) (permanent (make-complex-matrix 2 3)))
  (expect-argument-error (matrix permanent) (permanent (make-array '(2 2) :initial-element 1)))
  (expect-argument-error (matrix permanent) (permanent (make-array '(2 2) :initial-element #C(1.0 0.0))))
  (expect-argument-error (matrix permanent) (permanent '((1 2) (3 4))))
  (expect-argument-error (matrix permanent) (permanent (make-array 4 :initial-element #C(1d0 0d0))))
  (expect-argument-error (method permanent) (permanent (ones 2) :method :naive))
  (expect-argument-error (method permanent) (permanent (ones 2) :method nil))
  (expect-argument-error (method permanent) (permanent (ones 2) :method "glynn")))

(defun permanent-hostile-calls (x)
  "One call of PERMANENT with X in each place that wants something else."
  (list (lambda () (permanent x))
        (lambda () (permanent (ones 2) :method x))
        (lambda () (permanent (ones 2) :limit x))))

(deftest permanent-hostile-arguments (:suite permanents :claim "PERMANENT, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (loop for call in (permanent-hostile-calls x)
          for which from 0
          do (expect-equal :fine
                           (handler-case (progn (funcall call) :fine)
                             (photonic-error () :fine)
                             (error (c) (list :other-error (type-of c)
                                              (let ((*print-circle* t)) (princ-to-string c)))))
                           :description (let ((*print-circle* t)) (format nil "place ~D with ~S" which x))))))

;;; ------------------------------------------------------------------

(deftest every-permanents-export-is-covered (:suite permanents :claim "Every symbol the permanents package exports is one this suite tests, and the layer imports only COMPLEX-MATRIX-P from the matrices layer")
  (let ((named '(permanent permanent-methods *photon-limit*)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/permanents))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (expect (fboundp 'permanent))
    (expect (fboundp 'permanent-methods))
    (expect (boundp '*photon-limit*))
    (expect (stringp (documentation '*photon-limit* 'variable))))
  (let ((imported (loop for s being the present-symbols of '#:cl-photonic/permanents
                        when (eq (symbol-package s) (find-package '#:cl-photonic/matrices))
                          collect (symbol-name s))))
    (expect-equal (list "COMPLEX-MATRIX-P") imported)))
