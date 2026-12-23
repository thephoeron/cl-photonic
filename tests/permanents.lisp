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
;;; Against 0.3.0 (tests/reference.lisp), and with underflow trapped

(defun zero-line-p (matrix)
  "True when a row or a column of the square MATRIX is all zeros."
  (let ((n (array-dimension matrix 0)))
    (loop for i below n
            thereis (or (loop for j below n always (zerop (aref matrix i j)))
                        (loop for j below n always (zerop (aref matrix j i)))))))

(deftest permanents-keep-their-bits
    (:suite permanents :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For random matrices and Haar-random unitaries of 1 to 12 rows, PERMANENT gives by both methods exactly the number 0.3.0 gave, since scaling by powers of two and the floors change no bit; a zero row or column gives exactly 0, where 0.3.0 could leave a rounding error")
  (with-factors ((n (integers 1 12)) (seed (seeds)) (unitary (booleans)) (method (one-of '(:glynn :ryser))))
    (let ((a (if unitary (random-unitary n :uniform (uniform-from seed)) (random-square seed n))))
      (expect-equal (if (zero-line-p a) 0 (cl-photonic/tests/reference::permanent a :method method))
                    (permanent a :method method)
                    :test #'= :description (format nil "~S on ~D rows" method n)))))

(defun shifted-matrix (matrix rows columns)
  "MATRIX with row i times 2 to the i-th of the integers ROWS and column j
times 2 to the j-th of COLUMNS."
  (let* ((n (array-dimension matrix 0)) (b (make-complex-matrix n n)))
    (dotimes (i n b)
      (dotimes (j n)
        (let ((z (aref matrix i j)) (e (+ (elt rows i) (elt columns j))))
          (setf (aref b i j) (complex (scale-float (realpart z) e) (scale-float (imagpart z) e))))))))

(defun dark-exponent (prng)
  "0, half the time, or an integer from -300 to -40."
  (if (zerop (prng-below prng 2)) 0 (- (+ 40 (prng-below prng 261)))))

(defun dense-matrix (prng n)
  "A random N x N complex matrix whose entries have parts of 1/2 to 2 in
size, with random signs."
  (flet ((part () (* (if (zerop (prng-below prng 2)) 1 -1) (+ 0.5d0 (* 1.5d0 (prng-float prng))))))
    (let ((m (make-complex-matrix n n)))
      (dotimes (k (* n n) m)
        (setf (row-major-aref m k) (complex (part) (part)))))))

(deftest permanents-of-dark-matrices
    (:suite permanents :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "With underflow trapped, scaling the rows and columns of a random matrix of 1 to 6 rows with no zero entry by powers of two between 2^-40 and 2^-300 scales its permanent, by both methods, by their product, within the rounding bound, or within 2^9 times it when two of the lines summed over differ by a factor from 2 to 2^10, since a line up to 2^8 darker than the brightest is left as it is; a part that would fall below 2^-1022 comes out as zero")
  (with-factors ((n (integers 1 6)) (seed (seeds)) (method (one-of '(:glynn :ryser))))
    (let* ((prng (make-prng seed))
           (a (dense-matrix prng n))
           (rows (loop repeat n collect (dark-exponent prng)))
           (columns (loop repeat n collect (dark-exponent prng)))
           (dark (shifted-matrix a rows columns))
           (factor (expt 2 (+ (reduce #'+ rows) (reduce #'+ columns))))
           (exact (* factor (naive-permanent a)))
           (summed (if (eq method :ryser) columns rows))
           (slack (if (loop for x in summed thereis (loop for y in summed thereis (<= 1 (- x y) 10))) 512 1))
           (bound (+ (* factor slack (rational (permanent-tolerance a))) (expt 2 -1022)))
           (value (with-strict-float-traps (permanent dark :method method))))
      (flet ((close-p (part exact) (<= (abs (- (rational part) exact)) bound)))
        (expect (close-p (realpart value) (realpart exact)) (format nil "real part ~S" (realpart value)))
        (expect (close-p (imagpart value) (imagpart exact)) (format nil "imaginary part ~S" (imagpart value)))))))

(deftest permanents-in-chunks
    (:suite permanents :trials 60 :evidence (:max-failure-rate 1/20)
     :claim "Both methods' sums can start at any term, and give the same bits whatever the order in which their chunks are computed, for matrices of 1 to 10 rows")
  (with-factors ((n (integers 1 10)) (seed (seeds)) (ryser (booleans)))
    (check-permanent-chunks (random-square seed n) n ryser)))

(defun check-permanent-chunks (matrix n ryser)
  "CHECK-CHUNKS on the kernel of Ryser's formula, or Glynn's, for MATRIX."
  (multiple-value-bind (re im) (cl-photonic/permanents::matrix-parts matrix n ryser)
    (when (cl-photonic/permanents::scale-lines re im n)
      (check-chunks (if ryser
                        (lambda (first count) (cl-photonic/permanents::ryser-chunk re im n first count))
                        (lambda (first count) (cl-photonic/permanents::glynn-chunk re im n first count)))
                    (ash 1 (if ryser n (1- n)))
                    (min 16 cl-photonic/matrices::+chunk-terms+)))))

(deftest permanents-of-several-chunks (:suite permanents :claim "Past one chunk of terms, at 14 rows by Ryser's formula and 15 by Glynn's, a unitary's permanent is still 0.3.0's within 1e-14, and its chunks' order still changes nothing")
  (loop for (method n) in '((:ryser 14) (:glynn 15))
        do (let ((u (random-unitary n :uniform (uniform-from n))))
             (expect (< (abs (- (permanent u :method method)
                                (cl-photonic/tests/reference::permanent u :method method)))
                        1d-14)
                     (format nil "~S" method))
             (multiple-value-bind (re im) (cl-photonic/permanents::matrix-parts u n (eq method :ryser))
               (cl-photonic/permanents::scale-lines re im n)
               (check-chunks (if (eq method :ryser)
                                 (lambda (first count) (cl-photonic/permanents::ryser-chunk re im n first count))
                                 (lambda (first count) (cl-photonic/permanents::glynn-chunk re im n first count)))
                             (ash 1 14) cl-photonic/matrices::+chunk-terms+)))))

(deftest permanents-do-not-underflow (:suite permanents :claim "With underflow trapped, permanents too small for a double-float are zero, tiny ones that fit are right, and small entries that decide a permanent are kept")
  (flet ((diagonal-of (n x) (let ((m (make-complex-matrix n n))) (dotimes (i n m) (setf (aref m i i) (complex x 0d0))))))
    (dolist (method (permanent-methods))
      (flet ((p (m) (with-strict-float-traps (permanent m :method method))))
        (expect-equal #C(0d0 0d0) (p (diagonal-of 13 1d-25)) :description "1e-325 is below every double-float")
        (expect (< (abs (- 1 (/ (realpart (p (diagonal-of 12 1d-25))) 1d-300))) 1d-12) "1e-300 fits")
        (expect-equal #C(1d-250 0d0) (p (cm '(1d-250))))
        ;; every term holds one entry of the dark column, or of the dark row
        (expect (< (abs (- 1 (/ (realpart (p (cm '(1 1d-200) '(1 1d-200)))) 2d-200))) 1d-15) "a dark column")
        (expect (< (abs (- 1 (/ (realpart (p (cm '(1 1) '(1d-200 1d-200)))) 2d-200))) 1d-15) "a dark row")
        (expect (< (abs (- 1 (/ (realpart (p (cm '(1d200 1) '(1 1d-200)))) 2))) 1d-14) "entries of 1e200 and 1e-200")
        ;; Two lines of ones, and 11 more with a single one, in the same place,
        ;; among entries of 2^-90, so no line is scaled.  Some terms have 12
        ;; factors of about 2^-90; the permanent, 13! 2^-900, is far below a rounding.
        (dolist (transpose '(nil t))
          (let ((m (make-complex-matrix 13 13)))
            (dotimes (i 13)
              (dotimes (j 13)
                (setf (aref m (if transpose j i) (if transpose i j))
                      (complex (if (or (< i 2) (zerop j)) 1d0 (scale-float 1d0 -90)) 0d0))))
            (expect (< (abs (p m)) 1d-9) (format nil "products of 12 dark sums~:[~;, transposed~]" transpose))))))))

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

(deftest every-permanents-export-is-covered (:suite permanents :claim "Every symbol the permanents package exports is one this suite tests, and the layer imports only COMPLEX-MATRIX-P and the kernels' arithmetic from the matrices layer")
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
    (expect-equal (kernel-imports "COMPLEX-MATRIX-P" "FLOORED") (sort imported #'string<))))
