;;;; tests/matrices.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the matrices layer (notes/BUILD-PLAN.md, M2): known answers first,
;;; then properties over seeded random matrices, then the statistical test
;;; of the Haar distribution.  Every random matrix is drawn from the trial's
;;; PRNG, so every failure replays from its seed.

;;; ------------------------------------------------------------------
;;; Helpers and generators

(defun cm (&rest rows)
  "A complex matrix with ROWS as its rows."
  (make-complex-matrix (length rows) (if rows (length (first rows)) 0) :initial-contents rows))

(defun entries (matrix)
  "The entries of MATRIX as a list of rows."
  (loop for i below (array-dimension matrix 0)
        collect (loop for j below (array-dimension matrix 1) collect (aref matrix i j))))

(defun same-entries-p (a b)
  "True when the matrices A and B have the same dimensions and equal entries."
  (and (equal (array-dimensions a) (array-dimensions b))
       (dotimes (i (array-total-size a) t)
         (unless (= (row-major-aref a i) (row-major-aref b i)) (return nil)))))

(defun close-p (a b &optional (tolerance 1d-12))
  "True when the matrices A and B have the same dimensions and their
Frobenius distance is at most TOLERANCE times (1 + the larger norm)."
  (and (equal (array-dimensions a) (array-dimensions b))
       (<= (frobenius-distance a b)
           (* tolerance (+ 1 (max (frobenius-norm a) (frobenius-norm b)))))))

(defun random-entry (prng)
  "A complex number with real and imaginary parts in [-2, 2): sometimes
integers, sometimes zero, mostly double-floats."
  (case (prng-below prng 6)
    (0 0)
    (1 (complex (- (prng-below prng 5) 2) (- (prng-below prng 5) 2)))
    (t (complex (- (* 4 (prng-float prng)) 2d0) (- (* 4 (prng-float prng)) 2d0)))))

(defun random-matrix (prng rows columns)
  "A ROWS x COLUMNS complex matrix of RANDOM-ENTRY values; a quarter of the
time one of its columns is made zero, so rank-deficient matrices occur."
  (let ((m (make-complex-matrix rows columns
                                :initial-contents (loop repeat rows
                                                        collect (loop repeat columns
                                                                      collect (random-entry prng))))))
    (when (and (plusp columns) (zerop (prng-below prng 4)))
      (let ((j (prng-below prng columns)))
        (dotimes (i rows) (setf (aref m i j) #C(0d0 0d0)))))
    m))

(defun matrices (rows columns)
  "A generator of ROWS x COLUMNS random complex matrices."
  (make-generator (lambda (prng) (random-matrix prng rows columns))
                  (format nil "~D x ~D complex matrices" rows columns)))

(defun seeds ()
  "Seeds for a PRNG, so that a test can draw many numbers from one factor."
  (integers 0 (1- (expt 2 62))))

(defun uniform-from (seed)
  "A function of no arguments returning double-floats uniform in [0, 1),
from a cl-falsify PRNG seeded with SEED."
  (let ((prng (make-prng seed)))
    (lambda () (prng-float prng))))

(defun permutations (n)
  "A generator of random permutations of 0 .. N-1, as lists (Fisher-Yates)."
  (make-generator (lambda (prng)
                    (let ((v (make-array n)))
                      (dotimes (i n) (setf (aref v i) i))
                      (loop for i from (1- n) downto 1
                            do (rotatef (aref v i) (aref v (prng-below prng (1+ i)))))
                      (coerce v 'list)))
                  (format nil "permutations of ~D" n)))

(defun upper-triangular-p (matrix)
  "True when every entry of MATRIX below its diagonal is exactly zero."
  (loop for i below (array-dimension matrix 0)
        always (loop for j below (min i (array-dimension matrix 1))
                     always (zerop (aref matrix i j)))))

(defmacro expect-argument-error ((name &optional operator) form)
  "Expect FORM to signal ARGUMENT-ERROR about the argument NAME, from OPERATOR
when given.  Argument names are the library's own symbols, mostly internal
to its packages, so they are compared by name."
  `(expect-equal '(,(symbol-name name) ,@(when operator (list operator)))
                 (handler-case (progn ,form '(:no-error))
                   (argument-error (c)
                     (list* (symbol-name (argument-error-name c))
                            ,(when operator '(list (photonic-condition-operator c))))))
                 :description ,(format nil "~S signals ARGUMENT-ERROR about ~S" form name)))

(defmacro with-strict-float-traps (&body body)
  "Run BODY with floating-point underflow and overflow signalled, as
CLISP and ABCL signal underflow by default.  On SBCL, whose default
leaves underflow quiet, the traps are set for BODY and restored after it;
elsewhere BODY runs as the implementation has its traps."
  #+sbcl `(let ((modes (sb-int:get-floating-point-modes)))
            (unwind-protect
                 (progn (sb-int:set-floating-point-modes
                         :traps '(:underflow :overflow :invalid :divide-by-zero))
                        ,@body)
              (apply #'sb-int:set-floating-point-modes modes)))
  #-sbcl `(progn ,@body))

(defmacro with-quiet-float-traps (&body body)
  "Run BODY with no floating-point trap set, so that an overflow gives an
infinity, as it may where the default is to signal nothing.  On SBCL the
traps are taken off for BODY and restored after it; elsewhere BODY runs as
the implementation has its traps."
  #+sbcl `(let ((modes (sb-int:get-floating-point-modes)))
            (unwind-protect
                 (progn (sb-int:set-floating-point-modes :traps '())
                        ,@body)
              (apply #'sb-int:set-floating-point-modes modes)))
  #-sbcl `(progn ,@body))

(defparameter *beyond-range* (list (expt 10 400) (- (expt 10 400)) (/ (expt 10 400) 3))
  "Reals too large for a double-float.")

(defmacro expect-range-error ((name operator) (variable) form)
  "Expect FORM to signal ARGUMENT-ERROR from OPERATOR about the argument
NAME with VARIABLE each of *BEYOND-RANGE*, whether or not overflow is
trapped."
  `(dolist (,variable *beyond-range*)
     (expect-argument-error (,name ,operator) ,form)
     (with-quiet-float-traps (expect-argument-error (,name ,operator) ,form))))

;;; ------------------------------------------------------------------
;;; F2.1  The complex matrix core: known answers

(deftest construction-known (:suite matrices :claim "MAKE-COMPLEX-MATRIX makes specialised complex double-float matrices from an element, lists or an array")
  (let ((m (make-complex-matrix 2 3 :initial-element 1)))
    (expect-equal '(2 3) (array-dimensions m))
    (expect-equal (upgraded-array-element-type '(complex double-float)) (array-element-type m)
                  :description "specialised where the implementation offers it")
    (expect (every (lambda (e) (and (typep e '(complex double-float)) (= e 1))) (apply #'append (entries m)))
            "every entry is the complex double-float 1"))
  (let ((m (make-complex-matrix 2 2 :initial-contents '((1 #C(0 2)) (1/2 -3.5)))))
    (expect-equal (list (list #C(1d0 0d0) #C(0d0 2d0)) (list #C(0.5d0 0d0) #C(-3.5d0 0d0))) (entries m))
    (expect (typep (aref m 0 0) '(complex double-float)) "a real entry is still a complex")
    (expect (same-entries-p m (make-complex-matrix 2 2 :initial-contents (make-array '(2 2) :initial-contents '((1 #C(0 2)) (1/2 -3.5)))))
            "a two-dimensional array gives the same matrix")
    (expect (same-entries-p m (make-complex-matrix 2 2 :initial-contents (vector (list 1 #C(0 2)) (vector 1/2 -3.5))))
            "any sequence of sequences gives the same matrix"))
  (expect-equal '(0 3) (array-dimensions (make-complex-matrix 0 3)))
  (expect-equal '(0 0) (array-dimensions (make-complex-matrix 0 0 :initial-contents '())))
  (expect-equal '(0 3) (array-dimensions (make-complex-matrix 0 3 :initial-contents '()))
                :description "no rows suit any width")
  (expect-equal #C(0d0 0d0) (aref (make-complex-matrix 1 1) 0 0) :description "the default element is zero")
  (expect-equal 4 (matrix-rows (make-complex-matrix 4 7)))
  (expect-equal 7 (matrix-columns (make-complex-matrix 4 7))))

(deftest entries-beyond-range (:suite matrices :claim "MAKE-COMPLEX-MATRIX rejects a number too large for a double-float, in either part, as an argument error, whether or not overflow is trapped")
  (expect-range-error (initial-element make-complex-matrix) (x) (make-complex-matrix 1 1 :initial-element x))
  (expect-range-error (initial-element make-complex-matrix) (x) (make-complex-matrix 1 1 :initial-element (complex 1 x)))
  (expect-range-error (initial-contents make-complex-matrix) (x) (make-complex-matrix 1 2 :initial-contents (list (list 1 x)))))

(deftest construction-errors (:suite matrices :claim "MAKE-COMPLEX-MATRIX, MATRIX-ROWS and MATRIX-COLUMNS reject what isn't a size, a number or a matrix")
  (expect-argument-error (rows make-complex-matrix) (make-complex-matrix -1 2))
  (expect-argument-error (rows) (make-complex-matrix 1.5 2))
  (expect-argument-error (columns make-complex-matrix) (make-complex-matrix 2 'a))
  (expect-argument-error (initial-element make-complex-matrix) (make-complex-matrix 2 2 :initial-element 'x))
  (expect-argument-error (initial-contents make-complex-matrix) (make-complex-matrix 2 2 :initial-contents '((1 2) (3))))
  (expect-argument-error (initial-contents) (make-complex-matrix 2 2 :initial-contents 5))
  (expect-argument-error (initial-contents) (make-complex-matrix 1 2 :initial-contents '(1 2)))
  (expect-argument-error (initial-contents) (make-complex-matrix 1 2 :initial-contents '((1 "two"))))
  (expect-argument-error (initial-contents) (make-complex-matrix 1 2 :initial-contents '((1 . 2))))
  (expect-argument-error (initial-contents) (make-complex-matrix 1 2 :initial-contents '((1 2) . 3)))
  (expect-equal '(make-complex-matrix (2 2) (2 3))
                (handler-case (make-complex-matrix 2 2 :initial-contents '((1 2 3) (4 5 6)))
                  (dimension-mismatch (c) (list (photonic-condition-operator c)
                                                (dimension-mismatch-expected c) (dimension-mismatch-actual c)))))
  (expect-argument-error (matrix matrix-rows) (matrix-rows #(1 2)))
  (expect-argument-error (matrix matrix-columns) (matrix-columns 'm)))

(deftest complex-matrix-type (:suite matrices :claim "COMPLEX-MATRIX-P and the type COMPLEX-MATRIX accept exactly the two-dimensional arrays of complex double-floats")
  (let ((general (make-array '(2 2) :initial-element #C(1d0 0d0)))
        (mixed (make-array '(2 2) :initial-element #C(1d0 0d0))))
    (setf (aref mixed 1 1) 1d0)
    (dolist (case (list (list t (make-complex-matrix 2 2)) (list t (make-complex-matrix 0 5)) (list t general)
                        (list nil mixed)
                        (list nil (make-array '(2 2) :initial-element 1d0))
                        (list nil (make-array '(2 2) :initial-element #C(1.0 0.0) :element-type '(complex single-float)))
                        (list nil (make-array '(2 2) :initial-element 1))
                        (list nil (make-array 2 :initial-element #C(1d0 0d0)))
                        (list nil (make-array '(1 1 1) :initial-element #C(1d0 0d0)))
                        (list nil '((1 2) (3 4))) (list nil nil) (list nil #C(1d0 0d0))))
      (destructuring-bind (expected object) case
        (expect-equal expected (and (complex-matrix-p object) t) :description (format nil "COMPLEX-MATRIX-P of ~S" object))
        (expect-equal expected (typep object 'complex-matrix) :description (format nil "TYPEP COMPLEX-MATRIX of ~S" object))))))

(deftest identity-and-permutation-known (:suite matrices :claim "IDENTITY-MATRIX is the identity, and PERMUTATION-MATRIX puts a 1 at row p(j) of column j")
  (expect-equal (list (list #C(1d0 0d0) #C(0d0 0d0) #C(0d0 0d0)) (list #C(0d0 0d0) #C(1d0 0d0) #C(0d0 0d0))
                      (list #C(0d0 0d0) #C(0d0 0d0) #C(1d0 0d0)))
                (entries (identity-matrix 3)))
  (expect-equal '(0 0) (array-dimensions (identity-matrix 0)))
  (expect (same-entries-p (cm '(0 0 1) '(1 0 0) '(0 1 0)) (permutation-matrix '(1 2 0)))
          "p = (1 2 0): mode 0 goes to mode 1, 1 to 2 and 2 to 0")
  (expect (same-entries-p (cm '(0 1) '(1 0)) (permutation-matrix #(1 0))) "a vector permutation")
  (expect (same-entries-p (identity-matrix 4) (permutation-matrix '(0 1 2 3))))
  (expect-equal '(0 0) (array-dimensions (permutation-matrix '())))
  (expect-argument-error (n identity-matrix) (identity-matrix -1))
  (dolist (bad (list '(0 0) '(0 2) '(1 2) '(0 1.0) '(0 "1") '(-1 0) 5 #2A((0 1)) '(0 . 1) '(1 0 . 2)
                   (let ((loop (list 0 1))) (setf (cdr (last loop)) loop) loop)))
    (expect-argument-error (permutation permutation-matrix) (permutation-matrix bad))))

(deftest product-known (:suite matrices :claim "MATRIX* multiplies left to right, copies a single matrix and checks dimensions")
  (expect (same-entries-p (cm '(#C(1 1) #C(1 2)) '(#C(2 2) #C(1 1)))
                          (matrix* (cm '(1 #C(0 1)) '(#C(1 1) 0)) (cm '(2 1) '(#C(1 1) 2))))
          "[[1, i], [1+i, 0]] [[2, 1], [1+i, 2]] = [[1+i, 1+2i], [2+2i, 1+i]]")
  (expect (same-entries-p (cm '(14) '(32)) (matrix* (cm '(1 2 3) '(4 5 6)) (cm '(1) '(2) '(3)))) "2x3 by 3x1")
  (expect (same-entries-p (cm '(44)) (matrix* (cm '(1 2)) (cm '(1 2) '(3 4)) (cm '(2) '(3)))) "three factors")
  (let* ((a (cm '(1 2) '(3 4))) (copy (matrix* a)))
    (expect (same-entries-p a copy) "one factor gives its entries")
    (expect (not (eq a copy)) "as a fresh matrix"))
  (expect-equal '(matrix* (3 1) (2 1))
                (handler-case (matrix* (cm '(1 2 3)) (cm '(1) '(2)))
                  (dimension-mismatch (c) (list (photonic-condition-operator c)
                                                (dimension-mismatch-expected c) (dimension-mismatch-actual c)))))
  (expect-argument-error (matrix matrix*) (matrix* 5))
  (expect-argument-error (matrix matrix*) (matrix* (identity-matrix 2) '((1 0) (0 1))))
  (expect-equal '(2 2) (array-dimensions (matrix* (make-complex-matrix 2 0) (make-complex-matrix 0 2)))
                :description "an inner dimension of 0 gives a zero matrix")
  (expect (same-entries-p (make-complex-matrix 2 2) (matrix* (make-complex-matrix 2 0) (make-complex-matrix 0 2)))))

(deftest adjoint-and-norms-known (:suite matrices :claim "ADJOINT conjugates and transposes; FROBENIUS-NORM and FROBENIUS-DISTANCE give known values")
  (expect (same-entries-p (cm '(1 #C(4 -1)) '(#C(0 -2) 5) '(3 #C(0 1)))
                          (adjoint (cm '(1 #C(0 2) 3) '(#C(4 1) 5 #C(0 -1))))))
  (expect-equal '(3 0) (array-dimensions (adjoint (make-complex-matrix 0 3))))
  (expect-equal 5d0 (frobenius-norm (cm '(3 #C(0 4)))))
  (expect-equal 0d0 (frobenius-norm (make-complex-matrix 0 0)))
  (expect-equal 5d0 (frobenius-distance (cm '(1 1)) (cm '(4 #C(1 4)))))
  (expect (typep (frobenius-norm (cm '(1))) 'double-float))
  (expect-equal '(frobenius-distance (1 2) (2 1))
                (handler-case (frobenius-distance (cm '(1 2)) (cm '(1) '(2)))
                  (dimension-mismatch (c) (list (photonic-condition-operator c)
                                                (dimension-mismatch-expected c) (dimension-mismatch-actual c)))))
  (expect-argument-error (matrix adjoint) (adjoint 1))
  (expect-argument-error (matrix frobenius-norm) (frobenius-norm #2A((1 2))))
  (expect-argument-error (a frobenius-distance) (frobenius-distance nil (cm '(1))))
  (expect-argument-error (b frobenius-distance) (frobenius-distance (cm '(1)) nil))
  (expect-argument-error (matrix copy-matrix) (copy-matrix "matrix")))

;;; F2.1  Properties

(deftest product-properties
    (:suite matrices :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "The identity is neutral exactly, the product is associative within rounding, and a copy is equal and fresh")
  (with-factors ((l (integers 0 5)) (m (integers 0 5)) (n (integers 0 5)) (k (integers 0 5)))
    (with-factors ((a (matrices l m)) (b (matrices m n)) (c (matrices n k)))
      (expect (same-entries-p a (matrix* (identity-matrix l) a)) "I A = A")
      (expect (same-entries-p a (matrix* a (identity-matrix m))) "A I = A")
      (expect (close-p (matrix* (matrix* a b) c) (matrix* a (matrix* b c))) "(AB)C = A(BC)")
      (expect (close-p (matrix* a b c) (matrix* a (matrix* b c))) "MATRIX* with three factors")
      (let ((copy (copy-matrix a)))
        (expect (and (same-entries-p a copy) (not (eq a copy))))
        (expect (complex-matrix-p copy))))))

(deftest adjoint-properties
    (:suite matrices :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "The adjoint is an involution, reverses products, and keeps the Frobenius norm")
  (with-factors ((l (integers 0 5)) (m (integers 0 5)) (n (integers 0 5)))
    (with-factors ((a (matrices l m)) (b (matrices m n)))
      (expect (same-entries-p a (adjoint (adjoint a))) "(A*)* = A")
      (expect-equal (list m l) (array-dimensions (adjoint a)))
      (expect (close-p (adjoint (matrix* a b)) (matrix* (adjoint b) (adjoint a))) "(AB)* = B* A*")
      (expect (<= (abs (- (frobenius-norm a) (frobenius-norm (adjoint a)))) (* 1d-14 (+ 1 (frobenius-norm a))))
              "|A*| = |A|, up to the order of summation")
      (dotimes (i l)
        (dotimes (j m)
          (expect (= (conjugate (aref a i j)) (aref (adjoint a) j i))))))))

(deftest frobenius-properties
    (:suite matrices :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "The Frobenius norm is the root of the sum of squared moduli; the distance is the norm of the difference, symmetric and zero only for equal matrices")
  (with-factors ((m (integers 0 5)) (n (integers 0 5)))
    (with-factors ((a (matrices m n)) (b (matrices m n)))
      (let ((sum (loop for row in (entries a) sum (loop for e in row sum (expt (abs e) 2)))))
        (expect (<= (abs (- (frobenius-norm a) (sqrt sum))) (* 1d-12 (+ 1 (sqrt sum))))))
      (expect-equal (frobenius-norm a) (frobenius-distance a (make-complex-matrix m n)))
      (expect-equal (frobenius-distance a b) (frobenius-distance b a))
      (expect-equal 0d0 (frobenius-distance a (copy-matrix a)))
      (expect (eq (same-entries-p a b) (zerop (frobenius-distance a b))) "zero exactly when equal"))))

(deftest permutation-properties
    (:suite matrices :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Permutation matrices send mode j to mode p(j), compose as permutations do, and are exactly unitary")
  (with-factors ((n (integers 0 6)))
    (with-factors ((p (permutations n)) (q (permutations n)))
      (let ((pm (permutation-matrix p)) (qm (permutation-matrix q)))
        (dotimes (j n)
          (dotimes (i n)
            (expect-equal (if (= i (nth j p)) #C(1d0 0d0) #C(0d0 0d0)) (aref pm i j))))
        (expect (same-entries-p (permutation-matrix (loop for j below n collect (nth (nth j p) q)))
                                (matrix* qm pm))
                "p then q is QM PM")
        (expect (same-entries-p (adjoint pm)
                                (permutation-matrix (loop for i below n collect (position i p))))
                "the adjoint is the inverse permutation")
        (expect-equal 0d0 (unitarity-deviation pm))))))

;;; ------------------------------------------------------------------
;;; F2.2  Householder QR and unitarity checks

(deftest qr-known (:suite matrices :claim "QR-DECOMPOSITION gives the Householder factors of known matrices")
  (multiple-value-bind (q r) (qr-decomposition (cm '(3) '(4)))
    (expect (close-p (cm '(-5) '(0)) r) "R of [3; 4] is [-5; 0]")
    (expect (close-p (cm '(-0.6d0 -0.8d0) '(-0.8d0 0.6d0)) q) "and Q is the reflection"))
  (multiple-value-bind (q r) (qr-decomposition (cm '(#C(0 3)) '(4)))
    (expect (close-p (cm '(#C(0 -5)) '(0)) r) "the reflection takes the phase of the first entry")
    (expect (close-p (cm '(#C(0 3)) '(4)) (matrix* q r))))
  (multiple-value-bind (q r) (qr-decomposition (identity-matrix 2))
    (expect (same-entries-p (cm '(-1 0) '(0 1)) q))
    (expect (same-entries-p (cm '(-1 0) '(0 1)) r)))
  (multiple-value-bind (q r) (qr-decomposition (make-complex-matrix 3 2))
    (expect (same-entries-p (identity-matrix 3) q) "a zero matrix needs no reflection")
    (expect (same-entries-p (make-complex-matrix 3 2) r)))
  (multiple-value-bind (q r) (qr-decomposition (make-complex-matrix 0 0))
    (expect-equal '((0 0) (0 0)) (list (array-dimensions q) (array-dimensions r))))
  (multiple-value-bind (q r) (qr-decomposition (cm '(#C(2 1))))
    (expect (same-entries-p (identity-matrix 1) q) "a single row needs no reflection")
    (expect (same-entries-p (cm '(#C(2 1))) r)))
  (expect-argument-error (matrix qr-decomposition) (qr-decomposition '((1 2) (3 4)))))

(deftest qr-properties
    (:suite matrices :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For any M x N complex matrix A, QR-DECOMPOSITION gives an M x M unitary Q and an M x N upper-triangular R with QR = A")
  (with-factors ((m (integers 0 6)) (n (integers 0 6)))
    (with-factors ((a (matrices m n)))
      (multiple-value-bind (q r) (qr-decomposition a)
        (expect-equal (list (list m m) (list m n)) (list (array-dimensions q) (array-dimensions r)))
        (expect (and (complex-matrix-p q) (complex-matrix-p r)))
        (expect (unitaryp q :tolerance 1d-12) "Q is unitary")
        (expect (upper-triangular-p r) "R is exactly zero below its diagonal")
        (expect (close-p a (matrix* q r)) "QR = A")
        (let ((before (copy-matrix a)))
          (qr-decomposition a)
          (expect (same-entries-p a before) "A itself is not changed"))))))

(deftest unitarity-known (:suite matrices :claim "The unitarity checks measure |U*U - I| and compare it with a stated tolerance")
  (expect-equal 0d0 (unitarity-deviation (identity-matrix 3)))
  (expect-equal 0d0 (unitarity-deviation (make-complex-matrix 0 0)))
  (let ((two (make-complex-matrix 3 3 :initial-contents '((2 0 0) (0 2 0) (0 0 2))))
        (expected (* 3 (sqrt 3d0))))
    (expect (<= (abs (- expected (unitarity-deviation two))) 1d-15) "2I in 3 modes deviates by 3 sqrt 3")
    (expect-equal (list nil (unitarity-deviation two)) (multiple-value-list (unitaryp two)))
    (expect (unitaryp two :tolerance (unitarity-deviation two)) "a deviation equal to the tolerance passes")
    (expect (not (unitaryp two :tolerance (* 0.999 (unitarity-deviation two)))))
    (expect (eq two (ensure-unitary two :tolerance 6)) "ENSURE-UNITARY returns its argument")
    (expect-equal (list 'ensure-unitary (unitarity-deviation two) 1d-10)
                  (handler-case (ensure-unitary two)
                    (not-unitary (c) (list (photonic-condition-operator c) (not-unitary-deviation c)
                                           (not-unitary-tolerance c)))))
    (expect-equal (list 'compile-mesh 1/2)
                  (handler-case (ensure-unitary two :tolerance 1/2 :operator 'compile-mesh)
                    (not-unitary (c) (list (photonic-condition-operator c) (not-unitary-tolerance c))))))
  (let ((u (cm (list (sqrt 0.5d0) (sqrt 0.5d0)) (list (sqrt 0.5d0) (- (sqrt 0.5d0))))))
    (expect (unitaryp u) "the balanced beam splitter")
    (expect (eq u (ensure-unitary u))))
  (expect-equal 1d-10 *unitarity-tolerance* :description "the stated default tolerance")
  (let ((nearly (cm '(1 0) (list 0 (+ 1 1d-8)))))
    (expect (not (unitaryp nearly)) "2e-8 off is not unitary at the default")
    (let ((*unitarity-tolerance* 1d-6))
      (expect (unitaryp nearly) "but is under a bound *UNITARITY-TOLERANCE* of 1e-6")
      (expect (eq nearly (ensure-unitary nearly)))))
  (expect-argument-error (matrix unitarity-deviation) (unitarity-deviation (make-complex-matrix 2 3)))
  (expect-argument-error (matrix unitarity-deviation) (unitarity-deviation 7))
  (expect-argument-error (matrix unitarity-deviation) (unitaryp (make-complex-matrix 3 2)))
  (expect-argument-error (tolerance unitaryp) (unitaryp (identity-matrix 2) :tolerance -1))
  (expect-argument-error (tolerance ensure-unitary) (ensure-unitary (identity-matrix 2) :tolerance 'small))
  (expect-argument-error (tolerance ensure-unitary) (ensure-unitary (identity-matrix 2) :tolerance #C(1 1))))

(deftest unitarity-properties
    (:suite matrices :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Scaling a unitary by c gives a deviation of |c^2 - 1| sqrt N, and the checks accept it exactly when that is within the tolerance")
  (with-factors ((n (integers 1 6)) (seed (seeds)) (c (floats 0.5d0 1.5d0)))
    (let* ((u (random-unitary n :uniform (uniform-from seed)))
           (scaled (make-complex-matrix n n :initial-contents (entries u)))
           (expected (* (abs (- (* c c) 1)) (sqrt (coerce n 'double-float)))))
      (dotimes (i (* n n)) (setf (row-major-aref scaled i) (* c (row-major-aref scaled i))))
      (expect (<= (abs (- expected (unitarity-deviation scaled))) 1d-12))
      (expect-equal (<= (unitarity-deviation scaled) 0.1d0) (values (unitaryp scaled :tolerance 0.1d0)))
      (expect-equal (> (unitarity-deviation scaled) 0.1d0)
                    (handler-case (progn (ensure-unitary scaled :tolerance 0.1d0) nil)
                      (not-unitary () t))))))

;;; ------------------------------------------------------------------
;;; F2.3  Haar-random unitaries

(deftest random-unitary-known (:suite matrices :claim "RANDOM-UNITARY reproduces from its uniforms or random state, and rejects bad arguments")
  (expect-equal '(0 0) (array-dimensions (random-unitary 0)))
  (let ((u (random-unitary 1 :uniform (uniform-from 7))))
    (expect (<= (abs (- 1 (abs (aref u 0 0)))) 1d-15) "a 1 x 1 unitary is a phase"))
  (expect (same-entries-p (random-unitary 4 :uniform (uniform-from 99)) (random-unitary 4 :uniform (uniform-from 99)))
          "the same uniforms give the same matrix")
  (expect (not (same-entries-p (random-unitary 4 :uniform (uniform-from 99)) (random-unitary 4 :uniform (uniform-from 100)))))
  (let ((state (make-random-state t)))
    (expect (same-entries-p (random-unitary 3 :random-state (make-random-state state))
                            (random-unitary 3 :random-state (make-random-state state)))
            "copies of one random state give the same matrix"))
  (let ((*random-state* (make-random-state t)))
    (expect (unitaryp (random-unitary 5)) "the default random state works"))
  (expect (unitaryp (random-unitary 2 :uniform (constantly 1/2)))
          "a uniform may return any real in [0, 1), here a rational")
  (expect-argument-error (n random-unitary) (random-unitary -2))
  (expect-argument-error (n random-unitary) (random-unitary 2.0))
  (expect-argument-error (random-state random-unitary) (random-unitary 2 :random-state 5))
  (expect-argument-error (uniform random-unitary) (random-unitary 2 :uniform 5))
  (expect-argument-error (uniform random-unitary) (random-unitary 2 :uniform (constantly 1)))
  (expect-argument-error (uniform random-unitary) (random-unitary 2 :uniform (constantly -0.1d0)))
  (expect-argument-error (uniform random-unitary) (random-unitary 2 :uniform (constantly 'half))))

(deftest random-unitary-properties
    (:suite matrices :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "RANDOM-UNITARY returns an N x N complex matrix that is unitary within 1e-12")
  (with-factors ((n (integers 0 8)) (seed (seeds)))
    (let ((u (random-unitary n :uniform (uniform-from seed))))
      (expect (complex-matrix-p u))
      (expect-equal (list n n) (array-dimensions u))
      (expect (unitaryp u :tolerance 1d-12)))))

;;; The statistical test.  For a Haar-random N x N unitary U (N >= 2):
;;;   - each |U_ij|^2 is Beta(1, N-1)-distributed (a column of U is uniform
;;;     on the unit sphere of C^N);
;;;   - each arg U_ij is uniform on (-pi, pi] (Haar measure is invariant
;;;     under multiplying U by diagonal phases);
;;;   - |tr U|^2 has mean 1 and variance 1 (Diaconis and Shahshahani,
;;;     J. Appl. Probab. 31A, 1994: E|tr U|^(2k) = k! for k <= N).
;;; For N = 2, 3 and 5, with 2000 matrices each, the test runs a
;;; Kolmogorov-Smirnov test of |U_ij|^2 and of arg U_ij, at an entry (i, j)
;;; drawn afresh for each matrix, and a two-sided z-test of the mean of
;;; |tr U|^2: nine tests in all.  The family-wise significance level is
;;; 10^-6, split by Bonferroni into 10^-6/9 per test, so a correct
;;; RANDOM-UNITARY fails this test in at most 1 run in a million.
;;; Without Mezzadri's phase correction, U_11 is always a negative real
;;; (the Householder QR's first column is -z/|z| times the phase of z_11),
;;; and the test of arg U_ij rejects at once; the deliberate-break tool
;;; checks this and other breaks.

(defparameter +haar-sizes+ '(2 3 5))
(defparameter +haar-samples+ 2000)
(defparameter +haar-family-alpha+ 1/1000000)

(defun haar-test-statistics (seed)
  "Run the nine tests on matrices drawn from SEED.  Returns a list of
entries (name n p-value), where p-value is a double-float."
  (let ((prng (make-prng seed)) (results '()))
    (dolist (n +haar-sizes+ (nreverse results))
      (let ((moduli '()) (phases '()) (traces 0d0))
        (dotimes (s +haar-samples+)
          (let* ((u (random-unitary n :uniform (lambda () (prng-float prng))))
                 (e (aref u (prng-below prng n) (prng-below prng n)))
                 (trace (loop for i below n sum (aref u i i))))
            (push (expt (abs e) 2) moduli)
            (push (phase e) phases)
            (incf traces (expt (abs trace) 2))))
        (push (list :modulus-squared n (nth-value 1 (ks-test moduli (beta-1-cdf n)))) results)
        (push (list :phase n (nth-value 1 (ks-test phases #'uniform-phase-cdf))) results)
        ;; z = (mean - 1) / (1 / sqrt samples); p = P(|Z| > |z|).
        (let ((z (* (- (/ traces +haar-samples+) 1) (sqrt (coerce +haar-samples+ 'double-float)))))
          (push (list :trace n (abs z)) results))))))

(deftest haar-distribution
    (:suite matrices :trials 1
     :claim "RANDOM-UNITARY's |U_ij|^2, arg U_ij and |tr U|^2 follow the Haar laws for N = 2, 3, 5 (KS and z-tests, family-wise alpha 10^-6, Bonferroni)")
  (with-factors ((seed (seeds)))
    (let* ((tests (haar-test-statistics seed))
           (alpha (/ +haar-family-alpha+ (length tests)))
           (z-critical (normal-quantile (- 1 (/ alpha 2)))))
      (expect-equal 9 (length tests))
      (dolist (entry tests)
        (destructuring-bind (name n value) entry
          (observe (intern (format nil "~A-~D" name n) :keyword) value)
          (if (eq name :trace)
              (expect (<= value z-critical)
                      (format nil "|z| of the mean |tr U|^2 for N = ~D: ~,3F, critical ~,3F" n value z-critical))
              (expect (>= value alpha)
                      (format nil "KS p-value of ~(~A~) for N = ~D: ~,3E, alpha ~,3E" name n value alpha))))))))

(deftest kolmogorov-tail-known (:suite matrices :claim "The KS test's tail function matches published critical values, and the test rejects a wrong distribution")
  ;; Standard critical values of the Kolmogorov distribution: Q(1.2238) = 0.10,
  ;; Q(1.3581) = 0.05, Q(1.6276) = 0.01, Q(1.9495) = 0.001.
  (loop for (x q) in '((1.2238d0 0.10d0) (1.3581d0 0.05d0) (1.6276d0 0.01d0) (1.9495d0 0.001d0)
                       (0.8276d0 0.50d0) (0.5196d0 0.95d0))
        do (expect (<= (abs (- q (kolmogorov-tail x))) (* 2d-3 (max q 0.01d0)))
                   (format nil "Q(~F) is ~F, got ~F" x q (kolmogorov-tail x))))
  (expect-equal 1d0 (kolmogorov-tail 0.1d0))
  (expect (<= (abs (- (kolmogorov-tail 0.99999d0) (kolmogorov-tail 1.00001d0))) 1d-4)
          "the two forms agree where they meet")
  (let ((evenly (loop for i below 100 collect (/ (+ i 0.5d0) 100))))
    (expect (> (nth-value 1 (ks-test evenly (lambda (x) x))) 0.99d0) "an even grid fits the uniform")
    (expect (< (nth-value 1 (ks-test evenly (lambda (x) (* x x)))) 1d-4) "and not x^2"))
  (expect (<= (abs (- 0.75d0 (funcall (beta-1-cdf 3) 0.5d0))) 1d-15) "Beta(1, 2) at 1/2")
  (expect (<= (abs (- 0.75d0 (uniform-phase-cdf (/ pi 2)))) 1d-15)))

(deftest every-matrices-export-is-covered (:suite matrices :claim "Every symbol the matrices package exports is one this suite tests")
  (let ((named '(complex-matrix complex-matrix-p make-complex-matrix matrix-rows matrix-columns copy-matrix
                 identity-matrix permutation-matrix matrix* adjoint frobenius-norm frobenius-distance
                 qr-decomposition *unitarity-tolerance* unitarity-deviation unitaryp ensure-unitary
                 random-unitary)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/matrices))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (s named)
      (expect (or (fboundp s) (boundp s) (eq s 'complex-matrix))
              (format nil "~S is a function or a variable" s)))
    (multiple-value-bind (subtype-p certain) (subtypep 'complex-matrix 'array)
      ;; SUBTYPEP may answer "don't know" (NIL, NIL) for a SATISFIES type,
      ;; as ECL and Clasp do; it must never answer "no" (NIL, T).
      (expect (or subtype-p (not certain)) "COMPLEX-MATRIX is a type of array"))))
