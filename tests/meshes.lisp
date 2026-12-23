;;;; tests/meshes.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the meshes layer (notes/BUILD-PLAN.md, M3): the cells and their
;;; conventions, the mesh structure and its layouts, rebuilding a unitary
;;; from a mesh, the Clements and Reck decompositions, permutations, and
;;; hostile arguments.  Known answers come first, then properties over
;;; seeded random unitaries, permutations and angles, so every failure
;;; replays from its seed.  The helpers CM, ENTRIES, SAME-ENTRIES-P,
;;; CLOSE-P, SEEDS, UNIFORM-FROM, PERMUTATIONS and EXPECT-ARGUMENT-ERROR
;;; come from tests/matrices.lisp.

;;; ------------------------------------------------------------------
;;; Helpers and generators

(defparameter +half-pi+ (coerce (/ pi 2) 'double-float))
(defparameter +2pi+ (coerce (* 2 pi) 'double-float))

(defun s2 () (sqrt 0.5d0))

(defun layouts () (one-of '(:clements :reck)))
(defun conventions () (one-of '(:tbs-then-ps :ps-then-tbs)))

(defun angles (low high)
  "A generator of double-float angles in [LOW, HIGH)."
  (floats (coerce low 'double-float) (coerce high 'double-float)))

(defun decompose-by (layout unitary &rest keys)
  "The LAYOUT decomposition of UNITARY, with KEYS."
  (apply (ecase layout (:clements #'clements-decomposition) (:reck #'reck-decomposition)) unitary keys))

(defun cell-list (mesh)
  "MESH's cells as a list of (mode theta phi)."
  (map 'list (lambda (c) (list (mesh-cell-mode c) (mesh-cell-theta c) (mesh-cell-phi c))) (mesh-cells mesh)))

(defun pairs (n)
  "N(N-1)/2, the number of cells of a universal mesh on N modes."
  (/ (* n (1- n)) 2))

(defun expected-depth (layout n)
  "The number of columns of LAYOUT's mesh on N modes: Clements N for
N >= 3, Reck 2N-3 for N >= 2, one column for N = 2, none below."
  (cond ((< n 2) 0)
        ((= n 2) 1)
        ((eq layout :clements) n)
        (t (- (* 2 n) 3))))

(defun near-multiple-of-half-pi-p (angle)
  "True when ANGLE is within 1e-15 of a multiple of pi/2."
  (let ((k (round angle +half-pi+)))
    (<= (abs (- angle (* k +half-pi+))) 1d-15)))

(defun random-mesh (prng layout convention n)
  "A mesh of LAYOUT on N modes with angles drawn from PRNG: thetas in
[0, 2 pi), phis and phases in [-4, 4)."
  (flet ((angle (low high) (+ low (* (- high low) (prng-float prng)))))
    (make-mesh n :layout layout :convention convention
                 :cells (mapcar (lambda (m) (make-mesh-cell m (angle 0 +2pi+) (angle -4 4)))
                                (layout-modes layout n))
                 :phases (loop repeat n collect (angle -4 4)))))

(defun embed (n m block)
  "The N x N matrix that is the 2 x 2 BLOCK on modes M and M+1 and the
identity elsewhere."
  (let ((u (identity-matrix n)))
    (dotimes (i 2 u)
      (dotimes (j 2)
        (setf (aref u (+ m i) (+ m j)) (aref block i j))))))

(defun phase-diagonal (angles)
  "The diagonal matrix of e^(i a) for the angles ANGLES."
  (let* ((n (length angles)) (d (make-complex-matrix n n)))
    (dotimes (i n d) (setf (aref d i i) (cis (elt angles i))))))

(defun mesh-product (mesh)
  "MESH's unitary computed the slow way, by MATRIX* of N x N matrices, as
the docs define it: an independent check on MESH-UNITARY."
  (let* ((n (mesh-modes mesh))
         (convention (mesh-convention mesh))
         (d (phase-diagonal (mesh-phases mesh)))
         (u (if (eq convention :tbs-then-ps) d (identity-matrix n))))
    (loop for c across (mesh-cells mesh)
          do (setf u (matrix* (embed n (mesh-cell-mode c)
                                     (cell-matrix (mesh-cell-theta c) (mesh-cell-phi c) :convention convention))
                              u)))
    (if (eq convention :ps-then-tbs) (matrix* d u) u)))

;;; ------------------------------------------------------------------
;;; F3.1  Cells and conventions

(deftest cell-matrix-known (:suite meshes :claim "CELL-MATRIX gives the TBS-then-PS and PS-then-TBS cells' known matrices, with TBS-then-PS the default")
  (expect-equal :tbs-then-ps *cell-convention* :description "QuiX's cell is the default")
  (expect-equal '(:tbs-then-ps :ps-then-tbs) (cell-conventions))
  (expect (not (eq (cell-conventions) (cell-conventions))) "a fresh list each time")
  (let ((h (s2)))
    (expect (close-p (cm (list (* h #C(0 1)) (* h #C(0 -1))) (list h h)) (cell-matrix (/ pi 4) (/ pi 2)) 1d-15)
            "TBS-then-PS at (pi/4, pi/2) is [[i, -i], [1, 1]]/sqrt 2")
    (expect (close-p (cm (list (* h #C(0 1)) (- h)) (list (* h #C(0 1)) h))
                     (cell-matrix (/ pi 4) (/ pi 2) :convention :ps-then-tbs) 1d-15)
            "PS-then-TBS at (pi/4, pi/2) is [[i, -1], [i, 1]]/sqrt 2"))
  (expect (same-entries-p (identity-matrix 2) (cell-matrix 0 0)) "theta = 0, phi = 0 is exactly the identity")
  (expect (close-p (cm '(-1 0) '(0 1)) (cell-matrix 0 pi) 1d-15) "theta = 0 is the bar state: only the phase acts")
  (expect (close-p (cm '(0 -1) '(1 0)) (cell-matrix (/ pi 2) 0) 1d-16) "theta = pi/2 is the cross state")
  (let ((*cell-convention* :ps-then-tbs))
    (expect (same-entries-p (cell-matrix 0.3d0 1.1d0 :convention :ps-then-tbs) (cell-matrix 0.3d0 1.1d0))
            "binding *CELL-CONVENTION* changes the default"))
  (expect (complex-matrix-p (cell-matrix 1 2)) "integers are angles too")
  (expect-argument-error (theta cell-matrix) (cell-matrix #C(0 1) 0))
  (expect-argument-error (phi cell-matrix) (cell-matrix 0 'a))
  (expect-range-error (theta cell-matrix) (x) (cell-matrix x 0))
  (expect-range-error (phi cell-matrix) (x) (cell-matrix 0 x))
  (expect-argument-error (convention cell-matrix) (cell-matrix 0 0 :convention :mzi))
  (expect-argument-error (convention cell-matrix) (cell-matrix 0 0 :convention nil)))

(deftest cell-matrix-properties
    (:suite meshes :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "Every cell is unitary; TBS-then-PS is D(phi) R(theta), PS-then-TBS is R(theta) D(phi), and the first is the transpose of the second at -theta")
  (with-factors ((theta (angles -7 7)) (phi (angles -7 7)))
    (let* ((a (cell-matrix theta phi :convention :tbs-then-ps))
           (b (cell-matrix theta phi :convention :ps-then-tbs))
           (r (cm (list (cos theta) (- (sin theta))) (list (sin theta) (cos theta))))
           (d (cm (list (cis phi) 0) (list 0 1))))
      (expect (unitaryp a :tolerance 1d-14))
      (expect (unitaryp b :tolerance 1d-14))
      (expect (close-p (matrix* d r) a 1d-15) "TBS-then-PS = D(phi) R(theta)")
      (expect (close-p (matrix* r d) b 1d-15) "PS-then-TBS = R(theta) D(phi)")
      (let ((b- (cell-matrix (- theta) phi :convention :ps-then-tbs)))
        (expect (close-p a (cm (list (aref b- 0 0) (aref b- 1 0)) (list (aref b- 0 1) (aref b- 1 1))) 1d-15)
                "TBS-then-PS(theta, phi) is the transpose of PS-then-TBS(-theta, phi)"))
      (expect (<= (abs (- (abs (aref a 1 0)) (abs (sin theta)))) 1d-15) "|sin theta| crosses over"))))

;;; ------------------------------------------------------------------
;;; Mesh structure and layouts

(deftest mesh-structure-known (:suite meshes :claim "MAKE-MESH-CELL and MAKE-MESH build meshes as given and reject what doesn't fit")
  (let ((c (make-mesh-cell 1 1/2 -3)))
    (expect (mesh-cell-p c))
    (expect-equal '(1 0.5d0 -3d0) (list (mesh-cell-mode c) (mesh-cell-theta c) (mesh-cell-phi c))
                  :description "angles are stored as double-floats"))
  (let ((m (make-mesh 3)))
    (expect (mesh-p m))
    (expect-equal '(3 0 #(0d0 0d0 0d0) nil :tbs-then-ps)
                  (list (mesh-modes m) (length (mesh-cells m)) (mesh-phases m) (mesh-layout m) (mesh-convention m))
                  :test #'equalp :description "defaults: no cells, zero phases, no layout, the default convention"))
  (let* ((cells (list (make-mesh-cell 0 0 0) (make-mesh-cell 1 0 0) (make-mesh-cell 0 0 0)))
         (m (make-mesh 3 :cells cells :phases '(1 2 3) :layout :clements :convention :ps-then-tbs)))
    (expect-equal '(:clements :ps-then-tbs #(1d0 2d0 3d0)) (list (mesh-layout m) (mesh-convention m) (mesh-phases m))
                  :test #'equalp)
    (expect-equal cells (coerce (mesh-cells m) 'list) :description "the cells, in order")
    (expect (vectorp (mesh-cells m))))
  (let ((*cell-convention* :ps-then-tbs))
    (expect-equal :ps-then-tbs (mesh-convention (make-mesh 2)) :description "the default convention is *CELL-CONVENTION*"))
  (expect (mesh-p (make-mesh 0)) "a mesh on no modes")
  (expect (mesh-p (make-mesh 4 :cells (vector (make-mesh-cell 2 0 0)))) "cells may be any sequence")
  (expect-argument-error (mode make-mesh-cell) (make-mesh-cell -1 0 0))
  (expect-argument-error (mode make-mesh-cell) (make-mesh-cell 0.5 0 0))
  (expect-argument-error (theta make-mesh-cell) (make-mesh-cell 0 "0" 0))
  (expect-argument-error (phi make-mesh-cell) (make-mesh-cell 0 0 #C(1 1)))
  (expect-argument-error (modes make-mesh) (make-mesh -1))
  (expect-argument-error (cells make-mesh) (make-mesh 2 :cells (list (make-mesh-cell 1 0 0))) )
  (expect-argument-error (cells make-mesh) (make-mesh 2 :cells '((0 0 0))))
  (expect-argument-error (cells make-mesh) (make-mesh 2 :cells (make-mesh-cell 0 0 0)))
  (expect-argument-error (cells make-mesh) (make-mesh 3 :cells (list (make-mesh-cell 0 0 0)) :layout :clements))
  (expect-argument-error (layout make-mesh) (make-mesh 3 :layout :triangle))
  (expect-argument-error (convention make-mesh) (make-mesh 3 :convention :other))
  (expect-argument-error (phases make-mesh) (make-mesh 2 :phases '(0 x)))
  (expect-argument-error (phases make-mesh) (make-mesh 2 :phases 0))
  (expect-equal '(make-mesh (2) (3))
                (handler-case (make-mesh 2 :phases '(0 0 0))
                  (dimension-mismatch (c) (list (photonic-condition-operator c)
                                                (dimension-mismatch-expected c) (dimension-mismatch-actual c))))))

(deftest layout-modes-known (:suite meshes :claim "LAYOUT-MODES gives the known cell positions of small Clements and Reck meshes")
  (expect-equal '() (layout-modes :clements 0))
  (expect-equal '() (layout-modes :reck 1))
  (expect-equal '(0) (layout-modes :clements 2))
  (expect-equal '(0 1 0) (layout-modes :clements 3))
  (expect-equal '(0 1 0) (layout-modes :reck 3) :description "for 3 modes the two layouts coincide")
  (expect-equal '(0 2 1 0 2 1) (layout-modes :clements 4) :description "four columns, alternating even and odd modes")
  (expect-equal '(0 1 0 2 1 0) (layout-modes :reck 4) :description "a triangle in five columns")
  (expect-argument-error (layout layout-modes) (layout-modes :square 3))
  (expect-argument-error (n layout-modes) (layout-modes :reck -1)))

(deftest layout-properties
    (:suite meshes :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "A layout on N modes has N(N-1)/2 cells; Clements fills N columns of alternating parity, Reck 2N-3 columns")
  (with-factors ((n (integers 0 14)) (layout (layouts)))
    (let* ((modes (layout-modes layout n))
           (mesh (make-mesh n :layout layout :cells (mapcar (lambda (m) (make-mesh-cell m 0 0)) modes)))
           (columns (mesh-layers mesh)))
      (expect-equal (pairs n) (length modes))
      (expect (every (lambda (m) (<= 0 m (- n 2))) modes) "every cell acts on two modes of the mesh")
      (expect-equal (expected-depth layout n) (length columns))
      (expect-equal modes (loop for column in columns append (mapcar #'mesh-cell-mode column))
                    :description "the cells are in column order")
      (when (eq layout :clements)
        (loop for column in columns for k from 0
              do (expect-equal (loop for m from (mod k 2) to (- n 2) by 2 collect m)
                               (mapcar #'mesh-cell-mode column)
                               :description (format nil "Clements column ~D holds every mode of its parity" k))))
      (when (eq layout :reck)
        (dotimes (m (max 0 (1- n)))
          (expect-equal (- n 1 m) (count m modes)
                        :description (format nil "the Reck triangle has ~D cells on mode ~D" (- n 1 m) m)))))))

(deftest mesh-layers-known (:suite meshes :claim "MESH-LAYERS puts each cell in the first column after the cells that share a mode with it")
  (let* ((a (make-mesh-cell 0 0 0)) (b (make-mesh-cell 2 0 0)) (c (make-mesh-cell 1 0 0)) (d (make-mesh-cell 3 0 0))
         (m (make-mesh 5 :cells (list a b c d))))
    (expect-equal (list (list a b) (list c d)) (mesh-layers m)
                  :description "cell 3 shares mode 3 with cell 2, so it waits a column"))
  (expect-equal '() (mesh-layers (make-mesh 4)))
  (expect-argument-error (mesh mesh-layers) (mesh-layers '(0 1))))

;;; ------------------------------------------------------------------
;;; Rebuilding the unitary

(deftest mesh-unitary-known (:suite meshes :claim "MESH-UNITARY multiplies the cells from input to output, with the phase layer at the input for TBS-then-PS and at the output for PS-then-TBS")
  (expect-equal '(0 0) (array-dimensions (mesh-unitary (make-mesh 0))))
  (expect (same-entries-p (identity-matrix 3) (mesh-unitary (make-mesh 3))) "an empty mesh is the identity")
  (expect (close-p (phase-diagonal '(1d0 2d0)) (mesh-unitary (make-mesh 2 :phases '(1 2))) 1d-16)
          "phases alone give their diagonal")
  (let ((cell (make-mesh-cell 0 0.7d0 1.3d0)))
    (expect (close-p (matrix* (cell-matrix 0.7d0 1.3d0) (phase-diagonal '(0.2d0 0.5d0)))
                     (mesh-unitary (make-mesh 2 :cells (list cell) :phases '(0.2d0 0.5d0))) 1d-15)
            "TBS-then-PS: the cell after the phases")
    (expect (close-p (matrix* (phase-diagonal '(0.2d0 0.5d0)) (cell-matrix 0.7d0 1.3d0 :convention :ps-then-tbs))
                     (mesh-unitary (make-mesh 2 :cells (list cell) :phases '(0.2d0 0.5d0) :convention :ps-then-tbs)) 1d-15)
            "PS-then-TBS: the phases after the cell"))
  (let ((m (make-mesh 3 :cells (list (make-mesh-cell 0 (/ pi 2) 0) (make-mesh-cell 1 (/ pi 2) 0)))))
    (expect (close-p (cm '(0 -1 0) '(0 0 -1) '(1 0 0)) (mesh-unitary m) 1d-15)
            "two crosses in turn send mode 0 to 2, 2 to 1 and 1 to 0, with signs"))
  (expect-argument-error (mesh mesh-unitary) (mesh-unitary (identity-matrix 2))))

(deftest mesh-unitary-properties
    (:suite meshes :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For any mesh, MESH-UNITARY is unitary and equals the product of embedded cell matrices and the phase diagonal")
  (with-factors ((n (integers 0 7)) (layout (one-of '(:clements :reck nil))) (convention (conventions)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (mesh (if layout
                     (random-mesh prng layout convention n)
                     (make-mesh n :convention convention
                                  :cells (when (> n 1)
                                           (loop repeat (prng-below prng 12)
                                                 collect (make-mesh-cell (prng-below prng (1- n))
                                                                         (* 7 (prng-float prng)) (* 7 (prng-float prng)))))
                                  :phases (loop repeat n collect (* 7 (prng-float prng))))))
           (u (mesh-unitary mesh)))
      (expect (unitaryp u :tolerance 1d-13))
      (expect (close-p (mesh-product mesh) u 1d-13) "the slow product agrees"))))

;;; ------------------------------------------------------------------
;;; F3.2, F3.3  The Clements and Reck decompositions

(deftest decomposition-known (:suite meshes :claim "The decompositions give known meshes for the identity, a phase and the balanced beam splitter")
  (dolist (layout '(:clements :reck))
    (dolist (convention '(:tbs-then-ps :ps-then-tbs))
      (let ((m (decompose-by layout (identity-matrix 4) :convention convention)))
        (expect (every (lambda (c) (and (zerop (mesh-cell-theta c)) (zerop (mesh-cell-phi c)))) (mesh-cells m))
                (format nil "~(~A~), ~(~A~): the identity is every cell in the bar state, phi 0" layout convention))
        (expect (every #'zerop (mesh-phases m)))
        (expect (same-entries-p (identity-matrix 4) (mesh-unitary m)) "and rebuilds exactly")
        (expect-equal (list layout convention) (list (mesh-layout m) (mesh-convention m))))
      (let ((m (decompose-by layout (cm '(#C(0 1))) :convention convention)))
        (expect-equal 0 (length (mesh-cells m)))
        (expect (<= (abs (- +half-pi+ (aref (mesh-phases m) 0))) 1d-15) "one mode: a phase of pi/2 for i"))
      (expect-equal 0 (mesh-modes (decompose-by layout (make-complex-matrix 0 0) :convention convention)))))
  (let* ((h (s2)) (bs (cm (list h h) (list h (- h)))))
    (let ((m (clements-decomposition bs)))
      (expect-equal 1 (length (mesh-cells m)))
      (expect (<= (abs (- (/ pi 4) (mesh-cell-theta (aref (mesh-cells m) 0)))) 1d-15) "theta pi/4")
      (expect (<= (abs (mesh-cell-phi (aref (mesh-cells m) 0))) 1d-15) "TBS-then-PS: phi 0")
      (expect (<= (abs (aref (mesh-phases m) 0)) 1d-15) "input phases (0, pi)")
      (expect (<= (abs (- pi (aref (mesh-phases m) 1))) 1d-15)))
    (let ((m (clements-decomposition bs :convention :ps-then-tbs)))
      (expect (<= (abs (- pi (mesh-cell-phi (aref (mesh-cells m) 0)))) 1d-15) "PS-then-TBS: phi pi")
      (expect (<= (abs (- pi (aref (mesh-phases m) 0))) 1d-15) "output phases (pi, pi)")
      (expect (<= (abs (- pi (aref (mesh-phases m) 1))) 1d-15)))))

(deftest decomposition-properties
    (:suite meshes :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For a Haar-random N x N unitary U, each layout and convention gives a mesh of N(N-1)/2 cells at the layout's positions, with angles in range, whose unitary is U within 1e-12")
  (with-factors ((n (integers 0 10)) (layout (layouts)) (convention (conventions)) (seed (seeds)))
    (let* ((u (random-unitary n :uniform (uniform-from seed)))
           (before (copy-matrix u))
           (m (decompose-by layout u :convention convention)))
      (expect (mesh-p m))
      (expect-equal (list n layout convention) (list (mesh-modes m) (mesh-layout m) (mesh-convention m)))
      (expect-equal (layout-modes layout n) (map 'list #'mesh-cell-mode (mesh-cells m)))
      (expect (every (lambda (c) (<= 0 (mesh-cell-theta c) +half-pi+)) (mesh-cells m)) "theta in [0, pi/2]")
      (expect (every (lambda (c) (and (<= 0 (mesh-cell-phi c)) (< (mesh-cell-phi c) +2pi+))) (mesh-cells m))
              "phi in [0, 2 pi)")
      (expect (every (lambda (p) (and (<= 0 p) (< p +2pi+))) (mesh-phases m)) "phases in [0, 2 pi)")
      (expect (close-p u (mesh-unitary m) 1d-12) "the mesh rebuilds U")
      (expect (same-entries-p before u) "U itself is not changed"))))

(deftest phases-round-trip
    (:suite meshes :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "From any phases at a layout's positions, rebuilding the unitary and decomposing it again gives a mesh with the same unitary within 1e-12")
  (with-factors ((n (integers 0 8)) (layout (layouts)) (convention (conventions)) (seed (seeds)))
    (let* ((given (random-mesh (make-prng seed) layout convention n))
           (u (mesh-unitary given))
           (again (decompose-by layout u :convention convention)))
      (expect (close-p u (mesh-unitary again) 1d-12))
      (expect-equal (map 'list #'mesh-cell-mode (mesh-cells given)) (map 'list #'mesh-cell-mode (mesh-cells again))))))

(deftest decomposition-convention-default (:suite meshes :claim "The decompositions use *CELL-CONVENTION* unless told otherwise")
  (let ((u (random-unitary 3 :uniform (uniform-from 5))))
    (expect-equal :tbs-then-ps (mesh-convention (clements-decomposition u)))
    (let ((*cell-convention* :ps-then-tbs))
      (expect-equal :ps-then-tbs (mesh-convention (reck-decomposition u)))
      (expect-equal :tbs-then-ps (mesh-convention (reck-decomposition u :convention :tbs-then-ps))))))

(deftest decomposition-errors (:suite meshes :claim "The decompositions reject a matrix that isn't square or unitary within the tolerance, and bad keys")
  (let ((two (cm '(2 0) '(0 2))))
    (dolist (operator '(clements-decomposition reck-decomposition))
      (expect-equal (list operator t 1d-10)
                    (handler-case (funcall operator two)
                      (not-unitary (c) (list (photonic-condition-operator c) (< (abs (- (not-unitary-deviation c) (* 3 (sqrt 2d0)))) 1d-12)
                                             (not-unitary-tolerance c))))
                    :description (format nil "~(~A~) names itself in NOT-UNITARY" operator))
      (expect (mesh-p (funcall operator two :tolerance 5)) "a loose tolerance lets a non-unitary through")
      (let ((*unitarity-tolerance* 5))
        (expect (mesh-p (funcall operator two)) "and so does a bound *UNITARITY-TOLERANCE*"))
      (let ((zero (funcall operator (make-complex-matrix 3 3) :tolerance 100)))
        (expect-equal (list 3 '(0d0 0d0 0d0) '(0d0 0d0 0d0))
                      (list (length (mesh-cells zero))
                            (map 'list #'mesh-cell-theta (mesh-cells zero))
                            (coerce (mesh-phases zero) 'list))
                      :description (format nil "~(~A~) of the zero matrix, let through, is all bar cells and zero phases"
                                           operator)))))
  (expect-argument-error (unitary clements-decomposition) (clements-decomposition (make-complex-matrix 2 3)))
  (expect-argument-error (unitary reck-decomposition) (reck-decomposition '((1 0) (0 1))))
  (expect-argument-error (tolerance clements-decomposition) (clements-decomposition (identity-matrix 2) :tolerance -1))
  (expect-argument-error (convention reck-decomposition) (reck-decomposition (identity-matrix 2) :convention :x)))

;;; ------------------------------------------------------------------
;;; F3.4  Permutations

(deftest permutation-known (:suite meshes :claim "PROGRAM-PERMUTATION gives all-bar meshes for the identity, one cross for a swap, and rejects bad arguments")
  (let ((m (program-permutation '(0 1 2 3))))
    (expect (every (lambda (c) (zerop (mesh-cell-theta c))) (mesh-cells m)) "the identity is all bar")
    (expect-equal :clements (mesh-layout m)))
  (let ((m (program-permutation #(1 0) :layout :reck :convention :ps-then-tbs)))
    (expect-equal (list (list 0 +half-pi+ 0d0)) (cell-list m) :description "a swap is one cross")
    (expect (close-p (permutation-matrix '(1 0)) (mesh-unitary m) 1d-15))
    (expect-equal '(:reck :ps-then-tbs) (list (mesh-layout m) (mesh-convention m))))
  (expect-equal 0 (mesh-modes (program-permutation '())))
  (dolist (bad '((0 0) (1 2) (0 1.0) 5 "01"))
    (expect-argument-error (permutation program-permutation) (program-permutation bad)))
  (expect-argument-error (layout program-permutation) (program-permutation '(0 1) :layout nil))
  (expect-argument-error (convention program-permutation) (program-permutation '(0 1) :convention :y)))

(deftest program-permutation-properties
    (:suite meshes :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For any permutation, PROGRAM-PERMUTATION's cells are exactly bar or cross, its phases multiples of pi/2, and its unitary the permutation matrix within 1e-14")
  (with-factors ((n (integers 0 9)) (layout (layouts)) (convention (conventions)))
    (with-factors ((p (permutations n)))
      (let ((m (program-permutation p :layout layout :convention convention)))
        (expect-equal (layout-modes layout n) (map 'list #'mesh-cell-mode (mesh-cells m)))
        (expect (every (lambda (c) (member (mesh-cell-theta c) (list 0d0 +half-pi+))) (mesh-cells m))
                "every theta is exactly 0 or pi/2")
        (expect (every (lambda (c) (near-multiple-of-half-pi-p (mesh-cell-phi c))) (mesh-cells m)))
        (expect (every #'near-multiple-of-half-pi-p (mesh-phases m)))
        (expect (close-p (permutation-matrix p) (mesh-unitary m) 1d-14))))))

;;; ------------------------------------------------------------------
;;; Hostile arguments

(defun hostile-values ()
  "Arguments of every wrong kind: symbols, strings, proper, dotted and
circular lists, characters, functions, arrays of the wrong rank or
element type, complex numbers, negative and fractional sizes, a
non-square matrix, a non-unitary matrix, a real beyond double-float
range, a mesh where a cell belongs and the reverse."
  (list nil t :clements 'mesh "a string" '(0 1) '(1 . 2) '(0 1 . 2)
        (let ((loop (list 0 1))) (setf (cdr (last loop)) loop) loop)
        #\a #'car
        (make-array 3 :initial-element 0) (make-array '(2 2) :initial-element 1)
        (make-array '(1 1 1) :initial-element #C(1d0 0d0))
        #C(0 1) -1 1/2 1.5 (expt 10 400) (make-complex-matrix 2 3)
        (make-complex-matrix 2 2 :initial-element 1)
        (make-mesh 2) (make-mesh-cell 0 0 0)))

(defun hostile-calls (x)
  "One call of each meshes operator with X in a place that wants
something else."
  (let ((size (if (integerp x) (min x 5) x)))
    (list (lambda () (cell-matrix x 0))
          (lambda () (cell-matrix 0 x))
          (lambda () (cell-matrix 0 0 :convention x))
          (lambda () (make-mesh-cell x 0 0))
          (lambda () (make-mesh-cell 0 x x))
          (lambda () (make-mesh 2 :cells x))
          (lambda () (make-mesh 2 :phases x))
          (lambda () (make-mesh 2 :layout x))
          (lambda () (make-mesh size))
          (lambda () (layout-modes x 3))
          (lambda () (layout-modes :reck size))
          (lambda () (mesh-layers x))
          (lambda () (mesh-unitary x))
          (lambda () (clements-decomposition x))
          (lambda () (reck-decomposition (identity-matrix 2) :tolerance x))
          (lambda () (clements-decomposition (identity-matrix 2) :convention x))
          (lambda () (program-permutation x))
          (lambda () (program-permutation '(1 0) :layout x)))))

(deftest hostile-arguments (:suite meshes :claim "Every meshes operator, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (loop for call in (hostile-calls x)
          for which from 0
          do (expect-equal :fine
                           (handler-case (progn (funcall call) :fine)
                             (photonic-error () :fine)
                             (error (c) (list :other-error (type-of c)
                                                  (let ((*print-circle* t)) (princ-to-string c)))))
                           :description (let ((*print-circle* t)) (format nil "operator ~D with ~S" which x))))))

;;; ------------------------------------------------------------------

(deftest every-meshes-export-is-covered (:suite meshes :claim "Every symbol the meshes package exports is one this suite tests, and the layer imports only the matrices symbols it needs")
  (let ((named '(*cell-convention* cell-conventions cell-matrix mesh-cell make-mesh-cell mesh-cell-p
                 mesh-cell-mode mesh-cell-theta mesh-cell-phi mesh make-mesh mesh-p mesh-modes mesh-cells
                 mesh-phases mesh-layout mesh-convention layout-modes mesh-layers mesh-unitary
                 clements-decomposition reck-decomposition program-permutation)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/meshes))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (s named)
      (expect (or (fboundp s) (boundp s) (find-class s nil))
              (format nil "~S is a function, a variable or a class" s)))
    (expect (subtypep 'mesh 'structure-object))
    (expect (subtypep 'mesh-cell 'structure-object)))
  (let ((imported (loop for s being the present-symbols of '#:cl-photonic/meshes
                        when (eq (symbol-package s) (find-package '#:cl-photonic/matrices))
                          collect (symbol-name s))))
    (expect-equal (sort (list "COMPLEX-MATRIX-P" "MAKE-COMPLEX-MATRIX" "COPY-MATRIX" "IDENTITY-MATRIX"
                              "PERMUTATION-MATRIX" "ENSURE-UNITARY" "*UNITARITY-TOLERANCE*" "FINITE-DOUBLE")
                        #'string<)
                  (sort imported #'string<))))
