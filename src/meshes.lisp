;;;; src/meshes.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Meshes of tunable beam splitters and phase shifters (notes/BUILD-PLAN.md, M3).
;;;;
;;;; A mesh on N modes is a sequence of cells, each a tunable beam splitter
;;;; (TBS) and a phase shifter (PS) on two neighbouring modes M and M+1, and
;;;; a layer of N single-mode phases.  Its unitary is the product of its
;;;; cells' 2 x 2 matrices, embedded in N modes, and the diagonal matrix of
;;;; its phases.
;;;;
;;;; F3.1  Cell conventions.  The TBS with angle THETA is the real rotation
;;;;       R(theta) = [[cos theta, -sin theta], [sin theta, cos theta]] on
;;;;       modes (M, M+1), and the PS with angle PHI is D(phi) =
;;;;       diag(e^(i phi), 1), a phase on mode M.  Two orders are offered:
;;;;         :TBS-THEN-PS  the cell D(phi) R(theta): the TBS, then the PS on
;;;;                       its output, as in QuiX's processor (Taballione et
;;;;                       al., Quantum 7, 1071, 2023).  The default.
;;;;         :PS-THEN-TBS  the cell R(theta) D(phi): the PS on input M, then
;;;;                       the TBS, as in Clements et al., Optica 3, 1460
;;;;                       (2016), eq. 1.
;;;;       The mesh's layer of N phases sits where its cells' phase shifters
;;;;       don't: at the input for :TBS-THEN-PS, and at the output for
;;;;       :PS-THEN-TBS (Clements et al.'s D).
;;;; F3.2  The Clements decomposition: a rectangular mesh, N(N-1)/2 cells in
;;;;       N columns, by Clements et al.'s nulling order.
;;;; F3.3  The Reck decomposition: a triangular mesh, N(N-1)/2 cells in
;;;;       2N-3 columns (Reck et al., Phys. Rev. Lett. 73, 58, 1994).
;;;; F3.4  Permutations, whose cells are all bar (theta = 0) or cross
;;;;       (theta = pi/2).
;;;;
;;;; Both decompositions work in two steps.  First the unitary is reduced
;;;; to a diagonal matrix by complex Givens rotations on neighbouring
;;;; columns (from the right) and rows (from the left), in the layout's
;;;; nulling order; then the rotations, read as a sequence of 2 x 2
;;;; unitaries from input to output, are factored one by one into cells of
;;;; the chosen convention, carrying a layer of single-mode phases through
;;;; the mesh to the end where the convention keeps it.  Every 2 x 2
;;;; unitary factors that way, so both layouts work with both conventions.

(in-package #:cl-photonic/meshes)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun check-size (operator name value)
  "Signal ARGUMENT-ERROR unless VALUE is a non-negative integer."
  (unless (typep value '(integer 0))
    (argument-fail operator name value "a non-negative integer")))

(defun check-angle (operator name value)
  "VALUE, a real, as a double-float; ARGUMENT-ERROR otherwise, and for a
real too large for a double-float."
  ;; SBCL signals FLOATING-POINT-OVERFLOW for a real too large for a
  ;; double-float, and ABCL a TYPE-ERROR, so any error counts.
  (let ((angle (and (realp value)
                    (handler-case (coerce value 'double-float) (error () nil)))))
    ;; Infinities and NaNs, where an implementation makes them, fail this too.
    (unless (and angle (<= (- most-positive-double-float) angle most-positive-double-float))
      (argument-fail operator name value "a real angle, in radians, of double-float range"))
    angle))

(defparameter +cell-conventions+ '(:tbs-then-ps :ps-then-tbs)
  "The cell conventions, the default first.")

(defparameter +layouts+ '(:clements :reck)
  "The mesh layouts with a decomposition.")

(defun proper-sequence-p (object)
  "True when OBJECT is a vector or a proper list: one that ends in NIL,
not a dotted or circular list, which LENGTH, MAP and EVERY may reject
with an error of their own."
  (or (vectorp object)
      (loop for fast = object then (cddr fast)
            for slow = object then (cdr slow)
            for first = t then nil
            do (cond ((null fast) (return t))
                     ((atom fast) (return nil))
                     ((null (cdr fast)) (return t))
                     ((atom (cdr fast)) (return nil))
                     ((and (not first) (eq fast slow)) (return nil))))))

(defun check-convention (operator value)
  "Signal ARGUMENT-ERROR unless VALUE is a cell convention."
  (unless (member value +cell-conventions+)
    (argument-fail operator 'convention value
                   (format nil "one of the cell conventions ~{~S~^, ~}" +cell-conventions+))))

(defun check-unitary (operator unitary tolerance)
  "Signal ARGUMENT-ERROR unless UNITARY is a square complex matrix and
TOLERANCE a non-negative real, and NOT-UNITARY, from OPERATOR, unless
UNITARY is unitary within TOLERANCE."
  (unless (and (complex-matrix-p unitary)
               (= (array-dimension unitary 0) (array-dimension unitary 1)))
    (argument-fail operator 'unitary unitary "a square complex matrix"))
  (unless (and (realp tolerance) (>= tolerance 0))
    (argument-fail operator 'tolerance tolerance "a non-negative real"))
  (ensure-unitary unitary :tolerance tolerance :operator operator))

;;; ------------------------------------------------------------------
;;; Angles and phases

(defparameter +2pi+ (coerce (* 2 pi) 'double-float)
  "2 pi as a double-float.")

(defparameter +half-pi+ (coerce (/ pi 2) 'double-float)
  "pi/2 as a double-float: the angle of a cross cell.")

(defun phase-angle (z)
  "The phase of the non-zero complex Z as an angle in [0, 2 pi)."
  (let ((a (coerce (phase z) 'double-float)))
    (when (minusp a) (incf a +2pi+))
    (if (or (zerop a) (>= a +2pi+)) 0d0 a)))  ; no -0.0, no 2 pi

(defun unit-phase (z)
  "Z / |Z| for a non-zero complex Z, and 1 for zero."
  (if (zerop z) #C(1d0 0d0) (/ z (abs z))))

(defun cis* (angle)
  "e^(i ANGLE) as a complex double-float, exactly 1 for ANGLE 0."
  (if (zerop angle) #C(1d0 0d0) (cis angle)))

;;; ------------------------------------------------------------------
;;; F3.1  Cells and their conventions

(defvar *cell-convention* :tbs-then-ps
  "The default cell convention of every operator that takes one:
:TBS-THEN-PS (QuiX's cell, the TBS then the PS on its output) or
:PS-THEN-TBS (Clements et al.'s cell, the PS on input M then the TBS).")

(defun cell-conventions ()
  "The cell conventions, as a fresh list of keywords, the default first."
  (copy-list +cell-conventions+))

(defun cell-entries (theta phi convention)
  "The entries a, b, c, d of the 2 x 2 matrix [[a, b], [c, d]] of the cell
with angles THETA and PHI (double-floats) in CONVENTION."
  (let ((c (if (zerop theta) 1d0 (cos theta)))
        (s (if (zerop theta) 0d0 (sin theta)))
        (e (cis* phi)))
    (ecase convention
      (:tbs-then-ps (values (* e c) (* e (- s)) (complex s 0d0) (complex c 0d0)))
      (:ps-then-tbs (values (* e c) (complex (- s) 0d0) (* e s) (complex c 0d0))))))

(defun cell-matrix (theta phi &key (convention *cell-convention*))
  "The 2 x 2 complex matrix of the cell with TBS angle THETA and PS angle
PHI, reals in radians, in CONVENTION:
  :TBS-THEN-PS  D(phi) R(theta) = [[e cos theta, -e sin theta], [sin theta, cos theta]]
  :PS-THEN-TBS  R(theta) D(phi) = [[e cos theta, -sin theta], [e sin theta, cos theta]]
with e = e^(i phi).  Its rows and columns are modes M and M+1 of the cell.
THETA = 0 is the bar state, which passes each mode straight through, and
THETA = pi/2 the cross state, which swaps them."
  (let ((theta (check-angle 'cell-matrix 'theta theta))
        (phi (check-angle 'cell-matrix 'phi phi)))
    (check-convention 'cell-matrix convention)
    (multiple-value-bind (a b c d) (cell-entries theta phi convention)
      (make-complex-matrix 2 2 :initial-contents (list (list a b) (list c d))))))

;;; ------------------------------------------------------------------
;;; Meshes

(defstruct (mesh-cell (:constructor %make-mesh-cell (mode theta phi)) (:copier nil))
  "A cell of a mesh: a TBS and a PS on modes MODE and MODE+1, with angles
THETA and PHI in radians."
  (mode 0 :type unsigned-byte :read-only t)
  (theta 0d0 :type double-float :read-only t)
  (phi 0d0 :type double-float :read-only t))

(setf (documentation 'mesh-cell-mode 'function) "The lower of the two modes the cell acts on."
      (documentation 'mesh-cell-theta 'function) "The cell's TBS angle, in radians."
      (documentation 'mesh-cell-phi 'function) "The cell's PS angle, in radians.")

(defun make-mesh-cell (mode theta phi)
  "A cell on modes MODE and MODE+1, MODE a non-negative integer, with TBS
angle THETA and PS angle PHI, reals in radians, stored as double-floats."
  (check-size 'make-mesh-cell 'mode mode)
  (%make-mesh-cell mode (check-angle 'make-mesh-cell 'theta theta) (check-angle 'make-mesh-cell 'phi phi)))

(defstruct (mesh (:constructor %make-mesh (modes cells phases layout convention)) (:copier nil))
  "A mesh on MODES modes: CELLS, a vector of MESH-CELL objects from input
to output, and PHASES, a vector of MODES angles, the layer of single-mode
phases at the input (convention :TBS-THEN-PS) or the output
(:PS-THEN-TBS).  LAYOUT is :CLEMENTS or :RECK when the cells sit at that
layout's positions, and NIL otherwise."
  (modes 0 :type unsigned-byte :read-only t)
  (cells #() :type vector :read-only t)
  (phases #() :type vector :read-only t)
  (layout nil :read-only t)
  (convention :tbs-then-ps :read-only t))

(setf (documentation 'mesh-modes 'function) "The number of modes of the mesh."
      (documentation 'mesh-cells 'function) "The mesh's cells, a vector of MESH-CELL objects from input to output."
      (documentation 'mesh-phases 'function) "The mesh's layer of single-mode phases, a vector of angles in radians."
      (documentation 'mesh-layout 'function) "The mesh's layout: :CLEMENTS, :RECK or NIL."
      (documentation 'mesh-convention 'function) "The mesh's cell convention: :TBS-THEN-PS or :PS-THEN-TBS.")

;;; The positions of a layout's cells.

(defun cell-layers (modes)
  "The layer of each cell in a mesh whose cells act on MODES, a list of
lower modes from input to output: each cell goes in the first layer after
every earlier cell that shares a mode with it.  Layers count from 0."
  (let ((last (make-hash-table)))
    (loop for m in modes
          collect (let ((layer (1+ (max (gethash m last -1) (gethash (1+ m) last -1)))))
                    (setf (gethash m last) layer (gethash (1+ m) last) layer)))))

(defun in-layer-order (cells modes)
  "CELLS, whose lower modes are MODES, reordered by layer and, within a
layer, by mode.  Cells in one layer act on different modes, and a cell's
layer is above that of every earlier cell sharing a mode with it, so the
reordering leaves the mesh's unitary as it was."
  (mapcar #'cdr
          (sort (loop for cell in cells for m in modes for layer in (cell-layers modes)
                      collect (cons (cons layer m) cell))
                (lambda (x y) (or (< (caar x) (caar y))
                                  (and (= (caar x) (caar y)) (< (cdar x) (cdar y))))))))

(defun clements-order (n)
  "Clements et al.'s nulling steps for an N x N unitary, as a list of
(side row column): SIDE :RIGHT nulls entry (row, column) by a rotation
of columns COLUMN and COLUMN+1; SIDE :LEFT nulls it by a rotation of rows
ROW-1 and ROW.  Indices count from 0."
  (loop for i from 1 below n
        append (if (oddp i)
                   (loop for j from 0 below i
                         collect (list :right (- n 1 j) (- i 1 j)))
                   (loop for j from 1 to i
                         collect (list :left (- (+ n j) i 1) (1- j))))))

(defun reck-order (n)
  "The Reck nulling steps for an N x N unitary, as CLEMENTS-ORDER gives
them: every entry left of the diagonal, from the bottom row up and each
row from the left, by rotations of columns."
  (loop for r from (1- n) downto 1
        append (loop for c from 0 below r collect (list :right r c))))

(defun nulling-order (layout n)
  "LAYOUT's nulling steps for an N x N unitary."
  (ecase layout
    (:clements (clements-order n))
    (:reck (reck-order n))))

(defun cell-modes-in-order (steps)
  "The lower modes of the cells that the nulling STEPS give, from input to
output: the column rotations in the order applied, then the row rotations
in reverse."
  (append (loop for (side nil column) in steps when (eq side :right) collect column)
          (reverse (loop for (side row nil) in steps when (eq side :left) collect (1- row)))))

(defun layout-modes (layout n)
  "The lower modes of the cells of LAYOUT's mesh on N modes, a list from
input to output in the order of the mesh's cells: by column, and within
a column by mode.  LAYOUT is :CLEMENTS or :RECK."
  (unless (member layout +layouts+)
    (argument-fail 'layout-modes 'layout layout (format nil "one of ~{~S~^, ~}" +layouts+)))
  (check-size 'layout-modes 'n n)
  (let ((modes (cell-modes-in-order (nulling-order layout n))))
    (in-layer-order modes modes)))

(defun make-mesh (modes &key (cells '()) (phases nil phases-p) layout (convention *cell-convention*))
  "A mesh on MODES modes, a non-negative integer.  CELLS is a sequence of
MESH-CELL objects, from input to output, each on modes below MODES.
PHASES is a sequence of MODES real angles, by default all 0.  CONVENTION
is the cell convention, by default *CELL-CONVENTION*.  LAYOUT, when given,
is :CLEMENTS or :RECK, and then the cells' modes must be LAYOUT-MODES of
that layout.  Signals ARGUMENT-ERROR for anything else, and
DIMENSION-MISMATCH when PHASES has the wrong length."
  (check-size 'make-mesh 'modes modes)
  (check-convention 'make-mesh convention)
  (unless (and (proper-sequence-p cells)
               (every (lambda (cell) (and (mesh-cell-p cell) (< (1+ (mesh-cell-mode cell)) modes))) cells))
    (argument-fail 'make-mesh 'cells cells
                   (format nil "a sequence of mesh cells on modes below ~D" modes)))
  (unless (or (null layout) (member layout +layouts+))
    (argument-fail 'make-mesh 'layout layout (format nil "NIL or one of ~{~S~^, ~}" +layouts+)))
  (when (and layout (not (equal (map 'list #'mesh-cell-mode cells) (layout-modes layout modes))))
    (argument-fail 'make-mesh 'cells cells
                   (format nil "cells at the ~(~A~) positions for ~D modes, ~S"
                           layout modes (layout-modes layout modes))))
  (let ((phases (if phases-p
                    (if (proper-sequence-p phases)
                        (map 'vector (lambda (p) (check-angle 'make-mesh 'phases p)) phases)
                        (argument-fail 'make-mesh 'phases phases "a sequence of real angles"))
                    (make-array modes :initial-element 0d0))))
    (unless (= (length phases) modes)
      (error 'dimension-mismatch :operator 'make-mesh :expected (list modes) :actual (list (length phases))))
    (%make-mesh modes (coerce cells 'vector) phases layout convention)))

(defun mesh-layers (mesh)
  "The columns of MESH: a list of lists of its cells, from input to
output, each column holding cells on different modes, in mode order.  A
cell goes in the first column after every earlier cell sharing a mode
with it."
  (unless (mesh-p mesh) (argument-fail 'mesh-layers 'mesh mesh "a mesh"))
  (let* ((cells (coerce (mesh-cells mesh) 'list))
         (layers (cell-layers (mapcar #'mesh-cell-mode cells)))
         (columns (make-array (if layers (1+ (reduce #'max layers)) 0) :initial-element '())))
    (loop for cell in cells for layer in layers do (push cell (aref columns layer)))
    (map 'list (lambda (column) (sort column #'< :key #'mesh-cell-mode)) columns)))

;;; ------------------------------------------------------------------
;;; Rebuilding the unitary

(defun mesh-unitary (mesh)
  "The N x N unitary of MESH, N its number of modes: the product of its
cells, from input to output, with its layer of phases at the input
(convention :TBS-THEN-PS) or at the output (:PS-THEN-TBS)."
  (unless (mesh-p mesh) (argument-fail 'mesh-unitary 'mesh mesh "a mesh"))
  (let* ((n (mesh-modes mesh))
         (convention (mesh-convention mesh))
         (u (identity-matrix n)))
    (flet ((apply-phases ()
             (dotimes (i n)
               (let ((e (cis* (aref (mesh-phases mesh) i))))
                 (dotimes (j n) (setf (aref u i j) (* e (aref u i j))))))))
      (when (eq convention :tbs-then-ps) (apply-phases))
      (loop for cell across (mesh-cells mesh)
            do (multiple-value-bind (a b c d)
                   (cell-entries (mesh-cell-theta cell) (mesh-cell-phi cell) convention)
                 (let ((m (mesh-cell-mode cell)))
                   (dotimes (j n)
                     (let ((x (aref u m j)) (y (aref u (1+ m) j)))
                       (setf (aref u m j) (+ (* a x) (* b y))
                             (aref u (1+ m) j) (+ (* c x) (* d y))))))))
      (when (eq convention :ps-then-tbs) (apply-phases))
      u)))

;;; ------------------------------------------------------------------
;;; F3.2, F3.3  Decompositions

(defun null-by-columns (u r c)
  "Null U[R, C] by a unitary G on columns C and C+1, U <- U G, and return
G's entries g11, g12, g21, g22.  With (x, y) = (U[R, C], U[R, C+1]) and
n = |(x, y)|, G = [[y, x*], [-x, y*]] / n; G = I when n = 0."
  (let* ((x (aref u r c)) (y (aref u r (1+ c)))
         (n (sqrt (+ (expt (abs x) 2) (expt (abs y) 2)))))
    (if (zerop n)
        (values #C(1d0 0d0) #C(0d0 0d0) #C(0d0 0d0) #C(1d0 0d0))
        (let ((g11 (/ y n)) (g12 (/ (conjugate x) n)) (g21 (/ (- x) n)) (g22 (/ (conjugate y) n)))
          (dotimes (i (array-dimension u 0))
            (let ((p (aref u i c)) (q (aref u i (1+ c))))
              (setf (aref u i c) (+ (* p g11) (* q g21))
                    (aref u i (1+ c)) (+ (* p g12) (* q g22)))))
          (setf (aref u r c) #C(0d0 0d0))
          (values g11 g12 g21 g22)))))

(defun null-by-rows (u r c)
  "Null U[R, C] by a unitary G on rows R-1 and R, U <- G U, and return
G's entries g11, g12, g21, g22.  With (x, y) = (U[R-1, C], U[R, C]) and
n = |(x, y)|, G = [[x*, y*], [-y, x]] / n; G = I when n = 0."
  (let* ((x (aref u (1- r) c)) (y (aref u r c))
         (n (sqrt (+ (expt (abs x) 2) (expt (abs y) 2)))))
    (if (zerop n)
        (values #C(1d0 0d0) #C(0d0 0d0) #C(0d0 0d0) #C(1d0 0d0))
        (let ((g11 (/ (conjugate x) n)) (g12 (/ (conjugate y) n)) (g21 (/ (- y) n)) (g22 (/ x n)))
          (dotimes (j (array-dimension u 1))
            (let ((p (aref u (1- r) j)) (q (aref u r j)))
              (setf (aref u (1- r) j) (+ (* g11 p) (* g12 q))
                    (aref u r j) (+ (* g21 p) (* g22 q)))))
          (setf (aref u r c) #C(0d0 0d0))
          (values g11 g12 g21 g22)))))

(defun reduce-to-diagonal (unitary layout)
  "Reduce a copy of UNITARY to a diagonal matrix by LAYOUT's nulling
steps.  Returns the sequence of factors of UNITARY from input to output:
entries (:CELL m w11 w12 w21 w22), a 2 x 2 unitary on modes M and M+1,
and one entry (:DIAGONAL d), a vector of N unit phases, between them."
  (let* ((u (copy-matrix unitary))
         (n (array-dimension u 0))
         (right '()) (left '()))
    (loop for (side r c) in (nulling-order layout n)
          do (if (eq side :right)
                 (multiple-value-bind (g11 g12 g21 g22) (null-by-columns u r c)
                   ;; U = ... G^-1, so G^* is a factor on the input side.
                   (push (list :cell c (conjugate g11) (conjugate g21) (conjugate g12) (conjugate g22)) right))
                 (multiple-value-bind (g11 g12 g21 g22) (null-by-rows u r c)
                   (push (list :cell (1- r) (conjugate g11) (conjugate g21) (conjugate g12) (conjugate g22)) left))))
    ;; U_0 = L_1* ... L_k* D R_m* ... R_1*: from input to output, R_1* first.
    (append (reverse right)
            (list (list :diagonal (let ((d (make-array n)))
                                    (dotimes (i n d) (setf (aref d i) (unit-phase (aref u i i)))))))
            left)))

(defun factor-output-diagonal (w11 w12 w21 w22)
  "Factor the 2 x 2 unitary W = [[w11, w12], [w21, w22]] as diag(a, b)
R(theta) D(phi), the :PS-THEN-TBS cell with phases after it.  Returns
theta in [0, pi/2], phi in [0, 2 pi), a and b."
  (let ((s (abs w12)) (c (abs w22)))
    (cond ((zerop s) (values 0d0 0d0 (unit-phase w11) (unit-phase w22)))
          ((zerop c) (values +half-pi+ 0d0 (unit-phase (- w12)) (unit-phase w21)))
          (t (let ((a (unit-phase (- w12))) (b (unit-phase w22)))
               (values (atan s c) (phase-angle (/ w11 a)) a b))))))

(defun factor-input-diagonal (w11 w12 w21 w22)
  "Factor the 2 x 2 unitary W = [[w11, w12], [w21, w22]] as D(phi)
R(theta) diag(a, b), the :TBS-THEN-PS cell with phases before it.
Returns theta in [0, pi/2], phi in [0, 2 pi), a and b."
  (let ((s (abs w21)) (c (abs w22)))
    (cond ((zerop s) (values 0d0 0d0 (unit-phase w11) (unit-phase w22)))
          ((zerop c) (values +half-pi+ 0d0 (unit-phase w21) (unit-phase (- w12))))
          (t (let ((a (unit-phase w21)) (b (unit-phase w22)))
               (values (atan s c) (phase-angle (/ w11 a)) a b))))))

(defun factor-into-cells (factors n convention)
  "The cells and the phase layer of the mesh whose unitary is the product
of FACTORS (as REDUCE-TO-DIAGONAL returns them) on N modes, in
CONVENTION.  For :PS-THEN-TBS a layer of phases D is carried from the
input to the output: each factor W times D on its two modes is factored
as diag(a, b) times a cell, and (a, b) replaces D there.  For
:TBS-THEN-PS the layer is carried from the output to the input the same
way.  Returns the list of cells, from input to output, and the vector of
phase angles."
  (let ((d (make-array n :initial-element #C(1d0 0d0)))
        (cells '()))
    (flet ((absorb (entry)
             (ecase (first entry)
               (:diagonal (dotimes (i n) (setf (aref d i) (* (aref d i) (aref (second entry) i)))))
               (:cell
                (destructuring-bind (m w11 w12 w21 w22) (rest entry)
                  (let ((p (aref d m)) (q (aref d (1+ m))))
                    (multiple-value-bind (theta phi a b)
                        (if (eq convention :ps-then-tbs)
                            (factor-output-diagonal (* w11 p) (* w12 q) (* w21 p) (* w22 q))
                            (factor-input-diagonal (* p w11) (* p w12) (* q w21) (* q w22)))
                      (setf (aref d m) a (aref d (1+ m)) b)
                      (push (%make-mesh-cell m theta phi) cells))))))))
      (if (eq convention :ps-then-tbs)
          (progn (mapc #'absorb factors) (setf cells (nreverse cells)))
          (mapc #'absorb (reverse factors)))
      (values cells (map 'vector #'phase-angle d)))))

(defun decompose (operator layout unitary tolerance convention)
  "The mesh of LAYOUT and CONVENTION whose unitary is UNITARY."
  (check-unitary operator unitary tolerance)
  (check-convention operator convention)
  (let ((n (array-dimension unitary 0)))
    (multiple-value-bind (cells phases)
        (factor-into-cells (reduce-to-diagonal unitary layout) n convention)
      (let ((ordered (in-layer-order cells (mapcar #'mesh-cell-mode cells))))
        (%make-mesh n (coerce ordered 'vector) phases layout convention)))))

(defun clements-decomposition (unitary &key (convention *cell-convention*) (tolerance *unitarity-tolerance*))
  "The rectangular (Clements) mesh whose unitary is UNITARY, an N x N
complex matrix that is unitary within TOLERANCE: N(N-1)/2 cells, at the
positions (LAYOUT-MODES :CLEMENTS N), in CONVENTION, with every cell's
theta in [0, pi/2], and every phi and phase in [0, 2 pi).  MESH-UNITARY
of the mesh is UNITARY up to rounding.  The nulling order is that of
Clements et al., Optica 3, 1460 (2016).  Signals ARGUMENT-ERROR for an
argument of the wrong kind, and NOT-UNITARY when UNITARY isn't unitary
within TOLERANCE."
  (decompose 'clements-decomposition :clements unitary tolerance convention))

(defun reck-decomposition (unitary &key (convention *cell-convention*) (tolerance *unitarity-tolerance*))
  "The triangular (Reck) mesh whose unitary is UNITARY, an N x N complex
matrix that is unitary within TOLERANCE: N(N-1)/2 cells, at the positions
(LAYOUT-MODES :RECK N), in CONVENTION, with every cell's theta in
[0, pi/2], and every phi and phase in [0, 2 pi).  MESH-UNITARY of the
mesh is UNITARY up to rounding.  Reck et al., Phys. Rev. Lett. 73, 58
(1994).  Signals ARGUMENT-ERROR for an argument of the wrong kind, and
NOT-UNITARY when UNITARY isn't unitary within TOLERANCE."
  (decompose 'reck-decomposition :reck unitary tolerance convention))

;;; ------------------------------------------------------------------
;;; F3.4  Permutations

(defun program-permutation (permutation &key (layout :clements) (convention *cell-convention*))
  "The mesh of LAYOUT (:CLEMENTS or :RECK) and CONVENTION that routes a
photon entering mode J to mode (ELT PERMUTATION J): its unitary is
(PERMUTATION-MATRIX PERMUTATION) up to rounding.  PERMUTATION is a
sequence holding each of the integers 0 to N-1 once.  Every cell of the
mesh is in the bar state (theta exactly 0) or the cross state (theta
exactly the double-float nearest pi/2), and every phi and phase is a
multiple of pi/2."
  (unless (member layout +layouts+)
    (argument-fail 'program-permutation 'layout layout (format nil "one of ~{~S~^, ~}" +layouts+)))
  (check-convention 'program-permutation convention)
  (let ((matrix (handler-case (permutation-matrix permutation)
                  (argument-error ()
                    (argument-fail 'program-permutation 'permutation permutation
                                   "a sequence of the integers 0 to N-1, each once")))))
    (decompose 'program-permutation layout matrix 0 convention)))
