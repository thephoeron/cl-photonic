;;;; tests/tools/deliberate-breaks.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Shows that the tests can fail: each break redefines part of the library
;;;; wrongly, runs the tests aimed at it, and expects at least one of them to
;;;; be falsified; then the real source is loaded again.  From the
;;;; repository root, with cl-falsify where ASDF finds it:
;;;;   sbcl --non-interactive --no-userinit --load tests/tools/deliberate-breaks.lisp
;;;; It prints one line per break and exits 1 if any break goes unnoticed.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))
(push (uiop:getcwd) asdf:*central-registry*)
(ql:quickload "cl-photonic/parallel-tests" :silent t)

(defpackage #:cl-photonic/breaks (:use #:cl))
(in-package #:cl-photonic/breaks)

(defun source (name)
  "The source file NAME: a file of src/, or, when NAME has a slash, the file
NAME.lisp of the system."
  (asdf:system-relative-pathname
   "cl-photonic" (format nil (if (find #\/ name) "~A.lisp" "src/~A.lisp") name)))

(defun load-edited-source (name old new)
  "Load the source file NAME with the text OLD replaced by NEW, which must occur in it."
  (let* ((text (uiop:read-file-string (source name)))
         (at (or (search old text) (error "~S is not in ~A.lisp" old name))))
    (with-input-from-string (in (concatenate '(simple-array character (*)) (subseq text 0 at) new (subseq text (+ at (length old)))))
      (load in))))

(defun restore ()
  "Load the real source again, over whatever a break changed.  The
DEFVARs of *UNITARITY-TOLERANCE*, *CELL-CONVENTION*, *PHOTON-LIMIT*,
*DISTINGUISHABILITY-LIMIT*, *HAFNIAN-LIMIT*, *AMPLITUDE-LIMIT* and
*PURITY-TOLERANCE* set them only when they are unbound, so they are made unbound first, and so are the
variables of the tasks layer."
  (makunbound 'cl-photonic/tasks:*runner*)
  (makunbound 'cl-photonic/tasks:*least-work*)
  (makunbound 'cl-photonic/matrices:*unitarity-tolerance*)
  (makunbound 'cl-photonic/hafnians:*hafnian-limit*)
  (makunbound 'cl-photonic/gaussian::*purity-tolerance*)
  (makunbound 'cl-photonic/time-bins:*amplitude-limit*)
  (makunbound 'cl-photonic/meshes:*cell-convention*)
  (makunbound 'cl-photonic/permanents:*photon-limit*)
  (makunbound 'cl-photonic/photons:*distinguishability-limit*)
  (handler-bind ((warning #'muffle-warning))
    (dolist (name '("package" "conditions" "tasks" "streams" "matrices" "meshes" "permanents" "hafnians" "photons" "gaussian"
                    "sampling" "sources" "heralding" "adaptive" "entanglement" "hardware" "time-bins"
                    "devices" "reports" "cl-photonic" "conformance/conformance"
                    "tests/statistics" "tests/permanents" "tests/hafnians" "tests/photons" "tests/sampling" "tests/sources"
                    "tests/gaussian" "tests/heralding" "tests/adaptive" "tests/entanglement" "tests/hardware" "tests/time-bins" "tests/devices" "tests/quandela" "tests/reports"
                    "tests/tasks" "parallel/workers" "parallel/lparallel"))
      (load (source name)))))

(defun apply-break (form)
  "Evaluate FORM, or, for (:EDIT name old new), load the source file NAME
with OLD replaced by NEW."
  (if (and (consp form) (eq (first form) :edit))
      (apply #'load-edited-source (rest form))
      (eval form)))

;;; Each break: a description, the forms that break the library, and the tests
;;; aimed at it.  The forms are read and evaluated in the conditions package,
;;; so that their symbols are the library's own; the tests are read here.  A
;;; form (:EDIT name old new) loads the source file NAME with the text OLD
;;; replaced by NEW, so that a break inside a function needs no copy of it.
(defmacro breaks (&rest entries)
  `(list ,@(loop for (description forms tests) in entries
                 collect `(list ,description ,(prin1-to-string forms) ',tests))))

(defparameter *breaks*
  (breaks
   ("the operator prefix is never printed"
     ((defun report-operator (condition stream) (declare (ignore condition stream)) nil))
     (cl-photonic/tests::known-reports cl-photonic/tests::reports-carry-every-slot))
    ("the operator prefix is printed even when the operator is unknown"
     ((defun report-operator (condition stream) (format stream "~S: " (photonic-condition-operator condition))))
     (cl-photonic/tests::reports-carry-every-slot))
    ("a report leaves out a slot's value"
     ((define-condition dimension-mismatch (photonic-error)
        ((expected :initarg :expected :reader dimension-mismatch-expected)
         (actual :initarg :actual :reader dimension-mismatch-actual))
        (:report (lambda (c stream) (report-operator c stream)
                   (format stream "expected dimensions ~S." (dimension-mismatch-expected c))))))
     (cl-photonic/tests::known-reports cl-photonic/tests::reports-carry-every-slot))
    ("a reader returns another slot"
     ((define-condition photon-limit-exceeded (photonic-error)
        ((photons :initarg :photons :reader photon-limit-exceeded-limit)
         (limit :initarg :limit :reader photon-limit-exceeded-photons))
        (:report (lambda (c stream) (report-operator c stream)
                   (format stream "~D photons exceed the limit of ~D for exact computation."
                           (photon-limit-exceeded-photons c) (photon-limit-exceeded-limit c))))))
     (cl-photonic/tests::slots-and-readers cl-photonic/tests::known-reports))
    ("the operator slot has no default"
     ((funcall (find-symbol "LOAD-EDITED-SOURCE" "CL-PHOTONIC/BREAKS") "conditions"
               ":initform nil :reader photonic-condition-operator" ":reader photonic-condition-operator"))
     (cl-photonic/tests::slots-and-readers))
    ("the warning root is an error"
     ((define-condition photonic-warning (photonic-condition error) ()))
     (cl-photonic/tests::hierarchy cl-photonic/tests::signalling))
    ("an error class sits outside PHOTONIC-ERROR"
     ((define-condition unsupported-operation (photonic-condition error)
        ((device :initarg :device :reader unsupported-operation-device)
         (operation :initarg :operation :reader unsupported-operation-operation))))
     (cl-photonic/tests::hierarchy cl-photonic/tests::signalling))
    ("the conditions package exports a stray symbol"
     ((export (intern "STRAY-EXPORT" '#:cl-photonic/conditions) '#:cl-photonic/conditions))
     (cl-photonic/tests::every-export-is-covered))
    ("a layer uses another layer"
     ((use-package '#:cl-photonic/matrices '#:cl-photonic/meshes))
     (cl-photonic/tests::layer-meshes))
    ("a layer loses its docstring"
     ((setf (documentation (find-package '#:cl-photonic/sampling) t) nil))
     (cl-photonic/tests::layer-sampling))
    ("the conditions package loses its docstring"
     ((setf (documentation (find-package '#:cl-photonic/conditions) t) nil))
     (cl-photonic/tests::conditions-package))
    ("the top-level package stops using the conditions"
     ((unuse-package '#:cl-photonic/conditions '#:cl-photonic))
     (cl-photonic/tests::conditions-package))
    ("the top-level package stops using matrices"
     ((unuse-package '#:cl-photonic/matrices '#:cl-photonic))
     (cl-photonic/tests::layer-matrices))
    ("the top-level package stops using permanents"
     ((unuse-package '#:cl-photonic/permanents '#:cl-photonic))
     (cl-photonic/tests::layer-permanents))
    ("photons' docstring names a build-plan milestone"
     ((setf (documentation (find-package '#:cl-photonic/photons) t) "Photons (BUILD-PLAN.md, M6)."))
     (cl-photonic/tests::layer-photons))
    ("hardware uses a package other than CL and the conditions"
     ((use-package '#:cl-photonic/reports '#:cl-photonic/hardware))
     (cl-photonic/tests::layer-hardware))
    ("devices loses its docstring"
     ((setf (documentation (find-package '#:cl-photonic/devices) t) nil))
     (cl-photonic/tests::layer-devices))
    ("the top-level package stops using reports"
     ((unuse-package '#:cl-photonic/reports '#:cl-photonic))
     (cl-photonic/tests::layer-reports))
    ("the top-level package misses a layer's export"
     ((let ((s (intern "LAYER-ONLY" '#:cl-photonic/reports)))
        (export s '#:cl-photonic/reports)))
     (cl-photonic/tests::top-level-package))
    ("the top-level package exports a symbol of its own"
     ((export (intern "TOP-ONLY" '#:cl-photonic) '#:cl-photonic))
     (cl-photonic/tests::top-level-package))
    ;; M2, the matrices layer.
    ("COMPLEX-MATRIX-P accepts any two-dimensional array"
     ((:edit "matrices" "(unless (complex-double-p (row-major-aref object i))" "(unless t"))
     (cl-photonic/tests::complex-matrix-type))
    ("entries lose their imaginary parts"
     ((:edit "matrices" "(complex (part (realpart value)) (part (imagpart value)))" "(complex (part (realpart value)) 0d0)"))
     (cl-photonic/tests::construction-known cl-photonic/tests::product-known))
    ("a real entry gets the imaginary part -0.0"
     ((:edit "matrices" "(complex (part value) 0d0)" "(complex (part value) -0d0)"))
     (cl-photonic/tests::construction-known))
    ("MAKE-COMPLEX-MATRIX ignores its initial element"
     ((:edit "matrices" "(setf (row-major-aref m i) value)" "(setf (row-major-aref m i) (* 0 value))"))
     (cl-photonic/tests::construction-known))
    ("the default initial element is 1"
     ((:edit "matrices" "&key (initial-element 0)" "&key (initial-element 1)"))
     (cl-photonic/tests::construction-known))
    ("an array of initial contents is read transposed"
     ((:edit "matrices" "(aref initial-contents i j)" "(aref initial-contents j i)"))
     (cl-photonic/tests::construction-known))
    ("initial contents with the wrong columns are accepted"
     ((:edit "matrices" "(unless (equal dimensions (list rows columns))" "(unless (eql (first dimensions) rows)"))
     (cl-photonic/tests::construction-errors))
    ("a negative size is accepted"
     ((:edit "matrices" "(unless (typep value '(integer 0))" "(unless (typep value 'integer)"))
     (cl-photonic/tests::construction-errors cl-photonic/tests::random-unitary-known))
    ("MATRIX-ROWS returns the columns"
     ((:edit "matrices" "(check-matrix 'matrix-rows 'matrix matrix)
  (array-dimension matrix 0)" "(check-matrix 'matrix-rows 'matrix matrix)
  (array-dimension matrix 1)"))
     (cl-photonic/tests::construction-known))
    ("COPY-MATRIX returns its argument"
     ((:edit "matrices" "(dotimes (i (array-total-size matrix) copy)" "(dotimes (i 0 matrix)"))
     (cl-photonic/tests::product-known cl-photonic/tests::product-properties))
    ("the identity has its ones on the antidiagonal"
     ((:edit "matrices" "(setf (aref m i i) #C(1d0 0d0))" "(setf (aref m i (- n i 1)) #C(1d0 0d0))"))
     (cl-photonic/tests::identity-and-permutation-known cl-photonic/tests::product-properties))
    ("permutation matrices are transposed"
     ((:edit "matrices" "(setf (aref m (elt permutation j) j)" "(setf (aref m j (elt permutation j))"))
     (cl-photonic/tests::identity-and-permutation-known cl-photonic/tests::permutation-properties))
    ("a permutation may repeat a mode"
     ((:edit "matrices" "(not (aref seen k))" "t"))
     (cl-photonic/tests::identity-and-permutation-known))
    ("the product leaves out its last term"
     ((:edit "matrices" "(dotimes (k inner)" "(dotimes (k (max 0 (1- inner)))"))
     (cl-photonic/tests::product-known cl-photonic/tests::product-properties))
    ("the product doesn't check dimensions"
     ((:edit "matrices" "(unless (= (array-dimension product 1) (array-dimension next 0))"
             "(unless (<= (array-dimension next 0) (array-dimension product 1))"))
     (cl-photonic/tests::product-known))
    ("the adjoint doesn't conjugate"
     ((:edit "matrices" "(conjugate (aref matrix i j))" "(aref matrix i j)"))
     (cl-photonic/tests::adjoint-and-norms-known cl-photonic/tests::adjoint-properties))
    ("the Frobenius norm is squared"
     ((:edit "matrices" "(* scale (sqrt sum))" "(* scale scale sum)"))
     (cl-photonic/tests::adjoint-and-norms-known cl-photonic/tests::frobenius-properties))
    ("the Frobenius distance adds instead of subtracting"
     ((:edit "matrices" "(- (row-major-aref matrix i) (row-major-aref other i))"
             "(+ (row-major-aref matrix i) (row-major-aref other i))"))
     (cl-photonic/tests::adjoint-and-norms-known cl-photonic/tests::frobenius-properties))
    ("the QR reflects onto +|x| instead of -|x|"
     ((:edit "matrices" "(alpha (- (* (phase-of (aref r k k)) norm)))" "(alpha (* (phase-of (aref r k k)) norm))"))
     (cl-photonic/tests::qr-known))
    ("the QR leaves the entries below the diagonal"
     ((:edit "matrices" "(loop for i from (1+ k) below m do (setf (aref r i k) #C(0d0 0d0)))" ""))
     (cl-photonic/tests::qr-known cl-photonic/tests::qr-properties))
    ("the QR reflects R with H = I - v v*/(v* v)"
     ((:edit "matrices" "(f (/ (* 2 s) vv))" "(f (/ s vv))"))
     (cl-photonic/tests::qr-properties))
    ("Q is accumulated without conjugating v"
     ((:edit "matrices" "(* f (conjugate (aref v i)))" "(* f (aref v i))"))
     (cl-photonic/tests::qr-known cl-photonic/tests::qr-properties))
    ("the deviation forgets to subtract the identity"
     ((:edit "matrices" "(frobenius-distance (multiply-two (adjoint matrix) matrix) (identity-matrix n))"
             "(frobenius-norm (multiply-two (adjoint matrix) matrix))"))
     (cl-photonic/tests::unitarity-known cl-photonic/tests::unitarity-properties))
    ("a deviation equal to the tolerance fails"
     ((:edit "matrices" "(values (<= deviation tolerance) deviation)" "(values (< deviation tolerance) deviation)"))
     (cl-photonic/tests::unitarity-known))
    ("a negative tolerance is accepted"
     ((:edit "matrices" "(unless (and (realp value) (>= value 0))" "(unless (realp value)"))
     (cl-photonic/tests::unitarity-known))
    ("NOT-UNITARY doesn't name the caller's operator"
     ((:edit "matrices" ":operator operator :deviation" ":operator 'ensure-unitary :deviation"))
     (cl-photonic/tests::unitarity-known))
    ("the default tolerance is 1e-6"
     ((setf cl-photonic/matrices:*unitarity-tolerance* 1d-6))
     (cl-photonic/tests::unitarity-known))
    ("Mezzadri's phase correction is left out"
     ((:edit "matrices" "(setf (aref q i j) (* (aref q i j) phase))" "(setf (aref q i j) (aref q i j))"))
     (cl-photonic/tests::haar-distribution))
    ("the phase correction multiplies by r_jj, not by its phase"
     ((:edit "matrices" "(phase (phase-of (aref r j j)))" "(phase (aref r j j))"))
     (cl-photonic/tests::random-unitary-properties))
    ("the test's Kolmogorov tail uses exp(-k^2 x^2)"
     ((:edit "tests/statistics" "(safe-exp (* -2 k k x x))" "(safe-exp (* -1 k k x x))"))
     (cl-photonic/tests::kolmogorov-tail-known))
    ;; Using the conjugate phases in the correction is not here: for N = 2 it
    ;; still gives exactly Haar unitaries (U.diag(conj(d)^2), with d_j the
    ;; phases of U_11 and U_22, is again in U(2) with uniform parameters), and
    ;; moment checks for N = 3 and 5 match Haar too, so no test should find it.
    ("the Gaussians are real"
     ((:edit "matrices" "(complex (* radius (cos angle)) (* radius (sin angle)))" "(complex (* radius (cos angle)) 0d0)"))
     (cl-photonic/tests::haar-distribution))
    ("Box-Muller's radius is uniform, so the entries aren't Gaussian"
     ((:edit "matrices" "(radius (sqrt (- (log u1))))" "(radius (sqrt u1))"))
     (cl-photonic/tests::haar-distribution))
    ("RANDOM-UNITARY ignores its uniforms"
     ((:edit "streams" "(cond (uniform" "(cond (nil"))
     (cl-photonic/tests::random-unitary-known))
    ("a uniform outside [0, 1) is accepted"
     ((:edit "streams" "(unless (and (realp u) (<= 0 u) (< u 1))" "(unless (realp u)"))
     (cl-photonic/tests::random-unitary-known))
    ("dotted lists pass the matrices layer's sequence check"
     ((:edit "matrices" "((atom (cdr fast)) (return nil))" "((atom (cdr fast)) (return t))"))
     (cl-photonic/tests::construction-errors cl-photonic/tests::identity-and-permutation-known))
    ("the matrices package exports a stray symbol"
     ((export (intern "STRAY-MATRIX" '#:cl-photonic/matrices) '#:cl-photonic/matrices))
     (cl-photonic/tests::every-matrices-export-is-covered))
    ;; M3: the meshes layer.
    ("the default cell convention is PS-then-TBS"
     ((setf cl-photonic/meshes:*cell-convention* :ps-then-tbs))
     (cl-photonic/tests::cell-matrix-known cl-photonic/tests::decomposition-convention-default))
    ("CELL-CONVENTIONS hands out its own list"
     ((:edit "meshes" "(copy-list +cell-conventions+)" "+cell-conventions+"))
     (cl-photonic/tests::cell-matrix-known))
    ("the TBS-then-PS cell's lower-left entry has the wrong sign"
     ((:edit "meshes" "(:tbs-then-ps (values (* e c) (* e (- s)) (complex s 0d0) (complex c 0d0)))"
             "(:tbs-then-ps (values (* e c) (* e (- s)) (complex (- s) 0d0) (complex c 0d0)))"))
     (cl-photonic/tests::cell-matrix-known cl-photonic/tests::cell-matrix-properties))
    ("the PS-then-TBS cell puts its phase on the output, as TBS-then-PS does"
     ((:edit "meshes" "(:ps-then-tbs (values (* e c) (complex (- s) 0d0) (* e s) (complex c 0d0)))"
             "(:ps-then-tbs (values (* e c) (* e (- s)) (complex s 0d0) (complex c 0d0)))"))
     (cl-photonic/tests::cell-matrix-known cl-photonic/tests::cell-matrix-properties))
    ("the bar state's cosine is 0"
     ((:edit "meshes" "(let ((c (if (zerop theta) 1d0 (cos theta)))" "(let ((c (if (zerop theta) 0d0 (cos theta)))"))
     (cl-photonic/tests::cell-matrix-known cl-photonic/tests::permutation-known))
    ("CELL-MATRIX doesn't check theta"
     ((:edit "meshes" "(let ((theta (check-angle 'cell-matrix 'theta theta))" "(let ((theta theta)"))
     (cl-photonic/tests::hostile-arguments))
    ("MAKE-MESH accepts a cell on the last mode"
     ((:edit "meshes" "(< (1+ (mesh-cell-mode cell)) modes)" "(<= (mesh-cell-mode cell) modes)"))
     (cl-photonic/tests::mesh-structure-known))
    ("MAKE-MESH doesn't check a layout's positions"
     ((:edit "meshes" "(when (and layout (not (equal" "(when (and nil layout (not (equal"))
     (cl-photonic/tests::mesh-structure-known))
    ("dotted lists pass the meshes layer's sequence check"
     ((:edit "meshes" "((atom (cdr fast)) (return nil))" "((atom (cdr fast)) (return t))"))
     (cl-photonic/tests::hostile-arguments))
    ("CHECK-ANGLE lets an overflowing bignum through to COERCE"
     ((:edit "meshes" "(finite-double value)" "(coerce value 'double-float)"))
     (cl-photonic/tests::hostile-arguments cl-photonic/tests::cell-matrix-known))
    ("a number too large for a double-float becomes an infinity where overflow isn't trapped"
     ((:edit "matrices" "(and (<= (- most-positive-double-float) x most-positive-double-float) x)" "x"))
     (cl-photonic/tests::entries-beyond-range cl-photonic/tests::gram-matrices-known cl-photonic/tests::gaussian-numbers-beyond-range))
    ("a number too large for a double-float is the Lisp's own error where overflow is trapped"
     ((:edit "matrices" "(error () nil)))

(defun to-complex-double" "(type-error () nil)))

(defun to-complex-double"))
     (cl-photonic/tests::entries-beyond-range cl-photonic/tests::gram-matrices-known cl-photonic/tests::gaussian-numbers-beyond-range))
    ("every cell goes one layer after the last cell on its lower mode only"
     ((:edit "meshes" "(let ((layer (1+ (max (gethash m last -1) (gethash (1+ m) last -1)))))"
             "(let ((layer (1+ (gethash m last -1))))"))
     (cl-photonic/tests::mesh-layers-known cl-photonic/tests::layout-modes-known))
    ("LAYOUT-MODES gives the nulling order, not the column order"
     ((:edit "meshes" "(in-layer-order modes modes)))" "modes))"))
     (cl-photonic/tests::layout-modes-known cl-photonic/tests::layout-properties))
    ("the Clements order nulls the even diagonals by columns too"
     ((:edit "meshes" "collect (list :left (- (+ n j) i 1) (1- j))" "collect (list :right (- (+ n j) i 1) (1- j))"))
     (cl-photonic/tests::layout-modes-known cl-photonic/tests::decomposition-properties))
    ("the Reck order nulls each row from the right"
     ((:edit "meshes" "append (loop for c from 0 below r collect (list :right r c))"
             "append (loop for c from (1- r) downto 0 collect (list :right r c))"))
     (cl-photonic/tests::decomposition-properties))
    ("MESH-UNITARY applies the cells from output to input"
     ((:edit "meshes" "(loop for cell across (mesh-cells mesh)" "(loop for cell across (reverse (mesh-cells mesh))"))
     (cl-photonic/tests::mesh-unitary-known cl-photonic/tests::decomposition-properties))
    ("MESH-UNITARY applies the phases twice for TBS-then-PS and never for PS-then-TBS"
     ((:edit "meshes" "(when (eq convention :ps-then-tbs) (apply-phases))" "(when (eq convention :tbs-then-ps) (apply-phases))"))
     (cl-photonic/tests::mesh-unitary-known))
    ("the column rotation doesn't conjugate x"
     ((:edit "meshes" "(g12 (/ (conjugate x) n))" "(g12 (/ x n))"))
     (cl-photonic/tests::decomposition-properties))
    ("the row rotation's g21 has the wrong sign"
     ((:edit "meshes" "(g21 (/ (- y) n))" "(g21 (/ y n))"))
     (cl-photonic/tests::decomposition-properties))
    ("PS-then-TBS factoring takes theta as atan(c, s)"
     ((:edit "meshes" "(values (atan s c) (phase-angle (/ w11 a)) a b)" "(values (atan c s) (phase-angle (/ w11 a)) a b)"))
     (cl-photonic/tests::decomposition-properties))
    ("TBS-then-PS factoring takes both input phases from w21"
     ((:edit "meshes" "(t (let ((a (unit-phase w21)) (b (unit-phase w22)))" "(t (let ((a (unit-phase w21)) (b (unit-phase w21)))"))
     (cl-photonic/tests::decomposition-properties))
    ("a PS-then-TBS cross cell swaps its output phases"
     ((:edit "meshes" "((zerop c) (values +half-pi+ 0d0 (unit-phase (- w12)) (unit-phase w21)))"
             "((zerop c) (values +half-pi+ 0d0 (unit-phase w21) (unit-phase (- w12))))"))
     (cl-photonic/tests::permutation-known cl-photonic/tests::program-permutation-properties))
    ("PS-then-TBS carries its phases from the output, as TBS-then-PS does"
     ((:edit "meshes" "(progn (mapc #'absorb factors) (setf cells (nreverse cells)))" "(mapc #'absorb (reverse factors))"))
     (cl-photonic/tests::decomposition-properties))
    ("phases are left negative"
     ((:edit "meshes" "(when (minusp a) (incf a +2pi+))" ""))
     (cl-photonic/tests::decomposition-properties))
    ("the decomposition's cells aren't put in layer order"
     ((:edit "meshes" "(let ((ordered (in-layer-order cells (mapcar #'mesh-cell-mode cells))))" "(let ((ordered cells))"))
     (cl-photonic/tests::decomposition-properties))
    ("the decompositions ignore their tolerance"
     ((:edit "meshes" "(ensure-unitary unitary :tolerance tolerance :operator operator)" "(ensure-unitary unitary :operator operator)"))
     (cl-photonic/tests::decomposition-errors))
    ("the decompositions accept a negative tolerance"
     ((:edit "meshes" "(unless (and (realp tolerance) (>= tolerance 0))" "(unless (realp tolerance)"))
     (cl-photonic/tests::decomposition-errors))
    ("PROGRAM-PERMUTATION programs the inverse permutation"
     ((:edit "meshes" "(handler-case (permutation-matrix permutation)" "(handler-case (cl-photonic/matrices:adjoint (permutation-matrix permutation))"))
     (cl-photonic/tests::permutation-known cl-photonic/tests::program-permutation-properties))
    ("PROGRAM-PERMUTATION lets PERMUTATION-MATRIX's error through as it is"
     ((:edit "meshes" "(argument-error ()
                    (argument-fail 'program-permutation" "(type-error ()
                    (argument-fail 'program-permutation"))
     (cl-photonic/tests::permutation-known))
    ("the meshes package exports a stray symbol"
     ((export (intern "STRAY-MESH" '#:cl-photonic/meshes) '#:cl-photonic/meshes))
     (cl-photonic/tests::every-meshes-export-is-covered))
    ("a chunk of Ryser's sum starts with the sign + wherever it starts"
     ((:edit "permanents" "(sign (if (evenp first) 1d0 -1d0)))" "(sign 1d0))"))
     (cl-photonic/tests::permanents-in-chunks cl-photonic/tests::permanents-of-several-chunks))
    ("Ryser drops the factor (-1)^N"
     ((:edit "permanents" "(when (and ryser (oddp n))" "(when nil"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("Ryser adds a column back when it leaves the subset"
     ((:edit "permanents" "(term base (if (logbitp j code) 1d0 -1d0))" "(term base 1d0)"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("the Gray code flips the highest bit, not the lowest"
     ((:edit "permanents" "`(1- (integer-length (logand ,k (- ,k))))" "`(1- (integer-length ,k))"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("Glynn's sign never alternates"
     ((:edit "permanents" "(twice (if (logbitp bit code) 2d0 -2d0)))
                 (declare (type (integer 0 61) bit) (type fixnum base) (type double-float twice))
                 (setf sign (- sign)
                       code"
                         "(twice (if (logbitp bit code) 2d0 -2d0)))
                 (declare (type (integer 0 61) bit) (type fixnum base) (type double-float twice))
                 (setf code"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("Glynn changes a column sum by once a row, not twice"
     ((:edit "permanents" "(twice (if (logbitp bit code) 2d0 -2d0))" "(twice (if (logbitp bit code) 1d0 -1d0))"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("Glynn leaves out the all-plus term"
     ((:edit "permanents" "(term 0 0d0)
      (loop for k of-type (unsigned-byte 62) from (1+ first) below (+ first count)
            do (let* ((bit"
                         "(loop for k of-type (unsigned-byte 62) from (1+ first) below (+ first count)
            do (let* ((bit"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("Glynn divides by 2^N, not 2^(N-1)"
     ((:edit "permanents" "(if ryser exponent (- exponent (1- n)))" "(if ryser exponent (- exponent n))"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("the product of the sums conjugates as it goes"
     ((:edit "permanents" "pq (+ (* pr b) (* pq a))" "pq (- (* pr b) (* pq a))"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("the imaginary parts are dropped"
     ((:edit "permanents" "(aref im k) (imagpart e)" "(aref im k) 0d0"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("the empty matrix's permanent is 0"
     ((:edit "permanents" "(zerop n)
        #C(1d0 0d0)" "(zerop n)
        #C(0d0 0d0)"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::methods-agree-on-random-matrices))
    ("Ryser is the default"
     ((:edit "permanents" "(method :glynn)" "(method :ryser)"))
     (cl-photonic/tests::permanent-known))
    ("PERMANENT-METHODS hands out its own list"
     ((:edit "permanents" "(list :glynn :ryser)" "'(:glynn :ryser)"))
     (cl-photonic/tests::permanent-known))
    ("an unknown method falls back to Glynn"
     ((:edit "permanents" "(unless (member method (permanent-methods))" "(unless t"))
     (cl-photonic/tests::permanent-argument-errors))
    ("a non-square matrix is accepted"
     ((:edit "permanents" "(= (array-dimension value 0) (array-dimension value 1))" "t"))
     (cl-photonic/tests::permanent-argument-errors cl-photonic/tests::permanent-hostile-arguments))
    ("the limit refuses its own size"
     ((:edit "permanents" "(when (> n limit)" "(when (>= n limit)"))
     (cl-photonic/tests::photon-limit))
    ("the limit is never applied"
     ((:edit "permanents" "(when (> n limit)" "(when nil"))
     (cl-photonic/tests::photon-limit))
    ("a limit past 62 is accepted"
     ((:edit "permanents" "(typep value `(integer 0 ,+largest-limit+))" "(typep value '(integer 0))"))
     (cl-photonic/tests::photon-limit))
    ("the default limit is 30, not the timing table's 25"
     ((setf cl-photonic/permanents:*photon-limit* 30))
     (cl-photonic/tests::photon-limit))
    ("the limit error names no operator"
     ((:edit "permanents" "(error 'photon-limit-exceeded :operator 'permanent" "(error 'photon-limit-exceeded"))
     (cl-photonic/tests::photon-limit))
    ("the tests' naive permanent takes signs, like a determinant"
     ((:edit "tests/permanents" "sum (* (aref a row j) (expand" "sum (* (if (oddp (loop for k below j count (not (logbitp k used)))) -1 1) (aref a row j) (expand"))
     (cl-photonic/tests::naive-permanent-known))
    ("the permanents package exports a stray symbol"
     ((export (intern "STRAY-PERMANENT" '#:cl-photonic/permanents) '#:cl-photonic/permanents))
     (cl-photonic/tests::every-permanents-export-is-covered))
    ("the permanents layer imports a second matrices symbol"
     ((import 'cl-photonic/matrices:identity-matrix '#:cl-photonic/permanents))
     (cl-photonic/tests::every-permanents-export-is-covered))
    ("Fock states count each listed mode once"
     ((:edit "photons" "(incf (nth m state))" "(setf (nth m state) 1)"))
     (cl-photonic/tests::fock-states-known))
    ("pattern order puts more photons first"
     ((:edit "photons" "(< na nb)" "(> na nb)"))
     (cl-photonic/tests::detection-known cl-photonic/tests::threshold-detection-merges))
    ("pattern order puts the smaller count first"
     ((:edit "photons" "when (/= x y) return (> x y)" "when (/= x y) return (< x y)"))
     (cl-photonic/tests::detection-known cl-photonic/tests::threshold-detection-merges))
    ("patterns are listed with the smaller count first"
     ((:edit "photons" "(loop for first from photons downto 0 collect first)" "(loop for first from 0 to photons collect first)"))
     (cl-photonic/tests::fock-states-known cl-photonic/tests::fock-state-properties))
    ("the amplitude divides by the factorials, not their square root"
     ((:edit "photons" "(sqrt (coerce (* (factorial-product input) (factorial-product output)) 'double-float))" "(coerce (* (factorial-product input) (factorial-product output)) 'double-float)"))
     (cl-photonic/tests::two-photon-known cl-photonic/tests::amplitudes-match-fock-space))
    ("the transfer matrix is transposed"
     ((:edit "photons" "(setf (aref m l k) (aref unitary r c))" "(setf (aref m l k) (aref unitary c r))"))
     (cl-photonic/tests::amplitudes-match-fock-space))
    ("an amplitude between different photon numbers is computed anyway"
     ((:edit "photons" "  (if (/= (reduce #'+ input) (reduce #'+ output))
      #C(0d0 0d0)" "  (if nil
      #C(0d0 0d0)"))
     (cl-photonic/tests::two-photon-known))
    ("the probability ignores the Gram matrix"
     ((:edit "photons" "(if gram
        (cdr (first (interference-distribution unitary nil input (list output) gram)))"
                      "(if nil
        nil"))
     (cl-photonic/tests::gram-extremes-known cl-photonic/tests::hom-dip-visibility))
    ("the Gram weights drop their phases"
     ((:edit "photons" "(scaled-entry (aref gram l k) 0)" "(scaled-entry (complex (abs (aref gram l k)) 0d0) 0)"))
     (cl-photonic/tests::partial-distinguishability-matches-fock-space))
    ("the input's norm is prod s_i! whatever the Gram matrix"
     ((:edit "photons" "(norm (input-norm input gram))" "(norm (coerce (factorial-product input) (quote double-float)))"))
     (cl-photonic/tests::gram-extremes-known cl-photonic/tests::partial-distinguishability-matches-fock-space))
    ("the second photon's amplitude is not conjugated"
     ((:edit "photons" "(* (aref amplitudes r k) (conjugate (aref amplitudes r l)))" "(* (aref amplitudes r k) (aref amplitudes r l))"))
     (cl-photonic/tests::gram-extremes-known cl-photonic/tests::partial-distinguishability-matches-fock-space))
    ("GRAM-MATRIX doesn't normalise the states"
     ((:edit "photons" "(map 'vector (lambda (x) (/ x norm)) v)" "v"))
     (cl-photonic/tests::gram-matrices-known))
    ("a probability too large for a double-float is accepted"
     ((:edit "photons" "(<= 0 (cdr e) most-positive-double-float)" "(<= 0 (cdr e))"))
     (cl-photonic/tests::reals-beyond-range))
    ("a sample record accepts a phase too large for a double-float"
     ((:edit "devices" "(and (realp p) (<= (- most-positive-double-float) p most-positive-double-float))" "(realp p)"))
     (cl-photonic/tests::reals-beyond-range))
    ("a Gaussian state report's numbers may be too large for a double-float"
     ((:edit "reports" "(and (realp x) (<= (- most-positive-double-float) x most-positive-double-float))" "(realp x)"))
     (cl-photonic/tests::reals-beyond-range))
    ("GRAM-MATRIX squares the entries of a state as they are, whatever their size"
     ((:edit "photons" "(let ((scale (- (exponent largest))))" "(let ((scale 0))"))
     (cl-photonic/tests::gram-matrix-any-size))
    ("GRAM-MATRIX keeps parts whose squares are below double-float range"
     ((:edit "photons" "(if (or (zerop x) (< (+ (exponent x) scale) -500))" "(if (zerop x)"))
     (cl-photonic/tests::gram-matrix-any-size))
    ("UNIFORM-GRAM-MATRIX leaves the overlap on the diagonal"
     ((:edit "photons" "(dotimes (i photons gram)
      (setf (aref gram i i) #C(1d0 0d0)))" "gram"))
     (cl-photonic/tests::gram-matrices-known cl-photonic/tests::hom-dip-visibility))
    ("a Gram matrix need not be Hermitian"
     ((:edit "photons" "(unless (<= (abs (- (aref gram i j) (conjugate (aref gram j i)))) tolerance)" "(unless t"))
     (cl-photonic/tests::gram-matrix-checks))
    ("a Gram matrix need not be positive semidefinite"
     ((:edit "photons" "(unless (>= (nth-value 1 (hermitian-function gram #'identity)) (- tolerance))" "(unless t"))
     (cl-photonic/tests::gram-matrix-checks))
    ("the distinguishability limit is never applied"
     ((:edit "photons" "(check-photons operator photons *distinguishability-limit* '*distinguishability-limit* 20)" "(check-photons operator photons)"))
     (cl-photonic/tests::photons-limits))
    ("the default distinguishability limit is 10, not the timing table's 8"
     ((setf cl-photonic/photons:*distinguishability-limit* 10))
     (cl-photonic/tests::photons-limits))
    ("threshold detection reports photon counts"
     ((:edit "photons" "      (mapcar (lambda (n) (min n 1)) pattern)
      (copy-list pattern)" "      (copy-list pattern)
      (copy-list pattern)"))
     (cl-photonic/tests::detection-known))
    ("DETECTION-TYPES hands out its own list"
     ((:edit "photons" "(list :number-resolving :threshold)" "'(:number-resolving :threshold)"))
     (cl-photonic/tests::detection-known))
    ("merging keeps the last probability instead of adding"
     ((:edit "photons" "(incf (gethash (car e) table 0d0) (coerce (cdr e) 'double-float))" "(setf (gethash (car e) table) (coerce (cdr e) 'double-float))"))
     (cl-photonic/tests::detection-known cl-photonic/tests::threshold-detection-merges cl-photonic/tests::postselect-passes-a-copy))
    ("a mode list may repeat a mode"
     ((:edit "photons" "(= (length modes) (length (remove-duplicates modes)))" "t"))
     (cl-photonic/tests::ancillas-known))
    ("the marginal sorts its modes"
     ((:edit "photons" "(cons (restrict (car e) modes) (cdr e))" "(cons (restrict (car e) (sort (copy-list modes) #'<)) (cdr e))"))
     (cl-photonic/tests::ancillas-known cl-photonic/tests::ancilla-photons-pass-untouched))
    ("heralding keeps the herald modes"
     ((:edit "photons" "collect (cons (restrict (car e) rest) (cdr e))" "collect (cons (car e) (cdr e))"))
     (cl-photonic/tests::ancillas-known cl-photonic/tests::heralding-is-postselection-and-marginal))
    ("conditioning doesn't renormalise"
     ((:edit "photons" "(cons (car e) (/ (cdr e) total))" "(cons (car e) (cdr e))"))
     (cl-photonic/tests::ancillas-known cl-photonic/tests::heralding-is-postselection-and-marginal))
    ("POSTSELECT hands its predicate the pattern itself"
     ((:edit "photons" "(funcall predicate (copy-list (car e)))" "(funcall predicate (car e))"))
     (cl-photonic/tests::postselect-passes-a-copy))
    ("EMBED-UNITARY transposes the network"
     ((:edit "photons" "(setf (aref result r c) (aref unitary a b))" "(setf (aref result r c) (aref unitary b a))"))
     (cl-photonic/tests::ancillas-known cl-photonic/tests::ancilla-photons-pass-untouched))
    ("the dilation's corner is -T, not -T+"
     ((:edit "photons" "(aref w (+ i n) (+ j n)) (- (conjugate (aref transmission j i)))" "(aref w (+ i n) (+ j n)) (- (aref transmission i j))"))
     (cl-photonic/tests::loss-dilation-properties))
    ("the dilation's off-diagonal blocks are swapped"
     ((:edit "photons" "(aref w i (+ j n)) (aref top i j)
                    (aref w (+ i n) j) (aref bottom i j)" "(aref w i (+ j n)) (aref bottom i j)
                    (aref w (+ i n) j) (aref top i j)"))
     (cl-photonic/tests::loss-dilation-properties cl-photonic/tests::lossy-input-loss-matches-fock-space))
    ("a transmission matrix that amplifies is accepted"
     ((:edit "photons" "(when (> largest (+ 1d0 tolerance))" "(when nil"))
     (cl-photonic/tests::loss-dilation-known))
    ("the eigenvalue method rotates the wrong way"
     ((:edit "photons" "(/ (float-sign theta 1d0)" "(/ (- (float-sign theta 1d0))"))
     (cl-photonic/tests::loss-dilation-properties))
    ("the eigenvalue method's phase step skips the eigenvectors"
     ((:edit "photons" "(setf (aref v k q) (* (aref v k q) (conjugate e)))" "(setf (aref v k q) (aref v k q))"))
     (cl-photonic/tests::loss-dilation-properties))
    ("the eigenvalue method rotates a negligible pivot"
     ((:edit "photons" "(* 1d-17 (+ (abs app) (abs aqq)))" "(* 1d-300 (+ (abs app) (abs aqq)))"))
     (cl-photonic/tests::loss-dilation-tiny-pivot))
    ("a lossy probability counts only patterns with no photon lost"
     ((:edit "photons" "(patterns-with modes lost) work" "(list (make-list modes :initial-element 0)) work"))
     (cl-photonic/tests::lossy-known cl-photonic/tests::lossy-output-loss-matches-thinning))
    ("uniform loss swaps eta and 1 - eta"
     ((:edit "photons" "(* (expt efficiency k) (expt (- 1 efficiency) (- n k))" "(* (expt (- 1 efficiency) k) (expt efficiency (- n k))"))
     (cl-photonic/tests::uniform-loss-known cl-photonic/tests::uniform-loss-matches-dilation))
    ("the uniform-loss shortcut ignores the Gram matrix"
     ((:edit "photons" "(if gram
      (multiple-value-bind (transmission lost-light)"
                      "(if nil
      (multiple-value-bind (transmission lost-light)"))
     (cl-photonic/tests::uniform-loss-matches-dilation cl-photonic/tests::bunched-loss-interferes))
    ("the uniform dilation loses photons with probability eta"
     ((:edit "photons" "(lose (complex (sqrt (- 1 efficiency)) 0d0))" "(lose (complex (sqrt efficiency) 0d0))"))
     (cl-photonic/tests::uniform-loss-matches-dilation))
    ("the tests' Fock-space model forgets the factorials"
     ((:edit "tests/photons" "(* (expt (abs c) 2) (reduce #'* (mapcar #'factorial key)))" "(expt (abs c) 2)"))
     (cl-photonic/tests::partial-distinguishability-matches-fock-space))
    ("the photons package exports a stray symbol"
     ((export (intern "STRAY-PHOTON" '#:cl-photonic/photons) '#:cl-photonic/photons))
     (cl-photonic/tests::every-photons-export-is-covered))
    ("the photons layer imports a third permanents symbol"
     ((import 'cl-photonic/permanents:permanent-methods '#:cl-photonic/photons))
     (cl-photonic/tests::every-photons-export-is-covered))
    ;; The sampling layer (M6).
    ("Clifford-Clifford draws rows by |amplitude|, not its square"
     ((:edit "sampling" "(setf (aref weights i) (squared-modulus zr zi))" "(setf (aref weights i) (sqrt (squared-modulus zr zi)))"))
     (cl-photonic/tests::clifford-clifford-matches-exact))
    ("Clifford-Clifford takes the columns in input order, unshuffled"
     ((:edit "sampling" "(order (shuffled (let ((v (make-array n))) (dotimes (k n v) (setf (aref v k) k))) uniform))"
             "(order (let ((v (make-array n))) (dotimes (k n v) (setf (aref v k) k))))"))
     (cl-photonic/tests::clifford-clifford-matches-exact))
    ("the column-deleted minors drop Ryser's sign (-1)^|S|"
     ((:edit "sampling" "(when (oddp g)
                 (setf pr (- pr) pq (- pq)))" ""))
     (cl-photonic/tests::clifford-clifford-matches-exact cl-photonic/tests::sampling-known))
    ("the internal states are the Cholesky factor's rows, unconjugated"
     ((:edit "sampling" "(complex (aref (car c) k) (- (aref (cdr c) k)))" "(complex (aref (car c) k) (aref (cdr c) k))"))
     (cl-photonic/tests::distinguishable-sampling-matches-exact))
    ("Clifford-Clifford sampling ignores the Gram matrix"
     ((:edit "sampling" "(clifford-clifford-sample unitary input-modes states (funcall source i) modes)"
                      "(clifford-clifford-sample unitary input-modes nil (funcall source i) modes)"))
     (cl-photonic/tests::distinguishable-sampling-matches-exact cl-photonic/tests::sampling-known))
    ("lossy samples count the loss modes' photons in the network's modes"
     ((:edit "sampling" "(let ((mode (floor row d)))" "(let ((mode (mod (floor row d) modes)))"))
     (cl-photonic/tests::lossy-sampling-matches-exact cl-photonic/tests::sampling-known))
    ("a partly overlapping pair in one mode goes to Clifford-Clifford, unsubstituted"
     ((:edit "sampling" "(when (and (eq method :clifford-clifford) (not (orthonormal-modes-p input-modes gram)))" "(when nil"))
     (cl-photonic/tests::table-method-matches-exact cl-photonic/tests::substitution-needs-a-partial-overlap))
    ("photons in different modes must not overlap partly either"
     ((:edit "sampling" "while (= (aref input-modes j) (aref input-modes k))" "while t"))
     (cl-photonic/tests::substitution-needs-a-partial-overlap))
    ("only neighbouring photons in a mode are compared"
     ((:edit "sampling" "for j from (1- k) downto 0" "for j from (1- k) downto (max 0 (1- k))"))
     (cl-photonic/tests::substitution-needs-a-partial-overlap))
    ("orthogonal photons in one mode fall back to the table"
     ((:edit "sampling" "(or (<= overlap +overlap-tolerance+)
                                      (<= (- 1 overlap) +overlap-tolerance+))" "(<= (- 1 overlap) +overlap-tolerance+)"))
     (cl-photonic/tests::substitution-needs-a-partial-overlap))
    ("a mode's several photons are entered once"
     ((:edit "sampling" "nconc (make-list n :initial-element i)" "nconc (make-list (min n 1) :initial-element i)"))
     (cl-photonic/tests::bunched-sampling-matches-exact cl-photonic/tests::sampled-patterns-are-possible))
    ("the sampler's weights are the moduli, seen without drawing"
     ((:edit "sampling" "(setf (aref weights i) (squared-modulus zr zi))" "(setf (aref weights i) (sqrt (squared-modulus zr zi)))"))
     (cl-photonic/tests::algorithm-b-is-exact))
    ("the uniform numbers are taken in another order"
     ((:edit "sampling" "for i from (1- (length v)) downto 1
          do" "for i from 1 below (length v)
          do"))
     (cl-photonic/tests::samples-keep-their-values))
    ("the :TABLE method draws every pattern alike"
     ((:edit "sampling" "(weights (map 'vector (lambda (e) (coerce (cdr e) 'double-float)) distribution))"
             "(weights (map 'vector (constantly 1d0) distribution))"))
     (cl-photonic/tests::table-method-matches-exact))
    ("parts are never flushed, so their products underflow"
     ((:edit "sampling" "(if (< (abs x) +negligible+) 0d0 x)" "x"))
     (cl-photonic/tests::sampling-strict-float-traps))
    ("Gram sampling is held to *DISTINGUISHABILITY-LIMIT* too"
     ((:edit "sampling" "(when (and gram (eq method :table))" "(when gram"))
     (cl-photonic/tests::sampling-limits cl-photonic/tests::many-photon-marginals))
    ("a Gram matrix that isn't positive semidefinite is accepted"
     ((:edit "sampling" "(argument-fail operator 'gram gram \"a Gram matrix, which is positive semidefinite\")" "nil"))
     (cl-photonic/tests::sampling-argument-errors))
    ("a uniform source's numbers aren't checked"
     ((:edit "streams" "(argument-fail operator 'uniform u \"a real in [0, 1)\")" "nil"))
     (cl-photonic/tests::sampling-argument-errors))
    ("SAMPLE-DISTRIBUTION gives counts, not frequencies"
     ((:edit "sampling" "(/ (coerce n 'double-float) total)" "(coerce n 'double-float)"))
     (cl-photonic/tests::sample-distribution-known))
    ("SAMPLE-DISTRIBUTION shares the samples' lists"
     ((:edit "sampling" "(push (cons (copy-list p)" "(push (cons p"))
     (cl-photonic/tests::sample-distribution-known))
    ("SAMPLING-METHODS hands out its own list"
     ((:edit "sampling" "(list :clifford-clifford :table))" "'(:clifford-clifford :table))"))
     (cl-photonic/tests::sampling-known))
    ("the tests' chi-squared tail counts one degree of freedom too many"
     ((:edit "tests/statistics" "(let* ((a (/ df 2d0))" "(let* ((a (/ (1+ df) 2d0))"))
     (cl-photonic/tests::chi-squared-tail-known))
    ("the tests' chi-squared test never pools small bins"
     ((:edit "tests/statistics" "((>= e 5) (push (cons o e) bins))" "((plusp e) (push (cons o e) bins))"))
     (cl-photonic/tests::chi-squared-tail-known))
    ("the sampling package exports a stray symbol"
     ((export (intern "STRAY-SAMPLE" '#:cl-photonic/sampling) '#:cl-photonic/sampling))
     (cl-photonic/tests::every-sampling-export-is-covered))
    ("the sampling layer imports a fourth matrices symbol"
     ((import 'cl-photonic/matrices:identity-matrix '#:cl-photonic/sampling))
     (cl-photonic/tests::every-sampling-export-is-covered))
    ;; The hardware layer (M7).
    ("the directional coupler's cross term has the wrong sign"
     ((:edit "hardware" "(values (complex (cos a) 0d0) (complex 0d0 (sin a))))" "(values (complex (cos a) 0d0) (complex 0d0 (- (sin a)))))"))
     (cl-photonic/tests::hardware-cell-matrix-known cl-photonic/tests::hardware-coupler-errors-known))
    ("the tunable beam splitter takes the wrong coupler in one entry"
     ((:edit "hardware" "(m12 (+ (* c2 p s1) (* s2 c1)))" "(m12 (+ (* c2 p s1) (* s2 s1)))"))
     (cl-photonic/tests::hardware-cell-matrix-known cl-photonic/tests::hardware-lossless-is-unitary))
    ("a TBS-then-PS cell puts its phase shifter first"
     ((:edit "hardware" "(:tbs-then-ps (values (* e a) (* e b) c d))" "(:tbs-then-ps (values (* a e) b (* c e) d))"))
     (cl-photonic/tests::hardware-cell-matrix-known cl-photonic/tests::hardware-mesh-drives-realise-mesh))
    ("the input facet loses nothing"
     ((:edit "hardware" "(dotimes (i n) (setf (aref u i i) (complex in 0d0)))" "(dotimes (i n) (setf (aref u i i) (complex 1d0 0d0)))"))
     (cl-photonic/tests::hardware-loss-known cl-photonic/tests::hardware-quix-preset-published-figures))
    ("the excess loss is left out"
     ((:edit "hardware" "     (aref (processor-excess-loss processor) mode)))" "     0))"))
     (cl-photonic/tests::hardware-loss-known))
    ("the insertion loss sums amplitudes, not powers"
     ((:edit "hardware" "(loop for i below n sum (expt (abs (aref u i j)) 2))" "(loop for i below n sum (abs (aref u i j)))"))
     (cl-photonic/tests::hardware-loss-known))
    ("crosstalk is read transposed"
     ((:edit "hardware" "(loop for j below n sum (* (aref x k j) (aref heaters j)) into s" "(loop for j below n sum (* (aref x j k) (aref heaters j)) into s"))
     (cl-photonic/tests::hardware-element-phases-known cl-photonic/tests::hardware-mesh-drives-with-wraps))
    ("the heater phase ignores the exponent"
     ((:edit "hardware" "(* (phase-response-gain response) (expt drive (phase-response-exponent response)))" "(* (phase-response-gain response) drive)"))
     (cl-photonic/tests::hardware-element-phases-known))
    ("MESH-DRIVES ignores the offsets"
     ((:edit "hardware" "(mod (- (aref phases k) offset +heater-margin+) two-pi)" "(mod (- (aref phases k) +heater-margin+) two-pi)"))
     (cl-photonic/tests::hardware-mesh-drives-realise-mesh))
    ("MESH-DRIVES accepts heater phases below the margin"
     ((:edit "hardware" "when (< (aref h k) +heater-margin+) collect k)" "when (< (aref h k) -1d0) collect k)"))
     (cl-photonic/tests::hardware-mesh-drives-with-wraps))
    ("the internal phase is 2 theta, not pi - 2 theta"
     ((:edit "hardware" "(psi (- +pi+ (* 2 (mesh-cell-theta cell))))" "(psi (* 2 (mesh-cell-theta cell)))"))
     (cl-photonic/tests::hardware-mesh-drives-realise-mesh cl-photonic/tests::hardware-program-unitary-known))
    ("the beam splitters' common phase is not carried on"
     ((:edit "hardware" "(p (* y (cis (/ psi 2)))))" "(p y))"))
     (cl-photonic/tests::hardware-mesh-drives-realise-mesh))
    ("common phases are carried the wrong way through the mesh"
     ((:edit "hardware" "(dolist (k (if (eq (mesh-convention mesh) :tbs-then-ps)" "(dolist (k (if (eq (mesh-convention mesh) :ps-then-tbs)"))
     (cl-photonic/tests::hardware-mesh-drives-realise-mesh))
    ("MESH-DRIVES accepts drives beyond the largest"
     ((:edit "hardware" "(when (find-if (lambda (d) (> d +largest-drive+)) drives)" "(when nil"))
     (cl-photonic/tests::hardware-mesh-drives-refusals))
    ("the unsettable phases are fitted on the wrong side"
     ((:edit "hardware" "(columns (eq (processor-convention processor) :tbs-then-ps))" "(columns (eq (processor-convention processor) :ps-then-tbs))"))
     (cl-photonic/tests::hardware-mesh-drives-realise-mesh cl-photonic/tests::hardware-program-unitary-known))
    ("the programming distance is absolute, not relative"
     ((:edit "hardware" "(sqrt (/ num den))))" "(sqrt num)))"))
     (cl-photonic/tests::hardware-program-unitary-known))
    ("refinement takes every step, better or worse"
     ((:edit "hardware" "(when (< cost2 cost)" "(when t"))
     (cl-photonic/tests::hardware-program-unitary-improves cl-photonic/tests::hardware-program-unitary-known))
    ("PROGRAM-UNITARY swaps its two distances"
     ((:edit "hardware" "(values (copy-seq drives) (distance drives) (distance start))" "(values (copy-seq drives) (distance start) (distance drives))"))
     (cl-photonic/tests::hardware-program-unitary-improves))
    ("refinement lets a drive go negative"
     ((:edit "hardware" "(max 0d0 (+ (aref drives k) (aref delta k)))" "(+ (aref drives k) (aref delta k))"))
     (cl-photonic/tests::hardware-program-unitary-known cl-photonic/tests::hardware-rare-branches))
    ("CHARACTERISE reports intensities, not amplitudes"
     ((:edit "hardware" "(complex (sqrt (max intensity 0d0)) 0d0)" "(complex (max intensity 0d0) 0d0)"))
     (cl-photonic/tests::hardware-characterise-exact))
    ("the small-mean Poisson sampler counts one too many"
     ((:edit "hardware" "(product (funcall uniform))
            (k 0))" "(product (funcall uniform))
            (k 1))"))
     (cl-photonic/tests::hardware-noise-distributions))
    ("the rejection sampler's hat is too wide"
     ((:edit "hardware" "(* 2.53d0 smu)" "(* 3.53d0 smu)"))
     (cl-photonic/tests::hardware-noise-distributions))
    ("the rejection sampler's acceptance is off by a factor of the mean"
     ((:edit "hardware" "(* k log-mean)" "(* (1+ k) log-mean)"))
     (cl-photonic/tests::hardware-noise-distributions))
    ("the detector noise has the wrong spread"
     ((:edit "hardware" "(sqrt (* -2d0 (log u)))" "(sqrt (* -1d0 (log u)))"))
     (cl-photonic/tests::hardware-noise-distributions))
    ("reconstruction takes the imaginary part with the wrong sign"
     ((:edit "hardware" "(im (flush (- base (intensity i k h j (complex 0d0 h))))))" "(im (flush (- (intensity i k h j (complex 0d0 h)) base))))"))
     (cl-photonic/tests::hardware-reconstruction-exact))
    ("reconstruction forgets a conjugate below the reference column"
     ((:edit "hardware" "(t (flush (/ (conjugate (gethash (list i j k) cross)) modulus)))" "(t (flush (/ (gethash (list i j k) cross) modulus)))"))
     (cl-photonic/tests::hardware-reconstruction-exact))
    ("amplitude fidelity normalises columns as rows"
     ((:edit "hardware" "(:columns (dotimes (j c)" "(:rows (dotimes (j c)"))
     (cl-photonic/tests::hardware-amplitude-fidelity-known))
    ("nothing is flushed"
     ((:edit "hardware" "(flet ((part (x) (if (< (abs x) +negligible+) 0d0 x)))" "(flet ((part (x) x))"))
     (cl-photonic/tests::hardware-strict-float-traps))
    ("the QuiX preset counts one facet"
     ((:edit "hardware" "(derived (- 2.9d0 (* 2 0.9d0) (* 0.07d0 length)))" "(derived (- 2.9d0 0.9d0 (* 0.07d0 length)))"))
     (cl-photonic/tests::hardware-quix-preset-published-figures))
    ("the Alquor preset allows more than 4 dB"
     ((:edit "hardware" "insertion-loss insertion-loss 0 4 \"a real from 0 to 4 (dB)\")" "insertion-loss insertion-loss 0 5 \"a real from 0 to 4 (dB)\")"))
     (cl-photonic/tests::hardware-argument-errors cl-photonic/tests::hardware-alquor-preset-envelope))
    ("random coupler errors are not clipped"
     ((:edit "hardware" "(max (- limit) (min limit (* spread (gaussian uniform))))" "(* spread (gaussian uniform))"))
     (cl-photonic/tests::hardware-random-coupler-errors-known))
    ("negative drives are accepted"
     ((:edit "hardware" "(<= 0 d +largest-drive+)" "(<= -1 d +largest-drive+)"))
     (cl-photonic/tests::hardware-argument-errors))
    ("INSERTION-LOSS doesn't check its processor"
     ((:edit "hardware" "(check-processor 'insertion-loss processor)" ""))
     (cl-photonic/tests::hardware-argument-errors cl-photonic/tests::hardware-hostile-arguments))
    ("the hardware package exports a stray symbol"
     ((export (intern "STRAY-HARDWARE" '#:cl-photonic/hardware) '#:cl-photonic/hardware))
     (cl-photonic/tests::every-hardware-export-is-covered))
    ("the hardware layer imports a fourth matrices symbol"
     ((import 'cl-photonic/matrices:identity-matrix '#:cl-photonic/hardware))
     (cl-photonic/tests::every-hardware-export-is-covered))
    ("DEVICE-OPERATIONS counts auxiliary methods"
     ((:edit "devices" "(eq (find '() (compute-applicable-methods function (cons device (make-list others)))
                   :key #'method-qualifiers)" "(eq (first (compute-applicable-methods function (cons device (make-list others))))"))
     (cl-photonic/tests::devices-operations-known))
    ("DEVICE-OPERATIONS lists every operation"
     ((:edit "devices" "when (%implemented-p operation arity device)" "when (integerp arity)"))
     (cl-photonic/tests::devices-operations-known))
    ("a device that declares nothing is universal"
     ((:edit "devices" "(:method ((device device)) nil))

(defgeneric device-photon-limit" "(:method ((device device)) t))

(defgeneric device-photon-limit"))
     (cl-photonic/tests::devices-limits-known))
    ("the photon limit ignores the Gram matrix"
     ((:edit "devices" "(if gram
      (min" "(if nil
      (min"))
     (cl-photonic/tests::devices-limits-known cl-photonic/tests::devices-photon-limit-holds))
    ("the photon limit with a Gram matrix ignores *PHOTON-LIMIT*"
     ((:edit "devices" "(min *photon-limit* *distinguishability-limit*)" "*distinguishability-limit*"))
     (cl-photonic/tests::devices-limits-known cl-photonic/tests::devices-photon-limit-holds))
    ("the conformance suite believes any distance"
     ((:edit "conformance/conformance" "(<= distance *tolerance*)" "(<= 0 distance)"))
     (cl-photonic/tests::broken-devices-are-caught))
    ("the conformance suite lets photons stray"
     ((:edit "conformance/conformance" "(<= stray (+ (* modes (expt *tolerance* 2)) 1d-12))" "(<= stray 1)"))
     (cl-photonic/tests::broken-devices-are-caught))
    ("the conformance suite's false-alarm rate is a half"
     ((:edit "conformance/conformance" "(defparameter *false-alarm-rate* 1d-6" "(defparameter *false-alarm-rate* 1/2"))
     (cl-photonic/tests::simulated-devices-conform))
    ("the conformance suite calls every probability consistent"
     ((:edit "conformance/conformance" "(and (or (>= upper 1)" "(or t (or (>= upper 1)"))
     (cl-photonic/tests::broken-devices-are-caught))
    ("a device error is signalled as the lower layer's"
     ((:edit "devices" "(argument-fail ,op (argument-error-name c) (argument-error-value c)" "(argument-fail (photonic-condition-operator c) (argument-error-name c) (argument-error-value c)"))
     (cl-photonic/tests::devices-errors-name-the-device-operator))
    ("a dimension mismatch below is not signalled again"
     ((:edit "devices" "(error 'dimension-mismatch :operator ,op" "(error 'dimension-mismatch :operator (photonic-condition-operator c)"))
     (cl-photonic/tests::devices-errors-name-the-device-operator))
    ("a substitution below is muffled"
     ((:edit "devices" "(warn 'method-substituted :operator ,op" "(progn 'method-substituted :operator ,op"))
     (cl-photonic/tests::devices-errors-name-the-device-operator))
    ("the photon limit is reported with the wrong limit"
     ((:edit "devices" ":limit (photon-limit-exceeded-limit c)" ":limit (photon-limit-exceeded-photons c)"))
     (cl-photonic/tests::devices-errors-name-the-device-operator))
    ("a non-device gets UNSUPPORTED-OPERATION"
     ((:edit "devices" "(argument-fail operator 'device device \"a device\"))" "(unsupported operator device))"))
     (cl-photonic/tests::devices-unsupported-operations cl-photonic/tests::devices-hostile-arguments))
    ("the default name ignores the processor's"
     ((:edit "devices" "(if (string= name \"\") \"device\" name)" "\"device\""))
     (cl-photonic/tests::devices-records-known))
    ("phases are shared, not copied"
     ((:edit "devices" "(defmethod device-phases ((device simulated-device))
  (copy-seq (%phases device)))" "(defmethod device-phases ((device simulated-device))
  (%phases device))"))
     (cl-photonic/tests::devices-records-known))
    ("records share the device's phase vector"
     ((:edit "devices" ":phases (copy-seq (funcall phases pattern))" ":phases (funcall phases pattern)"))
     (cl-photonic/tests::devices-records-known))
    ("a mesh is programmed transposed"
     ((:edit "devices" "(let ((drives (mesh-drives processor target)))" "(let ((drives (reverse (mesh-drives processor target))))"))
     (cl-photonic/tests::devices-programmed-mesh-matches-photons))
    ("PROGRAM-DEVICE ignores ITERATIONS"
     ((:edit "devices" "(program-unitary processor target :iterations iterations)" "(program-unitary processor target)"))
     (cl-photonic/tests::devices-program-unitary-known))
    ("INJECT forgets the Gram matrix"
     ((:edit "devices" "(setf (%input device) (copy-list input) (%gram device) gram)" "(setf (%input device) (copy-list input) (%gram device) nil)"))
     (cl-photonic/tests::devices-lossy-matches-photons cl-photonic/tests::devices-samples-fit-exact-distribution))
    ("INJECT accepts a state of the wrong size"
     ((:edit "devices" "(= (length input) modes))" "(<= (length input) modes))"))
     (cl-photonic/tests::devices-errors-name-the-device-operator cl-photonic/tests::devices-hostile-arguments))
    ("threshold detection is ignored"
     ((:edit "devices" "(let ((pattern (detect-pattern pattern detection)))" "(let ((pattern pattern))"))
     (cl-photonic/tests::devices-threshold-records cl-photonic/tests::devices-samples-fit-exact-distribution))
    ("DETECT ignores the Gram matrix"
     ((:edit "devices" ":gram (%gram device) :random-state random-state" ":gram nil :random-state random-state"))
     (cl-photonic/tests::devices-samples-fit-exact-distribution cl-photonic/tests::devices-detect-matches-sampling))
    ("every record has its own timestamp"
     ((:edit "devices" ":timestamp time
                                     :input" ":timestamp (timestamp 'detect device)
                                     :input"))
     (cl-photonic/tests::devices-records-known))
    ("a clock returning a negative time is accepted"
     ((:edit "devices" "(unless (typep time '(integer 0))" "(unless (integerp time)"))
     (cl-photonic/tests::devices-errors-name-the-device-operator))
    ("characterisations are not counted"
     ((:edit "devices" "(list :id (incf (%calibrations device)) :method :characterised" "(list :id 1 :method :characterised"))
     (cl-photonic/tests::devices-characterise-known))
    ("the exact distribution ignores the detectors"
     ((:edit "devices" ":gram (%gram device))
                                  (%detection device))" ":gram (%gram device))
                                  :number-resolving)"))
     (cl-photonic/tests::devices-samples-fit-exact-distribution))
    ("a threshold record may count two photons"
     ((:edit "devices" "(notevery (lambda (n) (<= n 1)) pattern)" "(notevery (lambda (n) (<= n 2)) pattern)"))
     (cl-photonic/tests::devices-make-sample-record-known))
    ("a record keeps the caller's pattern list"
     ((:edit "devices" "(%make-sample-record :pattern (copy-list pattern)" "(%make-sample-record :pattern pattern"))
     (cl-photonic/tests::devices-make-sample-record-known))
    ("SIMULATED-P keeps any true value"
     ((:edit "devices" ":simulated-p (and simulated-p t)" ":simulated-p simulated-p"))
     (cl-photonic/tests::devices-make-sample-record-known))
    ("RECORDS-DISTRIBUTION mixes detector models"
     ((:edit "devices" "(and (eq (sample-record-detection r) (sample-record-detection first))" "(and t"))
     (cl-photonic/tests::devices-make-sample-record-known cl-photonic/tests::devices-hostile-arguments))
    ("the QuiX device has threshold detectors"
     ((:edit "devices" "(defun make-quix-device (&key (detection :number-resolving)" "(defun make-quix-device (&key (detection :threshold)"))
     (cl-photonic/tests::devices-quix-device-known))
    ("a device's calibration starts empty"
     ((:edit "devices" "(setf (%calibration device) (list :id 0 :method :model :processor (processor-name processor)))" "(setf (%calibration device) nil)"))
     (cl-photonic/tests::devices-records-known))
    ("the devices package exports a stray symbol"
     ((export (intern "STRAY-DEVICE" '#:cl-photonic/devices) '#:cl-photonic/devices))
     (cl-photonic/tests::every-devices-export-is-covered))
    ("the devices layer imports a third sampling symbol"
     ((import 'cl-photonic/sampling:boson-samples '#:cl-photonic/devices))
     (cl-photonic/tests::every-devices-export-is-covered))
    ("negligible parts of the dilation are kept"
     ((:edit "photons" "(flet ((flush (x) (if (< (abs x) 1d-120) (float-sign x 0d0) x)))" "(flet ((flush (x) x))"))
     (cl-photonic/tests::loss-dilation-flushes-negligible-parts))
    ("negligible amplitudes are squared"
     ((:edit "photons" "(flet ((square (x) (if (< (abs x) 1d-150) 0d0 (* x x))))" "(flet ((square (x) (* x x)))"))
     (cl-photonic/tests::devices-strict-float-traps cl-photonic/tests::loss-dilation-flushes-negligible-parts))
    ("CELL-TRANSFER-MATRIX takes the next cell's phase shifter"
     ((:edit "hardware" "(cell-entries (aref phases (* 2 cell)) (aref phases (1+ (* 2 cell)))" "(cell-entries (aref phases (* 2 cell)) (aref phases (mod (+ 3 (* 2 cell)) (length phases)))"))
     (cl-photonic/tests::hardware-cell-transfer-matrix-known))
    ("CELL-TRANSFER-MATRIX ignores coupler errors"
     ((:edit "hardware" "                        (if errors (aref errors (* 2 cell)) 0d0)
                        (if errors (aref errors (1+ (* 2 cell))) 0d0)" "                        0d0 0d0"))
     (cl-photonic/tests::hardware-cell-transfer-matrix-known))
    ("CELL-TRANSFER-MATRIX transposes the cell"
     ((:edit "hardware" "(setf (aref m 0 0) (flush a) (aref m 0 1) (flush b)
              (aref m 1 0) (flush c) (aref m 1 1) (flush d))" "(setf (aref m 0 0) (flush a) (aref m 0 1) (flush c)
              (aref m 1 0) (flush b) (aref m 1 1) (flush d))"))
     (cl-photonic/tests::hardware-cell-transfer-matrix-known cl-photonic/tests::reports-hom-dip-balanced))
    ("CELL-TRANSFER-MATRIX accepts the cell past the last"
     ((:edit "hardware" "(unless (and (integerp cell) (< -1 cell cells))" "(unless (and (integerp cell) (< -1 cell (1+ cells)))"))
     (cl-photonic/tests::hardware-cell-transfer-matrix-errors))
    ("the HOM dip drops the exchange term"
     ((:edit "reports" "(* 2 (+ (* (realpart a) (realpart b)) (* (imagpart a) (imagpart b))))" "0d0"))
     (cl-photonic/tests::reports-hom-dip-balanced cl-photonic/tests::reports-hom-dip-closed-form))
    ("the HOM dip uses the overlap, not its square"
     ((:edit "reports" "(max 0d0 (+ direct (if (zerop g) 0d0 (* interfering g g))))" "(max 0d0 (+ direct (if (zerop g) 0d0 (* interfering g))))"))
     (cl-photonic/tests::reports-hom-dip-balanced cl-photonic/tests::reports-hom-dip-closed-form))
    ("the HOM dip conjugates the wrong amplitude"
     ((:edit "reports" "(* 2 (+ (* (realpart a) (realpart b)) (* (imagpart a) (imagpart b))))" "(* 2 (- (* (realpart a) (realpart b)) (* (imagpart a) (imagpart b))))"))
     (cl-photonic/tests::reports-hom-dip-closed-form))
    ("the HOM dip pairs the wrong entries"
     ((:edit "reports" "(a (flushed (* (aref m 0) (aref m 3))))" "(a (flushed (* (aref m 0) (aref m 2))))"))
     (cl-photonic/tests::reports-hom-dip-balanced cl-photonic/tests::reports-hom-dip-closed-form))
    ("the HOM dip's Gaussian has no factor of 1/2"
     ((:edit "reports" "(exp (- (/ (* r r) 2)))" "(exp (- (* r r)))"))
     (cl-photonic/tests::reports-hom-dip-balanced cl-photonic/tests::reports-hom-dip-closed-form))
    ("the HOM dip's default delays run to 2 coherence times"
     ((:edit "reports" "(loop for k from -12 to 12 collect (* k (/ coherence-time 4)))" "(loop for k from -12 to 12 collect (* k (/ coherence-time 6)))"))
     (cl-photonic/tests::reports-hom-dip-known))
    ("the HOM dip's visibility is measured against the dip"
     ((:edit "reports" ":visibility (when (plusp distinguishable) (/ (- distinguishable dip) distinguishable))" ":visibility (when (plusp dip) (/ (- distinguishable dip) dip))"))
     (cl-photonic/tests::reports-hom-dip-balanced cl-photonic/tests::reports-hom-dip-known))
    ("the HOM dip counts every delay as distinguishable past 1 coherence time"
     ((:edit "reports" "(> (abs delay) (* 16 coherence-time))" "(> (abs delay) coherence-time)"))
     (cl-photonic/tests::reports-hom-dip-balanced cl-photonic/tests::reports-hom-dip-closed-form))
    ("the HOM dip keeps no tiny parts back"
     ((:edit "reports" "(if (< (abs x) 1d-75) 0d0 (coerce x 'double-float))" "(coerce x 'double-float)"))
     (cl-photonic/tests::reports-strict-float-traps))
    ("the HOM dip accepts a matrix with gain"
     ((:edit "reports" "(+ 1d0 (* 2 *unitarity-tolerance*)))))))" "1d300)))))"))
     (cl-photonic/tests::reports-argument-errors))
    ("the HOM dip accepts any coherence time"
     ((:edit "reports" "(unless (and (realp coherence-time) (< 0 coherence-time 1d100))" "(unless (realp coherence-time)"))
     (cl-photonic/tests::reports-argument-errors cl-photonic/tests::reports-hostile-arguments))
    ("the interference experiment keeps patterns that lost photons"
     ((:edit "reports" "(let* ((kept (remove-if-not (lambda (e) (= (reduce #'+ (car e)) photons)) distribution))" "(let* ((kept distribution)"))
     (cl-photonic/tests::reports-interference-matches-photons))
    ("postselection doesn't renormalise"
     ((:edit "reports" "(mapcar (lambda (e) (cons (car e) (/ (cdr e) survival))) kept))" "kept)"))
     (cl-photonic/tests::reports-interference-matches-photons cl-photonic/tests::reports-quantum-walk-report))
    ("the total variation distance is not halved"
     ((:edit "reports" "        (loop for (pattern . y) in q unless (assoc pattern p :test #'equal) sum (abs y)))
     2))" "        (loop for (pattern . y) in q unless (assoc pattern p :test #'equal) sum (abs y)))
     1))"))
     (cl-photonic/tests::reports-interference-matches-photons cl-photonic/tests::reports-interference-known))
    ("distinguishable photons keep the Gram matrix"
     ((:edit "reports" ":gram (when (> photons 1) (identity-matrix photons))))" ":gram gram))"))
     (cl-photonic/tests::reports-interference-matches-photons cl-photonic/tests::reports-interference-known))
    ("the programmed run ignores the Gram matrix"
     ((:edit "reports" "(lossy (lossy-output-distribution (transfer-matrix processor drives) input :gram gram)))" "(lossy (lossy-output-distribution (transfer-matrix processor drives) input)))"))
     (cl-photonic/tests::reports-interference-known))
    ("the interference experiment programs one iteration"
     ((:edit "reports" "(as-operator ('interference-experiment) (program-unitary processor target :iterations iterations))" "(as-operator ('interference-experiment) (program-unitary processor target :iterations 0))"))
     (cl-photonic/tests::reports-interference-known cl-photonic/tests::reports-hostile-arguments))
    ("LINE-GRAPH joins the ends"
     ((:edit "reports" "collect (loop for j below modes collect (if (= (abs (- i j)) 1) 1 0))))" "collect (loop for j below modes collect (if (member (mod (- i j) modes) (list 1 (1- modes))) 1 0))))"))
     (cl-photonic/tests::reports-walk-known))
    ("CYCLE-GRAPH leaves out the closing edge"
     ((:edit "reports" "collect (if (member (mod (- i j) modes) (list 1 (1- modes))) 1 0))))" "collect (if (= (abs (- i j)) 1) 1 0))))"))
     (cl-photonic/tests::reports-walk-known cl-photonic/tests::reports-walk-on-a-cycle))
    ("a walk accepts an asymmetric graph"
     ((:edit "reports" "(unless (and a (symmetric-p a))" "(unless a"))
     (cl-photonic/tests::reports-argument-errors))
    ("a walk runs backwards in time"
     ((:edit "reports" "(phases (map 'vector (lambda (l) (flushed-120 (cis (- (* rate l))))) eigenvalues))" "(phases (map 'vector (lambda (l) (flushed-120 (cis (* rate l)))) eigenvalues))"))
     (cl-photonic/tests::reports-walk-known cl-photonic/tests::reports-walk-on-a-cycle))
    ("a walk transposes its eigenvectors"
     ((:edit "reports" "(let ((weight (* (aref vectors j m) (aref vectors k m))))" "(let ((weight (* (aref vectors m j) (aref vectors m k))))"))
     (cl-photonic/tests::reports-walk-on-a-cycle cl-photonic/tests::reports-walk-known))
    ("the Jacobi method stops after one sweep"
     ((:edit "reports" "(loop repeat 100
            for scale" "(loop repeat 1
            for scale"))
     (cl-photonic/tests::reports-walk-on-a-cycle))
    ("the Jacobi rotation takes the larger angle"
     ((:edit "reports" "(tn (/ (float-sign theta 1d0) (+ (abs theta) (sqrt (1+ (* theta theta))))))" "(tn (/ (float-sign theta 1d0) (- (abs theta) (sqrt (1+ (* theta theta))))))"))
     (cl-photonic/tests::reports-walk-on-a-cycle cl-photonic/tests::reports-walk-known))
    ("a quantum walk ignores the coupling"
     ((:edit "reports" "(let* ((u (walk-unitary a time :coupling coupling))" "(let* ((u (walk-unitary a time))"))
     (cl-photonic/tests::reports-quantum-walk-report))
    ("a quantum walk ignores the Gram matrix"
     ((:edit "reports" "(ideal (as-operator ('quantum-walk) (output-distribution u input :gram gram))))" "(ideal (as-operator ('quantum-walk) (output-distribution u input))))"))
     (cl-photonic/tests::reports-quantum-walk-without-processor))
    ("a quantum walk accepts a processor of any size"
     ((:edit "reports" "(unless (= (processor-modes processor) (array-dimension a 0))" "(unless t"))
     (cl-photonic/tests::reports-quantum-walk-without-processor))
    ("a probability report leaves out the total"
     ((:edit "reports" ":total (plain-real (reduce #'+ distribution :key #'cdr))" ":total 1"))
     (cl-photonic/tests::reports-probability-and-sample-reports))
    ("a probability report accepts patterns of two lengths"
     ((:edit "reports" "(= (length (car e)) (length (car (first object))))))" "t))"))
     (cl-photonic/tests::reports-argument-errors))
    ("a sample report loses the records' phases"
     ((:edit "reports" ":phases (plain-reals (sample-record-phases record))" ":phases ()"))
     (cl-photonic/tests::reports-probability-and-sample-reports))
    ("a sample report miscounts"
     ((:edit "reports" "(list :sample-list :count (length samples) :samples (mapcar #'copy-list samples)))" "(list :sample-list :count 1 :samples (mapcar #'copy-list samples)))"))
     (cl-photonic/tests::reports-probability-and-sample-reports))
    ("a fidelity report swaps the moduli"
     ((:edit "reports" "            :target-moduli (moduli target)
            :measured-moduli (moduli measured)" "            :target-moduli (moduli measured)
            :measured-moduli (moduli target)"))
     (cl-photonic/tests::reports-fidelity-and-phase-settings))
    ("a phase setting reports the drives as phases"
     ((:edit "reports" ":element-phases (plain-reals phases)" ":element-phases (plain-reals drives)"))
     (cl-photonic/tests::reports-fidelity-and-phase-settings))
    ("importing a phase setting ignores the layout"
     ((:edit "reports" "(eq (getf plist :layout) (processor-layout processor))" "t"))
     (cl-photonic/tests::reports-import-errors))
    ("importing a phase setting skips checking the drives"
     ((:edit "reports" "(as-operator ('import-phase-setting) (element-phases processor drives))" "nil"))
     (cl-photonic/tests::reports-import-errors))
    ("a report may be a dotted list"
     ((:edit "reports" "(cons (and (plusp depth) (proper-list-p object)" "(cons (and (plusp depth) (listp object)"))
     (cl-photonic/tests::reports-write-and-read))
    ("a report may hold any symbol"
     ((:edit "reports" "(symbol (or (keywordp object) (eq object t)))" "(symbol t)"))
     (cl-photonic/tests::reports-write-and-read))
    ("a report has no depth limit"
     ((:edit "reports" "(and (consp object) (keywordp (first object)) (plain-data-p object 100)))" "(and (consp object) (keywordp (first object)) (plain-data-p object 100000)))"))
     (cl-photonic/tests::reports-write-and-read))
    ("WRITE-REPORT writes single-floats as the default"
     ((:edit "reports" "  (with-standard-io-syntax
    (let ((*read-default-float-format* 'double-float))
      (prin1 report stream)" "  (with-standard-io-syntax
    (let ((*read-default-float-format* 'single-float))
      (prin1 report stream)"))
     (cl-photonic/tests::reports-write-and-read cl-photonic/tests::reports-fidelity-and-phase-settings))
    ("READ-REPORT evaluates #."
     ((:edit "reports" "(let ((*read-eval* nil)" "(let ((*read-eval* t)"))
     (cl-photonic/tests::reports-write-and-read))
    ("READ-REPORT reads into CL-USER"
     ((:edit "reports" "                                   (*package* package))" "                                   (*package* (find-package '#:cl-user)))"))
     (cl-photonic/tests::reports-write-and-read))
    ("READ-REPORT lets reader errors through"
     ((:edit "reports" "                         (error () stream))))" "                         )))"))
     (cl-photonic/tests::reports-write-and-read cl-photonic/tests::reports-hostile-arguments))
    ("the reports package exports a stray symbol"
     ((export (intern "STRAY-REPORT" '#:cl-photonic/reports) '#:cl-photonic/reports))
     (cl-photonic/tests::every-reports-export-is-covered))
    ("the reports layer imports another hardware symbol"
     ((import 'cl-photonic/hardware:make-processor '#:cl-photonic/reports))
     (cl-photonic/tests::every-reports-export-is-covered))
    ;; 0.3.0: hafnians
    ("a removal's factor leaves out its loops"
     ((:edit "hafnians" "(add-shifted-product re im factor (at p p) (at q q) degree n)" "nil"))
     (cl-photonic/tests::methods-agree-with-the-enumeration))
    ("the loop update forgets the path through q"
     ((:edit "hafnians" "(add-shifted-product re im (at j j) (at q q) (at p j) degree n)" "nil"))
     (cl-photonic/tests::methods-agree-with-the-enumeration))
    (":SIGNS divides by twice too much"
     ((:edit "hafnians" "(if signs (1- size) 0)" "(if signs size 0)"))
     (cl-photonic/tests::hafnian-known cl-photonic/tests::methods-agree-with-the-enumeration))
    ("the scale's power is one too many"
     ((:edit "hafnians" "(- (* size e)" "(- (* (1+ size) e)"))
     (cl-photonic/tests::hafnian-known))
    ("the hafnian limit lets one more index through"
     ((:edit "hafnians" "(when (> size limit)" "(when (> size (1+ limit))"))
     (cl-photonic/tests::hafnian-limit))
    ;; 0.3.0: Gaussian states
    ("the squeeze uses s for its conjugate in N"
     ((:edit "gaussian" "(mul (mul (conjugate si) sj) (+ delta (aref n j i)))" "(mul (mul si sj) (+ delta (aref n j i)))"))
     (cl-photonic/tests::gaussian-operations cl-photonic/tests::pure-probabilities-match-the-fock-basis))
    ("the network forgets to conjugate in N"
     ((:edit "gaussian" "(product (product (conjugated transmission) (%number-matrix state))" "(product (product transmission (%number-matrix state))"))
     (cl-photonic/tests::gaussian-operations cl-photonic/tests::lossy-probabilities-lie-in-the-fock-bounds))
    ("every inclusion-exclusion term is added"
     ((:edit "gaussian" "(if (evenp clicking) (incf total q) (decf total q))" "(incf total q)"))
     (cl-photonic/tests::click-probabilities-lie-in-the-fock-bounds cl-photonic/tests::click-distribution-sums-photon-counts))
    ("every state counts as pure"
     ((:edit "gaussian" ":pure (<= cross (* *purity-tolerance* (max 1d0 (largest-entry a))))" ":pure t"))
     (cl-photonic/tests::lossy-probabilities-lie-in-the-fock-bounds cl-photonic/tests::thermal-probabilities-match-the-fock-basis))
    ("count sampling aims at half the probability"
     ((:edit "gaussian" "(let ((target (* (funcall uniform) previous))" "(let ((target (* (funcall uniform) previous 1/2))"))
     (cl-photonic/tests::gaussian-samples-fit))
    ("click sampling makes a mode dark half as often"
     ((:edit "gaussian" "(if (< (* (svref (svref numbers i) k) before) dark)" "(if (< (* (svref (svref numbers i) k) before) (* 1/2 dark))"))
     (cl-photonic/tests::gaussian-samples-fit))
    ("nothing is flushed in the Gaussian layer"
     ((:edit "gaussian" "(if (< (abs x) +negligible+) 0d0 x)" "x"))
     (cl-photonic/tests::gaussian-strict-float-traps))
    ("the covariance takes N once"
     ((:edit "gaussian" "(+ delta (* 2 (realpart nij)) (* 2 (realpart kij)))" "(+ delta (realpart nij) (* 2 (realpart kij)))"))
     (cl-photonic/tests::quadratures-known cl-photonic/tests::quadratures-round-trip))
    ("the physicality check passes every state"
     ((:edit "gaussian" "(unless (positive-semidefinite-p (moment-matrix n k) tolerance)" "(unless t"))
     (cl-photonic/tests::gaussian-states-checked))
    ;; 0.3.0: Gaussian input on devices, reports and the conformance suite
    ("every device declares Gaussian input"
     ((:edit "devices" "(:method ((device device)) (list :fock)))" "(:method ((device device)) (list :fock :gaussian)))"))
     (cl-photonic/tests::devices-gaussian-input-known))
    ("a Gaussian input takes a Gram matrix"
     ((:edit "devices" "(when gram
             (argument-fail 'inject 'gram gram" "(when nil
             (argument-fail 'inject 'gram gram"))
     (cl-photonic/tests::devices-gaussian-input-known))
    ("DETECT leaves out the transfer matrix for Gaussian light"
     ((:edit "devices" "(gaussian-samples (apply-network input matrix) count" "(gaussian-samples input count"))
     (cl-photonic/tests::devices-gaussian-detect-matches-gaussian))
    ("number-resolving detectors give a click table for Gaussian light"
     ((:edit "devices" "((eq (%detection device) :threshold)
           (as-operator ('exact-distribution)" "(t
           (as-operator ('exact-distribution)"))
     (cl-photonic/tests::devices-gaussian-exact-distribution))
    ("a Gaussian state is exported with K for N"
     ((:edit "reports" ":number-matrix (plain-matrix (gaussian-number-matrix state))" ":number-matrix (plain-matrix (gaussian-pair-matrix state))"))
     (cl-photonic/tests::reports-gaussian-states))
    ("a Gaussian state report is imported unchecked"
     ((:edit "reports" "(unless (and plist (typep modes '(integer 1))" "(unless (or t plist (typep modes '(integer 1))"))
     (cl-photonic/tests::reports-gaussian-states cl-photonic/tests::reports-gaussian-import-errors))
    ("the conformance suite takes any kinds of input, repeated"
     ((:edit "conformance/conformance" "(expect-equal (length types) (length (remove-duplicates types)) :description \"each once\")" ""))
     (cl-photonic/tests::broken-devices-are-caught))
    ("the conformance suite takes any input back in a Gaussian record"
     ((:edit "conformance/conformance" "(expect (%same-gaussian-p state (sample-record-input record)) \"the injected state\")" ""))
     (cl-photonic/tests::broken-devices-are-caught))
    ("the conformance suite accepts a table of Gaussian light on number-resolving detectors"
     ((:edit "conformance/conformance" "(expect-signals unsupported-operation (exact-distribution device)" "(progn (ignore-errors (exact-distribution device))"))
     (cl-photonic/tests::broken-devices-are-caught))
    ("the conformance suite fits Gaussian samples to nothing"
     ((:edit "conformance/conformance" "(expect (%consistent-p count probability alpha logs)
                           (format nil \"~S: ~D of ~D runs, probability ~A\" pattern count *runs* probability))
                   (remhash pattern counts)))
        (expect-equal 0 (hash-table-count counts) :description \"no pattern outside the distribution\")))))

;;; ------------------------------------------------------------------
;;; Feed-forward" "(progn count probability alpha logs)
                   (remhash pattern counts)))
        (clrhash counts)))))

;;; ------------------------------------------------------------------
;;; Feed-forward"))
     (cl-photonic/tests::broken-devices-are-caught))
    ;; 0.4.0: streams, exact scaling, chunks and the double sum.
    ("one of Threefry's rotations is off by one"
     ((:edit "streams" "(four-rounds 6 20 17 11 25 10 18 20)" "(four-rounds 6 20 17 11 25 10 18 21)"))
     (cl-photonic/tests::threefry-vectors))
    ("Threefry leaves out its last key"
     ((:edit "streams" "(add-key 5 k0 k1 k2 k3)" "nil"))
     (cl-photonic/tests::threefry-vectors))
    ("substreams share their blocks with the stream's own numbers"
     ((:edit "streams" "(derived-stream stream index 1)" "(derived-stream stream index 0)"))
     (cl-photonic/tests::stream-numbers-known))
    ("a substream depends on what was drawn before"
     ((:edit "streams" "(derived-stream stream index 1)" "(derived-stream stream (+ index (%stream-block stream)) 1)"))
     (cl-photonic/tests::streams-are-functions-of-key-and-position))
    ("a block's second number is dropped"
     ((:edit "streams" "(setf (%stream-waiting stream) (word-pair-uniform c d))" "nil"))
     (cl-photonic/tests::stream-numbers-known))
    ("a stream's numbers favour the low half"
     ((:edit "streams" "(word-pair-uniform a b)))))" "(* 0.9d0 (word-pair-uniform a b))))))"))
     (cl-photonic/tests::stream-numbers-are-uniform))
    ("a sampler's call leaves the stream where it was"
     ((:edit "streams" "(derived-stream stream (next-block stream) 2)" "(derived-stream stream (%stream-block stream) 2)"))
     (cl-photonic/tests::streams-drive-every-random-function))
    ("every sample draws from one source in turn"
     ((:edit "streams" "(lambda (i) (uniform-source operator (substream fork i) nil))"
             "(constantly (uniform-source operator fork nil))"))
     (cl-photonic/tests::samples-known-on-every-lisp))
    ("neighbouring samples share a substream"
     ((:edit "streams" "(substream fork i)" "(substream fork (floor i 40))"))
     (cl-photonic/tests::stream-samples-fit))
    ("a stream is drawn from although :UNIFORM is given"
     ((:edit "streams" "(cond (uniform
         (unless" "(cond ((and uniform (not (random-stream-p random-state)))
         (unless"))
     (cl-photonic/tests::streams-argument-errors))
    ("the streams package exports a stray symbol"
     ((export (intern "STRAY-STREAM" '#:cl-photonic/streams) '#:cl-photonic/streams))
     (cl-photonic/tests::every-streams-export-is-covered))
    ("products are never floored"
     ((:edit "permanents" "(setf pr (floored pr) pq (floored pq))" "nil"))
     (cl-photonic/tests::permanents-do-not-underflow))
    ("a permanent isn't scaled back"
     ((:edit "permanents" "(complex (scaled-back total-re exponent) (scaled-back total-im exponent))" "(complex total-re total-im)"))
     (cl-photonic/tests::permanent-known cl-photonic/tests::permanents-keep-their-bits))
    ("a dark line of the sum is scaled as if the brightest were 1"
     ((:edit "permanents" "(- e brightest))" "e)"))
     (cl-photonic/tests::permanents-of-dark-matrices cl-photonic/tests::permanents-do-not-underflow))
    ("a chunk of Ryser's sum starts from the empty subset"
     ((:edit "permanents" "(code (gray-code first))" "(code 0)"))
     (cl-photonic/tests::permanents-in-chunks cl-photonic/tests::permanents-of-several-chunks))
    ("the last chunk is left out"
     ((:edit "matrices" "(floor terms chunk) (* work chunk)" "(1- (floor terms chunk)) (* work chunk)"))
     (cl-photonic/tests::permanents-of-several-chunks))
    ("chunks are added from one end, not along the tree"
     ((:edit "matrices" "(middle (ash (+ low high) -1))" "(middle (1+ low))"))
     (cl-photonic/tests::minors-of-several-chunks))
    ("a chunk of the sampler's sum starts from the empty subset"
     ((:edit "sampling" "(when (logbitp l code) (add-column l 1d0))" "nil"))
     (cl-photonic/tests::minors-in-chunks cl-photonic/tests::minors-of-several-chunks))
    ("the sampler flushes from 1e-60 up"
     ((:edit "sampling" "(if (< (abs x) +negligible+) 0d0 x)" "(if (< (abs x) 1d-60) 0d0 x)"))
     (cl-photonic/tests::sampler-keeps-its-bits))
    ("a pair of different sign vectors is counted once"
     ((:edit "photons" "(+ sum (* 2d0 sign product))" "(+ sum (* sign product))"))
     (cl-photonic/tests::sign-pairs-match-the-permutation-sum cl-photonic/tests::sign-pairs-reach-the-limits))
    ("a chunk of the double sum starts from the vector of ones"
     ((:edit "photons" "(if (and (plusp k) (logbitp (1- k) code)) -1d0 1d0)" "1d0"))
     (cl-photonic/tests::sign-pairs-in-chunks))
    ("lost photons are counted as if they could be told apart"
     ((:edit "photons" "(* (factorial-product output) (factorial-product (list lost)))" "(factorial-product output)"))
     (cl-photonic/tests::sign-pairs-match-the-permutation-sum))
    ("only one lost photon has a factor"
     ((:edit "photons" "for to from (1+ from) below (* (1+ kl) n)" "for to from (1+ from) below (1+ from)"))
     (cl-photonic/tests::sign-pairs-match-the-permutation-sum))
    ("the lost light's scale is left out"
     ((:edit "photons" "(if sink (* lost sink) 0)" "0"))
     (cl-photonic/tests::sign-pairs-match-the-permutation-sum cl-photonic/tests::sign-pairs-do-not-underflow))
    ("a slice's lower half isn't conjugated"
     ((:edit "photons" "(aref im below) (if (= k l) 0d0 (- (imagpart w)))" "(aref im below) (if (= k l) 0d0 (imagpart w))"))
     (cl-photonic/tests::sign-pairs-match-exact-arithmetic cl-photonic/tests::sign-pairs-match-the-permutation-sum))
    ("the workspace of the pairs keeps the last subset's polynomials"
     ((:edit "hafnians" "(fill re 0d0)
      (fill im 0d0)" "nil"))
     (cl-photonic/tests::methods-agree-with-the-enumeration cl-photonic/tests::hafnians-in-chunks))
    ("a chunk of the hafnian's signs starts from the vector of ones"
     ((:edit "hafnians" "(add-line i (if (logbitp i code) -1d0 1d0))" "(add-line i 1d0)"))
     (cl-photonic/tests::hafnians-in-chunks))
    ("a hafnian's pairs are scaled by 2^e, not 4^e"
     ((:edit "hafnians" "(set-entry i j (aref matrix i j) (* -2 e))" "(set-entry i j (aref matrix i j) (- e))"))
     (cl-photonic/tests::hafnians-scale-exactly cl-photonic/tests::methods-agree-with-the-enumeration))
    ("the polynomials' degree stops growing"
     ((:edit "hafnians" "(setf degree (min n (1+ (* 2 degree))))" "nil"))
     (cl-photonic/tests::methods-agree-with-the-enumeration))
    ("the Jacobian has the wrong sign"
     ((:edit "hardware" "(flush (/ (- (aref rk i) (aref r i)) h))" "(flush (/ (- (aref r i) (aref rk i)) h))"))
     (cl-photonic/tests::hardware-programming-keeps-its-bits))
    ("the normal equations leave out the diagonal"
     ((:edit "hardware" "(loop for b of-type fixnum from a below p" "(loop for b of-type fixnum from (1+ a) below p"))
     (cl-photonic/tests::hardware-programming-keeps-its-bits))
    ;; The sources layer (0.5.0).
    ("the ratio b/a is taken for small g2 only, g2/2"
     ((:edit "sources" "(/ g2 (+ (- 1 g2) (sqrt (max 0d0 (- 1 (* 2 g2))))))" "(/ g2 2)"))
     (cl-photonic/tests::source-figures-known cl-photonic/tests::sources-match-fock-space))
    ("a main photon is in the shared state with probability M, not its root"
     ((:edit "sources" ":shared (sqrt overlap)" ":shared overlap"))
     (cl-photonic/tests::sources-match-fock-space cl-photonic/tests::source-visibility-is-the-measured-one))
    ("the visibility forgets that extra photons don't interfere"
     ((:edit "sources" "(if (eq extra-photon :identical) 1d0 (/ 1 (expt (+ 1 (extra-ratio g2)) 2)))" "(progn extra-photon g2 1d0)"))
     (cl-photonic/tests::source-visibility-is-the-measured-one cl-photonic/tests::ascella-visibility))
    ("the visibility forgets g2"
     ((:edit "sources" "(- (* (%overlap source) (interference-share (%g2 source) (%extra-photon source))) (%g2 source))"
             "(* (%overlap source) (interference-share (%g2 source) (%extra-photon source)))"))
     (cl-photonic/tests::source-visibility-is-the-measured-one))
    ("an extra photon interferes like the main one"
     ((:edit "sources" "(* extra (if identical hr dd))" "(* extra (+ (* 0 (if identical 1 0)) hr))"))
     (cl-photonic/tests::sources-match-fock-space cl-photonic/tests::single-sum-matches-every-set))
    ("a pair in the shared state misses its norm of 2"
     ((:edit "sources" "(* shared 0.5d0 (- (* gr gr) (* gi gi)))" "(* shared (- (* gr gr) (* gi gi)))"))
     (cl-photonic/tests::sources-match-fock-space))
    ("a pair of one pulse is private or shared photon by photon"
     ((:edit "sources" "(floored (* both (+ (* shared 0.5d0 (- (* gr gr) (* gi gi))) (* private dd dd))))"
             "(floored (* both 0.5d0 (- (* hr hr) (* hi hi))))"))
     (cl-photonic/tests::sources-match-fock-space))
    ("private photons are left out of the single sum"
     ((:edit "sources" "(hr (+ (* shared gr) (* private dd)))" "(hr (* shared gr))"))
     (cl-photonic/tests::sources-match-fock-space cl-photonic/tests::sources-without-errors))
    ("the product takes the coefficient of a power too few"
     ((:edit "sources" "(after (* degree (- pulses i 1)))" "(after (* degree (max 0 (- pulses i 2))))"))
     (cl-photonic/tests::sources-match-fock-space cl-photonic/tests::single-sum-matches-every-set))
    ("a pair of sign vectors is counted once"
     ((:edit "sources" "(if (evenp h) (- sum (* 2 last)) (+ sum (* 2 last)))" "(if (evenp h) (- sum last) (+ sum last))"))
     (cl-photonic/tests::single-sum-matches-every-set))
    ("a chunk of the single sum starts from the vector of ones"
     ((:edit "sources" "initially (dotimes (j n) (add-line j (sign outer j) a-re a-im))" "initially (dotimes (j n) (add-line j 1d0 a-re a-im))"))
     (cl-photonic/tests::pulse-sums-in-chunks))
    ("the output's factorials are forgotten"
     ((:edit "sources" "(coerce (factorial-product output) 'double-float)" "1d0"))
     (cl-photonic/tests::sources-match-fock-space))
    ("loss is kept out of the source"
     ((:edit "sources" "(let* ((survival (min 1d0 largest))" "(let* ((survival 1d0)"))
     (cl-photonic/tests::source-loss-moves-through-the-network))
    ("any lossy network counts as lossless"
     ((:edit "sources" "(<= (unitarity-deviation rest) *unitarity-tolerance*)" "t"))
     (cl-photonic/tests::source-loss-moves-through-the-network cl-photonic/tests::fewest-photons-conditions))
    ("in the sum over sets, a pulse's identical pair is told apart from the shared photons"
     ((:edit "sources" "(list (* a b x) common common)" "(list (* a b x) own own)"))
     (cl-photonic/tests::source-loss-moves-through-the-network))
    ("in the sum over sets, an extra photon alone never happens"
     ((:edit "sources" "(list (* b (- 1 a)) unlike)" "(list 0d0 unlike)"))
     (cl-photonic/tests::source-loss-moves-through-the-network))
    ("the probabilities of kept runs aren't divided by the chance to be kept"
     ((:edit "sources" "(multiple-value-bind (f e) (kept-chance source survival)
      (pattern-chances" "(multiple-value-bind (f e) (values 1d0 0)
      (pattern-chances"))
     (cl-photonic/tests::fewest-photons-conditions cl-photonic/tests::rare-runs-keep-their-probabilities))
    ("clicks are kept by the number of photons behind them"
     ((:edit "sources" "(delete-if (lambda (e) (< (reduce #'+ (car e)) fewest))
                                   (detect-distribution counts detection))" "(detect-distribution counts detection)"))
     (cl-photonic/tests::fewest-photons-conditions))
    ("outcomes of more than one photon a pulse are scaled like the others"
     ((:edit "sources" "(cond ((and (> photons (length (%inputs source))) e2)" "(cond ((and nil e2)"))
     (cl-photonic/tests::rare-runs-keep-their-probabilities))
    ("the ratios of the draw forget their last step"
     ((:edit "sources" "(* (/ (aref next (1- k)) (reach (1- k))) (reach k))" "(reach k)"))
     (cl-photonic/tests::reach-ratios-are-exact cl-photonic/tests::source-samples-match-exact))
    ("the photons are drawn without the condition that enough survive"
     ((:edit "sources" "(if (plusp needed)" "(if (progn needed nil)"))
     (cl-photonic/tests::source-samples-known))
    ("every main photon is sampled in the shared state"
     ((:edit "sources" "(x (%shared source))
         (shared '())" "(x (+ 1 (* 0 (%shared source))))
         (shared '())"))
     (cl-photonic/tests::source-samples-match-exact))
    ("an extra photon is sampled in the shared state"
     ((:edit "sources" "(when extra
                     (push (list mode) others))" "(when extra
                     (push mode shared))"))
     (cl-photonic/tests::source-samples-match-exact))
    ("samples that the detectors report too little of are kept"
     ((:edit "sources" "when (>= (reduce #'+ pattern) fewest)" "when t"))
     (cl-photonic/tests::source-samples-match-exact))
    ("a source's inputs are its own list"
     ((:edit "sources" "(copy-list (%inputs source)))" "(%inputs source))"))
     (cl-photonic/tests::source-figures-known))
    ("photons in states of their own count towards *PHOTON-LIMIT*"
     ((:edit "sources" "(check-limit 'source-samples (length group)" "(check-limit 'source-samples (length chances)"))
     (cl-photonic/tests::sources-limits))
    ("a simulated device doesn't say that it takes photon sources"
     ((:edit "devices" "(list :fock :gaussian :source))" "(list :fock :gaussian))"))
     (cl-photonic/tests::devices-gaussian-input-known))
    ("a device takes a source of any number of modes"
     ((:edit "devices" "(and (photon-source-p input) (= (photon-source-modes input) modes))" "(photon-source-p input)"))
     (cl-photonic/tests::devices-source-input-known))
    ("a photon source with a Gram matrix is taken, and the matrix ignored"
     ((:edit "devices" "(when gram
             (argument-fail 'inject 'gram gram \"NIL: a photon source gives its photons' overlap itself\"))" ""))
     (cl-photonic/tests::devices-source-input-known))
    ("a source's rule counts photons, not a threshold device's clicks"
     ((:edit "devices" "(source-samples matrix input count :detection detection" "(source-samples matrix input count :detection :number-resolving"))
     (cl-photonic/tests::devices-source-matches-sources))
    ("a device's table for a source is of photon counts"
     ((:edit "devices" "(source-distribution matrix input :detection (%detection device))"
             "(source-distribution matrix input)"))
     (cl-photonic/tests::devices-source-matches-sources))
    ("a sample record takes a source of any number of modes"
     ((:edit "devices" "((photon-source-p input) (photon-source-modes input))" "((photon-source-p input) (length pattern))"))
     (cl-photonic/tests::devices-source-input-known))
    ("a report of records leaves the source out"
     ((:edit "reports" "((photon-source-p input) (export-photon-source input))" "((photon-source-p input) nil)"))
     (cl-photonic/tests::reports-photon-sources))
    ("a photon source report drops the kind of extra photon"
     ((:edit "reports" ":extra-photon (photon-source-extra-photon source)" ":extra-photon :distinguishable"))
     (cl-photonic/tests::reports-photon-sources))
    ("a photon source report with a figure missing is read"
     ((:edit "reports" "(= (length report) 15)" "t")
      (:edit "reports" "(loop for name in (list* :modes :inputs figures)
                       always (member name (rest report)))" "t"))
     (cl-photonic/tests::reports-photon-source-errors))
    ("the conformance suite doesn't know photon sources"
     ((:edit "conformance/conformance" "'(:fock :gaussian :source :bins)" "'(:fock :gaussian :bins)"))
     (cl-photonic/tests::broken-devices-are-caught))
    ;; The Quandela presets (0.5.0).
    ("Ascella's chip loses nothing"
     ((:edit "hardware" "(loss (if transmission (- (* 10 (log transmission 10d0))) 0d0))" "(loss (if transmission 0d0 0d0))"))
     (cl-photonic/tests::quandela-processors-known cl-photonic/tests::quandela-sources-known))
    ("Ascella's couplers are given their reflectivity's angle, not its error"
     ((:edit "hardware" "(- (asin (sqrt reflectivity)) (/ +pi+ 4))" "(- (/ +pi+ 4) (asin (sqrt reflectivity)))"))
     (cl-photonic/tests::quandela-processors-known))
    ("Belenos has Ascella's modes"
     ((:edit "hardware" ":name \"Quandela Belenos (Thomas et al. 2026)\" :modes 24" ":name \"Quandela Belenos (Thomas et al. 2026)\" :modes 12"))
     (cl-photonic/tests::quandela-processors-known))
    ("Ascella's source leaves out the light its chip's model loses"
     ((:edit "hardware" ":pulses 6 :mean-photons ,(/ 0.084d0 0.45d0)" ":pulses 6 :mean-photons 0.084d0"))
     (cl-photonic/tests::quandela-sources-known))
    ("Belenos's visibility is taken for its overlap"
     ((:edit "hardware" ":g2 0.019d0 :overlap ,(overlap-from-visibility 0.923d0 0.019d0)" ":g2 0.019d0 :overlap 0.923d0"))
     (cl-photonic/tests::quandela-sources-known))
    ("a replaced figure stays in the source's list"
     ((:edit "hardware" "(remove-if (lambda (figure) (member (first figure) given)) (mapcar" "(progn given (mapcar"))
     (cl-photonic/tests::quandela-sources-known))
    ("the presets hand out their own figures"
     ((:edit "hardware" "(mapcar #'copy-list (getf preset :figures))" "(getf preset :figures)"))
     (cl-photonic/tests::quandela-sources-known))
    ("Altair's source is quietly Belenos's"
     ((:edit "hardware" "(preset (or (rest (assoc name *quandela-sources*))" "(preset (or (rest (assoc (if (eq name :altair) :belenos name) *quandela-sources*))"))
     (cl-photonic/tests::quandela-sources-known))
    ("a simulated Ascella counts photons"
     ((:edit "devices" "(eq (second (find :detectors (processor-sources processor) :key #'first))
                                                  :threshold)" "nil"))
     (cl-photonic/tests::quandela-devices-known))
    ("the conformance suite takes any source in a record for the injected one"
     ((:edit "conformance/conformance" "(expect (eq source (sample-record-input record)) \"the injected source\")" ""))
     (cl-photonic/tests::broken-devices-are-caught))
    ;; 0.6.0: tasks and threads
    ("a runner's results come back in reverse"
     ((:edit "tasks" "      (run-tasks *runner* function count)" "      (reverse (run-tasks *runner* function count))"))
     (cl-photonic/tests::map-tasks-keeps-the-order))
    ("a loop that must stay in order is handed out"
     ((:edit "tasks" "(if (and (not in-order) (spread-p count work inner))" "(if (and (or in-order t) (spread-p count work inner))"))
     (cl-photonic/tests::map-tasks-keeps-the-order cl-photonic/tests::shared-numbers-stay-in-order))
    ("loops too small to be worth it are handed out"
     ((:edit "tasks" "(>= (* count work) *least-work*)" "t"))
     (cl-photonic/tests::which-loop-is-handed-out))
    ("an outer loop with fewer tasks than workers always keeps the inner ones from them"
     ((:edit "tasks" "(>= count inner)" "t"))
     (cl-photonic/tests::which-loop-is-handed-out cl-photonic/tests::one-level-of-tasks))
    ("the parts of a cut tree are joined in the wrong places"
     ((:edit "tasks" "(join-from 0 count +cut-depth+)" "(reduce join parts)"))
     (cl-photonic/tests::trees-can-be-cut-anywhere cl-photonic/tests::any-order-gives-the-same-sums))
    ("the two halves of a cut tree are swapped"
     ((:edit "tasks" "(funcall join left right)" "(funcall join right left)"))
     (cl-photonic/tests::trees-can-be-cut-anywhere))
    ("the tree is cut unevenly, by the number of workers"
     ((:edit "tasks" "(let ((middle (ash (+ low high) -1)))
                     (cut low middle" "(let ((middle (min (1- high) (+ low (runner-workers *runner*)))))
                     (cut low middle"))
     (cl-photonic/tests::trees-can-be-cut-anywhere))
    ("samples from a random stream take its numbers in turn"
     ((:edit "streams" "(uniform-source operator (substream fork i) nil)" "(uniform-source operator (progn i fork) nil)"))
     (cl-photonic/tests::any-order-gives-the-same-bits))
    ("samples from a random state are said to come in any order"
     ((:edit "streams" "(values (constantly (uniform-source operator random-state uniform)) nil)" "(values (constantly (uniform-source operator random-state uniform)) t)"))
     (cl-photonic/tests::which-samples-can-be-in-any-order cl-photonic/tests::shared-numbers-stay-in-order))
    ("the columns of the Jacobian share the drives they step"
     ((:edit "hardware" "(let* ((d (copy-seq drives))" "(let* ((d drives)"))
     (cl-photonic/tests::any-order-gives-the-same-bits))
    ("click samples draw their numbers mode by mode"
     ((:edit "gaussian" "(dotimes (i count numbers)
      (let ((uniform (funcall source i)) (row (make-array modes)))
        (dotimes (k modes) (setf (svref row k) (funcall uniform)))
        (setf (svref numbers i) row)))" "(dotimes (i count) (setf (svref numbers i) (make-array modes)))
    (dotimes (k modes numbers)
      (dotimes (i count) (setf (svref (svref numbers i) k) (funcall (funcall source i)))))"))
     (cl-photonic/tests::click-samples-in-turn))
    ("click samples leave one probability of the table uncomputed"
     ((:edit "gaussian" "(setf (gethash mask table) q))" "(setf (gethash mask table) (if (= mask 3) 1d0 q)))"))
     (cl-photonic/tests::gaussian-samples-fit))
    ("a worker doesn't see the caller's limits"
     ((:edit "parallel/lparallel" "(progv *carried-variables* values" "(progn values"))
     (cl-photonic/parallel-tests::workers-see-the-callers-variables cl-photonic/parallel-tests::a-samplers-errors))
    ("one variable isn't carried to the workers"
     ((:edit "parallel/lparallel" "    cl-photonic/hafnians:*hafnian-limit*
" ""))
     (cl-photonic/parallel-tests::no-variable-is-forgotten))
    ("the caller gets the error of the highest task"
     ((:edit "parallel/lparallel" "(< (car failure) (car failed)))" "(or (null condition) (> (car failure) (car failed))))"))
     (cl-photonic/parallel-tests::threads-signal-the-first-error))
    ("an error in a worker is lost"
     ((:edit "parallel/lparallel" "    (when condition (error condition))" ""))
     (cl-photonic/parallel-tests::threads-signal-the-first-error cl-photonic/parallel-tests::a-samplers-errors))
    ("a block leaves out its last task"
     ((:edit "parallel/lparallel" "(loop while (< i high)" "(loop while (< i (max (1+ low) (1- high)))"))
     (cl-photonic/parallel-tests::threads-signal-the-first-error cl-photonic/parallel-tests::threads-give-the-same-bits))
    ("a thread more than asked for"
     ((:edit "parallel/lparallel" "(lparallel:make-kernel count" "(lparallel:make-kernel (1+ count)"))
     (cl-photonic/parallel-tests::threads-end-with-the-body))
    ("a thread of bordeaux-threads' second API is waited for by the first"
     ((:edit "parallel/lparallel" "(if (typep thread 'bordeaux-threads-2:thread)
      #-ccl" "(if nil
      #-ccl"))
     (cl-photonic/parallel-tests::threads-of-both-apis-are-waited-for))
    ("a condition nothing handled in a worker is signalled when it is waited for"
     ((:edit "parallel/lparallel" "(bordeaux-threads-2:abnormal-exit () nil)" "(type-error () nil)"))
     (cl-photonic/parallel-tests::threads-of-both-apis-are-waited-for))
    ("a thread isn't waited for"
     ((:edit "parallel/lparallel" "      (bordeaux-threads:join-thread thread))
  (loop repeat 10000" "      thread)
  (loop repeat 0"))
     (cl-photonic/parallel-tests::threads-of-both-apis-are-waited-for))
    ("lparallel's own kernel is replaced"
     ((:edit "parallel/lparallel" "(let ((kernel (lparallel:make-kernel count :name \"cl-photonic\")))"
             "(let ((kernel (setf lparallel:*kernel* (lparallel:make-kernel count :name \"cl-photonic\"))))"))
     (cl-photonic/parallel-tests::threads-end-with-the-body))
    ("one worker keeps the ones around it"
     ((:edit "parallel/workers" "(cond ((= count 1)
         (let ((*runner* nil)) (funcall function)))" "(cond ((= count 1) (funcall function))"))
     (cl-photonic/parallel-tests::workers-and-values))
    ("no workers are taken for one"
     ((:edit "parallel/workers" "`(integer 1 ,+most-workers+)" "`(integer 0 ,+most-workers+)"))
     (cl-photonic/parallel-tests::workers-errors))
    ("a Lisp without threads doesn't say so"
     ((:edit "parallel/workers" "(warn 'method-substituted " "(list 'method-substituted "))
     (cl-photonic/parallel-tests::a-lisp-without-threads))
    ;; 0.7.0: heralded pairs
    ("a click needs no herald efficiency"
     ((:edit "heralding" "(times l h) (- 1 (* l (- 1 h)))" "(times l 1d0) (- 1 (* l (- 1 h)))"))
     (cl-photonic/tests::heralds-match-counted-pairs cl-photonic/tests::heralds-known-by-hand))
    ("the heralds of two Schmidt modes exclude each other"
     ((:edit "heralding" "(+ p (* x (- 1 p)))" "(+ p x)"))
     (cl-photonic/tests::heralds-match-counted-pairs))
    ("a counting herald fires like a click"
     ((:edit "heralding" "(* (dark-chance source) (reduce #'+ shares))" "(reduce #'+ shares)"))
     (cl-photonic/tests::heralds-match-counted-pairs))
    ("one more try adds its whole chance"
     ((:edit "heralding" "(either (a b) (+ a (* b (- 1 a))))" "(either (a b) (min 1d0 (+ a b)))"))
     (cl-photonic/tests::multiplexing-sums-over-herald-patterns cl-photonic/tests::many-tries))
    ("a click in one Schmidt mode needs the others dark"
     ((:edit "heralding" "(mapcar #'+ dark-here fired-here)" "dark-here"))
     (cl-photonic/tests::heralds-match-counted-pairs))
    ("the photons of a dark herald are forgotten"
     ((:edit "heralding" "(seen (* h (loop for i from 0 below n sum (power d i))))" "(seen 0d0)"))
     (cl-photonic/tests::heralds-match-counted-pairs))
    ("a lost signal photon can't be heralded"
     ((:edit "heralding" "(if (zerop n) 0d0 (times s n (power rho (1- n))))" "0d0"))
     (cl-photonic/tests::heralds-match-counted-pairs))
    ("a click's second moment leaves out what a dark herald leaves"
     ((:edit "heralding" "(* rise (+ rise r r))" "(* rise rise)"))
     (cl-photonic/tests::heralds-match-counted-pairs cl-photonic/tests::heralded-light-in-a-network))
    ("the purity is that of one Schmidt mode"
     ((:edit "heralding" "(/ (+ 1 (sqrt (* (1- k) excess))) k)" "(/ (+ 1 (sqrt excess)) k)"))
     (cl-photonic/tests::pumping-as-asked))
    ("the pairs a pulse are its largest weight"
     ((:edit "heralding" "(sum-over (lambda (l) (/ l (- 1 l))) weights)" "(sum-over #'identity weights)"))
     (cl-photonic/tests::pumping-as-asked))
    ("the kept pulse is there even when no try was heralded"
     ((:edit "heralding" ":mean-photons (* mean passed found)" ":mean-photons (* mean passed)"))
     (cl-photonic/tests::multiplexing-sums-over-herald-patterns cl-photonic/tests::heralded-light-in-a-network
      cl-photonic/tests::many-tries))
    ("every heralded photon is in the same state"
     ((:edit "heralding" ":overlap (min 1d0 (heralded-overlap source))" ":overlap 1d0"))
     (cl-photonic/tests::heralded-light-in-a-network cl-photonic/tests::fused-pairs-against-the-experiment))
    ;; adaptive networks
    ("a program tells the modes its steps read backwards"
     ((:edit "adaptive" "(list :read (copy-list (step-read step)) :transmission" "(list :read (reverse (step-read step)) :transmission"))
     (cl-photonic/tests::adaptive-limits))
    ("waiting costs its transmission in amplitude"
     ((:edit "adaptive" "(kept (sqrt (step-transmission step)))" "(kept (step-transmission step))"))
     (cl-photonic/tests::one-path-is-one-network))
    ("a step's network is transposed"
     ((:edit "adaptive" "sum (* z (flushed (aref chosen a b)))" "sum (* z (flushed (aref chosen b a)))"))
     (cl-photonic/tests::one-path-is-one-network))
    ("the record holds only the last reading"
     ((:edit "adaptive" "(setf record (append record (mapcar (lambda (m) (nth m reported)) (step-read step)))"
             "(setf record (progn record (mapcar (lambda (m) (nth m reported)) (step-read step)))"))
     (cl-photonic/tests::one-path-is-one-network))
    ("a click stands for one photon only"
     ((:edit "adaptive" "(more (- photons (length clicks)))" "(more 0)"))
     (cl-photonic/tests::one-path-is-one-network cl-photonic/tests::sources-in-programs))
    ("a source's rule isn't held against the table"
     ((:edit "adaptive" "(mapcar (lambda (e) (cons (car e) (/ (cdr e) sum))) kept)" "kept"))
     (cl-photonic/tests::sources-in-programs))
    ("a splitter draws from amplitudes, not probabilities"
     ((:edit "adaptive" "(* ways x x)" "(* ways x)"))
     (cl-photonic/tests::exact-with-swaps-and-dark-ways cl-photonic/tests::splitter-by-splitter-is-exact cl-photonic/tests::adaptive-samples-fit))
    ("a splitter forgets in how many ways photons are shared"
     ((:edit "adaptive" "(/ (* ways (- n k -1)) k)" "1"))
     (cl-photonic/tests::exact-with-swaps-and-dark-ways cl-photonic/tests::splitter-by-splitter-is-exact))
    ("a splitter gives the first mode the second one's photons"
     ((:edit "adaptive" "(setf (aref counts a state) k
                      (aref counts b state) (- n k))" "(setf (aref counts b state) k
                      (aref counts a state) (- n k))"))
     (cl-photonic/tests::exact-with-swaps-and-dark-ways cl-photonic/tests::splitter-by-splitter-is-exact))
    ("photons lost on the way leave no row"
     ((:edit "adaptive" "(loop for (row . l) in (group-lost group) do (add row l))"
             "(loop for (nil . l) in (group-lost group) do (add (svref (gate-after gate) a) l))"))
     (cl-photonic/tests::exact-with-swaps-and-dark-ways cl-photonic/tests::splitter-by-splitter-is-exact))
    ("the photons that stay are the ones to lose"
     ((:edit "adaptive" "unless (< (funcall uniform) (gate-share gate))" "when (< (funcall uniform) (gate-share gate))"))
     (cl-photonic/tests::exact-with-swaps-and-dark-ways cl-photonic/tests::splitter-by-splitter-is-exact cl-photonic/tests::adaptive-samples-fit))
    ("a lossy network's singular values come in any order"
     ((:edit "adaptive" "(stable-sort (loop for i below size collect i) #'>" "(stable-sort (loop for i below size collect i) #'<"))
     (cl-photonic/tests::exact-with-swaps-and-dark-ways))
    ("swapped modes keep their photons"
     ((:edit "adaptive" "(rotatef (aref counts (gate-a gate) state) (aref counts (gate-b gate) state))" "counts"))
     (cl-photonic/tests::exact-with-swaps-and-dark-ways))
    ("a step's function is asked for every run"
     ((:edit "adaptive" "        (car (or (gethash record met)" "        (car (or nil"))
     (cl-photonic/tests::policies-are-asked-once))
    ;; entangled states
    ("the product of two Paulis forgets the order of X and Z"
     ((:edit "entanglement" "(* 2 (logcount (logand (pauli-z a) (pauli-x b))))" "0"))
     (cl-photonic/tests::fidelity-is-the-overlap))
    ("Y is X times Z without the i"
     ((:edit "entanglement" "(when (char= c #\\Y) (incf power))" "nil"))
     (cl-photonic/tests::fidelity-is-the-overlap cl-photonic/tests::settings-measure-the-axes))
    ("Y is measured with the phase of -Y"
     ((:edit "entanglement" "(:y (/ pi 2))" "(:y (- (/ pi 2)))"))
     (cl-photonic/tests::settings-measure-the-axes cl-photonic/tests::fidelity-is-the-overlap))
    ("stabilizers that don't commute are accepted"
     ((:edit "entanglement" "unless (every (lambda (b) (commute-p a b)) rest) do (fail)" "unless (listp rest) do (fail)"))
     (cl-photonic/tests::entanglement-limits))
    ("the runs are counted once for each setting"
     ((:edit "entanglement" "(values (/ total (length settings)) (/ sum outcomes))" "(values total (/ sum outcomes))"))
     (cl-photonic/tests::fidelity-is-the-overlap cl-photonic/tests::generators-as-published))
    ("the herald's phase is corrected the wrong way"
     ((:edit "entanglement" "(phase (/ (* a (conjugate b)) (abs (* a b))))" "(phase (/ (- (* a (conjugate b))) (abs (* a b))))"))
     (cl-photonic/tests::generators-as-published))
    ("a generator's program corrects nothing"
     ((:edit "entanglement" "(cdr (assoc record heralds :test #'equal))" "(progn record heralds nil)"))
     (cl-photonic/tests::generator-programs-correct))
    ("a type-II fusion has the sign of XX wrong"
     ((:edit "entanglement" "(if (= b d) \"XX\" \"-XX\")" "(if (= b d) \"-XX\" \"XX\")"))
     (cl-photonic/tests::fusion-measures-what-it-says))
    ("a type-I fusion doesn't tell its sign"
     ((:edit "entanglement" "(if (= 1 (first pattern)) 1 -1)" "1"))
     (cl-photonic/tests::fusion-measures-what-it-says))
    ;; presets and control units
    ("light waits in a line of index 1"
     ((:edit "hardware" "(/ (* 0.299792458d-3 (control-unit-delay control)) (control-unit-line-index control))"
             "(* 0.299792458d-3 (control-unit-delay control))"))
     (cl-photonic/tests::hardware-waiting-costs-light cl-photonic/tests::hardware-control-units-known))
    ("QuiX's 12-mode chip loses its coupling once"
     ((:edit "hardware" ":facet-loss 2.1d0" ":facet-loss 1.05d0"))
     (cl-photonic/tests::hardware-quix-12-mode-published-figures))
    ("PsiQuantum's source is pumped twice as hard"
     ((:edit "hardware" "(&key (pairs 0.0010337d0)" "(&key (pairs 0.0020674d0)"))
     (cl-photonic/tests::hardware-psiquantum-figures cl-photonic/tests::fused-pairs-against-the-experiment))
    ;; devices with feed-forward
    ("the meshes don't undo the phases of the processor's outputs"
     ((:edit "devices" "(* (conjugate (aref turns i)) (flushed (aref transfer i j)))" "(* (abs (aref turns i)) (flushed (aref transfer i j)))"))
     (cl-photonic/tests::feed-forward-runs-what-was-asked))
    ("the records' phases leave out what a mesh must undo"
     ((:edit "devices" "when turn
" "when (and turn nil)
"))
     (cl-photonic/tests::feed-forward-phases-are-the-runs))
    ("a program outlives SET-PHASES's network"
     ((:edit "devices" "  (declare (ignore drives))
  (setf (%turns device) nil))" "  (declare (ignore drives))
  device)"))
     (cl-photonic/tests::feed-forward-forgets-the-target))
    ("waiting for the control unit is free"
     ((:edit "devices" "(* waits transmission)" "(progn waits transmission)"))
     (cl-photonic/tests::feed-forward-runs-what-was-asked))
    ("the control unit's outputs aren't counted"
     ((:edit "devices" "(check outputs (control-unit-outputs control)" "(check (* 0 outputs) (control-unit-outputs control)"))
     (cl-photonic/tests::feed-forward-control-limits))
    ("every mode read needs an input"
     ((:edit "devices" "when (getf step :to) maximize total" "maximize total"))
     (cl-photonic/tests::feed-forward-control-limits))
    ("a step's network may lose light"
     ((:edit "devices" "(ensure-unitary matrix :operator operator)" "matrix"))
     (cl-photonic/tests::feed-forward-refusals))
    ("the records of a call share the first run's phases"
     ((:edit "devices" "(or (gethash record known)
                (setf" "(or (loop for phases being the hash-values of known return phases)
                (setf"))
     (cl-photonic/tests::feed-forward-phases-are-the-runs))
    ("a feed-forward step's photon limit isn't lowered"
     ((:edit "devices" "(min (call-next-method) *distinguishability-limit*)" "(call-next-method)"))
     (cl-photonic/tests::feed-forward-refusals))
    ("the conformance suite takes any path for the right one"
     ((:edit "conformance/conformance" "(<= stray (+ (* 10 modes (expt *tolerance* 2)) 1d-12))" "(<= stray 1)"))
     (cl-photonic/tests::broken-devices-are-caught))
    ;; delay loops
    ("a loop's switches meet the bins in the wrong order"
     ((:edit "time-bins" "(list (switch-gate back mode (nth (- bin length) settings)))" "(list (switch-gate mode back (nth (- bin length) settings)))"))
     (cl-photonic/tests::loops-are-networks-on-bins cl-photonic/tests::time-bins-known))
    ("a later loop doesn't wait for the one before it"
     ((:edit "time-bins" "(incf start (delay-loop-length stage))" "start"))
     (cl-photonic/tests::loops-are-networks-on-bins))
    ("light that leaves an emptied loop passes its switch for nothing"
     ((:edit "time-bins" "(when (and (>= bin length) (< bin (+ bins length))) (leaving back))" "(when nil (leaving back))"))
     (cl-photonic/tests::loops-are-networks-on-bins cl-photonic/tests::loss-follows-the-trips))
    ("an open loop starts with the wrong slot"
     ((:edit "time-bins" "(slot (+ slots (mod bin length)))" "(slot (+ slots (mod (1+ bin) (1+ length))))"))
     (cl-photonic/tests::loops-are-networks-on-bins))
    ("a trip loses twice what it should"
     ((:edit "time-bins" "(* pass (delay-loop-trip-transmission loop))" "(* pass (expt (delay-loop-trip-transmission loop) 2))"))
     (cl-photonic/tests::loops-are-networks-on-bins cl-photonic/tests::loss-follows-the-trips))
    ("a trip adds no phase"
     ((:edit "time-bins" "(unless-zero (delay-loop-phase loop) mode)" "'()"))
     (cl-photonic/tests::loops-are-networks-on-bins cl-photonic/tests::phases-that-photons-cant-tell))
    ("the loss in common is taken off twice"
     ((:edit "time-bins" "(flet ((leaving (mode) (if common '() (unless-one pass mode)))" "(flet ((leaving (mode) (unless-one pass mode))"))
     (cl-photonic/tests::loops-are-networks-on-bins cl-photonic/tests::loss-follows-the-trips))
    ("every bin meets the first bin's network across the rails"
     ((:edit "time-bins" "(if (rest networks) (nth bin networks) (first networks))" "(first networks)"))
     (cl-photonic/tests::loops-are-networks-on-bins))
    ;; settings
    ("the exact method leaves the phases of a loop's outputs behind"
     ((:edit "time-bins" "(flushed (* (aref turned i j) (svref phases j)))" "(aref turned i j)"))
     (cl-photonic/tests::settings-are-found-when-lengths-divide))
    ("a row turned round forgets its input phases"
     ((:edit "time-bins" "(+ (- (aref angles (1+ k))) (input-phase a) (- (input-phase b)))" "(progn #'input-phase a b (- (aref angles (1+ k))))"))
     (cl-photonic/tests::settings-are-found-when-lengths-divide))
    ("the exact method lets in columns that loops can't make"
     ((:edit "time-bins" "(svref counts (min bins (+ bin reach 1)))" "0"))
     (cl-photonic/tests::settings-are-found-when-lengths-divide))
    ("a small direction counts as none"
     ((:edit "time-bins" "for room in '(1d-7 1d-10 1d-13)" "for room in '(1d-7)"))
     (cl-photonic/tests::settings-of-nearly-nothing))
    ("a derivative by PHI has the wrong sign"
     ((:edit "time-bins" "(fill-in (1+ (* 2 k)) 0d0 (- (* s (conjugate ie))) (* s ie) 0d0)" "(fill-in (1+ (* 2 k)) 0d0 (* s (conjugate ie)) (- (* s ie)) 0d0)"))
     (cl-photonic/tests::settings-of-forty-eight-bins cl-photonic/tests::settings-are-searched-for-otherwise))
    ("the output phases aren't taken out of the derivatives"
     ((:edit "time-bins" "(setf along (quiet along))" "(setf along 0d0)"))
     (cl-photonic/tests::settings-of-forty-eight-bins cl-photonic/tests::settings-are-searched-for-otherwise))
    ("the phases of the trips aren't made up for"
     ((:edit "time-bins" "(+ (aref angles k) (- (svref turned b) (svref turned a)))" "(aref angles k)"))
     (cl-photonic/tests::a-programmed-machine))
    ("TIME-BIN-MACHINE-AT drops the loops' loss"
     ((:edit "time-bins" "                                 :trip-transmission (delay-loop-trip-transmission loop)
" ""))
     (cl-photonic/tests::a-programmed-machine))
    ;; light described bin by bin
    ("squeezed light has the squeezing's sign reversed"
     ((:edit "time-bins" "(a (* (tanh squeezing) (phase-factor phase)))" "(a (- (* (tanh squeezing) (phase-factor phase))))"))
     (cl-photonic/tests::bins-of-squeezed-light))
    ("a displacement takes no notice of the squeezing"
     ((:edit "time-bins" "(b (- displacement (* a (conjugate displacement))))" "(b displacement)"))
     (cl-photonic/tests::bins-of-squeezed-light))
    ("a photon is taken away without its square root"
     ((:edit "time-bins" "collect (* (sqrt (coerce n 'double-float)) (svref amplitudes n))" "collect (svref amplitudes n)"))
     (cl-photonic/tests::bins-with-photons-taken-away cl-photonic/tests::a-weak-mirror-takes-a-photon-away))
    ("the error bound forgets the cut"
     ((:edit "time-bins" ":error-bound (* 2 (sqrt out))" ":error-bound 0d0"))
     (cl-photonic/tests::bins-of-squeezed-light cl-photonic/tests::bins-with-photons-taken-away))
    ;; the sampler
    ("a switch splits photons without interference"
     ((:edit "time-bins" "(incf x (- (* u p) (* v q)))" "(incf x (* (abs u) (abs p)))"))
     (cl-photonic/tests::streaming-is-the-exact-law cl-photonic/tests::streaming-samples-follow-the-table))
    ("a detector's reading leaves its photons in the state"
     ((:edit "time-bins" "(constantly 0) mode)" "(lambda (n k) (declare (ignore k)) n) mode)"))
     (cl-photonic/tests::streaming-is-the-exact-law))
    ("photons are lost with the chance of staying"
     ((:edit "time-bins" "(expt share kept) (expt gone lost)" "(expt share lost) (expt gone kept)"))
     (cl-photonic/tests::streaming-is-the-exact-law))
    ("a state after a draw isn't weighed by what was drawn"
     ((:edit "time-bins" "(sqrt (the double-float (aref chances n drawn)))" "1d0"))
     (cl-photonic/tests::streaming-is-the-exact-law cl-photonic/tests::streaming-samples-follow-the-table))
    ("the sampler leaves out amplitudes that matter"
     ((:edit "time-bins" "(least (max +negligible-weight+ (/ spare size)))" "(least (max 1d-2 (/ spare size)))"))
     (cl-photonic/tests::streaming-is-the-exact-law cl-photonic/tests::the-sampler-goes-the-ways-of-its-law))
    ("a photon alone in its state enters in the first bin"
     ((:edit "time-bins" "(svref alone (first group))" "(svref alone (first (photon-source-inputs source)))"))
     (cl-photonic/tests::source-samples-follow-the-table))
    ("a lone photon that is lost arrives in the first mode"
     ((:edit "time-bins" "(when (< mode modes) (incf (nth mode counts)))" "(incf (nth (mod mode modes) counts))"))
     (cl-photonic/tests::source-samples-follow-the-table))
    ("a source's rule on the fewest photons is dropped"
     ((:edit "time-bins" "(if (photon-source-p input) (photon-source-fewest-photons input) 0)" "0"))
     (cl-photonic/tests::source-samples-follow-the-table))
    ("the state may outgrow *AMPLITUDE-LIMIT*"
     ((:edit "time-bins" "(when (> count *amplitude-limit*)" "(when (> 0 *amplitude-limit*)"))
     (cl-photonic/tests::a-state-too-large-is-refused))
    ("PT-2's transmission is called published at any size"
     ((:edit "time-bins" "(and (= share 0.3d0) (= bins 16))" "(= share 0.3d0)"))
     (cl-photonic/tests::orca-machines-known))
    ;; the device of delay loops
    ("a device of loops samples from a network it can't make"
     ((:edit "devices" "(when (> distance +made-distance+)" "(when (> distance 10)"))
     (cl-photonic/tests::time-bin-devices-refuse-what-loops-cannot-make))
    ("any row of loops is universal"
     ((:edit "devices" "(>= (length (time-bin-machine-stages machine)) (1- (time-bin-machine-bins machine)))" "t"))
     (cl-photonic/tests::time-bin-devices-known))
    ("a device of loops forgets the photons' Gram matrix"
     ((:edit "devices" "(or gram (gaussian-state-p input))" "(progn gram (gaussian-state-p input))"))
     (cl-photonic/tests::time-bin-devices-match-the-layers))
    ("a device of loops takes light of any number of modes"
     ((:edit "devices" "(and (bin-light-p input) (= (bin-light-modes input) modes))" "(bin-light-p input)"))
     (cl-photonic/tests::time-bin-devices-inputs))
    ("a sample record takes bin light of any number of modes"
     ((:edit "devices" "((bin-light-p input) (bin-light-modes input))" "((bin-light-p input) (length pattern))"))
     (cl-photonic/tests::time-bin-devices-inputs))
    ("a report leaves out the light of the bins"
     ((:edit "reports" "((bin-light-p input) (export-bin-light input))" "((bin-light-p input) nil)"))
     (cl-photonic/tests::reports-bin-light))
    ("the conformance suite takes any samples of bins"
     ((:edit "conformance/conformance" "(deftest bins-samples-fit-the-distribution" "(deftest bins-samples-forgotten"))
     (cl-photonic/tests::broken-devices-are-caught))
))

(defun undo-package-breaks ()
  "Take back the package changes that reloading the source doesn't undo."
  (let ((top (find-package '#:cl-photonic)))
    (dolist (spec '(("STRAY-EXPORT" #:cl-photonic/conditions) ("LAYER-ONLY" #:cl-photonic/reports)
                    ("TOP-ONLY" #:cl-photonic) ("STRAY-MATRIX" #:cl-photonic/matrices) ("STRAY-MESH" #:cl-photonic/meshes)
                    ("STRAY-PERMANENT" #:cl-photonic/permanents) ("STRAY-PHOTON" #:cl-photonic/photons)
                    ("STRAY-SAMPLE" #:cl-photonic/sampling) ("STRAY-HARDWARE" #:cl-photonic/hardware)
                    ("STRAY-DEVICE" #:cl-photonic/devices) ("STRAY-STREAM" #:cl-photonic/streams) ("STRAY-REPORT" #:cl-photonic/reports)))
      (destructuring-bind (name package) spec
        (let ((s (find-symbol name package)))
          (when s
            (when (eq (nth-value 1 (find-symbol name top)) :external) (unexport s top))
            (unless (eq (find-package package) top) (unexport s package))
            (unintern s top)
            (unintern s package)))))
    (when (eq (find-symbol "IDENTITY-MATRIX" '#:cl-photonic/permanents) 'cl-photonic/matrices:identity-matrix)
      (unintern 'cl-photonic/matrices:identity-matrix '#:cl-photonic/permanents))
    (when (eq (find-symbol "IDENTITY-MATRIX" '#:cl-photonic/sampling) 'cl-photonic/matrices:identity-matrix)
      (unintern 'cl-photonic/matrices:identity-matrix '#:cl-photonic/sampling))
    (when (eq (find-symbol "PERMANENT-METHODS" '#:cl-photonic/photons) 'cl-photonic/permanents:permanent-methods)
      (unintern 'cl-photonic/permanents:permanent-methods '#:cl-photonic/photons))
    (when (eq (find-symbol "IDENTITY-MATRIX" '#:cl-photonic/hardware) 'cl-photonic/matrices:identity-matrix)
      (unintern 'cl-photonic/matrices:identity-matrix '#:cl-photonic/hardware))
    (when (eq (find-symbol "BOSON-SAMPLES" '#:cl-photonic/devices) 'cl-photonic/sampling:boson-samples)
      (unintern 'cl-photonic/sampling:boson-samples '#:cl-photonic/devices))
    (when (eq (find-symbol "MAKE-PROCESSOR" '#:cl-photonic/reports) 'cl-photonic/hardware:make-processor)
      (unintern 'cl-photonic/hardware:make-processor '#:cl-photonic/reports))
    ;; The break that has READ-REPORT read into CL-USER leaves the test's
    ;; symbol there, which the test then finds on every later run.
    (let ((s (find-symbol "CL-PHOTONIC-NOT-A-SYMBOL-ANYWHERE" '#:cl-user)))
      (when s (unintern s '#:cl-user)))
    (unuse-package '#:cl-photonic/matrices '#:cl-photonic/meshes)
    (unuse-package '#:cl-photonic/reports '#:cl-photonic/hardware)
    (use-package '(#:cl-photonic/conditions #:cl-photonic/matrices #:cl-photonic/permanents
                   #:cl-photonic/reports)
                 top)))

(let ((unnoticed 0))
  (dolist (break *breaks*)
    (destructuring-bind (description forms tests) break
      (let ((*package* (find-package '#:cl-photonic/conditions)))
        (handler-bind ((warning #'muffle-warning))
          (dolist (form (read-from-string forms)) (apply-break form))))
      (let* ((report (cl-falsify:run tests :print nil))
             (falsified (remove-if-not (lambda (r) (member (cl-falsify:result-status r) '(:failed :errored)))
                                       (cl-falsify:report-results report))))
        (format t "~&~:[UNNOTICED~;falsified~]: ~A~@[ (by ~{~(~A~)~^, ~})~]~%"
                falsified description (mapcar #'cl-falsify:result-name falsified))
        (unless falsified (incf unnoticed)))
      (undo-package-breaks)
      (restore)))
  (let* ((reports (list (cl-falsify:run 'cl-photonic/tests:all :print nil)
                        (cl-falsify:run 'cl-photonic/parallel-tests:all :print nil)))
         (passed (every #'cl-falsify:report-passed-p reports)))
    (format t "~&After restoring: ~:[a suite FAILS~;both whole suites pass~]~@[ (~{~(~A~)~^, ~})~].~%"
            passed
            (loop for report in reports
                  append (mapcar #'cl-falsify:result-name
                                 (remove-if-not (lambda (r) (member (cl-falsify:result-status r) '(:failed :errored)))
                                                (cl-falsify:report-results report)))))
    (uiop:quit (if (and (zerop unnoticed) passed) 0 1))))
