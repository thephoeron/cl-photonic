;;;; src/hardware.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Models of programmable photonic processors (notes/BUILD-PLAN.md, M7).
;;;;
;;;; F7.1  A processor: N modes, cells at the positions of the Clements or
;;;;       Reck layout in a cell convention of the meshes layer, two
;;;;       thermo-optic elements a cell (the tunable beam splitter's
;;;;       internal phase, then the cell's phase shifter), each with a phase
;;;;       response, coupler errors in each tunable beam splitter, thermal
;;;;       crosstalk between elements, and facet, propagation and excess
;;;;       loss; and its transfer matrix T for a setting of the drives.
;;;; F7.2  Presets: QuiX's 20-mode Si3N4 processor (Taballione et al.,
;;;;       Quantum 7, 1071, 2023) and the Alquor 2.0 envelopes of 8, 20 and
;;;;       32 modes (QuiX's product page), and the chips and photon sources
;;;;       of Quandela's processors (0.5.0), each with its sources, every
;;;;       unpublished parameter marked as an assumption.
;;;; F7.3  Programming under imperfections: drives whose T best matches a
;;;;       target unitary, from the Clements (or Reck) phases with the
;;;;       phase response and crosstalk inverted, then refined by
;;;;       Levenberg-Marquardt steps.  A generic method, not QuiX's, whose
;;;;       compensation is unpublished.
;;;; F7.4  Simulated characterisation: coherent light into each input, the
;;;;       output intensities with optional shot and detector noise, |T|
;;;;       estimated from them; QuiX's amplitude fidelity; and the full
;;;;       complex T, up to a phase on each output, from pairs of inputs
;;;;       (a variant of S. Rahimi-Keshari et al., Optics Express 21,
;;;;       13450, 2013: every pair, at relative phases 0 and pi/2, where
;;;;       they pair input 1 with each other input and scan the phase).
;;;;
;;;; The tunable beam splitter.  It is modelled as a Mach-Zehnder
;;;; interferometer: B(pi/4 + e1), then the internal phase psi of a heater
;;;; on the upper arm, diag(e^(i psi), 1), then B(pi/4 + e2), with
;;;; B(a) = [[cos a, i sin a], [i sin a, cos a]], and fixed phases on its
;;;; ports:
;;;;   TBS(psi; e1, e2) = (-i) B(pi/4 + e2) diag(e^(i psi), 1) B(pi/4 + e1) diag(1, -1).
;;;; With e1 = e2 = 0, B diag(e^(i psi), 1) B = i e^(i psi/2) [[sin psi/2,
;;;; cos psi/2], [cos psi/2, -sin psi/2]], so TBS = e^(i psi/2) R(theta) at
;;;; psi = pi - 2 theta: the real rotation of the meshes layer times a phase
;;;; common to the cell's two modes.  MESH-DRIVES moves those common phases
;;;; through the mesh onto the cells' phase shifters and the free side (as
;;;; Clements et al. move phases through a mesh), so a perfect processor
;;;; realises the mesh exactly.
;;;; The coupler errors e1 and e2 are the reflectivity errors: a coupler
;;;; B(pi/4 + e) sends sin^2(pi/4 + e) of the light across instead of 1/2.
;;;;
;;;; No phase layer.  A mesh from the decompositions has a layer of N
;;;; single-mode phases; a processor has none, as QuiX's has none (190 cells
;;;; and 380 elements on 20 modes).  Phases on a processor's inputs or
;;;; outputs change no photon-counting statistic of Fock-state light and no
;;;; single-input intensity, so a processor realises a target up to them:
;;;; up to input phases in the :TBS-THEN-PS convention, where the
;;;; decompositions put the layer, and up to output phases in :PS-THEN-TBS.

(in-package #:cl-photonic/hardware)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted or
circular list."
  (loop for fast = object then (cddr fast)
        for slow = object then (cdr slow)
        for first = t then nil
        do (cond ((null fast) (return t))
                 ((atom fast) (return nil))
                 ((null (cdr fast)) (return t))
                 ((atom (cdr fast)) (return nil))
                 ((and (not first) (eq fast slow)) (return nil)))))

(defun joined (&rest strings)
  "STRINGS, one after another, as one string of any characters.  A result
type of STRING would do in most Lisps, but LispWorks makes that a string of
BASE-CHARs by default, which holds no character beyond code 255."
  (apply #'concatenate '(simple-array character (*)) strings))

(defun proper-sequence-p (object)
  "True when OBJECT is a vector or a proper list."
  (or (vectorp object) (proper-list-p object)))

(defun check-real (operator name value low high &optional (expected nil))
  "VALUE, a real from LOW to HIGH, as a double-float; ARGUMENT-ERROR otherwise."
  (if (and (realp value) (<= low value high))
      (coerce value 'double-float)
      (argument-fail operator name value
                     (or expected (format nil "a real from ~A to ~A" low high)))))

;; PI is a long-float, which some Lisps (Clasp, CLISP) keep wider than a
;; double-float, and a long-float in any sum makes the whole sum one.
(defparameter +pi+ (coerce pi (quote double-float)))

(defconstant +negligible+ 1d-120
  "Parts of numbers below this size are set to zero before they are
multiplied, so that no product reaches the subnormal range.")

(declaim (inline flush))
(defun flush (z)
  "Z, a real or complex double-float, with each part smaller than
+NEGLIGIBLE+ set to zero."
  (flet ((part (x) (if (< (abs x) +negligible+) 0d0 x)))
    (if (complexp z)
        (complex (part (realpart z)) (part (imagpart z)))
        (part z))))

(defun check-modes (operator value)
  "Signal ARGUMENT-ERROR unless VALUE is a mode count from 2 to 64."
  (unless (typep value '(integer 2 64))
    (argument-fail operator 'modes value "an integer from 2 to 64")))

(defun real-vector (operator name value length low high)
  "VALUE, a real or a sequence of LENGTH reals, each from LOW to HIGH, as a
fresh vector of LENGTH double-floats; a single real is used for all."
  (cond ((realp value)
         (make-array length :initial-element (check-real operator name value low high)))
        ((and (proper-sequence-p value) (= (length value) length) (every #'realp value)
              (every (lambda (x) (<= low x high)) value))
         (map 'vector (lambda (x) (coerce x 'double-float)) value))
        (t (argument-fail operator name value
                          (format nil "a real from ~A to ~A, or a sequence of ~D of them" low high length)))))

;;; ------------------------------------------------------------------
;;; F7.1  Phase responses

(defstruct (phase-response (:constructor %make-phase-response (offset gain exponent)) (:copier nil))
  "How an element's phase follows its drive: phase = OFFSET + GAIN *
drive^EXPONENT, plus crosstalk, for a drive of 0 or more."
  (offset 0d0 :type double-float :read-only t)
  (gain 1d0 :type double-float :read-only t)
  (exponent 1d0 :type double-float :read-only t))

(setf (documentation 'phase-response-offset 'function) "The phase, in radians, an element has at drive 0."
      (documentation 'phase-response-gain 'function) "The heater phase, in radians, at drive 1."
      (documentation 'phase-response-exponent 'function) "The power of the drive the heater phase follows: 1 for a phase linear in the drive, 2 for a heater driven by a voltage (phase proportional to power).")

(setf (documentation 'phase-response-p 'function) "True when the argument is a phase response.")

(defun make-phase-response (&key (offset 0) (gain 1) (exponent 1))
  "A phase response: an element driven at D, a real from 0 to 1000, has
heater phase GAIN * D^EXPONENT and phase OFFSET plus its heater phase.
OFFSET is a real angle from -1000 to 1000 radians, GAIN a real from
1e-6 to 1000, and EXPONENT a real from 1/2 to 4.  A drive below 1e-30
counts as 0.  The default is the
identity: the drive is the phase, in radians."
  (%make-phase-response
   (check-real 'make-phase-response 'offset offset -1000 1000)
   (check-real 'make-phase-response 'gain gain 1/1000000 1000)
   (check-real 'make-phase-response 'exponent exponent 1/2 4)))

(defparameter +identity-response+ (make-phase-response)
  "The identity phase response, shared by elements given no other.")

(defconstant +largest-drive+ 1000
  "The largest drive an element takes.")

(defun heater-phase (response drive)
  "The heater phase RESPONSE gives at DRIVE, a double-float of 0 or more."
  (if (< drive 1d-30)
      0d0
      (* (phase-response-gain response) (expt drive (phase-response-exponent response)))))

(defun drive-for (response heater)
  "The drive at which RESPONSE gives the heater phase HEATER, above 0
(MESH-DRIVES asks for at least +HEATER-MARGIN+)."
  (expt (/ heater (phase-response-gain response)) (/ 1d0 (phase-response-exponent response))))

;;; ------------------------------------------------------------------
;;; F7.1  Processors

(defparameter +layouts+ '(:clements :reck)
  "The layouts a processor's cells can have.")

(defstruct (processor (:constructor %make-processor) (:copier nil))
  "A model of a programmable photonic processor.  See MAKE-PROCESSOR."
  (name "" :type string :read-only t)
  (modes 2 :type fixnum :read-only t)
  (layout :clements :read-only t)
  (convention :tbs-then-ps :read-only t)
  (cell-modes #() :type simple-vector :read-only t)
  (phase-responses #() :type simple-vector :read-only t)
  (coupler-errors nil :read-only t)
  (crosstalk nil :read-only t)
  (facet-loss 0d0 :type double-float :read-only t)
  (propagation-loss 0d0 :type double-float :read-only t)
  (path-lengths #() :type simple-vector :read-only t)
  (excess-loss #() :type simple-vector :read-only t)
  (sources '() :type list :read-only t))

(setf (documentation 'processor-name 'function) "The processor's name, a string."
      (documentation 'processor-modes 'function) "The processor's number of modes."
      (documentation 'processor-layout 'function) "The layout of the processor's cells: :CLEMENTS or :RECK."
      (documentation 'processor-convention 'function) "The processor's cell convention: :TBS-THEN-PS or :PS-THEN-TBS."
      (documentation 'processor-cell-modes 'function) "The lower mode of each of the processor's cells, a vector from input to output: (LAYOUT-MODES layout modes)."
      (documentation 'processor-phase-responses 'function) "The phase response of each of the processor's elements, a vector: element 2k is cell k's tunable beam splitter, element 2k+1 its phase shifter."
      (documentation 'processor-coupler-errors 'function) "The coupler errors of the processor's tunable beam splitters, a vector of 2N(N-1)/2 angles in radians, (e1 e2) for each cell in turn, or NIL for none."
      (documentation 'processor-crosstalk 'function) "The processor's thermal crosstalk, a square array of double-floats over its elements, or NIL for none: entry [k, j] is the part of element j's heater phase that element k gets."
      (documentation 'processor-facet-loss 'function) "The loss at each facet, in dB."
      (documentation 'processor-propagation-loss 'function) "The propagation loss, in dB per cm."
      (documentation 'processor-path-lengths 'function) "The path length through the processor of each mode, a vector in cm."
      (documentation 'processor-excess-loss 'function) "The excess loss of each mode, a vector in dB: loss the other figures don't account for."
      (documentation 'processor-sources 'function) "Where each of the processor's figures comes from: a list of (parameter value status source), STATUS :PUBLISHED, :DERIVED (computed from published figures and assumptions) or :ASSUMPTION (unpublished, for the user to set).")

(setf (documentation 'processor-p 'function) "True when the argument is a processor.")

(defun processor-element-count (processor)
  "The number of elements of PROCESSOR: two per cell, N(N-1) for N modes."
  (unless (processor-p processor)
    (argument-fail 'processor-element-count 'processor processor "a processor"))
  (* 2 (length (processor-cell-modes processor))))

(defun check-crosstalk (crosstalk elements)
  "CROSSTALK as a fresh ELEMENTS x ELEMENTS array of double-floats, or NIL."
  (cond ((null crosstalk) nil)
        ((and (arrayp crosstalk) (equal (array-dimensions crosstalk) (list elements elements))
              (dotimes (i (array-total-size crosstalk) t)
                (let ((x (row-major-aref crosstalk i)))
                  (unless (and (realp x) (<= -1 x 1)) (return nil))))
              (dotimes (k elements t)
                (unless (zerop (aref crosstalk k k)) (return nil))))
         (let ((x (make-array (list elements elements) :element-type 'double-float)))
           (dotimes (i (array-total-size crosstalk) x)
             (let ((v (coerce (row-major-aref crosstalk i) 'double-float)))
               (setf (row-major-aref x i) (if (< (abs v) 1d-30) 0d0 v))))))
        (t (argument-fail 'make-processor 'crosstalk crosstalk
                          (format nil "NIL or a ~D x ~D array of reals from -1 to 1 with a zero diagonal"
                                  elements elements)))))

(defun make-processor (modes &key (name "") (layout :clements) (convention :tbs-then-ps)
                               (phase-responses +identity-response+) coupler-errors crosstalk
                               (facet-loss 0) (propagation-loss 0) (path-lengths 0) (excess-loss 0)
                               sources)
  "A processor on MODES modes, an integer from 2 to 64, with N(N-1)/2
cells at the positions of LAYOUT (:CLEMENTS or :RECK), in CONVENTION
(:TBS-THEN-PS or :PS-THEN-TBS), and two elements per cell: element 2k is
cell k's tunable beam splitter, element 2k+1 its phase shifter.

PHASE-RESPONSES is one PHASE-RESPONSE for every element or a sequence of
one per element.  COUPLER-ERRORS is NIL (none) or a sequence of two
angles per cell, (e1 e2) for each cell in turn, each from -pi/4 to pi/4
radians.  CROSSTALK is NIL or an E x E array of reals from -1 to 1 with a
zero diagonal, E the number of elements; entries below 1e-30 in size
count as 0.  FACET-LOSS (dB at each facet, from 0 to 100) and
PROPAGATION-LOSS (dB per cm, from 0 to 10) are reals; PATH-LENGTHS (cm,
from 0 to 100) and EXCESS-LOSS (dB, from 0 to 100) are a real for every
mode or a sequence of one per mode.  Amplitudes below 1e-120 in the
transfer matrix count as 0: such a path is dark.  NAME is a string, and SOURCES a
list of (parameter value status source) entries, as the presets give.

Signals ARGUMENT-ERROR for anything else."
  (check-modes 'make-processor modes)
  (unless (member layout +layouts+)
    (argument-fail 'make-processor 'layout layout "one of :CLEMENTS or :RECK"))
  (unless (member convention (cell-conventions))
    (argument-fail 'make-processor 'convention convention "one of :TBS-THEN-PS or :PS-THEN-TBS"))
  (unless (stringp name) (argument-fail 'make-processor 'name name "a string"))
  (unless (proper-list-p sources) (argument-fail 'make-processor 'sources sources "a list"))
  (let* ((cells (layout-modes layout modes))
         (elements (* 2 (length cells)))
         (responses (cond ((phase-response-p phase-responses)
                           (make-array elements :initial-element phase-responses))
                          ((and (proper-sequence-p phase-responses)
                                (= (length phase-responses) elements)
                                (every #'phase-response-p phase-responses))
                           (coerce phase-responses 'simple-vector))
                          (t (argument-fail 'make-processor 'phase-responses phase-responses
                                            (format nil "a phase response, or a sequence of ~D" elements))))))
    (%make-processor
     :name (copy-seq name) :modes modes :layout layout :convention convention
     :cell-modes (coerce cells 'simple-vector)
     :phase-responses (copy-seq responses)
     :coupler-errors (and coupler-errors
                          (if (realp coupler-errors)
                              (argument-fail 'make-processor 'coupler-errors coupler-errors
                                             (format nil "NIL or a sequence of ~D angles" elements))
                              (real-vector 'make-processor 'coupler-errors coupler-errors elements
                                           (- (/ +pi+ 4)) (/ +pi+ 4))))
     :crosstalk (check-crosstalk crosstalk elements)
     :facet-loss (check-real 'make-processor 'facet-loss facet-loss 0 100)
     :propagation-loss (check-real 'make-processor 'propagation-loss propagation-loss 0 10)
     :path-lengths (coerce (real-vector 'make-processor 'path-lengths path-lengths modes 0 100) 'simple-vector)
     :excess-loss (coerce (real-vector 'make-processor 'excess-loss excess-loss modes 0 100) 'simple-vector)
     :sources (copy-tree sources))))

;;; ------------------------------------------------------------------
;;; F7.1  Element phases and the transfer matrix

(defun check-processor (operator processor)
  "Signal ARGUMENT-ERROR unless PROCESSOR is a processor."
  (unless (processor-p processor)
    (argument-fail operator 'processor processor "a processor")))

(defun check-drives (operator processor drives)
  "DRIVES, a sequence of one real from 0 to 1000 per element of PROCESSOR,
as a fresh vector of double-floats."
  (let ((elements (processor-element-count processor)))
    (unless (and (proper-sequence-p drives) (= (length drives) elements)
                 (every (lambda (d) (and (realp d) (<= 0 d +largest-drive+))) drives))
      (argument-fail operator 'drives drives
                     (format nil "a sequence of ~D drives, reals from 0 to ~D" elements +largest-drive+)))
    (map 'vector (lambda (d) (if (< d 1d-30) 0d0 (coerce d 'double-float))) drives)))

(defun heater-phases (processor drives)
  "The heater phase of each element of PROCESSOR at DRIVES (checked)."
  (map 'vector #'heater-phase (processor-phase-responses processor) drives))

(defun phases-from-heaters (processor heaters)
  "The phase of each element: its offset, its heater phase, and the
crosstalk from the others' heater phases."
  (let* ((n (length heaters))
         (x (processor-crosstalk processor))
         (phases (make-array n :element-type 'double-float)))
    (dotimes (k n phases)
      (setf (aref phases k)
            (+ (phase-response-offset (aref (processor-phase-responses processor) k))
               (aref heaters k)
               (if x
                   (loop for j below n sum (* (aref x k j) (aref heaters j)) into s
                         finally (return (+ 0d0 s)))
                   0d0))))))

(defun element-phases (processor drives)
  "The phase of each element of PROCESSOR, in radians, when its elements
are driven at DRIVES, a sequence of one real from 0 to 1000 per element:
offset + heater phase + crosstalk, as a fresh vector of double-floats.
Element 2k is cell k's tunable beam splitter (internal phase), element
2k+1 its phase shifter."
  (check-processor 'element-phases processor)
  (phases-from-heaters processor (heater-phases processor (check-drives 'element-phases processor drives))))

(defun checked-phases (operator processor drives)
  "The element phases of PROCESSOR at DRIVES, the drives checked for OPERATOR."
  (phases-from-heaters processor (heater-phases processor (check-drives operator processor drives))))

(defun coupler (a)
  "The entries c and i s of the directional coupler B(A) = [[c, i s], [i s, c]]."
  (values (complex (cos a) 0d0) (complex 0d0 (sin a))))

(defun tbs-entries (psi e1 e2)
  "The entries of the tunable beam splitter (-i) B(pi/4 + E2) diag(e^(i
PSI), 1) B(pi/4 + E1) diag(1, -1)."
  (multiple-value-bind (c1 s1) (coupler (+ (/ +pi+ 4) e1))
    (multiple-value-bind (c2 s2) (coupler (+ (/ +pi+ 4) e2))
      (let* ((p (cis psi))
             ;; M = B2 diag(p, 1) B1, entry by entry.
             (m11 (+ (* c2 p c1) (* s2 s1)))
             (m12 (+ (* c2 p s1) (* s2 c1)))
             (m21 (+ (* s2 p c1) (* c2 s1)))
             (m22 (+ (* s2 p s1) (* c2 c1))))
        ;; (-i) M diag(1, -1).
        (values (* #C(0d0 -1d0) m11) (* #C(0d0 1d0) m12)
                (* #C(0d0 -1d0) m21) (* #C(0d0 1d0) m22))))))

(defun cell-entries (psi phi e1 e2 convention)
  "The 2 x 2 matrix of a processor cell: tunable beam splitter at internal
phase PSI with coupler errors E1 and E2, and phase shifter PHI, in
CONVENTION."
  (multiple-value-bind (a b c d) (tbs-entries psi e1 e2)
    (let ((e (cis phi)))
      (ecase convention
        (:tbs-then-ps (values (* e a) (* e b) c d))
        (:ps-then-tbs (values (* a e) b (* c e) d))))))

(defun amplitude (db)
  "The amplitude transmission of a power loss of DB decibels."
  (expt 10d0 (/ db -20d0)))

(defun output-loss (processor mode)
  "The loss in dB from the start of MODE's path to the output fibre."
  (+ (processor-facet-loss processor)
     (* (processor-propagation-loss processor) (aref (processor-path-lengths processor) mode))
     (aref (processor-excess-loss processor) mode)))

(deftype entries ()
  "A complex matrix as MAKE-COMPLEX-MATRIX makes it, for the loops below."
  '(simple-array (complex double-float) (* *)))

(defun mix-rows (u m a b c d)
  "Multiply the rows M and M + 1 of U by the 2 x 2 matrix [[A, B], [C, D]]."
  (declare (type entries u) (type (complex double-float) a b c d)
           (type (integer 0 (#.array-dimension-limit)) m) (optimize speed))
  (dotimes (j (array-dimension u 1))
    (let ((x (aref u m j)) (y (aref u (1+ m) j)))
      (setf (aref u m j) (flush (+ (* a x) (* b y)))
            (aref u (1+ m) j) (flush (+ (* c x) (* d y)))))))

(defun transfer-from-phases (processor phases)
  "The transfer matrix of PROCESSOR with its elements at PHASES."
  (let* ((n (processor-modes processor))
         (convention (processor-convention processor))
         (errors (processor-coupler-errors processor))
         (in (amplitude (processor-facet-loss processor)))
         (u (make-complex-matrix n n)))
    (declare (type fixnum n) (type entries u) (type double-float in))
    (dotimes (i n) (setf (aref u i i) (complex in 0d0)))
    (loop for m across (processor-cell-modes processor)
          for k from 0
          do (multiple-value-bind (a b c d)
                 (cell-entries (aref phases (* 2 k)) (aref phases (1+ (* 2 k)))
                               (if errors (aref errors (* 2 k)) 0d0)
                               (if errors (aref errors (1+ (* 2 k))) 0d0)
                               convention)
               (mix-rows u m (flush a) (flush b) (flush c) (flush d))))
    (dotimes (i n u)
      (let ((out (amplitude (output-loss processor i))))
        (declare (type double-float out))
        (dotimes (j n) (setf (aref u i j) (flush (* out (aref u i j)))))))))

(defun transfer-matrix (processor drives)
  "The N x N transfer matrix T of PROCESSOR, N its modes, with its
elements driven at DRIVES, a sequence of one real from 0 to 1000 per
element: T[i, j] is the amplitude from input fibre j to output fibre i.
It is the product of the cells, from input to output, each its tunable
beam splitter (a Mach-Zehnder with the processor's coupler errors) and
phase shifter at the ELEMENT-PHASES, between the input facet's loss and
each output's facet, propagation and excess loss.  T is unitary times
that loss, so a contraction."
  (check-processor 'transfer-matrix processor)
  (transfer-from-phases processor (checked-phases 'transfer-matrix processor drives)))
(defun cell-transfer-matrix (processor cell drives)
  "The 2 x 2 matrix of cell CELL of PROCESSOR (a cell number from 0, in the
order of PROCESSOR-CELL-MODES) when the processor's elements are driven at
DRIVES: its tunable beam splitter, with the processor's coupler errors,
and phase shifter at their ELEMENT-PHASES (crosstalk included), acting on
the modes m and m + 1, m the cell's entry of PROCESSOR-CELL-MODES.  The
matrix leaves out the processor's loss, so it is unitary; TRANSFER-MATRIX
is the product of the cells between the loss.  Entries with parts below
1e-120 count as 0."
  (check-processor 'cell-transfer-matrix processor)
  (let ((cells (length (processor-cell-modes processor))))
    (unless (and (integerp cell) (< -1 cell cells))
      (argument-fail 'cell-transfer-matrix 'cell cell
                     (format nil "a cell number, an integer from 0 below ~D" cells)))
    (let ((phases (checked-phases 'cell-transfer-matrix processor drives))
          (errors (processor-coupler-errors processor))
          (m (make-complex-matrix 2 2)))
      (multiple-value-bind (a b c d)
          (cell-entries (aref phases (* 2 cell)) (aref phases (1+ (* 2 cell)))
                        (if errors (aref errors (* 2 cell)) 0d0)
                        (if errors (aref errors (1+ (* 2 cell))) 0d0)
                        (processor-convention processor))
        (setf (aref m 0 0) (flush a) (aref m 0 1) (flush b)
              (aref m 1 0) (flush c) (aref m 1 1) (flush d)))
      m)))


(defun insertion-loss (processor &optional drives)
  "PROCESSOR's insertion loss in dB, averaged over its inputs, and the
list of each input's loss.  With DRIVES, input j's loss is -10 log10 of
the power that reaches the outputs, from column j of the TRANSFER-MATRIX;
without, it is the loss along mode j's own path: twice the facet loss
plus mode j's propagation and excess loss."
  (check-processor 'insertion-loss processor)
  (let* ((n (processor-modes processor))
         (losses
           (if drives
               (let ((u (transfer-matrix processor drives)))
                 (loop for j below n
                       collect (* -10d0 (log (max (loop for i below n sum (expt (abs (aref u i j)) 2))
                                                  1d-300)
                                             10d0))))
               (loop for j below n
                     collect (+ (processor-facet-loss processor) (output-loss processor j))))))
    (values (/ (reduce #'+ losses) n) losses)))

;;; ------------------------------------------------------------------
;;; F7.1, F7.3  Drives for a mesh

(defun solve-real (a b)
  "The solution x of A x = B, A an n x n array of double-floats and B a
vector, by Gaussian elimination with partial pivoting; NIL when A is
singular.  A and B are not changed."
  (let* ((n (length b))
         (m (make-array (list n (1+ n)) :element-type 'double-float)))
    (declare (type (integer 0 (#.array-dimension-limit)) n) (type (simple-array double-float (* *)) a m)
             (type parts b))
    (dotimes (i n)
      (dotimes (j n) (setf (aref m i j) (aref a i j)))
      (setf (aref m i n) (aref b i)))
    (dotimes (col n)
      (let ((pivot (loop with best = col
                         for r from col below n
                         when (> (abs (aref m r col)) (abs (aref m best col))) do (setf best r)
                         finally (return best))))
        (when (< (abs (aref m pivot col)) 1d-200) (return-from solve-real nil))
        (unless (= pivot col)
          (dotimes (j (1+ n)) (rotatef (aref m col j) (aref m pivot j))))
        (loop for r from (1+ col) below n
              do (let ((f (flush (/ (aref m r col) (aref m col col)))))
                   (unless (zerop f)
                     (loop for j from col to n
                           do (setf (aref m r j) (flush (- (aref m r j) (flush (* f (aref m col j))))))))))))
    (let ((x (make-array n :element-type 'double-float)))
      (loop for i from (1- n) downto 0
            do (setf (aref x i)
                     (flush (/ (- (aref m i n) (loop for j from (1+ i) below n sum (flush (* (aref m i j) (aref x j))) of-type double-float))
                               (aref m i i)))))
      x)))

(defconstant +heater-margin+ 0.5d0
  "The smallest heater phase MESH-DRIVES asks for, in radians: an element
whose phase is reached at a smaller heater phase gets 2 pi more, so that
PROGRAM-UNITARY can move it both ways.  (With an exponent above 1, the
phase barely moves near drive 0.)")

(defun heaters-for (processor phases)
  "Heater phases, all at least +HEATER-MARGIN+, that give each element
its PHASES modulo 2 pi, inverting the offsets and the crosstalk."
  (let* ((n (length phases))
         (x (processor-crosstalk processor))
         (two-pi (* 2 +pi+))
         (want (make-array n :element-type 'double-float)))
    (dotimes (k n)
      (let ((offset (phase-response-offset (aref (processor-phase-responses processor) k))))
        (setf (aref want k) (+ +heater-margin+ (mod (- (aref phases k) offset +heater-margin+) two-pi)))))
    (if (null x)
        want
        (let ((a (make-array (list n n) :element-type 'double-float)))
          (dotimes (i n) (dotimes (j n) (setf (aref a i j) (+ (if (= i j) 1d0 0d0) (aref x i j)))))
          ;; A heater phase that comes out below the margin gets 2 pi more
          ;; asked of it, which the others then compensate; a few rounds
          ;; settle it.
          (loop repeat (+ 4 n)
                do (let ((h (solve-real a want)))
                     (unless h
                       (argument-fail 'mesh-drives 'processor processor
                                      "a processor whose crosstalk leaves its elements independent"))
                     (let ((negative (loop for k below n when (< (aref h k) +heater-margin+) collect k)))
                       (if negative
                           (dolist (k negative) (incf (aref want k) two-pi))
                           (return h))))
                finally (argument-fail 'mesh-drives 'processor processor
                                       "a processor whose crosstalk allows heater phases of at least 0.5 rad"))))))

(defun mesh-element-phases (operator processor mesh)
  "The element phases that set PROCESSOR's cells to MESH's cells: pi - 2
theta for each tunable beam splitter and phi for each phase shifter."
  (unless (mesh-p mesh) (argument-fail operator 'mesh mesh "a mesh"))
  (unless (and (= (mesh-modes mesh) (processor-modes processor))
               (eq (mesh-convention mesh) (processor-convention processor))
               (equal (map 'list #'mesh-cell-mode (mesh-cells mesh))
                      (coerce (processor-cell-modes processor) 'list)))
    (argument-fail operator 'mesh mesh
                   (format nil "a mesh of ~D modes in the ~S convention with its cells at the ~(~A~) positions"
                           (processor-modes processor) (processor-convention processor)
                           (processor-layout processor))))
  ;; A perfect cell is D(phi') e^(i psi/2) R(theta) (:TBS-THEN-PS) or
  ;; e^(i psi/2) R(theta) D(phi') (:PS-THEN-TBS).  A diagonal DELTA of phases
  ;; is carried from the side that must match (the output, or the input) to
  ;; the free side: at each cell, with (x, y) DELTA's phases on its modes,
  ;; DELTA W' = C DELTA' (or W' DELTA = DELTA' C) for the mesh's cell C when
  ;; e^(i phi') = e^(i phi) y/x, and DELTA' has y e^(i psi/2) on both modes.
  (let* ((cells (mesh-cells mesh))
         (count (length cells))
         (phases (make-array (* 2 count) :element-type 'double-float))
         (delta (make-array (mesh-modes mesh) :initial-element #C(1d0 0d0))))
    (dolist (k (if (eq (mesh-convention mesh) :tbs-then-ps)
                   (loop for k from (1- count) downto 0 collect k)
                   (loop for k below count collect k)))
      (let* ((cell (aref cells k))
             (m (mesh-cell-mode cell))
             (psi (- +pi+ (* 2 (mesh-cell-theta cell))))
             (x (aref delta m))
             (y (aref delta (1+ m)))
             (p (* y (cis (/ psi 2)))))
        (setf (aref phases (* 2 k)) psi
              (aref phases (1+ (* 2 k))) (+ (mesh-cell-phi cell) (phase (/ y x)))
              (aref delta m) p
              (aref delta (1+ m)) p)))
    phases))

(defun mesh-drives (processor mesh)
  "Drives that set PROCESSOR's elements to the cells of MESH, a mesh of
as many modes with its cells at the processor's positions and in its
convention, as the decompositions give: each tunable beam splitter to
internal phase pi - 2 theta and each phase shifter to phi plus the phases
that the beam splitters' common phases move onto it, modulo 2 pi, with the
phase responses and the crosstalk inverted exactly.  Without coupler
errors the processor then realises the mesh's unitary times its loss, up
to phases on its free side.  The mesh's
layer of single-mode phases is not realised (a processor has none).
Coupler errors are not compensated; PROGRAM-UNITARY refines for them.
Returns a fresh vector of drives."
  (check-processor 'mesh-drives processor)
  (let* ((heaters (heaters-for processor (mesh-element-phases 'mesh-drives processor mesh)))
         (drives (map 'vector #'drive-for (processor-phase-responses processor) heaters)))
    (when (find-if (lambda (d) (> d +largest-drive+)) drives)
      (argument-fail 'mesh-drives 'processor processor
                     (format nil "a processor whose phase responses reach 2 pi within drive ~D" +largest-drive+)))
    drives))

;;; ------------------------------------------------------------------
;;; F7.3  Programming under imperfections

(defun check-target (operator processor target)
  "Signal ARGUMENT-ERROR unless TARGET is a square complex matrix of
PROCESSOR's size, and NOT-UNITARY unless it is unitary."
  (unless (and (complex-matrix-p target)
               (equal (array-dimensions target) (list (processor-modes processor) (processor-modes processor))))
    (argument-fail operator 'target target
                   (format nil "a ~D x ~D complex matrix" (processor-modes processor) (processor-modes processor))))
  (ensure-unitary target :operator operator))

(defun loss-scaled-target (processor target)
  "TARGET with PROCESSOR's input and output loss applied: the transfer
matrix a perfect processor of that loss would have."
  (let* ((n (processor-modes processor))
         (in (amplitude (processor-facet-loss processor)))
         (v (make-complex-matrix n n)))
    (dotimes (i n v)
      (let ((out (amplitude (output-loss processor i))))
        (dotimes (j n) (setf (aref v i j) (flush (* in out (flush (aref target i j))))))))))

(defun phase-fitted (processor transfer scaled)
  "SCALED with a phase on each column (:TBS-THEN-PS) or row (:PS-THEN-TBS)
chosen to bring it closest to TRANSFER: the phases a processor cannot set
and no counting experiment sees."
  (let* ((n (processor-modes processor))
         (columns (eq (processor-convention processor) :tbs-then-ps))
         (fitted (make-complex-matrix n n)))
    (declare (type fixnum n) (type entries transfer scaled fitted))
    (dotimes (a n fitted)
      (let* ((overlap (let ((s #C(0d0 0d0)))
                        (declare (type (complex double-float) s))
                        (dotimes (b n s)
                          (incf s (if columns
                                      (* (conjugate (aref scaled b a)) (aref transfer b a))
                                      (* (conjugate (aref scaled a b)) (aref transfer a b)))))))
             (e (if (zerop (flush overlap)) #C(1d0 0d0) (flush (/ overlap (abs (flush overlap)))))))
        (declare (type (complex double-float) overlap e))
        (dotimes (b n)
          (if columns
              (setf (aref fitted b a) (flush (* e (aref scaled b a))))
              (setf (aref fitted a b) (flush (* e (aref scaled a b))))))))))

(defun relative-distance (transfer fitted)
  "||TRANSFER - FITTED||_F / ||FITTED||_F; FITTED is a unitary scaled by
loss of at most 1300 dB a mode, so its norm is never 0."
  (let ((num 0d0) (den 0d0))
    (dotimes (i (array-total-size transfer))
      (incf num (expt (abs (flush (- (row-major-aref transfer i) (row-major-aref fitted i)))) 2))
      (incf den (expt (abs (row-major-aref fitted i)) 2)))
    (sqrt (/ num den))))

(defun programming-distance (processor drives target)
  "How far PROCESSOR at DRIVES is from realising the unitary TARGET: the
Frobenius distance from its TRANSFER-MATRIX to TARGET with the
processor's loss applied and the phases it cannot set (on the inputs in
the :TBS-THEN-PS convention, on the outputs in :PS-THEN-TBS) chosen
best, relative to that matrix's norm.  0 for a perfect match."
  (check-processor 'programming-distance processor)
  (check-target 'programming-distance processor target)
  (let ((transfer (transfer-matrix processor drives)))
    (relative-distance transfer (phase-fitted processor transfer (loss-scaled-target processor target)))))

(defun residual (processor drives scaled)
  "The residual vector (real and imaginary parts of T - fitted target) of
PROCESSOR at DRIVES, and the cost, its squared norm."
  (let* ((transfer (transfer-from-phases processor (phases-from-heaters processor (heater-phases processor drives))))
         (fitted (phase-fitted processor transfer scaled))
         (size (array-total-size transfer))
         (r (make-parts (* 2 size)))
         (cost 0d0))
    (declare (type entries transfer fitted) (type fixnum size) (type parts r) (type double-float cost))
    (dotimes (i size)
      (let ((z (flush (- (row-major-aref transfer i) (row-major-aref fitted i)))))
        (setf (aref r (* 2 i)) (realpart z) (aref r (1+ (* 2 i))) (imagpart z))))
    (dotimes (i (* 2 size))
      (incf cost (* (aref r i) (aref r i))))
    (values r cost)))

(defun jacobian (processor drives scaled r step)
  "The forward-difference Jacobian of RESIDUAL at DRIVES, where it is R: the
derivative by drive k in the M entries from k M on, M the length of R.  A
drive that STEP would take past the largest is stepped down instead."
  (declare (type parts drives r) (type double-float step))
  (let* ((m (length r))
         (p (length drives))
         (jac (make-parts (* m p))))
    ;; one task a drive, which sets only its own column
    (map-tasks (lambda (k)
                 (declare (type fixnum k))
                 (let* ((d (copy-seq drives))
                        (h (if (> (+ (aref d k) step) +largest-drive+) (- step) step))
                        (base (* k m)))
                   (declare (type parts d) (type fixnum base) (type double-float h))
                   (incf (aref d k) h)
                   (let ((rk (residual processor d scaled)))
                     (declare (type parts rk))
                     (dotimes (i m)
                       (setf (aref jac (+ base i)) (flush (/ (- (aref rk i) (aref r i)) h)))))))
               p (* 30 (expt (processor-modes processor) 3)))
    jac))

(defun normal-equations (jac r)
  "J^T J, a square array, and -J^T R, a vector, for the JACOBIAN JAC and the
residual R, which isn't empty: what a least-squares step solves."
  (declare (type parts jac r) (optimize speed))
  (let* ((m (length r))
         (p (floor (length jac) m))
         (jtj (make-array (list p p) :element-type 'double-float))
         (jtr (make-parts p)))
    (declare (type (integer 0 (#.array-dimension-limit)) p)
             ;; without this, Clozure CL 1.14 takes the sum below for the array
             (type (simple-array double-float (* *)) jtj))
    ;; one task a row, from the diagonal on, and its mirror: each entry is one
    ;; whole sum, so that its rounding doesn't depend on who computes it
    (map-tasks (lambda (a)
                 (declare (type (integer 0 (#.array-dimension-limit)) a))
                 (let ((base-a (* a m)))
                   (declare (type fixnum base-a))
                   (setf (aref jtr a)
                         (- (let ((s 0d0))
                              (declare (type double-float s))
                              (dotimes (i m s) (incf s (* (aref jac (+ base-a i)) (aref r i)))))))
                   (loop for b of-type fixnum from a below p
                         do (let ((base-b (* b m)) (s 0d0))
                              (declare (type fixnum base-b) (type double-float s))
                              (dotimes (i m)
                                (incf s (* (aref jac (+ base-a i)) (aref jac (+ base-b i)))))
                              (setf (aref jtj a b) s (aref jtj b a) s)))))
               p (floor (* p m) 4))
    (values jtj jtr)))

(defun refine (processor drives scaled iterations)
  "Levenberg-Marquardt refinement of DRIVES toward SCALED, with a
forward-difference Jacobian; drives stay from 0 to the largest drive.
Returns the refined drives."
  (let* ((p (length drives))
         (drives (coerce drives 'parts))
         (lambda 1d-3)
         (step 1d-7))
    (multiple-value-bind (r cost) (residual processor drives scaled)
      (loop repeat iterations
            until (< cost 1d-26)
            do (multiple-value-bind (jtj jtr) (normal-equations (jacobian processor drives scaled r step) r)
                 (declare (type (simple-array double-float (* *)) jtj))
                 (loop repeat 12
                       do (let ((damped (make-array (list p p) :element-type 'double-float)))
                            (dotimes (a p)
                              (dotimes (b p) (setf (aref damped a b) (aref jtj a b)))
                              (incf (aref damped a a) (* lambda (+ (aref jtj a a) 1d-12))))
                            (let ((delta (solve-real damped jtr)))
                              (when delta
                                (let ((trial (make-array p :element-type 'double-float)))
                                  (dotimes (k p)
                                    (setf (aref trial k)
                                          (min (coerce +largest-drive+ 'double-float)
                                               (max 0d0 (+ (aref drives k) (aref delta k))))))
                                  (multiple-value-bind (r2 cost2) (residual processor trial scaled)
                                    (when (< cost2 cost)
                                      (setf drives trial r r2 cost cost2
                                            lambda (max 1d-12 (/ lambda 10)))
                                      (return)))))
                              (setf lambda (* lambda 10))))
                       finally (return-from refine drives)))))
    drives))

(defun program-unitary (processor target &key (iterations 20))
  "Drives for PROCESSOR whose transfer matrix best matches the unitary
TARGET, an N x N complex matrix, N the processor's modes: start from the
decomposition of TARGET in the processor's layout and convention, set by
MESH-DRIVES (which inverts the phase responses and the crosstalk), then
refine by up to ITERATIONS Levenberg-Marquardt steps, a non-negative
integer, on PROGRAMMING-DISTANCE, with a forward-difference Jacobian.
This is a generic local method, not QuiX's (whose compensation is
unpublished): it finds a local optimum near the ideal phases, and a step
that would make a drive negative stops at 0.  Returns the drives, a
fresh vector, the PROGRAMMING-DISTANCE they reach and that of the
starting drives.  Each step costs one transfer matrix per element, so
large processors take time.  With coupler errors a target may be out of
reach (a Mach-Zehnder whose couplers aren't 50:50 can't fully extinguish
a mode) or the search may stop in a local optimum; the distance returned
says how close it came, and it is never above the starting distance.
Signals ARGUMENT-ERROR for an argument of
the wrong kind and NOT-UNITARY when TARGET isn't unitary."
  (check-processor 'program-unitary processor)
  (check-target 'program-unitary processor target)
  (unless (typep iterations '(integer 0 10000))
    (argument-fail 'program-unitary 'iterations iterations "an integer from 0 to 10000"))
  (let* ((mesh (if (eq (processor-layout processor) :clements)
                   (clements-decomposition target :convention (processor-convention processor))
                   (reck-decomposition target :convention (processor-convention processor))))
         (start (mesh-drives processor mesh))
         (scaled (loss-scaled-target processor target))
         (drives (if (plusp iterations) (refine processor (copy-seq start) scaled iterations) start)))
    (flet ((distance (d)
             (let ((transfer (transfer-from-phases processor (phases-from-heaters processor (heater-phases processor d)))))
               (relative-distance transfer (phase-fitted processor transfer scaled)))))
      (values (copy-seq drives) (distance drives) (distance start)))))

;;; ------------------------------------------------------------------
;;; Control units: what decides mid-run (ROADMAP.md, 0.7.0)

(defstruct (control-unit (:constructor %make-control-unit) (:copier nil))
  "What reads detectors and sets phase shifters while the light waits.  See
MAKE-CONTROL-UNIT."
  (name "" :type string :read-only t)
  (inputs nil :type (or null (integer 0)) :read-only t)
  (outputs nil :type (or null (integer 0)) :read-only t)
  (delay 0d0 :type double-float :read-only t)
  (line-loss 0.2d0 :type double-float :read-only t)
  (line-index 1.468d0 :type double-float :read-only t)
  (sources '() :type list :read-only t))

(setf (documentation 'control-unit-p 'function) "True when the argument is a control unit."
      (documentation 'control-unit-name 'function) "The control unit's name, a string."
      (documentation 'control-unit-inputs 'function) "How many detectors the control unit can read, or NIL for any number."
      (documentation 'control-unit-outputs 'function) "How many phase shifters the control unit can set, or NIL for any number."
      (documentation 'control-unit-delay 'function) "The time from a detector's signal to settled phase shifters, in ns."
      (documentation 'control-unit-line-loss 'function) "The loss of the line the light waits in, in dB per km."
      (documentation 'control-unit-line-index 'function) "The group index of the line the light waits in."
      (documentation 'control-unit-sources 'function) "Where each of the control unit's figures comes from, a list as PROCESSOR-SOURCES gives.")

(defun make-control-unit (&key (name "") inputs outputs (delay 0) (line-loss 0.2d0) (line-index 1.468d0) sources)
  "The electronics of a feed-forward device: it reads up to INPUTS detectors
and sets up to OUTPUTS phase shifters, each a non-negative integer or NIL, the
default, for any number, DELAY after the detectors fire (ns, from 0, the
default, to 1e9).  The light spends the delay in a line of LINE-LOSS (dB per
km, from 0 to 1e6) and the group index LINE-INDEX (from 1 to 10); the defaults,
0.2 dB per km and 1.468, are typical of telecom fibre and assumptions.  NAME is
a string, and SOURCES a list of (parameter value status source) entries, as the
presets give.

Phase noise while the light waits is not modelled.  Signals ARGUMENT-ERROR for
anything else."
  (flet ((fail (name value expected) (argument-fail 'make-control-unit name value expected)))
    (unless (stringp name) (fail 'name name "a string"))
    (unless (typep inputs '(or null (integer 0))) (fail 'inputs inputs "NIL or a non-negative integer"))
    (unless (typep outputs '(or null (integer 0))) (fail 'outputs outputs "NIL or a non-negative integer"))
    (unless (proper-list-p sources) (fail 'sources sources "a list"))
    (%make-control-unit :name (copy-seq name) :inputs inputs :outputs outputs
                        :delay (check-real 'make-control-unit 'delay delay 0 1000000000)
                        :line-loss (check-real 'make-control-unit 'line-loss line-loss 0 1000000)
                        :line-index (check-real 'make-control-unit 'line-index line-index 1 10)
                        :sources (copy-tree sources))))

(defun control-unit-transmission (control)
  "The probability that a photon outlives waiting for the control unit CONTROL
once: exactly 1 without a delay, and 0 when it is below 1e-120."
  (unless (control-unit-p control)
    (argument-fail 'control-unit-transmission 'control control "a control unit (MAKE-CONTROL-UNIT)"))
  ;; light covers 0.299792458 m in a ns
  (let* ((kilometres (/ (* 0.299792458d-3 (control-unit-delay control)) (control-unit-line-index control)))
         (loss (* kilometres (control-unit-line-loss control))))
    (cond ((< loss 1d-30) 1d0)
          ((> loss 1200) 0d0)
          (t (expt 10 (- (/ loss 10)))))))

;;; ------------------------------------------------------------------
;;; F7.4  Simulated characterisation

(defun log-factorial (k)
  "log k! for a non-negative integer K: summed below 10, Stirling's series
(to 1/x^5, error below 1e-12) from 10."
  (if (< k 10)
      (loop for i from 2 to k sum (log (coerce i 'double-float)) into s finally (return (+ 0d0 s)))
      (let ((x (coerce (1+ k) 'double-float)))
        (+ (* (- x 0.5d0) (log x)) (- x) (* 0.5d0 (log (* 2 +pi+)))
           (/ 1 (* 12 x)) (- (/ 1 (* 360 (expt x 3)))) (/ 1 (* 1260 (expt x 5)))))))

(defun poisson (mean uniform)
  "A Poisson-distributed count of MEAN, a non-negative double-float: by
Knuth's product of uniforms below 10, and by Hormann's transformed
rejection with squeeze (PTRS; W. Hormann, Insurance: Mathematics and
Economics 12, 39-45, 1993; the paper was not read, and the constants
agree with gonum's implementation, which cites it) from 10, which draws
about two uniforms a count whatever the mean."
  (if (< mean 10)
      (let ((limit (exp (- mean)))
            (product (funcall uniform))
            (k 0))
        (loop while (> product limit)
              do (let ((u (funcall uniform)))
                   (setf product (if (< u 1d-200) 0d0 (* product u))))
                 (incf k))
        k)
      (let* ((smu (sqrt mean))
             (b (+ 0.931d0 (* 2.53d0 smu)))
             (a (+ -0.059d0 (* 0.02483d0 b)))
             (inverse-alpha (+ 1.1239d0 (/ 1.1328d0 (- b 3.4d0))))
             (vr (- 0.9277d0 (/ 3.6224d0 (- b 2))))
             (log-mean (log mean)))
        (loop
          (let* ((u (- (funcall uniform) 0.5d0))
                 (v (funcall uniform))
                 (us (- 0.5d0 (abs u))))
            (when (plusp us)
              (let ((k (floor (+ (* (+ (/ (* 2 a) us) b) u) mean 0.43d0))))
                (cond ((and (>= us 0.07d0) (<= v vr)) (return k))
                      ((or (< k 0) (and (< us 0.013d0) (> v us))))
                      ((zerop v) (return k))
                      ((<= (+ (log v) (log inverse-alpha) (- (log (+ (/ a (* us us)) b))))
                           (+ (- mean) (* k log-mean) (- (log-factorial k))))
                       (return k))))))))))

(defun gaussian (uniform)
  "A standard normal deviate by the Box-Muller transform."
  (let ((u (- 1d0 (funcall uniform))) (v (funcall uniform)))
    (* (sqrt (* -2d0 (log u))) (cos (* 2 +pi+ v)))))

(defun check-noise (operator photons detector-noise)
  "Check PHOTONS (NIL or a real from 1e-6 to 1e9) and
DETECTOR-NOISE (a real from 0 to 1e9)."
  (unless (or (null photons) (and (realp photons) (<= 1d-6 photons 1d9)))
    (argument-fail operator 'photons photons "NIL or a real from 1e-6 to 1e9"))
  (unless (and (realp detector-noise) (<= 0 detector-noise 1d9))
    (argument-fail operator 'detector-noise detector-noise "a real from 0 to 1e9")))

(defun measure (intensity photons detector-noise uniform)
  "A measured intensity, in units of PHOTONS, of the true INTENSITY (power
transmission): the Poisson count of mean PHOTONS * INTENSITY when PHOTONS
is given, plus Gaussian noise of standard deviation DETECTOR-NOISE (in
counts), over PHOTONS; INTENSITY itself, plus DETECTOR-NOISE, without."
  (let* ((scale (if photons (coerce photons 'double-float) 1d0))
         (counts (if photons (coerce (poisson (* scale intensity) uniform) 'double-float) intensity))
         (noisy (if (>= detector-noise 1d-30) (+ counts (flush (* detector-noise (gaussian uniform)))) counts)))
    (/ noisy scale)))

(defun characterise (processor drives &key photons (detector-noise 0)
                                          (random-state *random-state*) uniform)
  "|T| of PROCESSOR at DRIVES, estimated as QuiX characterises a
processor: coherent light into each input j in turn, the intensity at each
output i measured, and |T[i, j]| taken as the square root of that
intensity (0 if noise makes it negative).  PHOTONS, when given (a real
from 1e-6 to 1e9), is the mean number of photons each injection would put through a
lossless path, so each intensity is a Poisson count of mean PHOTONS
|T[i, j]|^2; DETECTOR-NOISE adds Gaussian noise of that standard
deviation, in counts (in units of the full power without PHOTONS).  With
neither, the estimate is |T| exactly.  Uniform numbers come from UNIFORM,
a function of no arguments returning reals in [0, 1), or else
RANDOM-STATE, a random state or a random stream.  Returns an N x N complex
matrix with real non-negative entries."
  (check-processor 'characterise processor)
  (check-noise 'characterise photons detector-noise)
  (let* ((transfer (transfer-matrix processor drives))
         (uniform (uniform-source 'characterise random-state uniform))
         (n (processor-modes processor))
         (estimate (make-complex-matrix n n)))
    (dotimes (j n estimate)
      (dotimes (i n)
        (let ((intensity (measure (expt (abs (aref transfer i j)) 2) photons detector-noise uniform)))
          (setf (aref estimate i j) (complex (sqrt (max intensity 0d0)) 0d0)))))))

(defun normalisations ()
  "The ways AMPLITUDE-FIDELITY can normalise a measured matrix, as a fresh
list: :COLUMNS (the default), :ROWS and NIL."
  (list :columns :rows nil))

(defun normalised-moduli (matrix normalise)
  "The entry-wise moduli of MATRIX, each column (:COLUMNS) or row (:ROWS)
scaled to unit norm, or as they are (NIL)."
  (let* ((r (array-dimension matrix 0)) (c (array-dimension matrix 1))
         (m (make-array (list r c) :element-type 'double-float)))
    (dotimes (i r) (dotimes (j c) (setf (aref m i j) (abs (flush (aref matrix i j))))))
    (flet ((norm-of (cells) (sqrt (loop for (i . j) in cells sum (expt (aref m i j) 2)))))
      (case normalise
        (:columns (dotimes (j c)
                    (let ((s (norm-of (loop for i below r collect (cons i j)))))
                      (unless (zerop s) (dotimes (i r) (setf (aref m i j) (/ (aref m i j) s)))))))
        (:rows (dotimes (i r)
                 (let ((s (norm-of (loop for j below c collect (cons i j)))))
                   (unless (zerop s) (dotimes (j c) (setf (aref m i j) (/ (aref m i j) s)))))))))
    m))

(defun amplitude-fidelity (target measured &key (normalise :columns))
  "QuiX's amplitude fidelity of the measured matrix MEASURED against the
unitary TARGET, both N x N complex matrices: F = (1/N) Tr(|TARGET+|
|MEASURED|), with |.| taken entry by entry, which is (1/N) times the sum
over i, j of |TARGET[i, j]| |MEASURED[i, j]| (Taballione et al., Quantum
7, 1071, 2023).  The paper does not say how the measured matrix is
normalised; NORMALISE :COLUMNS (the default, an assumption) scales each
column of |MEASURED| to unit norm, as from each input's output intensity
distribution, :ROWS each row, and NIL none.  F is 1 when the moduli match
and at most 1 when they are normalised.  Entries with parts below 1e-120
count as 0.  Signals ARGUMENT-ERROR for an
argument of the wrong kind or size, and NOT-UNITARY when TARGET isn't
unitary."
  (unless (and (complex-matrix-p target) (= (array-dimension target 0) (array-dimension target 1)))
    (argument-fail 'amplitude-fidelity 'target target "a square complex matrix"))
  (ensure-unitary target :operator 'amplitude-fidelity)
  (unless (and (complex-matrix-p measured) (equal (array-dimensions measured) (array-dimensions target)))
    (argument-fail 'amplitude-fidelity 'measured measured
                   (format nil "a complex matrix of dimensions ~S" (array-dimensions target))))
  (unless (member normalise (normalisations))
    (argument-fail 'amplitude-fidelity 'normalise normalise "one of :COLUMNS, :ROWS or NIL"))
  (let ((n (array-dimension target 0))
        (m (normalised-moduli measured normalise)))
    (if (zerop n)
        1d0
        (/ (loop for i below n
                 sum (loop for j below n sum (* (abs (flush (aref target i j))) (aref m i j))))
           n))))

(defun reconstruct-transfer-matrix (processor drives &key photons (detector-noise 0)
                                                        (random-state *random-state*) uniform)
  "The complex transfer matrix of PROCESSOR at DRIVES, reconstructed from
simulated coherent-light measurements, up to a phase on each output:
first |T| from each input alone, as CHARACTERISE; then, for every pair
of inputs k < j, light of equal power 1/2 into both, with relative phase
0 and then pi/2, whose output intensities give Re and Im of conj(T[i, k])
T[i, j] (a variant of Rahimi-Keshari et al.'s two-input method, Optics
Express 21, 13450, 2013, which pairs input 1 with each other input and
scans the relative phase).  Row i is then fixed by making its entry of largest measured
modulus, at column k_i, real and positive: T[i, j] = conj(T[i, k_i])
T[i, j] / |T[i, k_i]|.  The result equals D T for a diagonal D of unit
phases when there is no noise; measured intensities below 1e-120 count
as 0.  PHOTONS, DETECTOR-NOISE, RANDOM-STATE and
UNIFORM are as for CHARACTERISE, PHOTONS counting each injection's light.
Returns an N x N complex matrix."
  (check-processor 'reconstruct-transfer-matrix processor)
  (check-noise 'reconstruct-transfer-matrix photons detector-noise)
  (let* ((transfer (transfer-matrix processor drives))
         (uniform (uniform-source 'reconstruct-transfer-matrix random-state uniform))
         (n (processor-modes processor))
         (single (make-array (list n n) :element-type 'double-float))
         (result (make-complex-matrix n n)))
    (flet ((intensity (i k a j b)
             ;; Output I of amplitude A into input K and B into input J.
             (flush (measure (expt (abs (flush (+ (* a (aref transfer i k)) (* b (aref transfer i j))))) 2)
                             photons detector-noise uniform))))
      (dotimes (j n)
        (dotimes (i n)
          (setf (aref single i j) (max (intensity i j 1d0 j 0d0) 0d0))))
      (let ((cross (make-hash-table :test #'equal))
            (h (sqrt 0.5d0)))
        ;; I(chi) = (|T_ik|^2 + |T_ij|^2)/2 + Re(conj(T_ik) T_ij e^(i chi)),
        ;; so chi = 0 gives Re z and chi = pi/2 gives -Im z, z = conj(T_ik) T_ij.
        (dotimes (k n)
          (loop for j from (1+ k) below n
                do (dotimes (i n)
                     (let* ((base (/ (+ (aref single i k) (aref single i j)) 2))
                            (re (flush (- (intensity i k h j h) base)))
                            (im (flush (- base (intensity i k h j (complex 0d0 h))))))
                       (setf (gethash (list i k j) cross) (complex re im))))))
        (dotimes (i n result)
          (let* ((k (loop with best = 0 for c from 1 below n
                          when (> (aref single i c) (aref single i best)) do (setf best c)
                          finally (return best)))
                 (modulus (sqrt (aref single i k))))
            (dotimes (j n)
              (setf (aref result i j)
                    (cond ((zerop modulus) #C(0d0 0d0))
                          ((= j k) (complex modulus 0d0))
                          ((< k j) (flush (/ (gethash (list i k j) cross) modulus)))
                          ;; z(j, k) = conj(T_ij) T_ik, so conj(T_ik) T_ij is its conjugate.
                          (t (flush (/ (conjugate (gethash (list i j k) cross)) modulus))))))))))))

;;; ------------------------------------------------------------------
;;; F7.2  Presets

(defun db-check (operator name value)
  "VALUE, a real from 0 to 100, as a double-float."
  (check-real operator name value 0 100))

(defun quix-20-mode-processor (&key (path-length 3) excess-loss coupler-errors crosstalk
                                   (phase-responses +identity-response+))
  "A model of QuiX's 20-mode Si3N4 processor (Taballione et al., Quantum
7, 1071, 2023): 20 modes, 190 cells in a square (Clements) mesh, each a
tunable beam splitter then a phase shifter (:TBS-THEN-PS), 380 elements;
0.9 dB per facet, 0.07 dB/cm propagation, and an insertion loss of 2.9 dB
on average.  Published figures not modelled (the 97.4 % and 99.5 %
amplitude fidelities, the 98 % HOM visibility) are in its sources too.

Unpublished, so assumptions for the user to set: PATH-LENGTH, each mode's
length in cm, from 0 to 100 (default 3, the chip's longer side, 30 mm); EXCESS-LOSS, dB
per mode (default derived so the total is the published 2.9 dB:
2.9 - 2 x 0.9 - 0.07 x PATH-LENGTH, which must not be negative);
COUPLER-ERRORS and CROSSTALK (default none) and PHASE-RESPONSES (default
the identity), as MAKE-PROCESSOR takes them."
  (let* ((length (check-real 'quix-20-mode-processor 'path-length path-length 0 100))
         (derived (- 2.9d0 (* 2 0.9d0) (* 0.07d0 length)))
         (excess (if excess-loss
                     (db-check 'quix-20-mode-processor 'excess-loss excess-loss)
                     (if (< derived 0)
                         (argument-fail 'quix-20-mode-processor 'path-length path-length
                                        "a path length of at most 1.1/0.07 cm, so the published 2.9 dB holds")
                         derived))))
    (make-processor
     20 :name "QuiX 20-mode Si3N4 processor (Taballione et al. 2023)"
        :layout :clements :convention :tbs-then-ps
        :phase-responses phase-responses :coupler-errors coupler-errors :crosstalk crosstalk
        :facet-loss 0.9d0 :propagation-loss 0.07d0 :path-lengths length :excess-loss excess
        :sources
        (let ((paper "Taballione et al., Quantum 7, 1071 (2023), arXiv:2203.01801 v5"))
          (list (list :modes 20 :published paper)
                (list :cells 190 :published paper)
                (list :elements 380 :published paper)
                (list :layout :clements :published (joined paper ": a universal square interferometer, citing Clements et al. 2016"))
                (list :convention :tbs-then-ps :published (joined paper ": a TBS followed by a PS"))
                (list :insertion-loss-db 2.9d0 :published (joined paper ": (2.9 +- 0.2) dB, averaged over all modes"))
                (list :facet-loss-db 0.9d0 :published paper)
                (list :propagation-loss-db-per-cm 0.07d0 :published (joined paper ": at 1562 nm"))
                (list :amplitude-fidelity-haar 0.974d0 :published (joined paper ": 1000 Haar-random matrices; not reproduced by the model"))
                (list :amplitude-fidelity-permutation 0.995d0 :published (joined paper ": 190 permutation matrices; not reproduced by the model"))
                (list :hom-visibility 0.98d0 :published (joined paper "; not reproduced by the model"))
                (list :path-length-cm length :assumption "not published; default 3 cm, the chip's longer side (30 mm)")
                (list :excess-loss-db excess (if excess-loss :assumption :derived)
                      (if excess-loss "set by the user" "2.9 dB - 2 x 0.9 dB - 0.07 dB/cm x path length"))
                (list :coupler-errors (if coupler-errors :set :none) :assumption "not published")
                (list :crosstalk (if crosstalk :set :none) :assumption "not published; QuiX's software compensates it by an unpublished method")
                (list :phase-responses (if (eq phase-responses +identity-response+) :identity :set) :assumption
                      "not published; the paper says each element's phase-voltage relation is characterised and tunes over more than 2 pi")
                (list :tbs-model :mach-zehnder :assumption "not published whether the TBS is a Mach-Zehnder of two couplers"))))))

(defun quix-12-mode-processor (&key coupler-errors crosstalk (phase-responses +identity-response+))
  "A model of QuiX's 12-mode Si3N4 processor (Taballione et al., Mater.
Quantum Technol. 1, 035002, 2021): 12 modes, 66 cells in a square (Clements)
mesh, each a tunable beam splitter then a phase shifter (:TBS-THEN-PS), 132
elements, and an insertion loss of about 5 dB, of which about 4.2 dB is coupling,
2.1 dB a facet here, and about 0.8 dB propagation at 0.1 dB/cm, so 8 cm a mode.
The published fidelities are in its sources too, but not reproduced by the model.

Unpublished, so assumptions for the user to set: COUPLER-ERRORS and CROSSTALK
(default none) and PHASE-RESPONSES (default the identity), as MAKE-PROCESSOR
takes them."
  (make-processor
   12 :name "QuiX 12-mode Si3N4 processor (Taballione et al. 2021)"
      :layout :clements :convention :tbs-then-ps
      :phase-responses phase-responses :coupler-errors coupler-errors :crosstalk crosstalk
      :facet-loss 2.1d0 :propagation-loss 0.1d0 :path-lengths 8
      :sources
      (let ((paper "Taballione et al., Mater. Quantum Technol. 1, 035002 (2021), read as arXiv:2012.05673 v1"))
        (list (list :modes 12 :published paper)
              (list :cells 66 :published paper)
              (list :elements 132 :published (joined paper ": 24 more phase shifters are not connected"))
              (list :layout :clements :published (joined paper ": a square topology"))
              (list :convention :tbs-then-ps :published (joined paper ": the phase shifter follows, on the bottom output"))
              (list :tbs-model :mach-zehnder :published (joined paper ": two 50:50 couplers and a phase shifter"))
              (list :insertion-loss-db 5d0 :published (joined paper ": about 5 dB on average, without 0.18 dB a connector"))
              (list :facet-loss-db 2.1d0 :derived "half of the published coupling loss, about 4.2 dB, taken as the same at both facets")
              (list :propagation-loss-db-per-cm 0.1d0 :published (joined paper ": as low as 0.1 dB/cm"))
              (list :path-length-cm 8d0 :derived "the published 0.8 dB of propagation loss at 0.1 dB/cm")
              (list :amplitude-fidelity-haar 0.904d0 :published (joined paper ": 0.904 +- 0.024 over 1000 Haar-random matrices; not reproduced by the model"))
              (list :amplitude-fidelity-permutation 0.93d0 :published (joined paper ": 0.930 +- 0.013; not reproduced by the model"))
              (list :amplitude-fidelity-switching 0.985d0 :published (joined paper ": 0.985 +- 0.006; not reproduced by the model"))
              (list :coupler-errors (if coupler-errors :set :none) :assumption "not published")
              (list :crosstalk (if crosstalk :set :none) :assumption "not published")
              (list :phase-responses (if (eq phase-responses +identity-response+) :identity :set) :assumption
                    "not published; the paper says every phase shifter tunes over more than 2 pi")))))

(defun quix-control-unit (&key (line-loss 0.2d0) (line-index 1.468d0))
  "QuiX's control unit for feed-forward, as the company announced it in 2026:
32 inputs, 32 outputs and about 150 ns from a detector's signal to a settled
phase.  Those figures come from a press release, not a paper.  What the light
waits in isn't said, so LINE-LOSS and LINE-INDEX, as MAKE-CONTROL-UNIT takes
them, are assumptions: with the defaults 150 ns are 30.6 m of fibre and cost
0.006 dB."
  (let ((release "QuiX Quantum's press release of June 2026, as The Quantum Insider reproduced it on 2026-06-03"))
    (make-control-unit
     :name "QuiX control unit" :inputs 32 :outputs 32 :delay 150
     :line-loss line-loss :line-index line-index
     :sources (list (list :inputs 32 :published release)
                    (list :outputs 32 :published release)
                    (list :delay-ns 150 :published (joined release ": about 150 ns"))
                    (list :line-loss-db-per-km line-loss :assumption "not published; the default is typical of telecom fibre")
                    (list :line-index line-index :assumption "not published; the default is typical of telecom fibre")))))

(defun alquor-processor (modes &key (insertion-loss 4) (path-length 3) coupler-errors crosstalk
                                 (phase-responses +identity-response+))
  "A model inside the published envelope of QuiX's Alquor 2.0 of MODES
modes, 8, 20 or 32 (QuiX's product page): insertion loss below 4 dB and
average amplitude fidelity above 90 %, figures given once for all three
sizes.  Alquor 2.0's layout, convention and element figures are not
published, so the model assumes the 20-mode paper's architecture (a
Clements mesh of :TBS-THEN-PS cells, 0.9 dB per facet and 0.07 dB/cm)
scales to MODES modes.  INSERTION-LOSS (dB, default 4, the envelope's
bound) sets the excess loss so that each mode's total is that; it must
be at most 4 and leave the excess loss non-negative.  PATH-LENGTH,
COUPLER-ERRORS, CROSSTALK and PHASE-RESPONSES are as for
QUIX-20-MODE-PROCESSOR."
  (unless (member modes '(8 20 32))
    (argument-fail 'alquor-processor 'modes modes "one of 8, 20 or 32"))
  (let* ((length (check-real 'alquor-processor 'path-length path-length 0 100))
         (loss (check-real 'alquor-processor 'insertion-loss insertion-loss 0 4 "a real from 0 to 4 (dB)"))
         (excess (- loss (* 2 0.9d0) (* 0.07d0 length))))
    (when (< excess 0)
      (argument-fail 'alquor-processor 'insertion-loss insertion-loss
                     "an insertion loss of at least the facet and propagation loss"))
    (make-processor
     modes :name (format nil "QuiX Alquor 2.0, ~D modes (envelope)" modes)
           :layout :clements :convention :tbs-then-ps
           :phase-responses phase-responses :coupler-errors coupler-errors :crosstalk crosstalk
           :facet-loss 0.9d0 :propagation-loss 0.07d0 :path-lengths length :excess-loss excess
           :sources
           (let ((page "QuiX Quantum, Alquor 2.0 product page (read 2026-12-17)"))
             (list (list :modes modes :published (joined page ": 8, 20 or 32 modes"))
                   (list :insertion-loss-bound-db 4 :published (joined page ": < 4 dB, one figure for all sizes"))
                   (list :amplitude-fidelity-bound 0.9d0 :published (joined page ": average > 90 %; not reproduced by the model"))
                   (list :phase-shifters 1000 :published (joined page ": its control unit drives up to 1,000"))
                   (list :insertion-loss-db loss :assumption "the envelope's bound by default")
                   (list :layout :clements :assumption "not published; the 20-mode paper's square mesh")
                   (list :convention :tbs-then-ps :assumption "not published; the 20-mode paper's cell")
                   (list :facet-loss-db 0.9d0 :assumption "not published; the 20-mode paper's figure")
                   (list :propagation-loss-db-per-cm 0.07d0 :assumption "not published; the 20-mode paper's figure")
                   (list :path-length-cm length :assumption "not published")
                   (list :excess-loss-db excess :derived "insertion loss - 2 x facet loss - propagation x path length")
                   (list :coupler-errors (if coupler-errors :set :none) :assumption "not published")
                   (list :crosstalk (if crosstalk :set :none) :assumption "not published")
                   (list :phase-responses (if (eq phase-responses +identity-response+) :identity :set) :assumption "not published"))))))

(defparameter *quandela-machines*
  (let ((ascella "Maring et al., Nature Photonics 18, 603-609 (2024), doi:10.1038/s41566-024-01403-4")
        (supplement "Maring et al., arXiv:2306.00874 v1, supplement; the published supplement was not compared")
        (scaleway "Scaleway's Quandela page, dated 2025-11-21 (read 2026-12-23)")
        (belenos "Thomas et al., arXiv:2510.07240 v3, doi:10.1103/d6k4-4xrz; the published text was not compared")
        (mosaiq "Quandela's MosaiQ page (read 2026-12-23)")
        (result "; a result of the whole machine, not reproduced by the chip's model"))
    (flet ((says (source &rest more) (apply #'joined source more)))
      `((:ascella
         :name "Quandela Ascella (Maring et al. 2024)" :modes 12
         :chip-transmission 0.45d0 :coupler-reflectivity 0.567d0
         :figures
         ((:modes 12 :published ,ascella)
          (:photons 6 :published ,ascella)
          (:couplers 132 :published ,ascella)
          (:phase-shifters 126 :published ,ascella)
          (:layout :clements :assumption "132 couplers are those of 66 cells, a 12-mode square mesh")
          (:convention :ps-then-tbs :assumption
                       "the model's 132 elements less the six phase shifters straight after an input, which change no photon count, are the published 126")
          (:detectors :threshold :published ,(says supplement ": superconducting nanowires, 92 % efficient, which QUANDELA-SOURCE holds"))
          (:chip-transmission 0.45d0 :published ,supplement)
          (:coupler-reflectivity 0.567d0 :published ,(says ascella ": 56.7 % on average at the photons' wavelength"))
          (:output-imbalance 0.75d0 :published ,(says supplement ": one output transmits 75 % of another; not modelled, the rest being only a plot"))
          (:crosstalk :none :assumption "published only as a plot")
          (:chip-fidelity 0.997d0 :published ,(says supplement "; not reproduced by the model"))
          (:t-gate-fidelity 0.996d0 :published ,(says ascella ": 99.6 +- 0.1 %" result))
          (:controlled-not-fidelity 0.938d0 :published ,(says ascella ": 93.8 +- 0.6 %" result))
          (:toffoli-fidelity 0.86d0 :published ,(says ascella ": 86 +- 1.2 %" result))
          (:indistinguishability-of-4 0.85d0 :published ,(says supplement ": 0.85 +- 0.02" result))
          (:indistinguishability-of-6 0.76d0 :published ,(says supplement ": 0.76 +- 0.02" result))
          (:two-qubit-fidelity 0.99d0 :published ,(says scaleway result))))
        (:altair
         :name "Quandela Altair" :modes 20
         :figures
         ((:modes 20 :published ,scaleway)
          (:photons 10 :published ,scaleway)
          (:layout :clements :assumption "not published; Ascella's")
          (:convention :ps-then-tbs :assumption "not published; Ascella's")
          (:chip-transmission :none :assumption "not published; the chip's model loses nothing")
          (:coupler-errors :none :assumption "not published")
          (:crosstalk :none :assumption "not published")
          (:one-qubit-fidelity 0.9994d0 :published ,(says scaleway ", which Quandela's announcement credits to error mitigation and transpilation" result))
          (:two-qubit-fidelity 0.982d0 :published ,(says scaleway ", which Quandela's announcement credits to error mitigation and transpilation" result))))
        (:belenos
         :name "Quandela Belenos (Thomas et al. 2026)" :modes 24
         :figures
         ((:modes 24 :published ,belenos)
          (:photons 12 :published ,scaleway)
          (:couplers 552 :published ,belenos)
          (:phase-shifters 676 :published ,(says belenos "; the model has 552, and where the other 124 sit is not published"))
          (:detectors "16 that count photons and 8 threshold ones" :published ,(says belenos "; a simulated device has one kind"))
          (:layout :clements :assumption "552 couplers are those of 276 cells, a 24-mode square mesh")
          (:convention :ps-then-tbs :assumption "not published; Ascella's")
          (:chip-transmission :none :assumption "not published on its own; QUANDELA-SOURCE carries the whole machine's loss")
          (:coupler-errors :none :assumption "not published")
          (:crosstalk :none :assumption "not published")
          (:two-qubit-fidelity 0.99d0 :published ,(says scaleway result))))
        (:mosaiq-24
         :name "Quandela MosaiQ-24" :modes 48
         :figures
         ((:modes 48 :published ,mosaiq)
          (:photons 24 :published ,mosaiq)
          (:layout :clements :assumption "not published; Ascella's")
          (:convention :ps-then-tbs :assumption "not published; Ascella's")
          (:chip-transmission :none :assumption "not published; the chip's model loses nothing")
          (:coupler-errors :none :assumption "not published")
          (:crosstalk :none :assumption "not published"))))))
  "What is published of Quandela's processors, and what is assumed: for each
name a property list of its :NAME, :MODES, the model's :CHIP-TRANSMISSION and
:COUPLER-REFLECTIVITY where published, and its :FIGURES, a preset's sources.")

(defun quandela-machine (operator name)
  "The entry of *QUANDELA-MACHINES* for NAME; ARGUMENT-ERROR when there is
none."
  (or (rest (assoc name *quandela-machines*))
      (argument-fail operator 'name name "one of :ASCELLA, :ALTAIR, :BELENOS or :MOSAIQ-24")))

(defun quandela-processor (name &key (coupler-errors nil coupler-errors-p) crosstalk
                                  (phase-responses +identity-response+))
  "A model of the chip of one of Quandela's processors, NAME: :ASCELLA (12
modes), :ALTAIR (20), :BELENOS (24) or :MOSAIQ-24 (48), each a square
(Clements) mesh of :PS-THEN-TBS cells.  PROCESSOR-SOURCES lists every figure
with where it comes from, or marks it as an assumption.

Ascella's chip transmits 45 % and its couplers reflect 56.7 % on average, as
published; the model gives every coupler that average, and COUPLER-ERRORS, as
for MAKE-PROCESSOR, or NIL for none, replaces it.  The others' losses and
couplers aren't published, so their models have neither: Belenos's whole loss
is in its QUANDELA-SOURCE.  CROSSTALK and PHASE-RESPONSES are as for
MAKE-PROCESSOR.  Published gate fidelities are results of whole machines,
listed and not modelled."
  (let* ((machine (quandela-machine 'quandela-processor name))
         (modes (getf machine :modes))
         (transmission (getf machine :chip-transmission))
         (reflectivity (getf machine :coupler-reflectivity))
         (error (and reflectivity (- (asin (sqrt reflectivity)) (/ +pi+ 4))))
         (loss (if transmission (- (* 10 (log transmission 10d0))) 0d0)))
    (make-processor
     modes :name (getf machine :name) :layout :clements :convention :ps-then-tbs
           :phase-responses phase-responses :crosstalk crosstalk :excess-loss loss
           :coupler-errors (cond (coupler-errors-p coupler-errors)
                                 (error (make-list (* modes (1- modes)) :initial-element error)))
           :sources
           (append
            (remove-if (lambda (figure)
                         (or (and coupler-errors-p (eq (first figure) :coupler-errors))
                             (and crosstalk (eq (first figure) :crosstalk))))
                       (getf machine :figures))
            (and transmission
                 (list (list :excess-loss-db loss :derived "the chip's published transmission, the same for every mode")))
            (cond (coupler-errors-p
                   (list (list :coupler-errors (if coupler-errors :set :none) :assumption "set by the user")))
                  (error
                   (list (list :coupler-errors error :derived
                               "arcsin sqrt 0.567 - pi/4 for every coupler: the published average for each, its reflectivity taken as the share that crosses"))))
            (and crosstalk (list (list :crosstalk :set :assumption "set by the user")))
            (list (list :phase-responses (if (eq phase-responses +identity-response+) :identity :set) :assumption
                        "not published"))))))

(defparameter *quandela-sources*
  (let ((supplement "Maring et al., arXiv:2306.00874 v1, supplement; the published supplement was not compared")
        (rambach "Rambach et al., arXiv:2512.08318 v2")
        (lopez "Lopez Carreno et al., arXiv:2605.10471 v1")
        (tully "Tully et al., arXiv:2606.18408 v2")
        (july "Tully et al., arXiv:2608.18153 v1"))
    (flet ((says (source &rest more) (apply #'joined source more)))
      `((:ascella
         :pulses 6 :mean-photons ,(/ 0.084d0 0.45d0) :g2 0.00732d0 :overlap 0.9438d0
         :figures
         ((:whole-transmission 0.084d0 :published ,(says supplement ": 8.4 +- 0.2 %, from the source to a detected photon"))
          (:mean-photons ,(/ 0.084d0 0.45d0) :derived
                         "the whole transmission over the chip's 45 %, which QUANDELA-PROCESSOR takes; so it holds the detectors' 92 %")
          (:g2 0.00732d0 :published ,(says supplement ": (7.32 +- 0.07) 10^-3"))
          (:overlap 0.9438d0 :published ,(says supplement ": corrected for g2, from a raw visibility of 0.9296"))
          (:extra-photon :distinguishable :assumption "what the paper's own correction assumes")
          (:inputs :every-other-mode :published ,supplement)
          (:g2-later 0.0195d0 :published ,(says rambach "; not used"))
          (:indistinguishability-later 0.8636d0 :published ,(says rambach "; not used"))))
        (:belenos
         :pulses 12 :mean-photons 0.0484d0 :g2 0.019d0 :overlap ,(overlap-from-visibility 0.923d0 0.019d0)
         :figures
         ((:mean-photons 0.0484d0 :published ,(says tully ": the whole transmittance, 4.84 %, chip and detectors included"))
          (:g2 0.019d0 :published ,lopez)
          (:visibility 0.923d0 :published ,(says lopez ": \"indistinguishability\", raw or corrected not said"))
          (:overlap ,(overlap-from-visibility 0.923d0 0.019d0) :assumption "from the visibility, taken as raw")
          (:extra-photon :distinguishable :assumption "not published")
          (:inputs :every-other-mode :assumption "not published; Ascella's")
          (:g2-later 0.011d0 :published ,(says july "; not used"))
          (:visibility-later 0.92d0 :published ,(says july "; not used"))
          (:mean-photons-later 0.05d0 :published ,(says july ": about 5 %; not used")))))))
  "The published figures of the sources of Quandela's processors, for those
that have any, as *QUANDELA-MACHINES* gives the chips'.")

(defun quandela-source (name &key inputs mean-photons g2 overlap (extra-photon :distinguishable) (fewest-photons 0))
  "The photon source of one of Quandela's processors with published source
figures, NAME: :ASCELLA, 6 pulses for 12 modes, or :BELENOS, 12 for 24.  As
the second value, a fresh list of its figures, each (parameter value status
source) as in PROCESSOR-SOURCES.

The mean photon number holds every loss but that of QUANDELA-PROCESSOR's
model, detectors included, so the two together lose what the machine does.
INPUTS (every other mode by default), MEAN-PHOTONS, G2, OVERLAP, EXTRA-PHOTON
and FEWEST-PHOTONS are as for MAKE-PHOTON-SOURCE, and replace the preset's:
its figures are one report each, and the machines drift.

No source figures were found for :ALTAIR and :MOSAIQ-24, so for them this
signals ARGUMENT-ERROR; give MAKE-PHOTON-SOURCE figures of your own."
  (let* ((modes (getf (quandela-machine 'quandela-source name) :modes))
         (preset (or (rest (assoc name *quandela-sources*))
                     (argument-fail 'quandela-source 'name name
                                    ":ASCELLA or :BELENOS, whose source figures are published; for the others use MAKE-PHOTON-SOURCE")))
         (given (append (and inputs '(:inputs)) (and mean-photons '(:mean-photons)) (and g2 '(:g2)) (and overlap '(:overlap))
                        (and (not (eq extra-photon :distinguishable)) '(:extra-photon))))
         (source (handler-case
                     (make-photon-source modes
                                         (or inputs (loop for k below (getf preset :pulses) collect (* 2 k)))
                                         :mean-photons (or mean-photons (getf preset :mean-photons))
                                         :g2 (or g2 (getf preset :g2))
                                         :overlap (or overlap (getf preset :overlap))
                                         :extra-photon extra-photon :fewest-photons fewest-photons)
                   (argument-error (c)
                     (argument-fail 'quandela-source (argument-error-name c) (argument-error-value c)
                                    (argument-error-expected c))))))
    (values source
            (append (remove-if (lambda (figure) (member (first figure) given)) (mapcar #'copy-list (getf preset :figures)))
                    (loop for parameter in given
                          collect (list parameter
                                        (ecase parameter
                                          (:inputs (photon-source-inputs source))
                                          (:mean-photons (photon-source-mean-photons source))
                                          (:g2 (photon-source-g2 source))
                                          (:overlap (photon-source-overlap source))
                                          (:extra-photon extra-photon))
                                        :assumption "set by the user"))))))

(defparameter *psiquantum-components*
  (let ((paper "PsiQuantum team, Nature 641, 876 (2025)"))
    (flet ((says (more) (joined paper more)))
      `((:detector-efficiency 0.934d0 :published ,(says ": the median of on-chip click detectors; their mean is 88.9 +- 3.5 %"))
        (:counting-detector-efficiency 0.989d0 :published ,(says ": the median of next-generation counting detectors; their mean is 96.2 +- 4.3 %"))
        (:waveguide-loss-db-per-m 0.5d0 :published ,(says ": multimode silicon nitride, 0.5 +- 0.3; single-mode 1.8 +- 0.2"))
        (:splitter-loss-db 0.0005d0 :published ,(says ": 0.5 +- 0.2 mdB"))
        (:crossing-loss-db 0.0012d0 :published ,(says ": 1.2 +- 0.4 mdB"))
        (:fibre-coupling-loss-db 0.052d0 :published ,(says ": 52 +- 12 mdB to UHNA4 fibre; 127 +- 18 mdB to SMF-28"))
        (:switch-phase-shifter-loss-db 0.1d0 :published ,(says ": about 100 mdB, of barium titanate"))
        (:interference-visibility 0.995d0 :published ,(says ": 99.50 +- 0.25 %; a result, which the model doesn't take in"))
        (:fusion-fidelity 0.9922d0 :published ,(says ": 99.22 +- 0.12 %; a result, which the model doesn't take in"))
        (:chip-to-chip-fidelity 0.9972d0 :published ,(says ": 99.72 +- 0.04 %; a result, which the model doesn't take in"))
        (:cascaded-source-purity 0.9935d0 :published ,(says ": an upper bound, of a next-generation source; not used"))
        (:cascaded-source-pair-probability 0.05d0 :published ,(says ": of a next-generation source; not used")))))
  "PsiQuantum's published figures for components, as PROCESSOR-SOURCES gives a
processor's.")

(defun psiquantum-components ()
  "The figures that PsiQuantum has published for the parts of its platform, as a
fresh list of (parameter value status source) entries like those of
PROCESSOR-SOURCES: the efficiencies of its detectors, the losses of its
waveguides, splitters, crossings, fibre couplers and switches, and results to
compare a model with.  They are of separate parts, some of them the best of
their kind; no machine made of all of them has been published."
  (mapcar #'copy-list *psiquantum-components*))

(defun psiquantum-pair-source (&key (pairs 0.0010337d0) (purity 0.995d0) (herald-efficiency 0.26d0)
                                    (signal-efficiency 0.26d0) (herald-detection :threshold))
  "The pair source of the interference and fusion experiments that PsiQuantum
published in Nature in 2025, for MAKE-PAIR-SOURCE's arguments; and as the second
value, a fresh list of its figures, each (parameter value status source) as in
PROCESSOR-SOURCES.

Its purity, 0.995, is published.  PAIRS is worked out from the published g2 of
its heralded photons, 0.00358.  The efficiencies are both the best that was
published, about 26 %, and hold every loss from the source to the detectors'
clicks; that both arms have it is an assumption."
  (let ((paper "PsiQuantum team, Nature 641, 876 (2025)"))
    (flet ((figure (name value preset status source)
             (if (eql value preset)
                 (list name value status source)
                 (list name value :assumption "set by the user"))))
      (values (make-pair-source :pairs pairs :purity purity :herald-efficiency herald-efficiency
                                :signal-efficiency signal-efficiency :herald-detection herald-detection)
              (list (figure :pairs pairs 0.0010337d0 :derived "from the heralded g2, the purity and the herald's efficiency")
                    (figure :purity purity 0.995d0 :published (joined paper ": 99.5 +- 0.1 %, without spectral filtering"))
                    (figure :herald-efficiency herald-efficiency 0.26d0 :published
                            (joined paper ": the greatest Klyshko efficiency, about 26 %"))
                    (figure :signal-efficiency signal-efficiency 0.26d0 :assumption "the herald's")
                    (figure :herald-detection herald-detection :threshold :published
                            (joined paper ": superconducting nanowire detectors, which click"))
                    (list :heralded-g2 0.00358d0 :published (joined paper ": 0.00358 +- 0.00024")))))))

(defun random-coupler-errors (modes spread &key (random-state *random-state*) uniform)
  "Coupler errors for a processor of MODES modes, an integer from 2 to
64: two per cell, each drawn from a normal distribution of mean 0 and
standard deviation SPREAD radians (a real from 0 to 0.2), clipped to
+-pi/4, as a fresh vector for MAKE-PROCESSOR's :COUPLER-ERRORS.  Uniform
numbers come from UNIFORM or RANDOM-STATE, as for CHARACTERISE."
  (check-modes 'random-coupler-errors modes)
  (let ((spread (check-real 'random-coupler-errors 'spread spread 0 1/5))
        (uniform (uniform-source 'random-coupler-errors random-state uniform))
        (limit (/ +pi+ 4)))
    (let ((errors (make-array (* modes (1- modes)) :element-type 'double-float)))
      (dotimes (k (length errors) errors)
        (setf (aref errors k) (max (- limit) (min limit (* spread (gaussian uniform)))))))))
