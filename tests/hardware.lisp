;;;; tests/hardware.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;; PI is a long-float, which some Lisps keep wider than a double-float.
(defparameter +pi+ (coerce pi (quote double-float)))

;;; Tests of the hardware layer (notes/BUILD-PLAN.md, M7).  A perfect processor
;;; is checked against the meshes layer (M3), which shares no code with its
;;; transfer matrix: driven by MESH-DRIVES it must realise the mesh's
;;; unitary times its loss, up to phases on its free side.  Imperfections
;;; are checked by known answers for one cell and by their invariants: a
;;; lossless processor is unitary for any coupler errors, and programming
;;; never ends further from the target than it starts.
;;;
;;; The statistical test (HARDWARE-NOISE-DISTRIBUTIONS) runs one trial
;;; with a fresh seed and holds its five checks to a family-wise
;;; significance of 10^-6 (Bonferroni), as the sampling tests do.
;;;
;;; The helpers SEEDS, UNIFORM-FROM, CM, CLOSE-P, SAME-ENTRIES-P and
;;; EXPECT-ARGUMENT-ERROR come from tests/matrices.lisp, HOSTILE-VALUES from
;;; tests/meshes.lisp, HAAR, SCALED, DIAGONAL and WITH-STRICT-FLOAT-TRAPS
;;; from tests/photons.lisp, and CHI-SQUARED-TAIL from tests/statistics.lisp.

;;; ------------------------------------------------------------------
;;; Helpers

(defun db-amplitude (db)
  "The amplitude transmission of DB decibels of power loss."
  (expt 10d0 (/ db -20d0)))

(defun random-processor (prng modes &key (errors 0) (crosstalk 0) (responses t) (loss t))
  "A processor of MODES modes drawn from PRNG: a random layout and
convention, phase responses with offsets, gains and exponents drawn when
RESPONSES, coupler errors of spread ERRORS, crosstalk between neighbouring
elements of size up to CROSSTALK, and random losses when LOSS: different
for each mode when T, the same for all when :UNIFORM."
  (let* ((elements (* modes (1- modes)))
         (x (when (plusp crosstalk)
              (let ((a (make-array (list elements elements) :initial-element 0d0)))
                (dotimes (k (1- elements) a)
                  (setf (aref a k (1+ k)) (* crosstalk (prng-float prng))
                        (aref a (1+ k) k) (* crosstalk (prng-float prng))))))))
    (make-processor modes
                    :layout (if (zerop (prng-below prng 2)) :clements :reck)
                    :convention (if (zerop (prng-below prng 2)) :tbs-then-ps :ps-then-tbs)
                    :phase-responses (if responses
                                         (coerce (loop repeat elements
                                                       collect (make-phase-response
                                                                :offset (* 4 (- (prng-float prng) 1/2))
                                                                :gain (+ 1/4 (* 2 (prng-float prng)))
                                                                :exponent (+ 1 (prng-float prng))))
                                                 'vector)
                                         (make-phase-response))
                    :coupler-errors (when (plusp errors)
                                      (random-coupler-errors modes errors :uniform (lambda () (prng-float prng))))
                    :crosstalk x
                    :facet-loss (if loss (* 2 (prng-float prng)) 0)
                    :propagation-loss (if loss (prng-float prng) 0)
                    :path-lengths (case loss
                                    ((nil) 0)
                                    (:uniform (* 3 (prng-float prng)))
                                    (t (loop repeat modes collect (* 3 (prng-float prng)))))
                    :excess-loss (case loss
                                   ((nil) 0)
                                   (:uniform (prng-float prng))
                                   (t (loop repeat modes collect (prng-float prng)))))))

(defun output-amplitudes (processor)
  "The amplitude each mode of PROCESSOR keeps from its input facet to its
output fibre, as the loss figures give it, without the input facet."
  (loop for i below (processor-modes processor)
        collect (db-amplitude (+ (processor-facet-loss processor)
                                 (* (processor-propagation-loss processor)
                                    (aref (processor-path-lengths processor) i))
                                 (aref (processor-excess-loss processor) i)))))

(defun lossless-part (processor transfer)
  "TRANSFER with PROCESSOR's input and output loss divided out."
  (let ((in (db-amplitude (processor-facet-loss processor))))
    (matrix* (diagonal (mapcar (lambda (a) (/ 1 a)) (output-amplitudes processor)))
             (scaled transfer (/ 1 in)))))

(defun same-up-to-free-phases-p (processor transfer target tolerance)
  "True when TRANSFER equals TARGET with PROCESSOR's loss applied, up to a
unit phase on each column (:TBS-THEN-PS) or row (:PS-THEN-TBS)."
  (let* ((n (processor-modes processor))
         (expected (matrix* (diagonal (output-amplitudes processor))
                            (scaled target (db-amplitude (processor-facet-loss processor)))))
         (columns (eq (processor-convention processor) :tbs-then-ps)))
    (dotimes (a n t)
      (let* ((overlap (loop for b below n
                            sum (if columns
                                    (* (conjugate (aref expected b a)) (aref transfer b a))
                                    (* (conjugate (aref expected a b)) (aref transfer a b)))))
             (e (/ overlap (abs overlap))))
        (dotimes (b n)
          (let ((x (if columns (aref transfer b a) (aref transfer a b)))
                (y (if columns (aref expected b a) (aref expected a b))))
            (unless (<= (abs (- x (* e y))) tolerance) (return-from same-up-to-free-phases-p nil))))))))

(defun two-mode-cell (convention psi phi)
  "The perfect cell of CONVENTION at internal phase PSI and phase PHI:
D(PHI) e^(i PSI/2) R(theta), or e^(i PSI/2) R(theta) D(PHI), theta = (pi - PSI)/2."
  (let* ((theta (/ (- +pi+ psi) 2))
         (r (scaled (cm (list (cos theta) (- (sin theta))) (list (sin theta) (cos theta))) (cis (/ psi 2))))
         (d (cm (list (cis phi) 0) (list 0 1))))
    (if (eq convention :tbs-then-ps) (matrix* d r) (matrix* r d))))

(defun power-matrix (matrix)
  "The entry-wise squared moduli of MATRIX, as a list of rows."
  (loop for i below (array-dimension matrix 0)
        collect (loop for j below (array-dimension matrix 1) collect (expt (abs (aref matrix i j)) 2))))

(defun mesh-for (processor unitary)
  "The decomposition of UNITARY in PROCESSOR's layout and convention."
  (if (eq (processor-layout processor) :clements)
      (clements-decomposition unitary :convention (processor-convention processor))
      (reck-decomposition unitary :convention (processor-convention processor))))

;;; ------------------------------------------------------------------
;;; F7.1  Processor descriptions: known answers

(deftest hardware-processor-structure (:suite hardware :claim "A processor has N(N-1)/2 cells at its layout's positions and two elements per cell, keeps the figures it was given, and takes one figure for all modes or elements, or one each")
  (let ((p (make-processor 4 :layout :reck :convention :ps-then-tbs :name "test" :facet-loss 1
                             :propagation-loss 1/2 :path-lengths '(1 2 3 4) :excess-loss 0.25
                             :sources '((:a 1 :assumption "x")))))
    (expect-equal "test" (processor-name p))
    (expect-equal 4 (processor-modes p))
    (expect-equal :reck (processor-layout p))
    (expect-equal :ps-then-tbs (processor-convention p))
    (expect-equal (layout-modes :reck 4) (coerce (processor-cell-modes p) 'list))
    (expect-equal 12 (processor-element-count p))
    (expect-equal 12 (length (processor-phase-responses p)))
    (expect (every #'phase-response-p (processor-phase-responses p)) "every element has a phase response")
    (expect-equal nil (processor-coupler-errors p))
    (expect-equal nil (processor-crosstalk p))
    (expect-equal 1d0 (processor-facet-loss p))
    (expect-equal 0.5d0 (processor-propagation-loss p))
    (expect-equal '(1d0 2d0 3d0 4d0) (coerce (processor-path-lengths p) 'list))
    (expect-equal (make-list 4 :initial-element 0.25d0) (coerce (processor-excess-loss p) 'list))
    (expect-equal '((:a 1 :assumption "x")) (processor-sources p)))
  (let ((p (make-processor 3)))
    (expect (processor-p p) "a processor")
    (expect-equal "" (processor-name p))
    (expect-equal :clements (processor-layout p))
    (expect-equal :tbs-then-ps (processor-convention p))
    (expect-equal (layout-modes :clements 3) (coerce (processor-cell-modes p) 'list)))
  (let ((r (make-phase-response :offset -1/2 :gain 2 :exponent 3/2)))
    (expect-equal '(-0.5d0 2d0 1.5d0)
                  (list (phase-response-offset r) (phase-response-gain r) (phase-response-exponent r))))
  (let ((r (make-phase-response)))
    (expect-equal '(0d0 1d0 1d0)
                  (list (phase-response-offset r) (phase-response-gain r) (phase-response-exponent r)))))

(deftest hardware-element-phases-known (:suite hardware :claim "ELEMENT-PHASES is offset + gain drive^exponent + the crosstalk from the other elements' heater phases, on known answers")
  (let ((p (make-processor 2 :phase-responses (list (make-phase-response :offset 3/10 :gain 1/2 :exponent 2)
                                                    (make-phase-response :offset -1 :gain 2)))))
    (expect (every (lambda (a b) (< (abs (- a b)) 1d-14)) '(2.3d0 2d0) (element-phases p '(2 3/2)))
            "offset, gain and exponent")
    (expect (every (lambda (a b) (< (abs (- a b)) 1d-14)) '(0.3d0 -1d0) (element-phases p #(0 0)))
            "drive 0 gives the offset"))
  (let* ((x (make-array '(2 2) :initial-contents '((0 0.1) (-0.2 0))))
         (p (make-processor 2 :crosstalk x)))
    (expect (every (lambda (a b) (< (abs (- a b)) 1d-6)) '(1.3d0 2.8d0) (element-phases p '(1 3)))
            "crosstalk adds X[k, j] times element j's heater phase")
    (expect (every (lambda (a b) (< (abs (- a b)) 1d-6)) '(0d0 0.1d0 -0.2d0 0d0)
                   (loop for i below 4 collect (row-major-aref (processor-crosstalk p) i)))
            "the crosstalk kept")))

(deftest hardware-cell-matrix-known (:suite hardware :trials 150 :evidence (:max-failure-rate 1/50)
                                      :claim "Without coupler errors or loss, a one-cell processor's transfer matrix at drives (psi, phi) is the perfect cell D(phi) e^(i psi/2) R(theta) or e^(i psi/2) R(theta) D(phi), theta = (pi - psi)/2, within 1e-12")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (psi (* 12 (prng-float prng)))
           (phi (* 12 (prng-float prng)))
           (convention (if (zerop (prng-below prng 2)) :tbs-then-ps :ps-then-tbs))
           (p (make-processor 2 :convention convention)))
      (expect (close-p (two-mode-cell convention psi phi) (transfer-matrix p (list psi phi)))
              "the perfect cell"))))

(deftest hardware-cell-transfer-matrix-known (:suite hardware :trials 150 :evidence (:max-failure-rate 1/50)
                                               :claim "Each CELL-TRANSFER-MATRIX of a lossless processor with coupler errors, crosstalk and phase responses is unitary, and their product in cell order, each acting on its cell's modes, is the processor's transfer matrix, within 1e-12")
  (with-factors ((seed (seeds)) (modes (integers 2 5)))
    (let* ((prng (make-prng seed))
           (p (random-processor prng modes :errors 0.1 :crosstalk 0.05 :loss nil))
           (drives (loop repeat (processor-element-count p) collect (* 20 (prng-float prng))))
           (product (identity-matrix modes)))
      (loop for m across (processor-cell-modes p)
            for k from 0
            do (let ((cell (cell-transfer-matrix p k drives))
                     (embedded (identity-matrix modes)))
                 (expect (unitaryp cell :tolerance 1d-12) (format nil "cell ~D is unitary" k))
                 (dotimes (i 2) (dotimes (j 2) (setf (aref embedded (+ m i) (+ m j)) (aref cell i j))))
                 (setf product (matrix* embedded product))))
      (expect (close-p product (transfer-matrix p drives)) "the product of the cells"))))

(deftest hardware-cell-transfer-matrix-errors (:suite hardware :claim "CELL-TRANSFER-MATRIX signals ARGUMENT-ERROR for something not a processor, a cell number out of range or not an integer, and drives of the wrong number")
  (let ((p (make-processor 3)))
    (expect-argument-error (processor cell-transfer-matrix) (cell-transfer-matrix 3 0 '(0 0 0 0 0 0)))
    (expect-argument-error (cell cell-transfer-matrix) (cell-transfer-matrix p -1 '(0 0 0 0 0 0)))
    (expect-argument-error (cell cell-transfer-matrix) (cell-transfer-matrix p 3 '(0 0 0 0 0 0)))
    (expect-argument-error (cell cell-transfer-matrix) (cell-transfer-matrix p 1.0 '(0 0 0 0 0 0)))
    (expect-argument-error (drives cell-transfer-matrix) (cell-transfer-matrix p 0 '(0 0)))
    (expect (unitaryp (cell-transfer-matrix p 2 '(0 0 0 0 0 1000)) :tolerance 1d-12) "the last cell")))


(deftest hardware-coupler-errors-known (:suite hardware :trials 150 :evidence (:max-failure-rate 1/50)
                                         :claim "With coupler errors e1 and e2 and internal phase 0, a tunable beam splitter's couplers add up to B(pi/2 + e1 + e2): it sends cos^2(e1 + e2) of the light across and sin^2(e1 + e2) straight through, within 1e-12")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed))
           (e1 (- (prng-float prng) 1/2))
           (e2 (- (prng-float prng) 1/2))
           (phi (* 6 (prng-float prng)))
           (p (make-processor 2 :coupler-errors (list e1 e2)))
           (powers (power-matrix (transfer-matrix p (list 0 phi))))
           (across (expt (cos (+ e1 e2)) 2))
           (through (expt (sin (+ e1 e2)) 2)))
      (expect (every (lambda (row expected) (every (lambda (a b) (< (abs (- a b)) 1d-12)) row expected))
                     powers (list (list through across) (list across through)))
              (format nil "powers ~S" powers)))))

(deftest hardware-loss-known (:suite hardware :claim "Facet, propagation and excess loss give known insertion losses: twice the facet loss plus each mode's propagation and excess loss, with and without drives")
  (let ((p (make-processor 3 :facet-loss 1 :propagation-loss 1/2 :path-lengths 2 :excess-loss 1/4)))
    (multiple-value-bind (mean each) (insertion-loss p)
      (expect (< (abs (- mean 3.25d0)) 1d-12) "mean nominal loss 3.25 dB")
      (expect-equal 3 (length each)))
    (multiple-value-bind (mean each) (insertion-loss p (make-list 6 :initial-element 1))
      (expect (< (abs (- mean 3.25d0)) 1d-9) "mean loss from the transfer matrix")
      (expect (every (lambda (x) (< (abs (- x 3.25d0)) 1d-9)) each) "each input loses 3.25 dB")))
  (let ((p (make-processor 2 :facet-loss 1 :excess-loss '(0 2))))
    (multiple-value-bind (mean each) (insertion-loss p)
      (expect (< (abs (- mean 3d0)) 1d-12) "mean of 2 and 4 dB")
      (expect (every (lambda (a b) (< (abs (- a b)) 1d-12)) '(2d0 4d0) each) "2 and 4 dB nominal")))
  (let ((p (make-processor 2 :excess-loss 100)))
    (expect (< (abs (- (insertion-loss p '(0 0)) 100)) 1d-6) "100 dB of excess loss")))

(deftest hardware-lossless-is-unitary (:suite hardware :trials 150 :evidence (:max-failure-rate 1/50)
                                        :claim "For random processors of 2 to 6 modes with coupler errors, crosstalk and phase responses, and random drives, the transfer matrix with the loss divided out is unitary within 1e-10: loss is diagonal at the input and output, and the rest is lossless")
  (with-factors ((modes (integers 2 6)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (p (random-processor prng modes :errors 0.05 :crosstalk 0.05))
           (drives (loop repeat (processor-element-count p) collect (* 5 (prng-float prng)))))
      (expect (unitaryp (lossless-part p (transfer-matrix p drives)) :tolerance 1d-10)
              "unitary after the loss"))))

;;; ------------------------------------------------------------------
;;; F7.1, F7.3  A perfect processor realises the meshes layer's mesh

(deftest hardware-mesh-drives-realise-mesh (:suite hardware :trials 150 :evidence (:max-failure-rate 1/50)
                                             :claim "For random processors of 2 to 6 modes without coupler errors, with random phase responses, crosstalk and loss, the drives MESH-DRIVES gives for the Clements or Reck decomposition of a Haar-random unitary U are all non-negative, and the transfer matrix is U with the processor's loss applied, up to phases on the free side, within 1e-9; PROGRAMMING-DISTANCE is then below 1e-9")
  (with-factors ((modes (integers 2 6)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (p (random-processor prng modes :crosstalk 0.05))
           (u (haar (prng-below prng (expt 2 40)) modes))
           (drives (mesh-drives p (mesh-for p u))))
      (expect (every (lambda (d) (<= 0 d)) drives) "non-negative drives")
      (expect (same-up-to-free-phases-p p (transfer-matrix p drives) u 1d-9) "U with loss, up to free phases")
      (expect (< (programming-distance p drives u) 1d-9) "programming distance"))))

(deftest hardware-mesh-drives-with-wraps (:suite hardware :claim "MESH-DRIVES finds non-negative heater phases when crosstalk makes the plain solution negative, by asking 2 pi more of an element, and the processor still realises the mesh")
  (let* ((x (make-array '(2 2) :initial-contents '((0 0.5) (0.5 0))))
         (p (make-processor 2 :crosstalk x))
         ;; The beam splitter's phase pi - 2 theta = 2 and the phase
         ;; shifter's 4 solve to heater phases 0 and 4 under this crosstalk;
         ;; 0 is below the 0.5 rad margin, so the beam splitter is asked for
         ;; 2 pi more.
         (mesh (make-mesh 2 :cells (list (make-mesh-cell 0 (/ (- +pi+ 2) 2) 4)) :phases '(0 0)))
         (drives (mesh-drives p mesh)))
    (expect (every (lambda (d) (<= 0 d)) drives) "non-negative drives")
    ;; With the default phase responses each drive is its heater phase.
    (expect (every (lambda (d) (>= d (- 0.5d0 1d-12))) drives) "heater phases of at least 0.5 rad")
    (expect (> (aref drives 0) 1) "the beam splitter's drive took 2 pi more")
    (expect (same-up-to-free-phases-p p (transfer-matrix p drives) (mesh-unitary mesh) 1d-12) "the mesh")))

;;; ------------------------------------------------------------------
;;; F7.3  Programming under imperfections

(deftest hardware-program-unitary-improves (:suite hardware :trials 1
                                             :claim "For 24 random processors of 3 to 5 modes with coupler errors of spread 0.02 rad and random phase responses and loss, PROGRAM-UNITARY always returns drives closer to a Haar-random target than the ideal phases and reports their distance correctly, and brings at least 18 of them below 1e-8 (some targets can't be reached exactly when couplers aren't 50:50; about 1 in 60 stayed above 1e-8 in 200 trial runs)")
  (with-factors ((seed (seeds)))
    (let ((prng (make-prng seed))
          (reached 0))
      (dotimes (case 24)
        (let* ((modes (+ 3 (prng-below prng 3)))
               (p (random-processor prng modes :errors 0.02))
               (u (haar (prng-below prng (expt 2 40)) modes)))
          (multiple-value-bind (drives final start) (program-unitary p u)
            (expect (or (< final 1d-12) (< final start)) (format nil "case ~D: ~A from ~A" case final start))
            (expect (< (abs (- final (programming-distance p drives u))) 1d-12) "the reported distance")
            (when (< final 1d-8) (incf reached)))))
      (expect (>= reached 18) (format nil "~D of 24 reached 1e-8" reached)))))

(deftest hardware-program-unitary-known (:suite hardware :claim "PROGRAM-UNITARY with 0 iterations returns MESH-DRIVES of the decomposition, for both layouts and conventions; a perfect processor needs no refinement; drives stay within [0, 1000]")
  (let ((u (haar 11 4)))
    (dolist (layout '(:clements :reck))
      (dolist (convention '(:tbs-then-ps :ps-then-tbs))
        (let ((p (make-processor 4 :layout layout :convention convention)))
          (multiple-value-bind (drives final start) (program-unitary p u :iterations 0)
            (expect (< final 1d-12) "perfect processor")
            (expect-equal final start)
            (expect (every #'= drives (mesh-drives p (mesh-for p u))) "the mesh's drives"))
          (expect (< (nth-value 1 (program-unitary p u)) 1d-12) "refining a perfect processor")))))
  ;; Coupler errors far beyond compensation: it still ends no further away,
  ;; with drives in range.
  (let ((p (make-processor 2 :coupler-errors '(0.7 0.7))))
    (multiple-value-bind (drives final start) (program-unitary p (cm '(0 1) '(1 0)) :iterations 5)
      (expect (<= final start) "no worse")
      (expect (every (lambda (d) (<= 0 d 1000)) drives) "drives in range")))
  ;; The distance is relative: loss leaves it as it is.
  (let* ((drives '(1 2))
         (swap (cm '(0 1) '(1 0)))
         (lossless (programming-distance (make-processor 2) drives swap))
         (lossy (programming-distance (make-processor 2 :facet-loss 3 :excess-loss 2) drives swap)))
    (expect (> lossless 0.1) "a real distance")
    (expect (< (abs (- lossless lossy)) 1d-12) "the same with loss")))

;;; ------------------------------------------------------------------
;;; F7.2  Presets

(deftest hardware-programming-keeps-its-bits
    (:suite hardware :trials 60 :evidence (:max-failure-rate 1/20)
     :claim "The typed loops of the programming search give exactly the numbers of 0.3.0's: the transfer matrix, and the drives after 1 to 3 steps, for processors of 2 to 5 modes in every layout and convention, with coupler errors, crosstalk and loss")
  (with-factors ((n (integers 2 5)) (iterations (integers 1 3)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (p (random-processor prng n :errors 1/20 :crosstalk 1/50))
           (u (haar (prng-below prng (expt 2 40)) n))
           (start (mesh-drives p (mesh-for p u)))
           (scaled (cl-photonic/hardware::loss-scaled-target p u))
           (drives (program-unitary p u :iterations iterations)))
      (expect-equal (cl-photonic/tests/reference::refine p (copy-seq start) scaled iterations) drives :test #'equalp)
      (expect-equal (cl-photonic/tests/reference::transfer-from-phases p (element-phases p drives))
                    (transfer-matrix p drives) :test #'equalp))))

(deftest hardware-quix-preset-published-figures (:suite hardware :claim "The QuiX 20-mode preset has the published architecture (20 modes, 190 cells, 380 elements, a Clements mesh of TBS-then-PS cells) and reproduces the published losses: 0.9 dB per facet, 0.07 dB/cm and 2.9 dB insertion loss, nominally and from its transfer matrix")
  (let ((q (quix-20-mode-processor)))
    (expect-equal 20 (processor-modes q))
    (expect-equal 190 (length (processor-cell-modes q)))
    (expect-equal 380 (processor-element-count q))
    (expect-equal :clements (processor-layout q))
    (expect-equal :tbs-then-ps (processor-convention q))
    (expect-equal 0.9d0 (processor-facet-loss q))
    (expect-equal 0.07d0 (processor-propagation-loss q))
    (expect (< (abs (- (insertion-loss q) 2.9d0)) 1d-12) "2.9 dB nominal")
    (multiple-value-bind (mean each) (insertion-loss q (mesh-drives q (clements-decomposition (haar 5 20))))
      (expect (< (abs (- mean 2.9d0)) 1d-9) "2.9 dB through the transfer matrix")
      (expect (every (lambda (x) (< (abs (- x 2.9d0)) 1d-9)) each) "every input"))
    (flet ((source (key) (find key (processor-sources q) :key #'first)))
      (dolist (key '(:modes :cells :elements :layout :convention :insertion-loss-db :facet-loss-db
                     :propagation-loss-db-per-cm :amplitude-fidelity-haar))
        (expect-equal :published (third (source key)) :description (format nil "~S is published" key)))
      (expect-equal 2.9d0 (second (source :insertion-loss-db)))
      (expect-equal 0.974d0 (second (source :amplitude-fidelity-haar)))
      (dolist (key '(:path-length-cm :coupler-errors :crosstalk :phase-responses :tbs-model))
        (expect-equal :assumption (third (source key)) :description (format nil "~S is an assumption" key)))
      (expect-equal :derived (third (source :excess-loss-db)))))
  (let ((q (quix-20-mode-processor :path-length 1 :excess-loss 0.5)))
    (expect (< (abs (- (insertion-loss q) (+ 1.8d0 0.07d0 0.5d0))) 1d-12) "the user's excess loss")
    (expect-equal :assumption (third (find :excess-loss-db (processor-sources q) :key #'first)))))

(deftest hardware-quix-12-mode-published-figures (:suite hardware :claim "The QuiX 12-mode preset has the published architecture (12 modes, 66 cells, 132 elements, a Clements mesh of TBS-then-PS cells) and loses the published 5 dB, 0.8 of it on the way, nominally and through its transfer matrix; its assumptions are marked, and marked as set when they are")
  (let ((q (quix-12-mode-processor)))
    (expect-equal '(12 66 132 :clements :tbs-then-ps)
                  (list (processor-modes q) (length (processor-cell-modes q)) (processor-element-count q)
                        (processor-layout q) (processor-convention q)))
    (expect (< (abs (- (insertion-loss q) 5)) 1d-12) "5 dB nominal")
    (expect (< (abs (- (insertion-loss q) (* 2 (processor-facet-loss q)) 0.8d0)) 1d-12) "0.8 dB of it propagation")
    (expect (< (abs (- (insertion-loss q (mesh-drives q (clements-decomposition (haar 5 12)))) 5)) 1d-9) "5 dB through the matrix")
    (flet ((status (key q) (third (find key (processor-sources q) :key #'first)))
           (value (key q) (second (find key (processor-sources q) :key #'first))))
      (dolist (key '(:modes :cells :elements :layout :convention :tbs-model :insertion-loss-db :propagation-loss-db-per-cm
                     :amplitude-fidelity-haar :amplitude-fidelity-permutation :amplitude-fidelity-switching))
        (expect-equal :published (status key q) :description (format nil "~S" key)))
      (dolist (key '(:facet-loss-db :path-length-cm)) (expect-equal :derived (status key q) :description (format nil "~S" key)))
      (dolist (key '(:coupler-errors :crosstalk :phase-responses))
        (expect-equal :assumption (status key q) :description (format nil "~S" key)))
      (let ((set (quix-12-mode-processor :coupler-errors (make-list 132 :initial-element 1/100)
                                         :phase-responses (make-phase-response :gain 2))))
        (expect-equal '(:set :none :set) (mapcar (lambda (key) (value key set)) '(:coupler-errors :crosstalk :phase-responses)))
        (expect-equal 132 (length (processor-coupler-errors set)))))))

(deftest hardware-psiquantum-figures (:suite hardware :claim "PsiQuantum's pair source has the published purity of 0.995 and gives the published heralded g2, 0.00358, within a tenth of its error; every figure has a status and a source, a figure the user sets is marked so, and both lists are fresh")
  (multiple-value-bind (source figures) (psiquantum-pair-source)
    (expect (< (abs (- (heralded-g2 source) 0.00358d0)) 0.000024d0) "the published g2")
    (expect (< (abs (- (heralded-g2 source) 0.00358d0)) 1d-6) "the pairs are worked out from it")
    (expect (< (abs (- (pair-source-purity source) 0.995d0)) 1d-12) "the purity")
    (expect-equal '(0.26d0 0.26d0 :threshold)
                  (list (pair-source-herald-efficiency source) (pair-source-signal-efficiency source)
                        (pair-source-herald-detection source)))
    (dolist (entry (append figures (psiquantum-components)))
      (expect (and (keywordp (first entry)) (member (third entry) '(:published :derived :assumption)) (stringp (fourth entry)))
              (format nil "~S" (first entry))))
    (expect-equal '(:derived :published :published :assumption :published :published) (mapcar #'third figures)))
  (multiple-value-bind (source figures) (psiquantum-pair-source :pairs 1/20 :herald-detection :number-resolving)
    (expect (< (abs (- (pair-source-pairs source) 1/20)) 1d-12) "the user's pairs")
    (expect-equal '((:pairs 1/20 :assumption "set by the user") (:herald-detection :number-resolving :assumption "set by the user"))
                  (list (find :pairs figures :key #'first) (find :herald-detection figures :key #'first))))
  (setf (second (first (psiquantum-components))) 0)
  (expect-equal '(:detector-efficiency 0.934d0) (subseq (first (psiquantum-components)) 0 2)))

(deftest hardware-alquor-preset-envelope (:suite hardware :claim "The Alquor 2.0 presets of 8, 20 and 32 modes keep within the published envelope: insertion loss 4 dB by default and at most 4 dB, with the bound and the fidelity figure recorded as published and the architecture as assumptions")
  (dolist (modes '(8 20 32))
    (let ((a (alquor-processor modes)))
      (expect-equal modes (processor-modes a))
      (expect (< (abs (- (insertion-loss a) 4)) 1d-12) "4 dB by default")
      (expect-equal :published (third (find :insertion-loss-bound-db (processor-sources a) :key #'first)))
      (expect-equal :published (third (find :amplitude-fidelity-bound (processor-sources a) :key #'first)))
      (expect-equal :assumption (third (find :layout (processor-sources a) :key #'first)))))
  (expect (< (abs (- (insertion-loss (alquor-processor 8 :insertion-loss 3)) 3)) 1d-12) "3 dB when asked")
  (expect-argument-error (insertion-loss alquor-processor) (alquor-processor 8 :insertion-loss 5))
  (expect-argument-error (insertion-loss alquor-processor) (alquor-processor 8 :insertion-loss 1))
  (expect-argument-error (modes alquor-processor) (alquor-processor 10))
  (expect-argument-error (path-length quix-20-mode-processor) (quix-20-mode-processor :path-length 20)))

(deftest hardware-random-coupler-errors-known (:suite hardware :claim "RANDOM-COUPLER-ERRORS gives two errors per cell, zero for spread 0, within +-pi/4 always, clipped there when a deviate goes beyond it, and is reproducible from its random state")
  (expect-equal 12 (length (random-coupler-errors 4 0.01)))
  (expect (every #'zerop (random-coupler-errors 3 0)) "spread 0")
  (let* ((state (make-random-state t))
         (a (random-coupler-errors 5 1/10 :random-state (make-random-state state)))
         (b (random-coupler-errors 5 1/10 :random-state (make-random-state state))))
    (expect (every #'= a b) "reproducible")
    (expect (every (lambda (e) (<= (abs e) (/ +pi+ 4))) a) "within pi/4"))
  ;; A uniform of 1 - 1e-15 makes the Box-Muller radius about 8.3, so a
  ;; spread of 1/5 asks for an error beyond pi/4.
  (let* ((values (list (- 1d0 1d-15) 0d0))
         (errors (random-coupler-errors 2 1/5 :uniform (lambda () (if values (pop values) 0.5d0)))))
    (expect (< (abs (- (aref errors 0) (/ +pi+ 4))) 1d-15) "clipped at pi/4")))

;;; ------------------------------------------------------------------
;;; F7.4  Characterisation

(deftest hardware-characterise-exact (:suite hardware :trials 150 :evidence (:max-failure-rate 1/50)
                                       :claim "Without noise, CHARACTERISE gives |T| exactly (within 1e-14), and AMPLITUDE-FIDELITY of a perfect processor's measurement against its target is 1 within 1e-12 when every mode loses the same")
  (with-factors ((modes (integers 2 5)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (p (random-processor prng modes :responses nil :loss :uniform))
           (u (haar (prng-below prng (expt 2 40)) modes))
           (drives (mesh-drives p (mesh-for p u)))
           (tr (transfer-matrix p drives))
           (m (characterise p drives)))
      (expect (dotimes (i (array-total-size m) t)
                (unless (< (abs (- (row-major-aref m i) (abs (row-major-aref tr i)))) 1d-14) (return nil)))
              "|T|")
      (expect (< (abs (- 1 (amplitude-fidelity u m))) 1d-12) "fidelity 1"))))

(deftest hardware-amplitude-fidelity-known (:suite hardware :claim "AMPLITUDE-FIDELITY is (1/N) sum |U_ij| |M_ij| with M's columns, rows or nothing normalised, on known answers")
  (let ((h (scaled (cm '(1 1) '(1 -1)) (sqrt 0.5d0)))
        (i2 (cm '(1 0) '(0 1))))
    (expect (< (abs (- 1 (amplitude-fidelity i2 i2))) 1d-15) "identity")
    (expect (< (abs (- (sqrt 0.5d0) (amplitude-fidelity h i2))) 1d-15) "a balanced splitter against the identity")
    (expect (< (abs (amplitude-fidelity i2 (cm '(0 1) '(1 0)))) 1d-15) "a swap against the identity")
    (let ((m (cm '(2 0) '(0 1))))
      (expect (< (abs (- 1 (amplitude-fidelity i2 m))) 1d-15) "columns normalised")
      (expect (< (abs (- 1 (amplitude-fidelity i2 m :normalise :rows))) 1d-15) "rows normalised")
      (expect (< (abs (- 1.5 (amplitude-fidelity i2 m :normalise nil))) 1d-15) "not normalised"))
    (let ((m (cm '(1 1) '(0 0))))
      (expect (< (abs (- (/ (sqrt 0.5d0) 2) (amplitude-fidelity i2 m :normalise :rows))) 1d-15) "a zero row stays zero")
      (expect (< (abs (- 0.5d0 (amplitude-fidelity i2 m))) 1d-15) "columns of a matrix with a zero row"))
    (expect (< (abs (- 0.5d0 (amplitude-fidelity i2 (cm '(0 0) '(0 1))))) 1d-15) "a zero column stays zero")
    (expect (< (abs (- 1 (amplitude-fidelity (make-complex-matrix 0 0) (make-complex-matrix 0 0)))) 1d-15) "empty"))
  (expect-equal '(:columns :rows nil) (normalisations)))

(deftest hardware-reconstruction-exact (:suite hardware :trials 150 :evidence (:max-failure-rate 1/50)
                                         :claim "Without noise, RECONSTRUCT-TRANSFER-MATRIX gives T up to a unit phase on each row: |R_ij| = |T_ij| and R_ij conj(R_ik) = T_ij conj(T_ik), within 1e-10")
  (with-factors ((modes (integers 2 5)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (p (random-processor prng modes :errors 0.05 :crosstalk 0.05))
           (drives (loop repeat (processor-element-count p) collect (* 6 (prng-float prng))))
           (tr (transfer-matrix p drives))
           (r (reconstruct-transfer-matrix p drives)))
      (expect (loop for i below modes
                    always (loop for j below modes
                                 always (loop for k below modes
                                              always (< (abs (- (* (aref r i j) (conjugate (aref r i k)))
                                                                (* (aref tr i j) (conjugate (aref tr i k)))))
                                                        1d-10))))
              "row products")
      (expect (loop for i below (array-total-size r)
                    always (< (abs (- (abs (row-major-aref r i)) (abs (row-major-aref tr i)))) 1d-10))
              "moduli"))))

(deftest hardware-noisy-characterisation (:suite hardware :claim "With shot and detector noise, CHARACTERISE and RECONSTRUCT-TRANSFER-MATRIX are reproducible from their random state, stay close to the truth with many photons, and give zero rows when almost no light is counted")
  (let* ((p (make-processor 3 :facet-loss 1))
         (drives '(1 2 3 4 5 6))
         (tr (transfer-matrix p drives)))
    (let* ((state (make-random-state t))
           (a (characterise p drives :photons 1d4 :detector-noise 2 :random-state (make-random-state state)))
           (b (characterise p drives :photons 1d4 :detector-noise 2 :random-state (make-random-state state))))
      (expect (same-entries-p a b) "reproducible"))
    (let ((m (characterise p drives :photons 1d8 :uniform (uniform-from 17))))
      (expect (loop for i below (array-total-size m)
                    always (< (abs (- (row-major-aref m i) (abs (row-major-aref tr i)))) 1d-3))
              "close with 1e8 photons"))
    (let ((m (characterise p drives :detector-noise 1d-3 :uniform (uniform-from 18))))
      (expect (loop for i below (array-total-size m)
                    always (< (abs (- (row-major-aref m i) (abs (row-major-aref tr i)))) 0.1))
              "close with small detector noise"))
    (let ((r (reconstruct-transfer-matrix p drives :photons 1d8 :uniform (uniform-from 19))))
      (expect (loop for i below (array-total-size r)
                    always (< (abs (- (abs (row-major-aref r i)) (abs (row-major-aref tr i)))) 1d-3))
              "moduli close with 1e8 photons"))
    (let ((r (reconstruct-transfer-matrix p drives :photons 1d-6 :uniform (uniform-from 20))))
      (expect (loop for i below (array-total-size r) always (zerop (row-major-aref r i)))
              "no light counted, all zero"))))

(defun hardware-poisson-p-value (mean draws uniform)
  "Pearson's p-value of DRAWS draws of the hardware layer's Poisson
sampler of MEAN against the Poisson distribution, with the counts beyond
six standard deviations pooled into the end bins and neighbouring counts
pooled until each bin expects 5 or more."
  (let* ((mean (coerce mean 'double-float))
         (low (max 0 (floor (- mean (* 6 (sqrt mean))))))
         (high (ceiling (+ mean (* 6 (sqrt mean)))))
         (counts (make-array (1+ high) :initial-element 0)))
    (dotimes (s draws)
      (incf (aref counts (min high (max low (cl-photonic/hardware::poisson mean uniform))))))
    (flet ((prob (k) (exp (- (* k (log mean)) mean (loop for i from 2 to k sum (log (coerce i 'double-float)))))))
      (let ((below-low (loop for i from 0 to low sum (prob i)))
            (bins '()) (expected 0d0) (observed 0))
        (loop for k from low to high
              do (incf expected (* draws (cond ((= k low) below-low)
                                               ((= k high) (max 0d0 (- 1 (loop for i from 0 below high sum (prob i)))))
                                               (t (prob k)))))
                 (incf observed (aref counts k))
                 (when (>= expected 5)
                   (push (cons observed expected) bins)
                   (setf expected 0d0 observed 0)))
        (when (plusp expected)
          (let ((last (pop bins)))
            (push (cons (+ (car last) observed) (+ (cdr last) expected)) bins)))
        (chi-squared-tail (loop for (o . e) in bins sum (/ (expt (- o e) 2) e)) (1- (length bins)))))))

(defparameter +noise-family-alpha+ 1/1000000
  "The family-wise significance level of HARDWARE-NOISE-DISTRIBUTIONS.")

(deftest hardware-noise-distributions (:suite hardware :claim "The shot-noise sampler is Poisson for small means (Knuth's method) and large ones (transformed rejection), and the detector-noise sampler is standard normal, by chi-squared tests at family-wise significance 10^-6")
  (with-factors ((seed (seeds)))
    (let ((uniform (uniform-from seed))
          (alpha (/ +noise-family-alpha+ 5)))
      (expect (> (hardware-poisson-p-value 3.5 4000 uniform) alpha) "Poisson, mean 3.5")
      (expect (> (hardware-poisson-p-value 10 4000 uniform) alpha) "Poisson, mean 10, the first by rejection")
      (expect (> (hardware-poisson-p-value 37.5 4000 uniform) alpha) "Poisson, mean 37.5")
      (expect (> (hardware-poisson-p-value 450 4000 uniform) alpha) "Poisson, mean 450")
      ;; Standard normal deviates in 10 bins of equal probability.
      (let ((edges '(-1.2815516 -0.8416212 -0.5244005 -0.2533471 0 0.2533471 0.5244005 0.8416212 1.2815516))
            (counts (make-array 10 :initial-element 0))
            (draws 4000))
        (dotimes (s draws)
          (let ((g (cl-photonic/hardware::gaussian uniform)))
            (incf (aref counts (or (position-if (lambda (e) (< g e)) edges) 9)))))
        (expect (> (chi-squared-tail (loop for c across counts sum (/ (expt (- c (/ draws 10)) 2) (/ draws 10))) 9)
                   alpha)
                "standard normal"))))
  (let ((uniform (uniform-from 23)))
    (expect (< (abs (- (/ (loop repeat 200 sum (cl-photonic/hardware::poisson 1d9 uniform)) 200d0) 1d9)) (* 6 (sqrt (/ 1d9 200))))
            "a mean of 1e9 within six standard errors")
    (expect (zerop (cl-photonic/hardware::poisson 0d0 uniform)) "mean 0"))
  (let ((values (list 0.9d0 1d-300)))
    (expect-equal 1 (cl-photonic/hardware::poisson 1d0 (lambda () (if values (pop values) 0.5d0))) :description "a uniform below 1e-200 ends the product"))
  (expect (< (abs (- (cl-photonic/hardware::log-factorial 20) (log 2432902008176640000d0))) 1d-12) "log 20!")
  (expect (= (cl-photonic/hardware::log-factorial 0) 0) "log 0!"))

(deftest hardware-rare-branches (:suite hardware :claim "The rare paths work: the rejection sampler skips a uniform of 0 and accepts on a second uniform of 0, refinement stops at the bounds from drives near 0 and at 1000, and the presets record phase responses that were set")
  (let ((values (list 0d0 0.5d0)))
    (expect-equal 20 (cl-photonic/hardware::poisson 20d0 (lambda () (if values (pop values) 0.5d0)))
                  :description "a first uniform of 0 is skipped, then the mean's mode"))
  (let ((values (list 0.96d0 0d0)))
    (expect-equal 31 (cl-photonic/hardware::poisson 20d0 (lambda () (if values (pop values) 0.5d0)))
                  :description "a second uniform of 0 accepts"))
  (let* ((p (make-processor 2 :coupler-errors '(0.1 -0.1)))
         (u (haar 9 2))
         (drives (cl-photonic/hardware::refine p (make-array 2 :element-type 'double-float :initial-element 1000d0)
                                               (cl-photonic/hardware::loss-scaled-target p u) 2)))
    (expect (every (lambda (d) (<= 0 d 1000)) drives) "drives stay within [0, 1000]"))
  ;; The target needs heater phases 2 pi - 0.3 and 2 pi - 0.2, so from
  ;; drives of 0.05 the nearest optimum is below 0.
  (let* ((p (make-processor 2))
         (u (transfer-matrix p (list (- (* 2 +pi+) 0.3d0) (- (* 2 +pi+) 0.2d0))))
         (drives (cl-photonic/hardware::refine p (make-array 2 :element-type 'double-float :initial-element 0.05d0)
                                               (cl-photonic/hardware::loss-scaled-target p u) 2)))
    (expect (every (lambda (d) (<= 0 d 1000)) drives) "drives near 0 stay within [0, 1000]"))
  (let ((r (make-phase-response :gain 2)))
    (expect (find '(:phase-responses :set) (processor-sources (quix-20-mode-processor :phase-responses r))
                  :test (lambda (a b) (equal a (subseq b 0 2))))
            "QuiX preset")
    (expect (find '(:phase-responses :set) (processor-sources (alquor-processor 8 :phase-responses r))
                  :test (lambda (a b) (equal a (subseq b 0 2))))
            "Alquor preset")))

;;; ------------------------------------------------------------------
;;; Argument errors

(deftest hardware-argument-errors (:suite hardware :claim "Every hardware operator signals ARGUMENT-ERROR, naming the argument and the operator, for arguments of the wrong kind or range, and NOT-UNITARY for a target that isn't unitary")
  (expect-argument-error (modes make-processor) (make-processor 1))
  (expect-argument-error (modes make-processor) (make-processor 65))
  (expect-argument-error (layout make-processor) (make-processor 3 :layout :mesh))
  (expect-argument-error (convention make-processor) (make-processor 3 :convention :other))
  (expect-argument-error (name make-processor) (make-processor 3 :name 'x))
  (expect-argument-error (sources make-processor) (make-processor 3 :sources '(1 . 2)))
  (expect-argument-error (phase-responses make-processor) (make-processor 3 :phase-responses (list (make-phase-response))))
  (expect-argument-error (phase-responses make-processor) (make-processor 2 :phase-responses '(1 2)))
  (expect-argument-error (coupler-errors make-processor) (make-processor 2 :coupler-errors 0.1))
  (expect-argument-error (coupler-errors make-processor) (make-processor 2 :coupler-errors '(0 1)))
  (expect-argument-error (coupler-errors make-processor) (make-processor 2 :coupler-errors '(0)))
  (expect-argument-error (crosstalk make-processor) (make-processor 2 :crosstalk (make-array '(2 2) :initial-element 0.1)))
  (expect-argument-error (crosstalk make-processor) (make-processor 2 :crosstalk (make-array '(2 2) :initial-contents '((0 2) (0 0)))))
  (expect-argument-error (crosstalk make-processor) (make-processor 2 :crosstalk (make-array '(3 3) :initial-element 0)))
  (expect-argument-error (crosstalk make-processor) (make-processor 2 :crosstalk 0))
  (expect-argument-error (facet-loss make-processor) (make-processor 2 :facet-loss -1))
  (expect-argument-error (propagation-loss make-processor) (make-processor 2 :propagation-loss 11))
  (expect-argument-error (path-lengths make-processor) (make-processor 2 :path-lengths '(1 2 3)))
  (expect-argument-error (excess-loss make-processor) (make-processor 2 :excess-loss '(1 x)))
  (expect-argument-error (offset make-phase-response) (make-phase-response :offset 1001))
  (expect-argument-error (gain make-phase-response) (make-phase-response :gain 0))
  (expect-argument-error (exponent make-phase-response) (make-phase-response :exponent 5))
  (let ((p (make-processor 2)))
    (expect-argument-error (processor processor-element-count) (processor-element-count 2))
    (expect-argument-error (processor element-phases) (element-phases 'p '(0 0)))
    (expect-argument-error (drives element-phases) (element-phases p '(0)))
    (expect-argument-error (drives transfer-matrix) (transfer-matrix p '(0 -1)))
    (expect-argument-error (drives transfer-matrix) (transfer-matrix p '(0 1001)))
    (expect-argument-error (drives transfer-matrix) (transfer-matrix p '(0 #C(0 1))))
    (expect-argument-error (processor transfer-matrix) (transfer-matrix nil '(0 0)))
    (expect-argument-error (processor insertion-loss) (insertion-loss nil))
    (expect-argument-error (processor mesh-drives) (mesh-drives nil (make-mesh 2)))
    (expect-argument-error (mesh mesh-drives) (mesh-drives p (make-mesh 3)))
    (expect-argument-error (mesh mesh-drives) (mesh-drives p (make-mesh 2 :convention :ps-then-tbs)))
    (expect-argument-error (mesh mesh-drives) (mesh-drives p 'mesh))
    (expect-argument-error (processor programming-distance) (programming-distance nil '(0 0) (identity-matrix 2)))
    (expect-argument-error (target programming-distance) (programming-distance p '(0 0) (identity-matrix 3)))
    (expect-argument-error (processor program-unitary) (program-unitary 1 (identity-matrix 2)))
    (expect-argument-error (target program-unitary) (program-unitary p '((1 0) (0 1))))
    (expect-argument-error (iterations program-unitary) (program-unitary p (identity-matrix 2) :iterations -1))
    (expect-equal :not-unitary (handler-case (program-unitary p (cm '(1 1) '(0 1))) (not-unitary () :not-unitary)))
    (expect-argument-error (processor characterise) (characterise nil '(0 0)))
    (expect-argument-error (photons characterise) (characterise p '(0 0) :photons 0))
    (expect-argument-error (detector-noise characterise) (characterise p '(0 0) :detector-noise -1))
    (expect-argument-error (random-state characterise) (characterise p '(0 0) :random-state 3))
    (expect-argument-error (uniform characterise) (characterise p '(0 0) :uniform 3))
    (expect-argument-error (uniform characterise) (characterise p '(0 0) :photons 10 :uniform (lambda () 1)))
    (expect-argument-error (uniform characterise) (characterise p '(0 0) :photons 10 :uniform (lambda () 'x)))
    (expect-argument-error (processor reconstruct-transfer-matrix) (reconstruct-transfer-matrix nil '(0 0)))
    (expect-argument-error (photons reconstruct-transfer-matrix) (reconstruct-transfer-matrix p '(0 0) :photons -1))
    (expect-argument-error (target amplitude-fidelity) (amplitude-fidelity (make-complex-matrix 2 3) (identity-matrix 2)))
    (expect-argument-error (measured amplitude-fidelity) (amplitude-fidelity (identity-matrix 2) (identity-matrix 3)))
    (expect-argument-error (normalise amplitude-fidelity) (amplitude-fidelity (identity-matrix 2) (identity-matrix 2) :normalise :both))
    (expect-equal :not-unitary (handler-case (amplitude-fidelity (cm '(1 1) '(0 1)) (identity-matrix 2)) (not-unitary () :not-unitary))))
  (expect-argument-error (modes random-coupler-errors) (random-coupler-errors 1 0.1))
  (expect-argument-error (spread random-coupler-errors) (random-coupler-errors 3 0.3))
  (expect-argument-error (excess-loss quix-20-mode-processor) (quix-20-mode-processor :excess-loss -1))
  (expect-argument-error (insertion-loss alquor-processor) (alquor-processor 20 :insertion-loss 4.5)))

(deftest hardware-mesh-drives-refusals (:suite hardware :claim "MESH-DRIVES refuses a processor whose crosstalk leaves its elements dependent, whose crosstalk needs too many 2 pi wraps, or whose phase responses can't reach 2 pi within the largest drive")
  (let ((mesh (make-mesh 2 :cells (list (make-mesh-cell 0 0.3 0.2)) :phases '(0 0))))
    (expect-argument-error (processor mesh-drives)
                           (mesh-drives (make-processor 2 :crosstalk (make-array '(2 2) :initial-contents '((0 -1) (-1 0)))) mesh))
    (expect-argument-error (processor mesh-drives)
                           (mesh-drives (make-processor 2 :crosstalk (make-array '(2 2) :initial-contents '((0 1) (0.999 0)))) mesh))
    (expect-argument-error (processor mesh-drives)
                           (mesh-drives (make-processor 2 :phase-responses (make-phase-response :gain 1/1000000)) mesh))))

;;; ------------------------------------------------------------------
;;; Control units (ROADMAP.md, 0.7.0)

(deftest hardware-waiting-costs-light (:suite hardware :trials 100 :evidence (:max-failure-rate 1/25)
                                        :claim "What CONTROL-UNIT-TRANSMISSION says outlives the delay is what is left of a photon after the line's loss over the distance light covers in the time: the logarithm grows with the delay and with the loss alike and falls with the index, and two delays in a row are one of their sum")
  (with-factors ((delay (integers 100 30000)) (more (integers 100 30000)) (loss (integers 1 40)) (index (integers 100 300)))
    (flet ((left (delay loss index)
             (log (control-unit-transmission (make-control-unit :delay delay :line-loss loss :line-index index)))))
      (let ((once (left delay loss (/ index 100))))
        (expect (close-number-p (exp (left (+ delay more) loss (/ index 100)))
                                (exp (+ once (left more loss (/ index 100)))) 1d-12)
                "two delays")
        (expect (< (abs (- (/ (left delay (* 2 loss) (/ index 100)) once) 2)) 1d-6) "twice the loss")
        (expect (< (abs (- (/ (left delay loss (/ index 50)) once) 1/2)) 1d-6) "twice the index")))))

(deftest hardware-control-units-known (:suite hardware :claim "A kilometre of line at 3 dB per km, which takes 3335.6 ns at an index of 1, halves the light; no delay and no loss cost nothing, exactly, and a delay beyond 1200 dB leaves nothing; QuiX's unit has 32 inputs, 32 outputs and 150 ns, published, and costs 0.0061 dB with its assumed fibre")
  (expect (< (abs (- (control-unit-transmission (make-control-unit :delay 3335.6409519815204d0 :line-index 1 :line-loss 3))
                     0.5011872336272722d0))
             1d-15)
          "10^-0.3")
  (expect-equal '(1d0 1d0 0d0 nil nil "" 0d0 0.2d0 1.468d0 ())
                (let ((unit (make-control-unit)))
                  (list (control-unit-transmission unit)
                        (control-unit-transmission (make-control-unit :delay 1000 :line-loss 0))
                        (control-unit-transmission (make-control-unit :delay 1000000000 :line-loss 1000000))
                        (control-unit-inputs unit) (control-unit-outputs unit) (control-unit-name unit)
                        (control-unit-delay unit) (control-unit-line-loss unit) (control-unit-line-index unit)
                        (control-unit-sources unit))))
  (let ((unit (quix-control-unit)))
    (expect-equal '(32 32 150d0 "QuiX control unit")
                  (list (control-unit-inputs unit) (control-unit-outputs unit) (control-unit-delay unit) (control-unit-name unit)))
    (expect (< (abs (- (* -10 (log (control-unit-transmission unit) 10)) 0.0061266d0)) 1d-6) "30.6 m at 0.2 dB per km")
    (expect-equal '((:inputs :published) (:outputs :published) (:delay-ns :published)
                    (:line-loss-db-per-km :assumption) (:line-index :assumption))
                  (mapcar (lambda (entry) (list (first entry) (third entry))) (control-unit-sources unit)))
    (expect-equal 5d0 (control-unit-line-loss (quix-control-unit :line-loss 5)))
    (expect (control-unit-p unit) "a control unit")
    (expect (not (control-unit-p (make-processor 2))) "a processor isn't one"))
  (expect-argument-error (control control-unit-transmission) (control-unit-transmission :none))
  (expect-argument-error (inputs make-control-unit) (make-control-unit :inputs -1))
  (expect-argument-error (outputs make-control-unit) (make-control-unit :outputs 1/2))
  (expect-argument-error (delay make-control-unit) (make-control-unit :delay -1))
  (expect-argument-error (line-loss make-control-unit) (make-control-unit :line-loss -1))
  (expect-argument-error (line-index make-control-unit) (make-control-unit :line-index 1/2)))

;;; ------------------------------------------------------------------
;;; Hostile arguments, float traps and exports

(defun hardware-hostile-calls (x)
  "One call of each hardware operator with X in a place that wants
something else."
  (let ((p (make-processor 2)))
    (list (lambda () (make-processor x))
          (lambda () (make-processor 2 :layout x))
          (lambda () (make-processor 2 :convention x))
          (lambda () (make-processor 2 :name x))
          (lambda () (make-processor 2 :sources x))
          (lambda () (make-processor 2 :phase-responses x))
          (lambda () (make-processor 2 :coupler-errors x))
          (lambda () (make-processor 2 :crosstalk x))
          (lambda () (make-processor 2 :facet-loss x))
          (lambda () (make-processor 2 :propagation-loss x))
          (lambda () (make-processor 2 :path-lengths x))
          (lambda () (make-processor 2 :excess-loss x))
          (lambda () (make-phase-response :offset x))
          (lambda () (make-phase-response :gain x))
          (lambda () (make-phase-response :exponent x))
          (lambda () (processor-element-count x))
          (lambda () (element-phases x '(0 0)))
          (lambda () (element-phases p x))
          (lambda () (transfer-matrix p x))
          (lambda () (insertion-loss x))
          (lambda () (insertion-loss p x))
          (lambda () (mesh-drives p x))
          (lambda () (programming-distance p '(0 0) x))
          (lambda () (program-unitary p x))
          (lambda () (program-unitary p (identity-matrix 2) :iterations x))
          (lambda () (characterise p x))
          (lambda () (characterise p '(0 0) :photons x))
          (lambda () (characterise p '(0 0) :detector-noise x))
          (lambda () (characterise p '(0 0) :photons 10 :random-state x))
          (lambda () (characterise p '(0 0) :uniform x))
          (lambda () (reconstruct-transfer-matrix x '(0 0)))
          (lambda () (reconstruct-transfer-matrix p '(0 0) :detector-noise x))
          (lambda () (amplitude-fidelity x (identity-matrix 2)))
          (lambda () (amplitude-fidelity (identity-matrix 2) x))
          (lambda () (amplitude-fidelity (identity-matrix 2) (identity-matrix 2) :normalise x))
          (lambda () (quix-20-mode-processor :path-length x))
          (lambda () (quix-20-mode-processor :excess-loss x))
          (lambda () (alquor-processor x))
          (lambda () (quandela-processor x))
          (lambda () (quandela-processor :ascella :coupler-errors x))
          (lambda () (quandela-processor :ascella :crosstalk x))
          (lambda () (quandela-processor :ascella :phase-responses x))
          (lambda () (quandela-source x))
          (lambda () (quandela-source :ascella :inputs x :g2 x))
          (lambda () (quandela-source :ascella :mean-photons x :overlap x))
          (lambda () (quandela-source :ascella :extra-photon x))
          (lambda () (quandela-source :ascella :fewest-photons x))
          (lambda () (alquor-processor 8 :insertion-loss x))
          (lambda () (make-control-unit :name x))
          (lambda () (make-control-unit :inputs x))
          (lambda () (make-control-unit :outputs x))
          (lambda () (make-control-unit :sources x))
          (lambda () (control-unit-transmission (make-control-unit :delay x)))
          (lambda () (control-unit-transmission (make-control-unit :delay 1 :line-loss x)))
          (lambda () (control-unit-transmission (make-control-unit :delay 1 :line-index x)))
          (lambda () (control-unit-transmission x))
          (lambda () (quix-12-mode-processor :coupler-errors x))
          (lambda () (quix-12-mode-processor :crosstalk x))
          (lambda () (quix-12-mode-processor :phase-responses x))
          (lambda () (psiquantum-pair-source :pairs x))
          (lambda () (psiquantum-pair-source :purity x))
          (lambda () (psiquantum-pair-source :herald-efficiency x))
          (lambda () (psiquantum-pair-source :signal-efficiency x))
          (lambda () (psiquantum-pair-source :herald-detection x))
          (lambda () (quix-control-unit :line-loss x))
          (lambda () (quix-control-unit :line-index x))
          (lambda () (random-coupler-errors x 0.01))
          (lambda () (random-coupler-errors 3 x)))))

(deftest hardware-hostile-arguments (:suite hardware :claim "Every hardware operator, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (loop for call in (hardware-hostile-calls x)
          for which from 0
          do (expect-equal :fine
                           (handler-case (progn (funcall call) :fine)
                             (photonic-error () :fine)
                             (error (c) (list :other-error (type-of c)
                                              (let ((*print-circle* t)) (princ-to-string c)))))
                           :description (let ((*print-circle* t)) (format nil "operator ~D with ~S" which x))))))

(deftest hardware-strict-float-traps (:suite hardware :claim "With underflow, overflow, invalid and divide-by-zero trapped, the hardware layer runs on extreme but valid figures: the largest losses, drives of 1000 with exponent 4, coupler errors of pi/4, tiny and huge photon numbers, and the 20-mode preset; amplitudes below 1e-120 come out as exactly 0")
  (with-strict-float-traps
    (let* ((p (make-processor 3 :facet-loss 100 :propagation-loss 10 :path-lengths 100 :excess-loss 100
                                :phase-responses (make-phase-response :gain 1000 :exponent 4)
                                :coupler-errors (make-list 6 :initial-element (/ +pi+ 4))))
           (drives (make-list 6 :initial-element 1000)))
      (expect (complex-matrix-p (transfer-matrix p drives)) "transfer matrix")
      (expect (realp (insertion-loss p drives)) "insertion loss")
      (expect (complex-matrix-p (characterise p drives :photons 1d9 :detector-noise 1d9 :uniform (uniform-from 1))) "characterise")
      (expect (complex-matrix-p (reconstruct-transfer-matrix p drives :photons 1d-6 :uniform (uniform-from 2))) "reconstruct")
      (expect (complex-matrix-p (reconstruct-transfer-matrix p drives)) "reconstruct without noise")
      (expect (realp (amplitude-fidelity (identity-matrix 3) (characterise p drives))) "fidelity of a dark processor")
      (expect (realp (programming-distance p drives (identity-matrix 3))) "distance"))
    ;; Through five modes of crossed couplers and 1300 dB, the corner
    ;; paths fall near 1e-129: below 1e-120, so dark.
    (let* ((p (make-processor 5 :facet-loss 100 :propagation-loss 10 :path-lengths 100 :excess-loss 100
                                :coupler-errors (make-list 20 :initial-element (/ +pi+ 4))))
           (m (transfer-matrix p (make-list 20 :initial-element 1000))))
      (expect (and (zerop (aref m 0 4)) (zerop (aref m 4 0))) "paths below 1e-120 are dark")
      (expect (< 1d-115 (abs (aref m 0 3)) 1d-110) "a path near 1e-113 is kept"))
    (let ((p (make-processor 3 :facet-loss 40)))
      (expect (complex-matrix-p (reconstruct-transfer-matrix p '(1 2 3 4 5 6))) "reconstruct at the edge of flushing")
      (expect (realp (amplitude-fidelity (cm '(1d-130 1 0) '(1 1d-130 0) '(0 0 1)) (characterise p '(1 2 3 4 5 6))))
              "tiny target entries"))
    (let ((p (make-processor 3 :phase-responses (make-phase-response :gain 1/1000000 :exponent 4)
                                :crosstalk (let ((a (make-array '(6 6) :initial-element 0d0)))
                                             (setf (aref a 0 1) 1d-31 (aref a 1 0) 1d-29) a))))
      (expect (realp (insertion-loss p '(1d-31 1d-29 1 2 3 4))) "tiny drives, gains and crosstalk"))
    (let ((p (make-processor 3 :coupler-errors (random-coupler-errors 3 0.05 :uniform (uniform-from 3)))))
      (expect (realp (nth-value 1 (program-unitary p (haar 4 3) :iterations 3))) "programming"))
    (let ((q (quix-20-mode-processor)))
      (expect (realp (amplitude-fidelity (haar 6 20) (characterise q (mesh-drives q (clements-decomposition (haar 6 20))))))
              "the preset"))))

(deftest every-hardware-export-is-covered (:suite hardware :claim "Every symbol the hardware package exports is one this suite tests, and the layer imports only the matrices, meshes, sources and heralding symbols it needs")
  (let ((named '(phase-response make-phase-response phase-response-p phase-response-offset phase-response-gain
                 phase-response-exponent processor make-processor processor-p processor-name processor-modes
                 processor-layout processor-convention processor-cell-modes processor-element-count
                 processor-phase-responses processor-coupler-errors processor-crosstalk processor-facet-loss
                 processor-propagation-loss processor-path-lengths processor-excess-loss processor-sources
                 element-phases transfer-matrix cell-transfer-matrix insertion-loss mesh-drives programming-distance program-unitary
                 characterise normalisations amplitude-fidelity reconstruct-transfer-matrix quix-20-mode-processor
                 alquor-processor quandela-processor quandela-source random-coupler-errors
                 control-unit make-control-unit control-unit-p control-unit-name control-unit-inputs control-unit-outputs
                 control-unit-delay control-unit-line-loss control-unit-line-index control-unit-sources
                 control-unit-transmission quix-control-unit quix-12-mode-processor
                 psiquantum-components psiquantum-pair-source))
        (types '(phase-response processor control-unit))
        ;; DEFSTRUCT made these; ECL and CLISP keep no docstring set on them, and CMUCL
        ;; none on a structure type, so those two checks run elsewhere.
        (struct-made '(phase-response-p phase-response-offset phase-response-gain phase-response-exponent
                       processor-p processor-name processor-modes processor-layout processor-convention
                       processor-cell-modes processor-phase-responses processor-coupler-errors
                       processor-crosstalk processor-facet-loss processor-propagation-loss
                       processor-path-lengths processor-excess-loss processor-sources
                       control-unit-p control-unit-name control-unit-inputs control-unit-outputs control-unit-delay
                       control-unit-line-loss control-unit-line-index control-unit-sources)))
    (declare (ignorable struct-made))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/hardware))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (s named)
      (cond ((member s types)
             #-cmucl (expect (stringp (documentation s 'structure)) (format nil "~S has a docstring" s)))
            (t (expect (fboundp s) (format nil "~S is a function" s))
               (unless #+(or ecl clisp) (member s struct-made) #-(or ecl clisp) nil
                 (expect (stringp (documentation s 'function)) (format nil "~S has a docstring" s)))))))
  (flet ((imported-from (layer)
           (sort (loop for s being the present-symbols of '#:cl-photonic/hardware
                       when (eq (symbol-package s) (find-package layer))
                         collect (symbol-name s))
                 #'string<)))
    (expect-equal (list "COMPLEX-MATRIX-P" "ENSURE-UNITARY" "MAKE-COMPLEX-MATRIX" "MAKE-PARTS" "PARTS") (imported-from '#:cl-photonic/matrices))
    (expect-equal (list "CELL-CONVENTIONS" "CLEMENTS-DECOMPOSITION" "LAYOUT-MODES" "MESH-CELL-MODE" "MESH-CELL-PHI"
                        "MESH-CELL-THETA" "MESH-CELLS" "MESH-CONVENTION" "MESH-MODES" "MESH-P" "RECK-DECOMPOSITION")
                  (imported-from '#:cl-photonic/meshes))
    (expect-equal (list "MAKE-PHOTON-SOURCE" "OVERLAP-FROM-VISIBILITY" "PHOTON-SOURCE-G2" "PHOTON-SOURCE-INPUTS"
                        "PHOTON-SOURCE-MEAN-PHOTONS" "PHOTON-SOURCE-OVERLAP")
                  (imported-from '#:cl-photonic/sources))
    (expect-equal (list "MAKE-PAIR-SOURCE") (imported-from '#:cl-photonic/heralding))))
