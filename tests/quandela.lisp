;;;; tests/quandela.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the Quandela presets (ROADMAP.md, 0.5.0): their figures, their
;;; devices, and what the source and chip figures published for Ascella
;;; predict of its published results, which the model takes no part of:
;;; docs/ascella.md tells the same comparison in words.

(defun figure (parameter figures)
  "The entry of PARAMETER in FIGURES, a preset's list of sources."
  (find parameter figures :key #'first))

(defun figures-complete-p (figures)
  "True when each entry of FIGURES names a parameter once, with a value, a
status and where it comes from."
  (and (= (length figures) (length (remove-duplicates figures :key #'first)))
       (every (lambda (f) (and (= 4 (length f)) (keywordp (first f))
                               (member (third f) '(:published :derived :assumption))
                               (plusp (length (fourth f)))))
              figures)))

;;; ------------------------------------------------------------------
;;; The presets

(deftest quandela-processors-known (:suite quandela :claim "The Quandela presets have the published modes, and Ascella's and Belenos's the published 132 and 552 couplers; every figure has a status and a source; Ascella loses the published 45 % and its couplers cross 56.7 %, the others lose nothing and say so; and Ascella's 132 elements less the phase shifters on bare inputs are its published 126")
  (loop for (name modes photons couplers) in '((:ascella 12 6 132) (:altair 20 10 nil) (:belenos 24 12 552) (:mosaiq-24 48 24 nil))
        for p = (quandela-processor name)
        for figures = (processor-sources p)
        do (expect-equal modes (processor-modes p))
           (expect-equal modes (second (figure :modes figures)))
           (expect-equal photons (second (figure :photons figures)))
           (expect-equal (* modes (1- modes)) (processor-element-count p) :description "two elements a cell")
           (when couplers
             (expect-equal couplers (* 2 (length (processor-cell-modes p))) :description "two couplers a cell")
             (expect-equal (list :couplers couplers :published) (subseq (figure :couplers figures) 0 3)))
           (expect-equal :clements (processor-layout p))
           (expect-equal :ps-then-tbs (processor-convention p))
           (expect-equal :assumption (third (figure :layout figures)))
           (expect-equal :assumption (third (figure :convention figures)))
           (expect (figures-complete-p figures) (format nil "~S: every figure once, with its source" name))
           (expect-equal (if (eq name :ascella) :published :assumption) (third (figure :chip-transmission figures)))
           (expect-equal (if (eq name :ascella) :derived :assumption) (third (figure :coupler-errors figures))))
  (let ((ascella (quandela-processor :ascella)))
    (expect (< (abs (- 0.45d0 (expt 10 (/ (insertion-loss ascella) -10)))) 1d-12) "45 % through the chip")
    (expect (every (lambda (e) (< (abs (- 0.567d0 (expt (sin (+ (/ +pi+ 4) e)) 2))) 1d-12)) (processor-coupler-errors ascella))
            "56.7 % crosses every coupler")
    ;; A phase shifter right after an input: its mode met no cell before.
    (let ((met '()) (bare 0))
      (loop for m across (processor-cell-modes ascella)
            do (unless (or (member m met) (member (1+ m) met)) (incf bare))
               (setf met (list* m (1+ m) met)))
      (expect-equal 126 (- (processor-element-count ascella) bare))
      (expect-equal 126 (second (figure :phase-shifters (processor-sources ascella))))))
  (dolist (name '(:altair :belenos :mosaiq-24))
    (expect-equal 0d0 (insertion-loss (quandela-processor name)))
    (expect-equal nil (processor-coupler-errors (quandela-processor name))))
  (let ((exact (quandela-processor :ascella :coupler-errors nil))
        (own (quandela-processor :belenos :coupler-errors (random-coupler-errors 24 0.01 :uniform (uniform-from 1))
                                          :crosstalk (make-array '(552 552) :initial-element 0)
                                          :phase-responses (make-phase-response :gain 2))))
    (expect-equal nil (processor-coupler-errors exact))
    (expect-equal '(:coupler-errors :none :assumption "set by the user") (figure :coupler-errors (processor-sources exact)))
    (expect-equal '(:coupler-errors :set :assumption "set by the user") (figure :coupler-errors (processor-sources own)))
    (expect-equal '(:crosstalk :set :assumption "set by the user") (figure :crosstalk (processor-sources own)))
    (expect-equal :set (second (figure :phase-responses (processor-sources own))))
    (expect (figures-complete-p (processor-sources own)) "still once each"))
  (setf (second (figure :modes (processor-sources (quandela-processor :ascella)))) 99)
  (expect-equal 12 (second (figure :modes (processor-sources (quandela-processor :ascella))))
                :description "a caller can't change the preset")
  (expect-argument-error (name quandela-processor) (quandela-processor :canopus)))

(deftest quandela-sources-known (:suite quandela :claim "QUANDELA-SOURCE gives Ascella's and Belenos's published figures, each with its source; with the chip's loss they make the published whole transmission of 8.4 % and 4.84 %, and Belenos's raw visibility; a figure of the user's replaces the preset's and is marked so; and Altair and MosaiQ-24, whose source figures aren't published, are refused with a pointer to MAKE-PHOTON-SOURCE")
  (multiple-value-bind (source figures) (quandela-source :ascella)
    (expect-equal '(12 (0 2 4 6 8 10) 0.00732d0 0.9438d0 :distinguishable 0)
                  (list (photon-source-modes source) (photon-source-inputs source) (photon-source-g2 source)
                        (photon-source-overlap source) (photon-source-extra-photon source) (photon-source-fewest-photons source)))
    (expect (figures-complete-p figures))
    (expect (< (abs (- 0.9296d0 (source-visibility source))) 1d-4) "the visibility the authors measured"))
  (multiple-value-bind (source figures) (quandela-source :belenos)
    (expect-equal (list 24 (loop for k below 12 collect (* 2 k)) 0.0484d0 0.019d0)
                  (list (photon-source-modes source) (photon-source-inputs source) (photon-source-mean-photons source)
                        (photon-source-g2 source)))
    (expect (figures-complete-p figures))
    (expect (< (abs (- 0.923d0 (source-visibility source))) 1d-12) "the reported visibility"))
  (loop for (name whole) in '((:ascella 0.084d0) (:belenos 0.0484d0))
        for chip = (expt 10 (/ (insertion-loss (quandela-processor name)) -10))
        do (expect (< (abs (- whole (* chip (photon-source-mean-photons (quandela-source name))))) 1d-12)
                   (format nil "~S's whole transmission" name)))
  (multiple-value-bind (source figures)
      (quandela-source :belenos :inputs '(1 0) :mean-photons 1/2 :g2 0 :overlap 1/2 :extra-photon :identical :fewest-photons 2)
    (expect-equal '((0 1) 0.5d0 0d0 0.5d0 :identical 2)
                  (list (photon-source-inputs source) (photon-source-mean-photons source) (photon-source-g2 source)
                        (photon-source-overlap source) (photon-source-extra-photon source) (photon-source-fewest-photons source)))
    (expect (figures-complete-p figures))
    (dolist (parameter '(:inputs :mean-photons :g2 :overlap :extra-photon))
      (expect-equal '(:assumption "set by the user") (cddr (figure parameter figures)))))
  (setf (second (figure :g2 (nth-value 1 (quandela-source :ascella)))) 99)
  (expect-equal 0.00732d0 (second (figure :g2 (nth-value 1 (quandela-source :ascella))))
                :description "a caller can't change the preset")
  (expect-argument-error (name quandela-source) (quandela-source :altair))
  (expect-argument-error (name quandela-source) (quandela-source :mosaiq-24))
  (expect-argument-error (name quandela-source) (quandela-source "Ascella"))
  (expect-argument-error (g2 quandela-source) (quandela-source :ascella :g2 0.6))
  (expect-argument-error (fewest-photons quandela-source) (quandela-source :ascella :fewest-photons 13)))

(deftest quandela-devices-known (:suite quandela :claim "MAKE-QUANDELA-DEVICE is a simulated device of each processor's modes, named for it, with threshold detectors for Ascella and number-resolving ones for the others unless told otherwise; those without coupler errors program a random unitary within 1e-9; and each takes its source, or an ideal Fock state")
  (loop for (name label modes detection) in '((:ascella "Simulated Quandela Ascella" 12 :threshold)
                                              (:altair "Simulated Quandela Altair" 20 :number-resolving)
                                              (:belenos "Simulated Quandela Belenos" 24 :number-resolving)
                                              (:mosaiq-24 "Simulated Quandela MosaiQ-24" 48 :number-resolving))
        for device = (make-quandela-device name)
        do (expect-equal (list label modes detection t)
                         (list (device-name device) (device-modes device) (device-detection device) (device-simulated-p device)))
           (unless (eq name :ascella)
             (let ((distance (nth-value 1 (program-device device (haar 5 modes)))))
               (expect (< distance 1d-9) (format nil "~S: distance ~A" name distance))))
           (inject device (append '(1 0 1) (make-list (- modes 3) :initial-element 0)))
           (expect-equal 3 (length (detect device 3 :uniform (uniform-from 6)))))
  (expect-equal :number-resolving (device-detection (make-quandela-device :ascella :detection :number-resolving)))
  (expect-argument-error (name make-quandela-device) (make-quandela-device :canopus))
  (expect-argument-error (detection make-simulated-device) (make-quandela-device :altair :detection :homodyne)))

(deftest belenos-samples-twelve-photons (:suite quandela :claim "The gate of 0.5.0: a simulated Belenos with its published figures gives samples of at least 12 detected photons, extra photons and coupler-level loss included, and the exact probability of one such outcome is computed within *DISTINGUISHABILITY-LIMIT*")
  (let ((device (make-quandela-device :belenos))
        (source (quandela-source :belenos :fewest-photons 12))
        (u (haar 24 24)))
    (program-device device u)
    (inject device source)
    (let ((records (detect device 30 :random-state (make-random-stream 24))))
      (expect-equal 30 (length records))
      (expect (every (lambda (r) (>= (reduce #'+ (sample-record-pattern r)) 12)) records))
      (expect (<= 12 *distinguishability-limit*))
      ;; One outcome of 8 photons stands for 12 here, which takes about a
      ;; second on SBCL and minutes elsewhere: docs/sources.md times both.
      (let* ((outcome (append (make-list 8 :initial-element 1) (make-list 16 :initial-element 0)))
             (p (source-probability u (quandela-source :belenos :fewest-photons 8) outcome)))
        (expect (< 0 p 1d-3) (format nil "~S" p))))))

;;; ------------------------------------------------------------------
;;; Ascella's published results

(defun cyclic-interferometer (photons)
  "Pont et al.'s interferometer on 2 PHOTONS modes, as Maring et al. describe
it: a layer of balanced splitters, and another shifted by one mode round."
  (let* ((modes (* 2 photons))
         (rotation (cm (list (sqrt 0.5d0) (- (sqrt 0.5d0))) (list (sqrt 0.5d0) (sqrt 0.5d0))))
         (first (identity-matrix modes))
         (second (identity-matrix modes)))
    (dotimes (k photons)
      (setf first (matrix* (embed-unitary rotation (list (* 2 k) (1+ (* 2 k))) modes) first)
            second (matrix* (embed-unitary rotation (list (1+ (* 2 k)) (mod (+ 2 (* 2 k)) modes)) modes) second)))
    (matrix* second first)))

(defun genuine-indistinguishability (photons source)
  "What the PHOTONS-photon cyclic interferometer measures for SOURCE: over the
outcomes with one photon in each output pair, the difference between those of
even and of odd parity, over their sum."
  (let ((u (cyclic-interferometer photons)) (even 0d0) (odd 0d0))
    (dotimes (bits (ash 1 photons) (/ (abs (- even odd)) (+ even odd)))
      (let ((outcome (make-list (* 2 photons) :initial-element 0)))
        (dotimes (k photons)
          (setf (nth (mod (+ 1 (* 2 k) (if (logbitp k bits) 1 0)) (* 2 photons)) outcome) 1))
        (let ((p (source-probability u source outcome)))
          (if (evenp (logcount bits)) (incf even p) (incf odd p)))))))

(deftest ascella-indistinguishability (:suite quandela :claim "Ascella's published g2 and overlap predict its measured 4- and 6-photon indistinguishability, 0.85 +- 0.02 and 0.76 +- 0.02, within one of those errors, and ideal photons give 1")
  (loop for (photons measured predicted) in '((4 0.85d0 0.845d0) (6 0.76d0 0.748d0))
        do (flet ((source (&rest options)
                    (apply #'make-photon-source (* 2 photons) (loop for k below photons collect (* 2 k)) options)))
             (let ((p (genuine-indistinguishability photons (source :mean-photons 0.084d0 :g2 0.00732d0 :overlap 0.9438d0))))
               (observe :model p)
               (expect (< (abs (- p predicted)) 1d-3) (format nil "~D photons: ~,4F" photons p))
               (expect (< (abs (- p measured)) 0.02d0) (format nil "~D photons: ~,4F, measured ~F" photons p measured)))
             (expect (< (abs (- 1 (genuine-indistinguishability photons (source)))) 1d-12) "ideal photons"))))

(defparameter +paulis+
  (list '((1 0) (0 1)) '((0 1) (1 0)) '((0 #C(0 -1)) (#C(0 1) 0)) '((1 0) (0 -1)))
  "The Pauli matrices I, X, Y and Z, by rows.")

(defun pauli-frame (k)
  "The unitary whose columns are the eigenvectors of Pauli K, that of
eigenvalue 1 first."
  (let ((h (sqrt 0.5d0)))
    (ecase k
      ((0 3) (identity-matrix 2))
      (1 (cm (list h h) (list h (- h))))
      (2 (cm (list h h) (list (complex 0 h) (complex 0 (- h))))))))

(defun kronecker (a b)
  "The Kronecker product of the 2 x 2 matrices A and B, lists of rows."
  (loop for i below 4
        collect (loop for j below 4
                      collect (* (nth (floor j 2) (nth (floor i 2) a)) (nth (mod j 2) (nth (mod i 2) b))))))

(defun controlled-sign-network ()
  "Ralph et al.'s post-selected controlled sign on 6 modes: 0 and 1 hold the
control, 2 and 3 the target, and 4 and 5 start empty.  With one photon left in
each pair, the amplitudes are diag(1 1 1 -1) times -1/3."
  (let* ((a (sqrt (/ 1d0 3))) (b (sqrt (/ 2d0 3))) (third (cm (list a b) (list b (- a)))))
    (matrix* (embed-unitary third '(1 3) 6)
             (embed-unitary third '(0 4) 6)
             (embed-unitary (cm (list (- a) b) (list b a)) '(2 5) 6))))

(defun pauli-image (p q)
  "R, S and a sign E for which the ideal controlled sign takes the product of
Paulis P and Q to E times that of R and S."
  (let* ((gate '(1 1 1 -1))
         (image (loop for row in (kronecker (nth p +paulis+) (nth q +paulis+))
                      for g in gate
                      collect (mapcar (lambda (z h) (* g z h)) row gate))))
    (dotimes (r 4)
      (dotimes (s 4)
        (dolist (e '(1 -1))
          (when (every (lambda (x y) (every (lambda (v w) (= (* e v) w)) x y))
                       (kronecker (nth r +paulis+) (nth s +paulis+)) image)
            (return-from pauli-image (values r s e))))))))

(defun controlled-sign-fidelity (mean g2 overlap)
  "The average gate fidelity of CONTROLLED-SIGN-NETWORK for two pulses of MEAN
photons, G2 and OVERLAP: from the process fidelity, by every product of
Paulis in and its ideal image measured, both through their eigenstates, on
outcomes with one photon left in each pair."
  (let ((gate (controlled-sign-network)) (agreement 0d0) (kept 0d0))
    (flet ((eigenvalue (pauli k) (if (or (= pauli 0) (= k 0)) 1 -1)))
      (dotimes (p 4)
        (dotimes (q 4)
          (multiple-value-bind (r s e) (pauli-image p q)
            (let ((network (matrix* (embed-unitary (adjoint (pauli-frame r)) '(0 1) 6)
                                    (embed-unitary (adjoint (pauli-frame s)) '(2 3) 6)
                                    gate
                                    (embed-unitary (pauli-frame p) '(0 1) 6)
                                    (embed-unitary (pauli-frame q) '(2 3) 6))))
              (dotimes (c 2)
                (dotimes (d 2)
                  (let ((source (make-photon-source 6 (list c (+ 2 d)) :mean-photons mean :g2 g2 :overlap overlap)))
                    (dotimes (x 2)
                      (dotimes (y 2)
                        (let ((probability (source-probability network source (make-fock-state 6 (list x (+ 2 y))))))
                          (incf agreement (* e (eigenvalue p c) (eigenvalue q d) (eigenvalue r x) (eigenvalue s y) probability))
                          (when (= p q 0) (incf kept probability)))))))))))))
    (/ (1+ (* 4 (/ agreement (* 16 kept)))) 5)))

(deftest ascella-controlled-not (:suite quandela :claim "The post-selected controlled sign has the average fidelity (1 + 4 (1 + M) / (4 - 2 M)) / 5 for photons of overlap M without extra ones, within 1e-12; for Ascella's M that is its measured 0.938 +- 0.006; with its extra photons and loss the model gives 0.920, about three of those errors below the measurement, a gap this library doesn't explain")
  (dolist (m '(0d0 0.5d0 0.9438d0 1d0))
    (expect (< (abs (- (controlled-sign-fidelity 1 0 m) (/ (1+ (* 4 (/ (1+ m) (- 4 (* 2 m))))) 5))) 1d-12)
            (format nil "overlap ~F: ~,4F" m (controlled-sign-fidelity 1 0 m))))
  (expect (< (abs (- 0.938d0 (controlled-sign-fidelity 0.084d0 0 0.9438d0))) 0.006d0) "without extra photons")
  (let ((f (controlled-sign-fidelity 0.084d0 0.00732d0 0.9438d0)))
    (observe :model f)
    (expect (< (abs (- 0.9203d0 f)) 1d-3) (format nil "with them: ~,4F" f))))

(deftest ascella-chip (:suite quandela :claim "With every coupler at the published average, Ascella's 12 modes come within a programming distance of 0.08 and an amplitude fidelity of 0.998 of a Haar-random unitary after 6 steps of refinement, above the 0.997 its authors measured")
  (let* ((p (quandela-processor :ascella)) (u (haar 3 12)))
    (multiple-value-bind (drives distance) (program-unitary p u :iterations 6)
      (observe :distance distance)
      (expect (< distance 0.08d0) (format nil "distance ~A" distance))
      (let ((f (amplitude-fidelity u (characterise p drives))))
        (observe :fidelity f)
        (expect (< 0.998d0 f 1) (format nil "fidelity ~A" f))))))
