;;;; tests/entanglement.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the entanglement layer (ROADMAP.md, 0.7.0).  The layer finds a
;;; fidelity from photon counts in many settings.  The reference never turns a
;;; qubit: it expands the light in creation operators, as tests/adaptive.lisp
;;; does, reads off the amplitudes of the qubits' states, one vector for every
;;; way the photons' internal states and the lost light can be, and takes their
;;; overlap with the target, a vector made by projecting on the stabilizers one
;;; by one.  The generators are held to their published chances of success and
;;; to the outcomes published never to occur.
;;;
;;; The helpers come from tests/matrices.lisp, tests/photons.lisp,
;;; tests/sampling.lisp, tests/sources.lisp, tests/gaussian.lisp and
;;; tests/adaptive.lisp.

;;; ------------------------------------------------------------------
;;; Helpers

(defun pauli-applied (string vector)
  "The signed product of Pauli operators STRING on VECTOR, the amplitudes of qubit
states whose number has a qubit's value at its bit."
  (let* ((minus (char= (char string 0) #\-))
         (letters (string-left-trim "+-" string))
         (result (make-array (length vector) :initial-element 0)))
    (dotimes (k (length vector) result)
      (let ((to k) (factor (if minus -1 1)))
        (loop for letter across letters
              for q from 0
              for one = (logbitp q k)
              do (ecase letter
                   (#\I)
                   (#\X (setf to (logxor to (ash 1 q))))
                   (#\Y (setf to (logxor to (ash 1 q)) factor (* factor (if one #C(0 -1) #C(0 1)))))
                   (#\Z (when one (setf factor (- factor))))))
        (incf (aref result to) (* factor (aref vector k)))))))

(defun squared-length (vector)
  "The squared norm of VECTOR."
  (reduce #'+ (map 'list (lambda (z) (expt (abs z) 2)) vector)))

(defun stabilizer-vector (stabilizers prng)
  "The normalised state that every one of STABILIZERS leaves alone, by projecting
a random vector on each in turn."
  (let ((v (coerce (loop repeat (ash 1 (length stabilizers)) collect (random-complex prng)) 'vector)))
    (dolist (s stabilizers)
      (setf v (map 'vector (lambda (a b) (/ (+ a b) 2)) v (pauli-applied s v))))
    (let ((norm (sqrt (squared-length v))))
      (map 'vector (lambda (z) (/ z norm)) v))))

(defun qubit-overlap (terms qubits herald depth modes target)
  "The probability that the state TERMS (tests/adaptive.lisp), of photons with
DEPTH internal states in MODES modes, has one photon in each of QUBITS and the
counts HERALD in the other modes, and that probability times the fidelity with
the vector TARGET."
  (let ((vectors (make-hash-table :test #'equal))
        (others (loop for m below modes unless (some (lambda (pair) (member m pair)) qubits) collect m)))
    (maphash (lambda (labels coefficient)
               ;; what a photon of a qubit holds besides the qubit, and all the
               ;; rest, say which vector the term belongs to
               (let ((rest (copy-list labels)) (bits 0) (inner '()))
                 (when (and (equal herald (reported labels others depth :number-resolving))
                            (loop for (zero one) in qubits
                                  for q from 0
                                  always (let ((here (remove-if-not (lambda (label) (member (floor label depth) (list zero one)))
                                                                    labels)))
                                           (when (= 1 (length here))
                                             (when (= one (floor (first here) depth)) (incf bits (ash 1 q)))
                                             (push (mod (first here) depth) inner)
                                             (setf rest (remove (first here) rest))
                                             t))))
                   (let ((vector (or (gethash (list inner rest) vectors)
                                     (setf (gethash (list inner rest) vectors)
                                           (make-array (ash 1 (length qubits)) :initial-element 0)))))
                     (incf (aref vector bits)
                           ;; counts above one belong to the rest
                           (* coefficient
                              (sqrt (reduce #'* (mapcar (lambda (label) (factorial (count label rest)))
                                                        (remove-duplicates rest))
                                            :initial-value 1d0))))))))
             terms)
    (let ((total 0d0) (sum 0d0))
      (maphash (lambda (key vector)
                 (declare (ignore key))
                 (incf total (squared-length vector))
                 (incf sum (expt (abs (reduce #'+ (map 'list (lambda (a b) (* (conjugate a) b)) target vector))) 2)))
               vectors)
      (values total sum))))

(defun through-network (terms network depth)
  "The state TERMS after NETWORK, its lost light in modes past NETWORK's own."
  (let* ((modes (array-dimension network 0)) (whole (if (unitaryp network) network (loss-dilation network))))
    (photons-moved terms
                   (lambda (label)
                     (multiple-value-bind (mode l) (floor label depth)
                       (loop for a below (array-dimension whole 0)
                             for z = (aref whole a mode)
                             when (> (abs z) 1d-14) collect (cons (+ (* (+ a (if (< a modes) 0 100)) depth) l) z)))))))

(defun random-stabilizers (prng qubits)
  "The stabilizers of a random state of QUBITS qubits: a Bell or GHZ state, or a
cluster state on random edges with some Paulis exchanged, with random signs."
  (flet ((signed (strings)
           (loop for s in strings collect (if (zerop (prng-below prng 2)) s (concatenate '(simple-array character (*)) "-" s)))))
    (if (and (> qubits 1) (zerop (prng-below prng 3)))
        (signed (ghz-stabilizers qubits))
        (let ((exchanges (loop repeat qubits collect (nth (prng-below prng 3) '("XYZ" "YZX" "ZYX")))))
          (signed (loop for s in (cluster-stabilizers
                                  qubits (loop for a below qubits
                                               nconc (loop for b below a when (zerop (prng-below prng 2)) collect (list a b))))
                        collect (let ((new (copy-seq s)))
                                  ;; a cyclic change of the letters, or one with a
                                  ;; sign that the random signs take in
                                  (loop for q below qubits
                                        for c = (position (char s q) "XYZ")
                                        when c do (setf (char new q) (char (nth q exchanges) c)))
                                  new)))))))

;;; ------------------------------------------------------------------
;;; Fidelity

(deftest fidelity-is-the-overlap
    (:suite entanglement :trials 50 :evidence (:max-failure-rate 1/12)
     :claim "For random networks, with and without loss, one or two qubits and up to 3 photons that are identical or differ, STABILIZER-FIDELITY is the overlap of the qubits' state with the target, and its second value the probability of one photon a qubit with the herald, within 1e-11")
  (with-factors ((qubits (integers 1 2)) (extra (integers 0 1)) (lossy (one-of '(nil t))) (alike (one-of '(nil t))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (modes (+ (* 2 qubits) (max extra (- 2 qubits))))
           (places (let ((left (loop for m below modes collect m)))
                     (loop repeat (* 2 qubits)
                           collect (let ((m (nth (prng-below prng (length left)) left))) (setf left (remove m left)) m))))
           (pairs (loop for (a b) on places by #'cddr collect (list a b)))
           (network (if lossy (random-contraction prng modes) (haar (prng-below prng (expt 2 40)) modes)))
           (seen (loop repeat (- modes (* 2 qubits)) collect (prng-below prng 2)))
           (photons (+ qubits (reduce #'+ seen) (if lossy (prng-below prng 2) 0)))
           (input (random-input prng modes photons))
           (depth (if alike 1 2))
           (states (if alike (make-list photons :initial-element '(1)) (random-states prng photons 2)))
           (stabilizers (random-stabilizers prng qubits)))
      (multiple-value-bind (total sum)
          (qubit-overlap (through-network (first-terms input states depth) network depth)
                         pairs seen depth modes (stabilizer-vector stabilizers prng))
        (when (> total 1d-6)
          (multiple-value-bind (fidelity probability)
              (stabilizer-fidelity network input pairs stabilizers :herald seen :gram (if alike nil (gram-matrix states)))
            (expect (< (abs (- probability total)) 1d-12) (format nil "probability ~S and ~S" probability total))
            (expect (< (abs (- (* probability fidelity) sum)) 1d-12)
                    (format nil "~S ~S: ~S and ~S" stabilizers pairs fidelity (/ sum total)))))))))

(deftest fidelity-of-other-light
    (:suite entanglement :trials 16 :evidence (:max-failure-rate 1/5)
     :claim "STABILIZER-FIDELITY of a photon source's light is that of the mixture of the photons its pulses can hold, and of squeezed and displaced light that of its Fock expansion, within 1e-10")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed)) (network (haar (prng-below prng (expt 2 40)) 4)) (pairs '((0 2) (3 1)))
           (stabilizers (random-stabilizers prng 2)) (target (stabilizer-vector stabilizers prng)))
      (flet ((check (light total sum)
               (when (> total 1d-6)
                 (multiple-value-bind (fidelity probability) (stabilizer-fidelity network light pairs stabilizers)
                   (expect (< (abs (- probability total)) 1d-10) (format nil "~S: ~S and ~S" light probability total))
                   (expect (< (abs (- (* probability fidelity) sum)) 1d-10) (format nil "~S: ~S and ~S" light fidelity (/ sum total)))))))
        (multiple-value-bind (source inputs mean g2 overlap kind) (random-source prng 4 2)
          (let ((total 0d0) (sum 0d0))
            (map-reference-sets (lambda (weight counts states)
                                  (when (= 2 (reduce #'+ counts))
                                    (multiple-value-bind (all good)
                                        (qubit-overlap (through-network (first-terms (spread counts inputs 4) states 5) network 5)
                                                       pairs '() 5 4 target)
                                      (incf total (* weight all))
                                      (incf sum (* weight good)))))
                                2 mean g2 overlap kind)
            (check source total sum)))
        (multiple-value-bind (squeezings phases displacements) (draw-preparation prng 4)
          (let ((amplitudes (mapcar #'mode-amplitudes squeezings phases displacements)) (terms (make-hash-table :test #'equal)))
            (dolist (input (output-patterns 4 2))
              (setf (gethash (loop for k in input for m from 0 nconc (make-list k :initial-element m)) terms)
                    (/ (input-amplitude amplitudes input)
                       (sqrt (coerce (reduce #'* (mapcar #'factorial input)) 'double-float)))))
            (multiple-value-bind (total sum) (qubit-overlap (through-network terms network 1) pairs '() 1 4 target)
              (check (prepared-state squeezings phases displacements (identity-matrix 4)) total sum))))))))

(deftest settings-measure-the-axes (:suite entanglement :claim "MEASUREMENT-NETWORK sends the state |0> + e^(iA) |1> to the first mode and |0> - e^(iA) |1> to the second, :X and :Y are the angles 0 and pi/2, and :Z changes nothing")
  (dolist (angle '(0 0.3d0 -2 1/2 3))
    (let* ((u (measurement-network angle)) (z (* (sqrt 0.5d0) (cis (coerce angle 'double-float)))) (h (sqrt 0.5d0)))
      (loop for (sign to away) in '((1 0 1) (-1 1 0))
            do (flet ((amplitude (row) (abs (+ (* (aref u row 0) h) (* (aref u row 1) sign z)))))
                 (expect (< (abs (- 1 (amplitude to))) 1d-15) (format nil "angle ~S, outcome ~D" angle sign))
                 (expect (< (amplitude away) 1d-15))))))
  (expect (same-entries-p (identity-matrix 2) (measurement-network :z)))
  (expect (close-p (measurement-network 0) (measurement-network :x) 1d-15))
  (expect (close-p (measurement-network (/ pi 2)) (measurement-network :y) 1d-15)))

(deftest stabilizers-by-name (:suite entanglement :claim "The stabilizers of Bell, GHZ and cluster states are those of the states' own vectors, for up to 4 qubits")
  (let ((prng (make-prng 7)) (h (sqrt 0.5d0)))
    (flet ((same-state-p (a b)
             (< (abs (- 1 (abs (reduce #'+ (map 'list (lambda (x y) (* (conjugate x) y)) a b))))) 1d-14)))
      (loop for (state . vector) in `((:phi+ ,h 0 0 ,h) (:phi- ,h 0 0 ,(- h)) (:psi+ 0 ,h ,h 0) (:psi- 0 ,h ,(- h) 0))
            do (expect (same-state-p (coerce vector 'vector) (stabilizer-vector (bell-stabilizers state) prng)) (format nil "~S" state)))
      (loop for n from 2 to 4
            do (let ((v (make-array (ash 1 n) :initial-element 0)))
                 (setf (aref v 0) h (aref v (1- (ash 1 n))) h)
                 (expect (same-state-p v (stabilizer-vector (ghz-stabilizers n) prng)) (format nil "~D qubits" n))))
      (dolist (edges '(() ((0 1)) ((0 1) (1 2)) ((0 1) (1 2) (2 3) (3 0)) ((2 0) (3 1) (0 1))))
        (let ((v (make-array 16)))
          (dotimes (k 16)
            (setf (aref v k) (/ (if (evenp (count-if (lambda (e) (and (logbitp (first e) k) (logbitp (second e) k))) edges)) 1 -1) 4)))
          (expect (same-state-p v (stabilizer-vector (cluster-stabilizers 4 edges) prng)) (format nil "~S" edges)))))
    (expect-equal '("XZI" "ZXZ" "IZX") (cluster-stabilizers 3 '((0 1) (1 2))))
    (expect-equal (ghz-stabilizers 2) (bell-stabilizers))))

;;; ------------------------------------------------------------------
;;; Generators

(defparameter *published-generators*
  '((:bell-four-photon 3/16) (:bell-fourier-5 12/125) (:bell-fourier-3 4/27) (:bell-six-mode 1/18)
    (:ghz-hadamard-4 3/64) (:ghz-ten-mode 1/54))
  "The chance of success published for each generator: arXiv:2106.13825 for the
first, arXiv:2610.26603, Table III, for the next four, and arXiv:2004.02691,
twice 1/108, for the last.")

(deftest generators-as-published (:suite entanglement :claim "Each generator succeeds with its published chance, within 1e-13, and leaves, corrected, exactly |0..0> + |1..1>: every other outcome beside a herald has an amplitude below 1e-15")
  (expect-equal (state-generator-names) (mapcar #'first *published-generators*))
  (loop for (name chance) in *published-generators*
        do (let* ((generator (find-state-generator name))
                  (input (state-generator-input generator)) (qubits (state-generator-qubits generator))
                  (network (state-generator-network generator)) (modes (length input))
                  (others (set-difference (loop for m below modes collect m) (reduce #'append qubits)))
                  (others (sort (copy-list others) #'<)) (places (reduce #'append qubits)))
             (multiple-value-bind (fidelity probability) (generator-fidelity generator input)
               (expect (< (abs (- 1 fidelity)) 1d-13) (format nil "~S: fidelity ~S" name fidelity))
               (expect (< (abs (- chance probability)) 1d-13) (format nil "~S: chance ~S" name probability)))
             (loop for (herald . correction) in (state-generator-heralds generator)
                   for whole = (if correction (matrix* (embed-unitary correction places modes) network) network)
                   do (let ((amplitudes
                              (loop for rest in (output-patterns (length places) (- (reduce #'+ input) (reduce #'+ herald)))
                                    collect (cons rest
                                                  (transition-amplitude
                                                   whole input
                                                   (loop for m below modes
                                                         collect (if (member m others)
                                                                     (nth (position m others) herald)
                                                                     (nth (position m places) rest))))))))
                        (flet ((amplitude (rest) (cdr (assoc rest amplitudes :test #'equal))))
                          (let* ((zeros (loop repeat (length qubits) append '(1 0)))
                                 (ones (loop repeat (length qubits) append '(0 1)))
                                 (a (amplitude zeros)))
                            (expect (> (abs a) 0.02) (format nil "~S ~S" name herald))
                            (expect (< (abs (- a (amplitude ones))) 1d-15) (format nil "~S ~S: ~S and ~S" name herald a (amplitude ones)))
                            (expect (every (lambda (e) (or (equal (car e) zeros) (equal (car e) ones) (< (abs (cdr e)) 1d-15)))
                                           amplitudes)
                                    (format nil "~S ~S: nothing else" name herald)))))))))

(deftest outcomes-published-never-to-occur (:suite entanglement :claim "The readings that would let a lost or an extra photon pass for a herald never occur, as published: four photons in the mode read of the 5-mode Fourier network, five in those of the pair of 3-mode ones, and 2 and 3 or 1 and 2 in those of the six-mode network")
  (loop for (name . readings) in '((:bell-fourier-5 (4)) (:bell-fourier-3 (5 0) (4 1) (3 2) (2 3) (1 4) (0 5))
                                   (:bell-six-mode (2 3) (3 2) (2 1) (1 2)))
        do (let* ((generator (find-state-generator name)) (modes (loop for m below (length (first readings)) collect m))
                  (table (marginal-distribution (output-distribution (state-generator-network generator) (state-generator-input generator))
                                                modes)))
             (dolist (reading readings)
               (expect (< (pattern-probability table reading) 1d-28) (format nil "~S ~S" name reading))))))

(deftest generator-programs-correct (:suite entanglement :claim "GENERATOR-PROGRAM is the generator with its corrections fed forward: with them the four-photon generator's qubits agree in every run measured along Z and in every run measured along X, and without them in half the runs or fewer")
  (let* ((generator (find-state-generator :bell-four-photon)) (input (state-generator-input generator))
         (program (generator-program generator)) (step (first (adaptive-program-steps program)))
         (heralds (mapcar #'car (state-generator-heralds generator))))
    (flet ((agreement (axis correct)
             (let* ((turn (let ((m (measurement-network axis))) (matrix* (embed-unitary m '(0 1) 4) (embed-unitary m '(2 3) 4))))
                    (program (make-adaptive-program
                              (state-generator-network generator)
                              (list (list :read (getf step :read) :to (getf step :to)
                                          :network (lambda (record)
                                                     (let ((c (and correct (funcall (getf step :network) record))))
                                                       (if c (matrix* turn c) turn)))))))
                    (agree 0d0) (all 0d0))
               (loop for (pattern . p) in (adaptive-distribution program input)
                     for (a b c d . herald) = pattern
                     when (and (member herald heralds :test #'equal) (= 1 (+ a b) (+ c d)))
                       do (incf all p)
                          (when (= a c) (incf agree p)))
               (values (/ agree all) all))))
      (multiple-value-bind (agree all) (agreement :z t)
        (expect (< (abs (- 1 agree)) 1d-13))
        (expect (< (abs (- 3/16 all)) 1d-13)))
      (expect (< (abs (- 1 (agreement :x t))) 1d-13))
      (expect (< (agreement :z nil) 0.7))
      (expect (< (agreement :x nil) 0.7)))
    (expect-equal '() (adaptive-program-steps
                       (generator-program (make-state-generator (identity-matrix 2) '(1 0) '((0 1)) '("Z") '((()))))))))

;;; ------------------------------------------------------------------
;;; Fusion

(deftest fusion-measures-what-it-says
    (:suite entanglement :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "For a random state of two qubits, the outcomes of a fusion that FUSION-RESULT reads alike have together the probability of the projection on what it says they measure, within 1e-13; one photon in type I leaves a |0> + S b |1>; and every other outcome never occurs")
  (with-factors ((type (one-of (fusion-types))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (network (fusion-network type))
           (state (let ((v (loop repeat 4 collect (random-complex prng))))
                    (let ((norm (sqrt (squared-length v)))) (map 'vector (lambda (z) (/ z norm)) v))))
           (inputs '((1 0 1 0) (0 1 1 0) (1 0 0 1) (0 1 0 1)))
           (results '()))
      (flet ((amplitude (output) (loop for input in inputs for z across state sum (* z (transition-amplitude network input output))))
             (read-by (output) (if (eq type :type-i) (subseq output 1 3) output)))
        (dolist (output (output-patterns 4 2))
          (let* ((result (fusion-result type (read-by output))) (p (expt (abs (amplitude output)) 2))
                 (known (assoc result results :test #'equal)))
            (if known (incf (cdr known) p) (push (cons result p) results))))
        (expect-equal 4 (+ (length results) (if (eq type :type-i) 1 0)))
        (loop for (result . p) in results
              do (let ((v state))
                   (dolist (s result) (setf v (map 'vector (lambda (a b) (/ (+ a b) 2)) v (pauli-applied s v))))
                   (expect (< (abs (- p (squared-length v))) 1d-13) (format nil "~S ~S: ~S" type result p))))
        (when (eq type :type-i)
          (dolist (seen '((1 0) (0 1)))
            (let ((sign (nth-value 1 (fusion-result :type-i seen))) (h (sqrt 0.5d0)))
              ;; |00> leaves its photon in mode 0, |11> in mode 3, up to a common sign
              (let ((zero (amplitude (list* 1 (append seen '(0))))) (one (amplitude (list* 0 (append seen '(1))))))
                (expect (< (abs (- (* zero (aref state 3) sign) (* one (aref state 0)))) 1d-14) (format nil "~S joins with ~D" seen sign))
                (expect (< (abs (- (abs zero) (* h (abs (aref state 0))))) 1d-14))))))))))

(deftest fusion-known (:suite entanglement :claim "Two photons of overlap M, prepared as |0> + |1> and |0> - |1> and kept when each exchanged pair holds one, are in a Bell state with the fidelity (1 + M) / 2; type II can't tell what it measures from other numbers of photons; and its network is the exchange and two balanced splitters")
  (let* ((minus (matrix* (cm '(1 0) '(0 -1)) (balanced)))
         (network (matrix* (permutation-matrix '(0 3 2 1)) (embed-unitary minus '(2 3) 4)
                           (embed-unitary (balanced) '(0 1) 4))))
    (dolist (overlap '(0 0.25d0 0.995d0 1))
      (multiple-value-bind (fidelity probability)
          (stabilizer-fidelity network (make-photon-source 4 '(0 2) :overlap overlap) '((0 1) (2 3)) (bell-stabilizers :phi-))
        (expect (< (abs (- fidelity (/ (+ 1 overlap) 2))) 1d-14) (format nil "overlap ~S: ~S" overlap fidelity))
        (expect (< (abs (- 1/2 probability)) 1d-14))))
    (expect (close-p (fusion-network :type-ii)
                     (matrix* (embed-unitary (balanced) '(0 1) 4) (embed-unitary (balanced) '(2 3) 4)
                              (permutation-matrix '(0 3 2 1)))
                     1d-15)))
  (dolist (pattern '((0 0 0 0) (1 0 0 0) (1 1 1 0) (2 0 2 0)))
    (expect-equal nil (fusion-result :type-ii pattern)))
  (expect-equal nil (fusion-result :type-i '(2 1))))

;;; ------------------------------------------------------------------
;;; Limits, hostile arguments and exports

(deftest entanglement-limits (:suite entanglement :claim "The layer refuses what its docstrings say it refuses: strings that don't commute, repeat one another or name other numbers of qubits, qubits that share a mode, heralds of the wrong size, light that can't give the herald, and unknown names; and a generator's readers give back what it was made of")
  (let* ((u (haar 2 4)) (pairs '((0 1) (2 3))) (bell (bell-stabilizers))
         (generator (make-state-generator u '(1 0 1 0) '((0 1)) '("X") (list (list '(0 1)) (cons '(1 0) (balanced))))))
    (expect (state-generator-p generator))
    (expect (not (state-generator-p u)))
    (expect (same-entries-p u (state-generator-network generator)))
    (expect-equal '(1 0 1 0) (state-generator-input generator))
    (expect-equal '((0 1)) (state-generator-qubits generator))
    (expect-equal '("X") (state-generator-stabilizers generator))
    (expect-equal '((0 1) (1 0)) (mapcar #'car (state-generator-heralds generator)))
    (expect (null (cdr (first (state-generator-heralds generator)))))
    (expect (same-entries-p (balanced) (cdr (second (state-generator-heralds generator)))))
    (expect (contains (princ-to-string generator) "1 qubit from 2 photons in 4 modes, 2 heralds"))
    (dolist (stabilizers (list "XX" '("XX") '("XX" "XX") '("XX" "-XX") '("XX" "ZI") '("XX" "Z") '("XX" "ZQ") '("XX" "") '("XX" "-")
                               '("II" "ZZ") '("-II" "ZZ") '("XX" "ZZ" "YY") '("XX" 5) '("XX" . "ZZ")))
      (expect-argument-error (stabilizers stabilizer-fidelity) (stabilizer-fidelity u '(1 0 1 0) pairs stabilizers)))
    (dolist (qubits (list '() '((0 1) (1 2)) '((0 0)) '((0 4)) '((0 1 2)) '((0 . 1)) 5 (loop for k below 13 collect (list (* 2 k) (1+ (* 2 k))))))
      (expect-argument-error (qubits stabilizer-fidelity) (stabilizer-fidelity (haar 1 (if (= 13 (length (if (listp qubits) qubits '()))) 26 4))
                                                                               '(1 0 1 0) qubits bell)))
    (expect-argument-error (network stabilizer-fidelity) (stabilizer-fidelity (make-complex-matrix 4 3) '(1 0 1 0) pairs bell))
    (expect-argument-error (herald stabilizer-fidelity) (stabilizer-fidelity u '(1 0 1 0) pairs bell :herald '(0)))
    (expect-argument-error (herald stabilizer-fidelity) (stabilizer-fidelity u '(1 0 1 0) '((0 1)) '("Z") :herald '(0)))
    (expect-argument-error (light stabilizer-fidelity) (stabilizer-fidelity u '(1 0 0 0) pairs bell))
    (expect-argument-error (light stabilizer-fidelity) (stabilizer-fidelity u :laser pairs bell))
    (expect-argument-error (light generator-fidelity) (generator-fidelity generator '(0 0 0 0)))
    (expect-signals dimension-mismatch (generator-fidelity generator '(1 0 1 0) :network (haar 1 3)))
    (expect-argument-error (network generator-fidelity) (generator-fidelity generator '(1 0 1 0) :network 3))
    (expect-signals not-unitary (make-state-generator (scaled u 1/2) '(1 0 1 0) pairs bell '((()))))
    (expect-argument-error (input make-state-generator) (make-state-generator u 'two pairs bell '((()))))
    (expect-signals dimension-mismatch (make-state-generator u '(1 1) pairs bell '((()))))
    (dolist (heralds (list '() '((0)) '((0 1) (0 1)) (list (cons '(0 1) u)) (list (cons '(0 1) (scaled (balanced) 1/2))) '(((0 1)) . 3)))
      (expect-argument-error (heralds make-state-generator) (make-state-generator u '(1 0 1 0) '((0 1)) '("X") heralds)))
    (expect-argument-error (name find-state-generator) (find-state-generator :bell))
    (expect-argument-error (qubits ghz-stabilizers) (ghz-stabilizers 1))
    (expect-argument-error (qubits ghz-stabilizers) (ghz-stabilizers 13))
    (expect-argument-error (state bell-stabilizers) (bell-stabilizers :phi))
    (dolist (edges '(((0 0)) ((0 3)) ((0 1) (1 0)) ((0 1 2)) 3 ((0 1) . 2)))
      (expect-argument-error (edges cluster-stabilizers) (cluster-stabilizers 3 edges)))
    (expect-argument-error (axis measurement-network) (measurement-network :w))
    (expect-range-error (axis measurement-network) (x) (measurement-network x))
    (expect-argument-error (type fusion-network) (fusion-network :type-iii))
    (expect-argument-error (type fusion-result) (fusion-result 1 '(1 1)))
    (expect-argument-error (pattern fusion-result) (fusion-result :type-ii '(1 1)))
    (expect-equal '(:type-i :type-ii) (fusion-types))))

(defun entanglement-hostile-calls (x)
  "One call of each entanglement operator with X in a place that wants something
else."
  (let* ((u (haar 1 2)) (one '((0 1))) (z '("Z")) (generator (make-state-generator u '(1 0) one z '((())))))
    (list (lambda () (ghz-stabilizers x)) (lambda () (bell-stabilizers x))
          (lambda () (cluster-stabilizers x '())) (lambda () (cluster-stabilizers 2 x)) (lambda () (cluster-stabilizers 2 (list x)))
          (lambda () (measurement-network x))
          (lambda () (stabilizer-fidelity x '(1 0) one z)) (lambda () (stabilizer-fidelity u x one z))
          (lambda () (stabilizer-fidelity u '(1 0) x z)) (lambda () (stabilizer-fidelity u '(1 0) (list x) z))
          (lambda () (stabilizer-fidelity u '(1 0) one x)) (lambda () (stabilizer-fidelity u '(1 0) one (list x)))
          (lambda () (stabilizer-fidelity u '(1 0) one z :herald x)) (lambda () (stabilizer-fidelity u '(1 0) one z :gram x))
          (lambda () (make-state-generator x '(1 0) one z '((())))) (lambda () (make-state-generator u x one z '((()))))
          (lambda () (make-state-generator u '(1 0) x z '((())))) (lambda () (make-state-generator u '(1 0) one x '((()))))
          (lambda () (make-state-generator u '(1 0) one z x)) (lambda () (make-state-generator u '(1 0) one z (list x)))
          (lambda () (make-state-generator u '(1 0) one z (list (cons '() x))))
          (lambda () (state-generator-network x)) (lambda () (state-generator-input x)) (lambda () (state-generator-qubits x))
          (lambda () (state-generator-stabilizers x)) (lambda () (state-generator-heralds x)) (lambda () (generator-program x))
          (lambda () (generator-fidelity x '(1 0))) (lambda () (generator-fidelity generator x))
          (lambda () (generator-fidelity generator '(1 0) :network x)) (lambda () (generator-fidelity generator '(1 0) :gram x))
          (lambda () (find-state-generator x)) (lambda () (fusion-network x)) (lambda () (fusion-result x '(1 0)))
          (lambda () (fusion-result :type-i x)))))

(deftest entanglement-hostile-arguments (:suite entanglement :claim "Every operator of the entanglement layer, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (dolist (call (entanglement-hostile-calls x))
      (expect-equal :fine
                    (handler-case (progn (funcall call) :fine)
                      (photonic-error () :fine)
                      (error (c) (list :other-error (type-of c))))
                    :description (let ((*print-circle* t)) (format nil "with ~S" x))))))

(deftest every-entanglement-export-is-covered (:suite entanglement :claim "Every symbol the entanglement package exports is one this suite tests, and each function has a docstring")
  (let ((named '(state-generator state-generator-p make-state-generator state-generator-network state-generator-input
                 state-generator-qubits state-generator-stabilizers state-generator-heralds state-generator-names
                 find-state-generator generator-program generator-fidelity stabilizer-fidelity ghz-stabilizers
                 bell-stabilizers cluster-stabilizers measurement-network fusion-types fusion-network fusion-result)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/entanglement))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (symbol (rest named))
      (expect (stringp (documentation symbol 'function)) (format nil "~S has a docstring" symbol)))
    (expect (stringp (documentation 'state-generator 'type)))))
