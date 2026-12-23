;;;; src/entanglement.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Entangled light for measurement-based machines (ROADMAP.md, 0.7.0): networks
;;;; that herald Bell and Greenberger-Horne-Zeilinger (GHZ) states of dual-rail
;;;; qubits, the fusions that join such states, and the fidelity with a Bell, GHZ
;;;; or cluster state.  docs/entanglement.md derives everything here and says
;;;; where each circuit was published.
;;;;
;;;; Qubits.  A dual-rail qubit is one photon in a pair of modes: 0 in the first,
;;;; 1 in the second.  A list of such pairs says where the qubits are.
;;;;
;;;; Stabilizers.  A state of q qubits is described by q independent, commuting
;;;; products of Pauli operators that leave it as it is, each written as a string
;;;; with a letter for each qubit and perhaps a sign: "XX" and "ZZ" for the Bell
;;;; state |00> + |11>.  A string stands here for i^k X^x Z^z, x and z bit masks of
;;;; the qubits, with Y = i X Z; then
;;;;   (i^k X^x Z^z) (i^k' X^x' Z^z') = i^(k + k' + 2 |z & x'|) X^(x+x') Z^(z+z').
;;;;
;;;; Fidelity.  The projector on the state is the mean of all 2^q products s of
;;;; its stabilizers, so F = 2^-q sum_s <s>.  Each <s> is an average of signs over
;;;; photon counts: a beam splitter on each qubit turns its Pauli operator into
;;;; "which mode", and an outcome with one photon a qubit counts with the parity
;;;; of the qubits that s acts on.  That holds for any light, mixed or with
;;;; photons that differ, and needs no density matrix: it is what experiments do.
;;;;
;;;; Heralds.  All the generators here leave a |0..0> + b |1..1> with |a| = |b|,
;;;; perhaps after a permutation of the modes; the phase of b / a depends on the
;;;; pattern that heralded it, and a phase shifter puts it right.
;;;;
;;;; Fusion.  Type II: the second rails of the qubits A and B change places, each
;;;; new pair of modes meets on a balanced beam splitter, and all four are read.
;;;; One photon in each pair came from |00> or from |11>, and which detectors saw
;;;; them tells the sign: that measures ZZ = 1 and XX.  Two photons in one pair
;;;; came from |01> or |10>, which measures each Z.  Type I: only A's second rail
;;;; and B's first meet, and are read.  One photon came from |00> or |11>, and the
;;;; two rails left hold one qubit, as |0><00| + |1><11| or |0><00| - |1><11|
;;;; makes it.  D. E. Browne and T. Rudolph, Phys. Rev. Lett. 95, 010501 (2005).

(in-package #:cl-photonic/entanglement)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted
or circular list."
  (and (listp object) (handler-case (list-length object) (type-error () nil)) t))

(defun check-qubits (operator qubits modes)
  "Signal ARGUMENT-ERROR from OPERATOR unless QUBITS is a list of 1 to 12 pairs
of modes below MODES, all different."
  (unless (and (proper-list-p qubits)
               (<= 1 (length qubits) 12)
               (every (lambda (pair) (and (proper-list-p pair) (= 2 (length pair))
                                          (every (lambda (m) (typep m `(integer 0 (,modes)))) pair)))
                      qubits)
               (let ((all (reduce #'append qubits)))
                 (= (length all) (length (remove-duplicates all)))))
    (argument-fail operator 'qubits qubits
                   (format nil "a list of 1 to 12 pairs of modes, all different, from 0 below ~D" modes))))

(defun other-modes (qubits modes)
  "The modes below MODES that are in none of the pairs QUBITS, in order."
  (let ((used (reduce #'append qubits)))
    (loop for m below modes unless (member m used) collect m)))

;;; ------------------------------------------------------------------
;;; Pauli products and stabilizer states

(defstruct (pauli (:copier nil) (:constructor make-pauli (power x z)))
  "The operator i^POWER X^X Z^Z, X and Z bit masks of the qubits."
  (power 0 :type (integer 0 3))
  (x 0 :type (integer 0))
  (z 0 :type (integer 0)))

(defun parsed-pauli (string)
  "The PAULI that STRING stands for, and its number of qubits; NIL when STRING
isn't a sign, or none, and then letters I, X, Y and Z."
  (when (and (stringp string) (plusp (length string)))
    (let* ((signed (find (char string 0) "+-"))
           (letters (if signed (subseq string 1) string)))
      (when (and (plusp (length letters)) (every (lambda (c) (find c "IXYZ")) letters))
        (let ((x 0) (z 0) (power (if (eql signed #\-) 2 0)))
          (loop for c across letters
                for bit = 1 then (ash bit 1)
                do (when (find c "XY") (setf x (logior x bit)))
                   (when (find c "ZY") (setf z (logior z bit)))
                   (when (char= c #\Y) (incf power)))
          (values (make-pauli (mod power 4) x z) (length letters)))))))

(defun pauli* (a b)
  "The product of the PAULIs A and B, in that order."
  (make-pauli (mod (+ (pauli-power a) (pauli-power b) (* 2 (logcount (logand (pauli-z a) (pauli-x b))))) 4)
              (logxor (pauli-x a) (pauli-x b))
              (logxor (pauli-z a) (pauli-z b))))

(defun pauli-sign (pauli)
  "The sign, 1 or -1, of PAULI as a signed product of X, Y and Z."
  (if (zerop (mod (- (pauli-power pauli) (logcount (logand (pauli-x pauli) (pauli-z pauli)))) 4)) 1 -1))

(defun commute-p (a b)
  "True when the PAULIs A and B commute."
  (evenp (+ (logcount (logand (pauli-x a) (pauli-z b))) (logcount (logand (pauli-z a) (pauli-x b))))))

(defun stabilizer-group (operator stabilizers qubits)
  "Every product of STABILIZERS, a list of PAULIs; ARGUMENT-ERROR from OPERATOR
unless they are the strings of a state of QUBITS qubits."
  (flet ((fail ()
           (argument-fail operator 'stabilizers stabilizers
                          (format nil "a list of ~D strings of ~:*~D letters I, X, Y or Z, with a sign or none, that commute and are independent"
                                  qubits))))
    (unless (and (proper-list-p stabilizers) (= (length stabilizers) qubits))
      (fail))
    (let ((generators (mapcar (lambda (string)
                                (multiple-value-bind (pauli length) (parsed-pauli string)
                                  (unless (eql length qubits) (fail))
                                  pauli))
                              stabilizers))
          (group (list (make-pauli 0 0 0))))
      (loop for (a . rest) on generators
            unless (every (lambda (b) (commute-p a b)) rest) do (fail))
      (dolist (g generators group)
        ;; one that the others already give would leave a state undetermined
        (when (find-if (lambda (p) (and (= (pauli-x p) (pauli-x g)) (= (pauli-z p) (pauli-z g)))) group)
          (fail))
        (setf group (append group (mapcar (lambda (p) (pauli* g p)) group)))))))

(defun check-count (operator name value least)
  "Signal ARGUMENT-ERROR unless VALUE is an integer from LEAST to 12."
  (unless (typep value `(integer ,least 12))
    (argument-fail operator name value (format nil "an integer from ~D to 12" least))))

(defun letters (qubits &rest places)
  "The string of QUBITS letters with those that PLACES says, a qubit, its letter
and so on, and I elsewhere."
  (let ((string (make-string qubits :initial-element #\I :element-type 'character)))
    (loop for (qubit letter) on places by #'cddr do (setf (char string qubit) letter))
    string))

(defun ghz-stabilizers (qubits)
  "The stabilizers of the GHZ state |0..0> + |1..1> of QUBITS qubits, 2 to 12:
X on all of them, and Z on each two neighbours.  For 2 it is a Bell state."
  (check-count 'ghz-stabilizers 'qubits qubits 2)
  (cons (make-string qubits :initial-element #\X :element-type 'character)
        (loop for q below (1- qubits) collect (letters qubits q #\Z (1+ q) #\Z))))

(defun bell-stabilizers (&optional (state :phi+))
  "The stabilizers of a Bell state: :PHI+ (the default) for |00> + |11>, :PHI-
for |00> - |11>, :PSI+ for |01> + |10> and :PSI- for |01> - |10>."
  (case state
    (:phi+ (list "XX" "ZZ"))
    (:phi- (list "-XX" "ZZ"))
    (:psi+ (list "XX" "-ZZ"))
    (:psi- (list "-XX" "-ZZ"))
    (t (argument-fail 'bell-stabilizers 'state state "one of :PHI+, :PHI-, :PSI+ or :PSI-"))))

(defun cluster-stabilizers (qubits edges)
  "The stabilizers of the cluster state of QUBITS qubits, 1 to 12, each prepared
as |0> + |1>, with a controlled-Z along every one of EDGES, a list of pairs of
qubits: for each qubit, X on it and Z on its neighbours."
  (check-count 'cluster-stabilizers 'qubits qubits 1)
  (unless (and (proper-list-p edges)
               (every (lambda (e) (and (proper-list-p e) (= 2 (length e)) (/= (length (remove-duplicates e)) 1)
                                       (every (lambda (q) (typep q `(integer 0 (,qubits)))) e)))
                      edges)
               (= (length edges) (length (remove-duplicates edges :test (lambda (a b) (null (set-exclusive-or a b)))))))
    (argument-fail 'cluster-stabilizers 'edges edges
                   (format nil "a list of different pairs of two qubits from 0 below ~D" qubits)))
  (loop for q below qubits
        collect (apply #'letters qubits q #\X
                       (loop for e in edges
                             when (member q e) append (list (if (= q (first e)) (second e) (first e)) #\Z)))))

;;; ------------------------------------------------------------------
;;; Fidelity

(defun matrix (rows)
  "The complex matrix whose rows are the lists ROWS."
  (make-complex-matrix (length rows) (length (first rows)) :initial-contents rows))

(defun balanced-splitter ()
  "The balanced beam splitter [[1, 1], [1, -1]] / sqrt 2, a Hadamard gate on a
dual-rail qubit."
  (let ((h (sqrt 0.5d0)))
    (matrix (list (list h h) (list h (- h))))))

(defun measurement-network (axis)
  "The 2 x 2 network that lets photon detectors measure a dual-rail qubit along
AXIS: it sends the state of outcome 1 to the first mode and that of outcome -1
to the second.  AXIS is :X, :Y or :Z, or a real angle A, for the observable
cos A X + sin A Y, whose states are |0> + e^(iA) |1> and |0> - e^(iA) |1>."
  (let ((angle (case axis
                 (:z (return-from measurement-network (identity-matrix 2)))
                 (:x 0d0)
                 (:y (/ pi 2))
                 (t (or (and (realp axis) (finite-double axis))
                        (argument-fail 'measurement-network 'axis axis
                                       ":X, :Y, :Z or a real angle, in radians, of double-float range"))))))
    (matrix* (balanced-splitter) (matrix (list (list 1 0) (list 0 (cis (- (coerce angle 'double-float)))))))))

(defun settings (group qubits)
  "The measurement settings that give every element of GROUP: a list of (axes .
elements), AXES a vector of :X, :Y or :Z for each of QUBITS qubits.  An element
joins the first setting it agrees with, those that act on the most qubits
first."
  (let ((settings '()))
    (flet ((axes (pauli)
             (coerce (loop for q below qubits
                           collect (let ((x (logbitp q (pauli-x pauli))) (z (logbitp q (pauli-z pauli))))
                                     (cond ((and x z) :y) (x :x) (z :z))))
                     'simple-vector)))
      (dolist (pauli (stable-sort (copy-list group) #'>
                                  :key (lambda (p) (logcount (logior (pauli-x p) (pauli-z p))))))
        (let* ((axes (axes pauli))
               (setting (find-if (lambda (s) (every (lambda (a b) (or (null a) (null b) (eq a b))) axes (car s)))
                                 settings)))
          (if setting
              (progn (push pauli (cdr setting))
                     (map-into (car setting) (lambda (a b) (or a b)) (car setting) axes))
              (setf settings (append settings (list (list axes pauli))))))))
    (dolist (s settings settings)
      (setf (car s) (map 'simple-vector (lambda (a) (or a :z)) (car s))))))

(defun outcome-chance (operator light network gram)
  "A function from a pattern of photon counts to its probability for LIGHT, a
Fock state (whose photons have the Gram matrix GRAM), a photon source or a
Gaussian state, behind NETWORK."
  (cond ((photon-source-p light) (lambda (pattern) (source-probability network light pattern)))
        ((gaussian-state-p light)
         (let ((state (apply-network light network)))
           (lambda (pattern) (values (gaussian-probability state pattern)))))
        ((not (fock-state-p light))
         (argument-fail operator 'light light "a Fock state, a photon source or a Gaussian state"))
        ((unitaryp network) (lambda (pattern) (output-probability network light pattern :gram gram)))
        (t (lambda (pattern) (lossy-output-probability network light pattern :gram gram)))))

(defun qubit-pattern (bits qubits others herald modes)
  "The pattern of MODES modes with one photon in each of QUBITS, in the mode that
the bit mask BITS says, and the counts HERALD in the modes OTHERS."
  (let ((pattern (make-list modes :initial-element 0)))
    (loop for pair in qubits
          for q from 0
          do (setf (nth (if (logbitp q bits) (second pair) (first pair)) pattern) 1))
    (loop for m in others for n in herald do (setf (nth m pattern) n))
    pattern))

(defun overlap-sums (operator network light qubits stabilizers herald gram)
  "The probability that LIGHT behind NETWORK gives HERALD in the modes outside
QUBITS and one photon in each qubit, and that probability times the fidelity of
such runs with the state of STABILIZERS."
  (let* ((modes (array-dimension network 0))
         (count (length qubits))
         (outcomes (ash 1 count))
         (others (other-modes qubits modes))
         (group (stabilizer-group operator stabilizers count))
         (total 0d0) (sum 0d0) (settings (settings group count)))
    (loop for (axes . elements) in settings
          do (let* ((turned (loop with result = network
                                  for pair in qubits
                                  for axis across axes
                                  unless (eq axis :z)
                                    do (setf result (matrix* (embed-unitary (measurement-network axis) pair modes) result))
                                  finally (return result)))
                    (chance (outcome-chance operator light turned gram))
                    (chances (map-tasks (lambda (bits) (funcall chance (qubit-pattern bits qubits others herald modes)))
                                        outcomes 100000)))
               (incf total (reduce #'+ chances))
               (dolist (element elements)
                 (let ((mask (logior (pauli-x element) (pauli-z element))))
                   (incf sum (* (pauli-sign element)
                                (loop for bits below outcomes
                                      for p across chances
                                      sum (if (evenp (logcount (logand bits mask))) p (- p)))))))))
    (values (/ total (length settings)) (/ sum outcomes))))

(defun fidelity-of (operator light total sum)
  "SUM over TOTAL, from 0 to 1, and TOTAL; ARGUMENT-ERROR when that is 0."
  (unless (plusp total)
    (argument-fail operator 'light light "light that can give the herald with one photon in every qubit"))
  (values (max 0d0 (min 1d0 (/ sum total))) total))

(defun check-square (operator name matrix)
  "Signal ARGUMENT-ERROR unless MATRIX is a square complex matrix."
  (unless (and (complex-matrix-p matrix) (= (array-dimension matrix 0) (array-dimension matrix 1)))
    (argument-fail operator name matrix "a square complex matrix")))

(defun stabilizer-fidelity (network light qubits stabilizers &key herald gram)
  "The fidelity with a Bell, GHZ, cluster or any other stabilizer state of the
dual-rail qubits QUBITS, a list of pairs of modes, when LIGHT has gone through
NETWORK, in the runs that have exactly one photon in each qubit; and the
probability of such a run.  STABILIZERS describes the state (GHZ-STABILIZERS,
BELL-STABILIZERS, CLUSTER-STABILIZERS): one string for each qubit.

LIGHT is a Fock state, whose photons can have the Gram matrix GRAM, a photon
source or a Gaussian state, and NETWORK a square complex matrix with singular
values at most 1.  HERALD is the photon counts of the modes that belong to no
qubit, in increasing order, and counts only runs that show them.

The fidelity is found as an experiment finds it, from the counts behind a
measurement of each qubit along X, Y or Z, for at most 2^q settings of 2^q
outcomes each for q qubits."
  (check-square 'stabilizer-fidelity 'network network)
  (let ((modes (array-dimension network 0)))
    (check-qubits 'stabilizer-fidelity qubits modes)
    (unless (and (fock-state-p herald) (= (length herald) (- modes (* 2 (length qubits)))))
      (argument-fail 'stabilizer-fidelity 'herald herald
                     (format nil "a list of ~D photon count~:P, one for each mode outside the qubits"
                             (- modes (* 2 (length qubits))))))
    (multiple-value-bind (total sum)
        (overlap-sums 'stabilizer-fidelity network light qubits stabilizers herald gram)
      (fidelity-of 'stabilizer-fidelity light total sum))))

;;; ------------------------------------------------------------------
;;; Generators

(defclass state-generator ()
  ((network :initarg :network :reader %network
            :documentation "The network, a unitary complex matrix.")
   (input :initarg :input :reader %input
          :documentation "The Fock state it takes.")
   (qubits :initarg :qubits :reader %qubits
           :documentation "Where the qubits come out, a list of pairs of modes.")
   (stabilizers :initarg :stabilizers :reader %stabilizers
                :documentation "The stabilizers of the state it makes, a list of strings.")
   (heralds :initarg :heralds :reader %heralds
            :documentation "The patterns that announce it, an alist from the counts of the modes outside the qubits to the network that then corrects the qubits' modes, or NIL."))
  (:documentation "A network that makes an entangled state of dual-rail qubits,
now and then, and says when.  It never changes.  See MAKE-STATE-GENERATOR and
FIND-STATE-GENERATOR."))

(defun state-generator-p (object)
  "True when OBJECT is a state generator."
  (typep object 'state-generator))

(defmethod print-object ((generator state-generator) stream)
  (print-unreadable-object (generator stream :type t :identity t)
    (format stream "~D qubit~:P from ~D photon~:P in ~D modes, ~D herald~:P" (length (%qubits generator))
            (reduce #'+ (%input generator)) (length (%input generator)) (length (%heralds generator)))))

(defun check-generator (operator generator)
  "Signal ARGUMENT-ERROR unless GENERATOR is a state generator."
  (unless (state-generator-p generator)
    (argument-fail operator 'generator generator "a state generator (MAKE-STATE-GENERATOR)")))

(defun make-state-generator (network input qubits stabilizers heralds)
  "A generator of an entangled state: the Fock state INPUT goes through the unitary
NETWORK, and when the modes that belong to no qubit report one of the patterns
of HERALDS, the dual-rail qubits QUBITS, a list of pairs of modes, are in the
state of STABILIZERS (one string for each qubit; see GHZ-STABILIZERS), once the
network that belongs to the pattern has corrected them.

HERALDS is a list of (pattern . correction): the photon counts of the modes
outside QUBITS in increasing order, and a unitary matrix on the modes of QUBITS,
in the order in which QUBITS lists them, or NIL when there is nothing to
correct.  Whether that state does come out is for GENERATOR-FIDELITY to say."
  (check-square 'make-state-generator 'network network)
  (ensure-unitary network :operator 'make-state-generator)
  (let* ((modes (array-dimension network 0)))
    (unless (fock-state-p input)
      (argument-fail 'make-state-generator 'input input "a Fock state (a list of non-negative integers)"))
    (unless (= (length input) modes)
      (error 'dimension-mismatch :operator 'make-state-generator :expected (list modes) :actual (list (length input))))
    (check-qubits 'make-state-generator qubits modes)
    (stabilizer-group 'make-state-generator stabilizers (length qubits))
    (let ((size (* 2 (length qubits))))
      (unless (and (proper-list-p heralds) heralds
                   (every (lambda (h) (and (consp h) (fock-state-p (car h)) (= (length (car h)) (- modes size))
                                           (or (null (cdr h))
                                               (and (complex-matrix-p (cdr h))
                                                    (equal (array-dimensions (cdr h)) (list size size))
                                                    (unitaryp (cdr h))))))
                          heralds)
                   (= (length heralds) (length (remove-duplicates heralds :key #'car :test #'equal))))
        (argument-fail 'make-state-generator 'heralds heralds
                       (format nil "a list of (pattern . correction), different patterns of ~D mode~:P, corrections NIL or ~D x ~:*~D unitary"
                               (- modes size) size))))
    (make-instance 'state-generator
                   :network (copy-matrix network) :input (copy-list input) :qubits (mapcar #'copy-list qubits)
                   :stabilizers (mapcar #'copy-seq stabilizers)
                   :heralds (loop for (pattern . correction) in heralds
                                  collect (cons (copy-list pattern) (and correction (copy-matrix correction)))))))

(defun state-generator-network (generator)
  "The unitary network of GENERATOR, as a fresh matrix."
  (check-generator 'state-generator-network generator)
  (copy-matrix (%network generator)))

(defun state-generator-input (generator)
  "The Fock state that GENERATOR takes, as a fresh list."
  (check-generator 'state-generator-input generator)
  (copy-list (%input generator)))

(defun state-generator-qubits (generator)
  "Where the qubits of GENERATOR come out: a fresh list of pairs of modes."
  (check-generator 'state-generator-qubits generator)
  (mapcar #'copy-list (%qubits generator)))

(defun state-generator-stabilizers (generator)
  "The stabilizers of the state GENERATOR makes, as a fresh list of strings."
  (check-generator 'state-generator-stabilizers generator)
  (copy-list (%stabilizers generator)))

(defun state-generator-heralds (generator)
  "The patterns that announce the state of GENERATOR, as MAKE-STATE-GENERATOR
takes them: a fresh list of (pattern . correction)."
  (check-generator 'state-generator-heralds generator)
  (loop for (pattern . correction) in (%heralds generator)
        collect (cons (copy-list pattern) (and correction (copy-matrix correction)))))

(defun generator-program (generator)
  "The adaptive program (MAKE-ADAPTIVE-PROGRAM) that runs GENERATOR: its network,
detectors on the modes outside its qubits, and the correction that belongs to
what they report.  Runs without a herald go on uncorrected."
  (check-generator 'generator-program generator)
  (let* ((network (%network generator))
         (others (other-modes (%qubits generator) (array-dimension network 0)))
         (heralds (%heralds generator)))
    (make-adaptive-program
     network
     (when others
       (list (list :read others :to (reduce #'append (%qubits generator))
                   :network (lambda (record) (cdr (assoc record heralds :test #'equal)))))))))

(defun generator-fidelity (generator light &key network gram)
  "The fidelity of the qubits that GENERATOR heralds from LIGHT with the state it
is meant to make, over all its heralds, corrected, in the runs with exactly one
photon in each qubit; and the probability of such a run.  With the
STATE-GENERATOR-INPUT for LIGHT they are 1 and the generator's chance of success.

LIGHT and GRAM are as for STABILIZER-FIDELITY.  NETWORK, the generator's own by
default, is what the light goes through instead: a lossy one, or what a
processor makes of it."
  (check-generator 'generator-fidelity generator)
  (let* ((qubits (%qubits generator))
         (network (or network (%network generator)))
         (modes (length (%input generator)))
         (total 0d0) (sum 0d0))
    (check-square 'generator-fidelity 'network network)
    (unless (= modes (array-dimension network 0))
      (error 'dimension-mismatch :operator 'generator-fidelity
                                 :expected (list modes modes) :actual (array-dimensions network)))
    (loop for (herald . correction) in (%heralds generator)
          do (multiple-value-bind (total-here sum-here)
                 (overlap-sums 'generator-fidelity
                               (if correction
                                   (matrix* (embed-unitary correction (reduce #'append qubits) modes) network)
                                   network)
                               light qubits (%stabilizers generator) herald gram)
               (incf total total-here)
               (incf sum sum-here)))
    (fidelity-of 'generator-fidelity light total sum)))

;;; ------------------------------------------------------------------
;;; Published generators

(defun fourier-network (size)
  "The network of the SIZE-mode discrete Fourier transform."
  (matrix (loop for i below size
                collect (loop for j below size
                              collect (/ (cis (/ (* 2 pi (mod (* i j) size)) size)) (sqrt (coerce size 'double-float)))))))

(defun hadamard-network ()
  "The 4-mode Hadamard network: entries 1/2, with a minus sign where the binary
digits of row and column share an odd number of ones."
  (matrix (loop for i below 4
                collect (loop for j below 4 collect (if (evenp (logcount (logand i j))) 0.5d0 -0.5d0)))))

(defun beside (&rest networks)
  "One network that holds NETWORKS side by side."
  (let* ((size (reduce #'+ networks :key (lambda (n) (array-dimension n 0)))) (result (identity-matrix size)) (first 0))
    (dolist (n networks result)
      (let ((k (array-dimension n 0)))
        (dotimes (i k)
          (dotimes (j k)
            (setf (aref result (+ first i) (+ first j)) (aref n i j))))
        (incf first k)))))

(defun reordered (network order)
  "NETWORK with its output modes renamed: mode k is the mode that is number k in
the list ORDER."
  (let* ((size (array-dimension network 0)) (result (make-complex-matrix size size)))
    (loop for from in order
          for to from 0
          do (dotimes (j size) (setf (aref result to j) (aref network from j))))
    result))

(defun two-term-generator (network input qubits heralds)
  "The generator whose heralds leave a |0..0> + b |1..1>, |a| = |b|, in QUBITS:
HERALDS is an alist from each pattern to the order that puts the qubits' modes
in their place first, or NIL.  The correction is that order and the phase of
a / b, found from the two amplitudes, on the second rail of the first qubit."
  (let* ((modes (length input)) (count (length qubits)) (size (* 2 count))
         (others (other-modes qubits modes)))
    (make-state-generator
     network input qubits (ghz-stabilizers count)
     (loop for (herald . order) in heralds
           collect (let* ((order (or order (loop for k below size collect k)))
                          (placed (reordered (identity-matrix size) order))
                          (whole (matrix* (embed-unitary placed (reduce #'append qubits) modes) network))
                          (a (transition-amplitude whole input (qubit-pattern 0 qubits others herald modes)))
                          (b (transition-amplitude whole input (qubit-pattern (1- (ash 1 count)) qubits others herald modes)))
                          (phase (/ (* a (conjugate b)) (abs (* a b))))
                          (shift (identity-matrix size)))
                     (setf (aref shift 1 1) phase)
                     (cons herald (matrix* shift placed)))))))

(defun completed-unitary (columns)
  "A unitary matrix that starts with the orthonormal COLUMNS, lists of reals."
  (let* ((size (length (first columns))) (count (length columns)) (matrix (make-complex-matrix size count)))
    (loop for column in columns
          for j from 0
          do (loop for x in column for i from 0 do (setf (aref matrix i j) (complex (coerce x 'double-float) 0d0))))
    (multiple-value-bind (q r) (qr-decomposition matrix)
      ;; undo the phases that QR leaves on the columns
      (dotimes (j count q)
        (let ((phase (/ (aref r j j) (abs (aref r j j)))))
          (dotimes (i size)
            (setf (aref q i j) (* phase (aref q i j)))))))))

(defun four-photon-bell ()
  "The common Bell generator.  Each photon leaves on one of two ways; two of the
second ways' four outputs behind a Hadamard network see one photon each.  The
two inputs those photons came from are a pair that both outputs treat alike,
and there are two such pairs, so what is left is one of two pairs of photons."
  (two-term-generator
   (matrix* (beside (identity-matrix 4) (hadamard-network))
            (reordered (beside (balanced-splitter) (balanced-splitter) (balanced-splitter) (balanced-splitter))
                       '(0 2 4 6 1 3 5 7))
            ;; photon k enters splitter k
            (reordered (identity-matrix 8) '(0 4 1 5 2 6 3 7)))
   '(1 1 1 1 0 0 0 0) '((0 1) (2 3))
   (loop for m below 4
         nconc (loop for n from (1+ m) below 4
                     collect (cons (loop for k below 4 collect (if (or (= k m) (= k n)) 1 0))
                                   (ecase (logxor m n) (1 nil) (2 '(0 2 1 3)) (3 '(0 1 3 2))))))))

(defun fourier-5-bell ()
  "Five photons through a 5-mode Fourier network, three of them seen in mode 0:
the photons left are in modes 1 and 4 or in modes 2 and 3."
  (two-term-generator (fourier-network 5) '(1 1 1 1 1) '((1 2) (4 3)) '(((3)))))

(defun fourier-3-bell ()
  "Three photons through each of two 3-mode Fourier networks, whose first outputs
meet on a balanced beam splitter where four photons are seen: three came from
one side and one from the other, which leaves its two other outputs with a
photon each."
  (two-term-generator (matrix* (beside (balanced-splitter) (identity-matrix 4))
                               (reordered (beside (fourier-network 3) (fourier-network 3)) '(0 3 1 2 4 5)))
                      '(1 1 1 1 1 1) '((2 4) (3 5)) '(((4 0)) ((3 1)) ((1 3)) ((0 4)))))

(defun six-mode-bell ()
  "Six photons through a complex Hadamard matrix of six modes, two of them seen
in mode 0 and two in mode 1.  The two left are together in one of the other
four, with amplitudes of one size.  Phase shifters make the signs of two of them
unlike those of the other two, and balanced beam splitters on pairs of modes
of unlike sign, a^2 - b^2 = (a + b) (a - b), turn that into a Bell state."
  (let* ((exponents '((0 0 0 0 0 0) (0 0 1 1 2 2) (0 1 0 2 2 1) (0 1 2 0 1 2) (0 2 2 1 0 1) (0 2 1 2 1 0)))
         (network (matrix (loop for row in exponents
                                collect (loop for e in row collect (/ (cis (/ (* 2 pi e) 3)) (sqrt 6d0))))))
         (input '(1 1 1 1 1 1))
         (shifts (identity-matrix 6)))
    (loop for m from 2 below 6
          for z = (transition-amplitude network input
                                        (loop for k below 6 collect (cond ((< k 2) 2) ((= k m) 2) (t 0))))
          ;; a phase e^(ip) on mode M turns the amplitude z of its pair by 2 p
          do (setf (aref shifts m m) (cis (- (if (evenp m) 0d0 (coerce (/ pi 2) 'double-float)) (/ (phase z) 2)))))
    (two-term-generator (matrix* (beside (identity-matrix 2) (balanced-splitter) (balanced-splitter)) shifts network)
                        input '((2 4) (3 5)) '(((2 2))))))

(defun hadamard-4-ghz ()
  "Four photons through each of two 4-mode Hadamard networks, whose first outputs
meet on a balanced beam splitter where five photons are seen: four came from
one side and one from the other, which leaves its three other outputs with a
photon each."
  (two-term-generator (matrix* (beside (balanced-splitter) (identity-matrix 6))
                               (reordered (beside (hadamard-network) (hadamard-network)) '(0 4 1 2 3 5 6 7)))
                      '(1 1 1 1 1 1 1 1) '((2 5) (3 6) (4 7))
                      (loop for k from 5 downto 0 collect (list (list k (- 5 k))))))

(defun ten-mode-ghz ()
  "The three-qubit generator of six photons in ten modes of Gubarev et al., from
the six columns of their Eq. 10 that the photons use."
  (let ((s (sqrt 1.5d0)) (w (sqrt 3d0)))
    (flet ((unit (scale &rest xs) (mapcar (lambda (x) (/ x (sqrt scale))) xs)))
      (two-term-generator
       (completed-unitary
        (list (unit 6d0 -2 0 0 0 0 0 1 1 0 0)
              (unit 6d0 0 0 0 2 0 0 1 -1 0 0)
              (unit 12d0 1 w w 0 0 0 1 1 (- s) s)
              (unit 12d0 0 0 0 -1 (- w) w 1 -1 s s)
              (unit 12d0 1 w (- w) 0 0 0 1 1 s (- s))
              (unit 12d0 0 0 0 -1 (- w) (- w) 1 -1 (- s) (- s))))
       '(1 1 1 1 1 1 0 0 0 0) '((0 1) (2 3) (4 5)) '(((1 1 1 0)) ((1 1 0 1)))))))

(defparameter +generators+
  '((:bell-four-photon . four-photon-bell)
    (:bell-fourier-5 . fourier-5-bell)
    (:bell-fourier-3 . fourier-3-bell)
    (:bell-six-mode . six-mode-bell)
    (:ghz-hadamard-4 . hadamard-4-ghz)
    (:ghz-ten-mode . ten-mode-ghz))
  "The published generators: their names and the functions that make them.")

(defun state-generator-names ()
  "The names of the published generators of FIND-STATE-GENERATOR, as a fresh
list."
  (mapcar #'car +generators+))

(defun find-state-generator (name)
  "The published state generator NAME, one of STATE-GENERATOR-NAMES:

  :BELL-FOUR-PHOTON  a Bell state from 4 photons in 8 modes, 3 times in 16
  :BELL-FOURIER-5    a Bell state from 5 photons in 5 modes, 12 times in 125
  :BELL-FOURIER-3    a Bell state from 6 photons in 6 modes, 4 times in 27
  :BELL-SIX-MODE     a Bell state from 6 photons in 6 modes, once in 18
  :GHZ-HADAMARD-4    a 3-qubit GHZ state from 8 photons in 8 modes, 3 times in 64
  :GHZ-TEN-MODE      a 3-qubit GHZ state from 6 photons in 10 modes, once in 54

The chances are those of single, identical photons, perfect detectors that
count them, and no loss.  docs/entanglement.md says where each was published."
  (let ((maker (cdr (assoc name +generators+))))
    (unless maker
      (argument-fail 'find-state-generator 'name name (format nil "one of ~{~S~^, ~}" (state-generator-names))))
    (funcall maker)))

;;; ------------------------------------------------------------------
;;; Fusion

(defun fusion-types ()
  "The types of fusion, as a fresh list: :TYPE-I, which joins two qubits into
one, and :TYPE-II, which reads both."
  (list :type-i :type-ii))

(defun check-fusion (operator type)
  "Signal ARGUMENT-ERROR unless TYPE is a type of fusion."
  (unless (member type (fusion-types))
    (argument-fail operator 'type type "one of :TYPE-I or :TYPE-II")))

(defun fusion-network (type)
  "The 4 x 4 network that fuses two dual-rail qubits, A in modes 0 and 1 and B in
modes 2 and 3, before detectors read some of the modes: 1 and 2 for :TYPE-I,
all four for :TYPE-II.  FUSION-RESULT says what their counts mean."
  (check-fusion 'fusion-network type)
  (if (eq type :type-i)
      (beside (identity-matrix 1) (balanced-splitter) (identity-matrix 1))
      (matrix* (beside (balanced-splitter) (balanced-splitter))
               (reordered (identity-matrix 4) '(0 3 2 1)))))

(defun fusion-result (type pattern)
  "What the photon counts PATTERN of the modes that a fusion of TYPE reads say of
its two qubits: a list of the Pauli products they have measured, each a string of
two letters with a minus sign for the outcome -1; or NIL for counts that two
qubits, of one photon each, can't give.

:TYPE-II reads modes 0 to 3.  Half the time, for qubits not known before, it
measures ZZ, always 1, and XX; it fails with the Z of each qubit.

:TYPE-I reads modes 1 and 2.  Half the time it sees one photon, measures ZZ,
always 1, and leaves one qubit in modes 0 and 3, A's first rail and B's second.
The second value is then the sign S with which it joined them: a |00> + b |11>
becomes a |0> + S b |1>.  It fails with the Z of each qubit too."
  (check-fusion 'fusion-result type)
  (let ((size (if (eq type :type-i) 2 4)))
    (unless (and (fock-state-p pattern) (= (length pattern) size))
      (argument-fail 'fusion-result 'pattern pattern (format nil "a list of ~D photon counts" size))))
  (let ((zero-one (list "ZI" "-IZ")) (one-zero (list "-ZI" "IZ")))
    (if (eq type :type-i)
        (case (reduce #'+ pattern)
          (0 zero-one)
          (1 (values (list "ZZ") (if (= 1 (first pattern)) 1 -1)))
          (2 one-zero)
          (t nil))
        (destructuring-bind (a b c d) pattern
          (cond ((/= 2 (+ a b c d)) nil)
                ((= 1 (+ a b)) (list "ZZ" (if (= b d) "XX" "-XX")))
                ((= 2 (+ a b)) zero-one)
                (t one-zero))))))
