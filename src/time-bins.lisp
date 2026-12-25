;;;; src/time-bins.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Time-bin processors (ROADMAP.md, 0.8.0): light sent bin after bin through
;;;; fibre delay loops, on one rail or several.  docs/time-bins.md has the proofs
;;;; in full.
;;;;
;;;; A loop of length L is a switch with one of its outputs led back to one of
;;;; its inputs through a delay of L bins.  At each bin it mixes the light that
;;;; comes in with the light that went round.  Give the light in the loop the
;;;; number of the bin that was sent in last.  At bin t the switch then meets the
;;;; light number t - L and the new bin t; what leaves is output bin t - L, and
;;;; what stays takes the number t.  So the loop is the product of two-mode
;;;; networks on the pairs (0, L), (1, L + 1), ..., in that order, and loops in a
;;;; row multiply: a later one only sees the same bins L later.  (K. R. Motes, A.
;;;; Gilchrist, J. P. Dowling and P. P. Rohde, "Scalable boson sampling with
;;;; time-bin encoding using a loop-based architecture", Phys. Rev. Lett. 113,
;;;; 120501, 2014.)
;;;;
;;;; That is a loop that is filled by the first L bins and emptied after the last
;;;; one (:EMPTIED).  An :OPEN one starts dark, mixes at every bin, and loses what
;;;; is still inside after the last: bin t meets the slot t mod L of the fibre.
;;;;
;;;; Loss.  Light that makes n trips passes the switch n + 1 times, so it keeps
;;;; the share d^n s^(n+1), d for a trip and s for a pass.  That is s for the pass
;;;; on which it leaves, which all light has in common, and s d for each time it
;;;; stays.
;;;;
;;;; So every machine is a list of gates on modes, in the order in which time
;;;; meets them: two modes mixed, a mode turned, a mode that loses light.  A mode
;;;; is a bin of a rail, mode r + R b for the rail r of R and the bin b, or a slot
;;;; of an open loop's fibre.  The matrix and the sampler both read that list.

(in-package #:cl-photonic/time-bins)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted
or circular list."
  (and (listp object) (handler-case (list-length object) (type-error () nil)) t))

(defun check-share (operator name value)
  "VALUE, a real from 0 to 1, as a double-float, one below 1e-30 as 0;
ARGUMENT-ERROR otherwise."
  (unless (and (realp value) (<= 0 value 1))
    (argument-fail operator name value "a real from 0 to 1"))
  (if (< value 1/1000000000000000000000000000000) 0d0 (coerce value 'double-float)))

(defun angle-p (object)
  "True when OBJECT is a real from -1000 to 1000, an angle in radians."
  (and (realp object) (<= -1000 object 1000)))

;;; ------------------------------------------------------------------
;;; Loops

(defstruct (delay-loop (:constructor %make-delay-loop) (:copier nil))
  "A delay loop and how its switch is set.  See MAKE-DELAY-LOOP."
  (length 1 :type (integer 1) :read-only t)
  (settings '() :type list :read-only t)
  (rail 0 :type (integer 0) :read-only t)
  (ends :emptied :type symbol :read-only t)
  (switch-transmission 1d0 :type double-float :read-only t)
  (trip-transmission 1d0 :type double-float :read-only t)
  (phase 0d0 :type double-float :read-only t))

(setf (documentation 'delay-loop-p 'function) "True when the argument is a delay loop."
      (documentation 'delay-loop-length 'function) "The number of bins by which the loop delays light on each trip."
      (documentation 'delay-loop-settings 'function) "The settings of the loop's switch, a list of (THETA PHI) in radians in the order of the bins."
      (documentation 'delay-loop-rail 'function) "The rail the loop is on."
      (documentation 'delay-loop-ends 'function) "What happens at the first and last bins: :EMPTIED or :OPEN."
      (documentation 'delay-loop-switch-transmission 'function) "The probability that a photon outlives one pass of the loop's switch."
      (documentation 'delay-loop-trip-transmission 'function) "The probability that a photon outlives one trip round the loop."
      (documentation 'delay-loop-phase 'function) "The phase of one trip round the loop, in radians.")

(defmethod print-object ((loop delay-loop) stream)
  (print-unreadable-object (loop stream :type t :identity t)
    (format stream "length ~D, rail ~D, ~D setting~:P, ~(~A~)" (delay-loop-length loop) (delay-loop-rail loop)
            (length (delay-loop-settings loop)) (delay-loop-ends loop))))

(defun check-settings (operator settings)
  "SETTINGS, a sequence of angles or of (THETA PHI), as a fresh list of (THETA
PHI) in double-floats; ARGUMENT-ERROR otherwise."
  (unless (and (or (vectorp settings) (proper-list-p settings))
               (every (lambda (s)
                        (or (angle-p s)
                            (and (proper-list-p s) (= (length s) 2) (every #'angle-p s))))
                      settings))
    (argument-fail operator 'settings settings
                   "a sequence of angles from -1000 to 1000, or of lists (THETA PHI) of two of them"))
  (map 'list (lambda (s)
               (destructuring-bind (theta &optional (phi 0)) (if (listp s) s (list s))
                 (list (coerce theta 'double-float) (coerce phi 'double-float))))
       settings))

(defun make-delay-loop (length settings &key (rail 0) (ends :emptied)
                                          (switch-transmission 1) (trip-transmission 1) (phase 0))
  "A fibre loop that delays light by LENGTH bins, a positive integer, on the
rail RAIL (by default 0, the only one of most machines).

At each bin its switch mixes the light that comes back with the light that
arrives.  A setting is (THETA PHI), or THETA alone for a PHI of 0, both in
radians: the light that comes back leaves with the amplitude cos THETA and goes
round again with e^(i PHI) sin THETA, and the light that arrives goes round
with cos THETA and leaves at once with -e^(-i PHI) sin THETA.  So a THETA of 0
exchanges the two, and pi/2 leaves each where it is.

ENDS says what happens at the first bins and the last.  With :EMPTIED, the
default, the first LENGTH bins all go into the loop, and after the last bin the
loop is emptied: SETTINGS has one setting fewer than the machine has bins, for
each of LENGTH bins, and output bin b leaves LENGTH bins later than it would have
without the loop; other rails wait for it.  With :OPEN the loop is dark at first,
SETTINGS has one setting for each bin, no rail waits, and light still inside
after the last bin is lost.

SWITCH-TRANSMISSION is the probability that a photon outlives one pass of the
switch, whatever the setting, and TRIP-TRANSMISSION one trip round the loop,
both 1 by default; PHASE is the phase of one trip."
  (unless (typep length '(integer 1 1000000))
    (argument-fail 'make-delay-loop 'length length "an integer from 1 to 1000000"))
  (unless (typep rail '(integer 0 1000000))
    (argument-fail 'make-delay-loop 'rail rail "an integer from 0 to 1000000"))
  (unless (member ends '(:emptied :open))
    (argument-fail 'make-delay-loop 'ends ends "one of :EMPTIED or :OPEN"))
  (unless (angle-p phase)
    (argument-fail 'make-delay-loop 'phase phase "an angle from -1000 to 1000"))
  (%make-delay-loop :length length :rail rail :ends ends
                    :settings (check-settings 'make-delay-loop settings)
                    :switch-transmission (check-share 'make-delay-loop 'switch-transmission switch-transmission)
                    :trip-transmission (check-share 'make-delay-loop 'trip-transmission trip-transmission)
                    :phase (coerce phase 'double-float)))

;;; ------------------------------------------------------------------
;;; Networks across the rails

(defstruct (rail-network (:constructor %make-rail-network) (:copier nil))
  "A network across a machine's rails, at every bin.  See MAKE-RAIL-NETWORK."
  (networks '() :type list :read-only t)
  (transmission 1d0 :type (or double-float list) :read-only t))

(setf (documentation 'rail-network-p 'function) "True when the argument is a network across rails."
      (documentation 'rail-network-networks 'function) "The unitaries the light meets, a list: one for every bin, or a single one that stays."
      (documentation 'rail-network-transmission 'function) "The probability that a photon outlives the network: one for all rails, or a list of one for each.")

(defmethod print-object ((network rail-network) stream)
  (let ((networks (rail-network-networks network)))
    (print-unreadable-object (network stream :type t :identity t)
      (format stream "~D rail~:P, ~:[a network for each of ~D bins~;the same network at every bin~]"
              (array-dimension (first networks) 0) (null (rest networks)) (length networks)))))

(defun make-rail-network (network &key (transmission 1))
  "A network across all the rails of a machine, which acts on the light of one
bin at a time: NETWORK, a unitary with a row and a column for each rail, for
every bin, or a list of one such unitary for each bin.  TRANSMISSION is the
probability that a photon outlives it: a real for all rails, 1 by default, or a
list of one for each rail, applied behind the network."
  (let ((networks (if (listp network) network (list network))))
    (unless (and networks (proper-list-p networks) (every #'complex-matrix-p networks))
      (argument-fail 'make-rail-network 'network network "a complex matrix, or a list of one for each bin"))
    (let ((rails (array-dimension (first networks) 0)))
      (dolist (m networks)
        (unless (equal (array-dimensions m) (list rails rails))
          (error 'dimension-mismatch :operator 'make-rail-network
                                     :expected (list rails rails) :actual (array-dimensions m)))
        (let ((deviation (unitarity-deviation m)))
          (unless (<= deviation *unitarity-tolerance*)
            (error 'not-unitary :operator 'make-rail-network :deviation deviation
                                :tolerance *unitarity-tolerance*))))
      (unless (or (realp transmission) (and (proper-list-p transmission) (= (length transmission) rails)))
        (argument-fail 'make-rail-network 'transmission transmission
                       (format nil "a real from 0 to 1, or a list of ~D" rails)))
      (%make-rail-network
       :networks (mapcar #'copy-matrix networks)
       :transmission (if (listp transmission)
                         (mapcar (lambda (x) (check-share 'make-rail-network 'transmission x)) transmission)
                         (check-share 'make-rail-network 'transmission transmission))))))

;;; ------------------------------------------------------------------
;;; Machines

(defstruct (time-bin-machine (:constructor %make-time-bin-machine) (:copier nil))
  "A processor of delay loops.  See MAKE-TIME-BIN-MACHINE."
  (name "" :type string :read-only t)
  (bins 1 :type (integer 1) :read-only t)
  (rails 1 :type (integer 1) :read-only t)
  (stages '() :type list :read-only t)
  (transmission 1d0 :type double-float :read-only t)
  (sources '() :type list :read-only t))

(setf (documentation 'time-bin-machine-p 'function) "True when the argument is a time-bin machine."
      (documentation 'time-bin-machine-name 'function) "The machine's name, a string."
      (documentation 'time-bin-machine-bins 'function) "The number of time bins the machine takes on each rail."
      (documentation 'time-bin-machine-rails 'function) "The number of the machine's rails."
      (documentation 'time-bin-machine-stages 'function) "The delay loops and the networks across the rails, a list in the order light meets them."
      (documentation 'time-bin-machine-transmission 'function) "The probability that a photon outlives what the stages leave out, the same for every mode."
      (documentation 'time-bin-machine-sources 'function) "Where each of the machine's figures comes from: a list of (parameter value status source), as a processor's.")

(defmethod print-object ((machine time-bin-machine) stream)
  (print-unreadable-object (machine stream :type t :identity t)
    (format stream "~S, ~D bin~:P, ~D rail~:P, ~D stage~:P" (time-bin-machine-name machine)
            (time-bin-machine-bins machine) (time-bin-machine-rails machine) (length (time-bin-machine-stages machine)))))

(defun check-stage (stage stages bins rails)
  "Signal ARGUMENT-ERROR from MAKE-TIME-BIN-MACHINE unless STAGE, one of STAGES,
fits a machine of BINS and RAILS."
  (flet ((fail (expected) (argument-fail 'make-time-bin-machine 'stages stages expected)))
    (cond ((delay-loop-p stage)
           (let* ((length (delay-loop-length stage))
                  (needed (if (eq (delay-loop-ends stage) :open) bins (- bins length))))
             (unless (< (delay-loop-rail stage) rails)
               (fail (format nil "stages on the rails below ~D" rails)))
             (unless (< length bins)
               (fail (format nil "loops shorter than the machine's ~D bins" bins)))
             (unless (= (length (delay-loop-settings stage)) needed)
               (fail (format nil "~D settings for a loop of length ~D that is ~(~A~), not ~D"
                             needed length (delay-loop-ends stage) (length (delay-loop-settings stage)))))))
          ((rail-network-p stage)
           (let ((networks (rail-network-networks stage)))
             (unless (= rails (array-dimension (first networks) 0))
               (fail (format nil "networks across the machine's ~D rail~:P" rails)))
             (unless (or (null (rest networks)) (= bins (length networks)))
               (fail (format nil "networks for every bin alike, or for each of ~D bins" bins)))))
          (t (fail "a list of delay loops (MAKE-DELAY-LOOP) and networks across rails (MAKE-RAIL-NETWORK)")))))

(defun make-time-bin-machine (bins stages &key (rails 1) (name "") (transmission 1) sources)
  "A processor that takes light in BINS time bins on each of RAILS rails, 1 by
default, and sends it through STAGES, a list of delay loops (MAKE-DELAY-LOOP) and
networks across the rails (MAKE-RAIL-NETWORK), in that order.  Its modes are the
bins of every rail, bin after bin: rail r of bin b is mode r + RAILS b, both
counted from 0.

TRANSMISSION, 1 by default, is the probability that a photon outlives everything
the stages leave out, such as sources, couplers and detectors.  NAME is a
string, and SOURCES a list of (parameter value status source) entries, as the
presets give."
  (unless (typep bins '(integer 1 1000000))
    (argument-fail 'make-time-bin-machine 'bins bins "an integer from 1 to 1000000"))
  (unless (typep rails '(integer 1 64))
    (argument-fail 'make-time-bin-machine 'rails rails "an integer from 1 to 64"))
  (unless (proper-list-p stages)
    (argument-fail 'make-time-bin-machine 'stages stages "a list of stages"))
  (dolist (stage stages) (check-stage stage stages bins rails))
  (unless (stringp name)
    (argument-fail 'make-time-bin-machine 'name name "a string"))
  (unless (proper-list-p sources)
    (argument-fail 'make-time-bin-machine 'sources sources "a list"))
  (%make-time-bin-machine :name (copy-seq name) :bins bins :rails rails :stages (copy-list stages)
                          :transmission (check-share 'make-time-bin-machine 'transmission transmission)
                          :sources (copy-tree sources)))

(defun check-machine (operator machine)
  "Signal ARGUMENT-ERROR unless MACHINE is a time-bin machine."
  (unless (time-bin-machine-p machine)
    (argument-fail operator 'machine machine "a time-bin machine (MAKE-TIME-BIN-MACHINE)")))

(defun modes (machine)
  "The number of modes of MACHINE."
  (* (time-bin-machine-bins machine) (time-bin-machine-rails machine)))

(defun time-bin-machine-modes (machine)
  "The number of modes of the time-bin machine MACHINE: its bins times its
rails."
  (check-machine 'time-bin-machine-modes machine)
  (modes machine))

;;; ------------------------------------------------------------------
;;; Gates

(defstruct (gate (:copier nil))
  "What happens to the light at one place and time: its KIND is :SPLIT, the
modes A and B through the network [[AA, AB], [BA, BB]]; :TURN, the mode A by the
phase of AA, of modulus 1; or :KEEP, each photon of A kept with probability
SHARE."
  (kind :split :type symbol)
  (a 0 :type (integer 0))
  (b 0 :type (integer 0))
  (aa #C(1d0 0d0))
  (ab #C(0d0 0d0))
  (ba #C(0d0 0d0))
  (bb #C(1d0 0d0))
  (share 1d0 :type double-float))

;;; Where a Lisp signals underflow, a product of two small numbers is an error, so
;;; they are set to 0 on the way: the sines, cosines and amplitudes of a state below
;;; 1e-60, by QUIET, and the entries of matrices below 1e-120, by FLUSHED.  No sum
;;; of theirs that matters shows it.

(declaim (inline quiet))
(defun quiet (x)
  "The double-float X, or 0 when it is below 1e-60."
  (declare (type double-float x))
  (if (< (abs x) 1d-60) 0d0 x))

(defun phase-factor (angle)
  "e^(i ANGLE) for a double-float ANGLE."
  (complex (quiet (cos angle)) (quiet (sin angle))))

(defun switch-gate (back new setting)
  "The gate of a loop's switch at SETTING, (THETA PHI), when the light BACK from
the loop meets the light NEW: BACK's number then goes to what leaves."
  (destructuring-bind (theta phi) setting
    (let ((c (quiet (cos theta))) (s (quiet (sin theta))))
      (make-gate :a back :b new
                 :aa (complex c 0d0) :ab (- (* s (phase-factor (- phi))))
                 :ba (* s (phase-factor phi)) :bb (complex c 0d0)))))

(defun unless-one (share mode)
  "A list of the gate that keeps the SHARE of the light in MODE, or () for all
of it."
  (if (= share 1) '() (list (make-gate :kind :keep :a mode :share share))))

(defun unless-zero (phase mode)
  "A list of the gate that turns MODE by PHASE, or () for a PHASE of 0."
  (if (zerop phase) '() (list (make-gate :kind :turn :a mode :aa (phase-factor phase)))))

(defun loop-gates (loop bin bins rails slots common)
  "The gates of LOOP at its own time BIN, in a machine of BINS and RAILS.  An
open loop's fibre has the modes from SLOTS on.  COMMON is true when the pass on
which light leaves is accounted for elsewhere."
  (let* ((length (delay-loop-length loop))
         (settings (delay-loop-settings loop))
         (pass (delay-loop-switch-transmission loop))
         (mode (+ (delay-loop-rail loop) (* rails bin))))
    (flet ((leaving (mode) (if common '() (unless-one pass mode)))
           (staying (mode)
             (append (unless-one (* pass (delay-loop-trip-transmission loop)) mode)
                     (unless-zero (delay-loop-phase loop) mode))))
      (if (eq (delay-loop-ends loop) :open)
          (when (< bin bins)
            (let* ((slot (+ slots (mod bin length)))
                   (gate (switch-gate slot mode (nth bin settings))))
              ;; what leaves is this bin's, and what stays is the slot's
              (append (list (make-gate :a mode :b slot
                                       :aa (gate-ab gate) :ab (gate-aa gate)
                                       :ba (gate-bb gate) :bb (gate-ba gate)))
                      (staying slot)
                      (leaving mode))))
          (let ((back (- mode (* rails length))))
            (append (when (<= length bin (1- bins))
                      (list (switch-gate back mode (nth (- bin length) settings))))
                    (when (< bin bins) (staying mode))
                    (when (and (>= bin length) (< bin (+ bins length))) (leaving back))))))))

(defun network-gates (network first)
  "The gates of the unitary NETWORK on the modes from FIRST on."
  (let ((mesh (clements-decomposition network :convention :ps-then-tbs)))
    (append (loop for cell across (mesh-cells mesh)
                  for a = (+ first (mesh-cell-mode cell))
                  for m = (cell-matrix (mesh-cell-theta cell) (mesh-cell-phi cell) :convention :ps-then-tbs)
                  collect (make-gate :a a :b (1+ a) :aa (flushed (aref m 0 0)) :ab (flushed (aref m 0 1))
                                     :ba (flushed (aref m 1 0)) :bb (flushed (aref m 1 1))))
            (loop for phase across (mesh-phases mesh)
                  for mode from first
                  append (unless-zero phase mode)))))

(defun moved-gates (gates modes)
  "GATES with every mode's number larger by MODES."
  (mapcar (lambda (gate)
            (let ((gate (copy-structure gate)))
              (incf (gate-a gate) modes)
              (incf (gate-b gate) modes)
              gate))
          gates))

(defun rail-network-gates (stage bins rails common)
  "A function from a bin to the gates of STAGE, a network across RAILS, at that
bin.  COMMON is true when its loss is accounted for elsewhere."
  (let* ((networks (mapcar (lambda (m) (if (= rails 1)
                                           (unless-zero (phase (aref m 0 0)) 0)
                                           (network-gates m 0)))
                           (rail-network-networks stage)))
         (transmission (rail-network-transmission stage))
         (losses (if common
                     '()
                     (loop for r below rails
                           append (unless-one (if (listp transmission) (nth r transmission) transmission) r)))))
    (lambda (bin)
      (and (< bin bins)
           (moved-gates (append (if (rest networks) (nth bin networks) (first networks)) losses)
                        (* rails bin))))))

(defun common-share (machine)
  "The largest loss that MACHINE's description shows all light to have in common:
the share of it that is left; and the stages whose part of it that is."
  (let ((share (time-bin-machine-transmission machine)) (stages '()))
    (dolist (stage (time-bin-machine-stages machine))
      (let ((own (cond ((delay-loop-p stage)
                        (and (= 1 (time-bin-machine-rails machine)) (delay-loop-switch-transmission stage)))
                       ((realp (rail-network-transmission stage)) (rail-network-transmission stage)))))
        (when own
          (setf share (quiet (* share own)))
          (push stage stages))))
    (values share stages)))

(defun unrolled (machine)
  "MACHINE as a list of GATEs in the order of time; the number of modes they are
on, the first of which are MACHINE's; and the share of the light left by a loss
that the gates leave out, since it is the same for every mode."
  (let* ((bins (time-bin-machine-bins machine))
         (rails (time-bin-machine-rails machine))
         (slots (modes machine))
         (start 0)
         (last 0))
    (multiple-value-bind (share common) (common-share machine)
      (let ((stages (loop for stage in (time-bin-machine-stages machine)
                          ;; START is how much later than the machine this stage runs
                          collect (let ((stage stage) (slots slots) (start start) (common (member stage common)))
                                    (cons start
                                          (if (delay-loop-p stage)
                                              (lambda (bin) (loop-gates stage bin bins rails slots common))
                                              (rail-network-gates stage bins rails common))))
                          when (delay-loop-p stage)
                            do (if (eq (delay-loop-ends stage) :open)
                                   (incf slots (delay-loop-length stage))
                                   (incf start (delay-loop-length stage)))
                               (setf last (max last start)))))
        (values (loop for tick from 0 below (+ bins last)
                      nconc (loop for (start . gates) in stages
                                  when (>= tick start)
                                    append (funcall gates (- tick start))))
                slots
                share)))))

(defun gates-matrix (gates all modes share)
  "The transfer matrix, on the first MODES modes, of GATES on ALL modes, and a
loss of every mode that keeps SHARE."
  (let ((rows (make-array all)) (matrix (make-complex-matrix modes modes)))
    (dotimes (i all)
      (setf (svref rows i) (make-array modes :initial-element #C(0d0 0d0)))
      (when (< i modes)
        (setf (svref (svref rows i) i) (complex (sqrt share) 0d0))))
    (flet ((scale (row z) (map-into row (lambda (x) (flushed (* z x))) row)))
      (dolist (gate gates)
        (let ((a (svref rows (gate-a gate))) (b (svref rows (gate-b gate))))
          (ecase (gate-kind gate)
            (:split
             (dotimes (j modes)
               (let ((x (svref a j)) (y (svref b j)))
                 (setf (svref a j) (flushed (+ (* (gate-aa gate) x) (* (gate-ab gate) y)))
                       (svref b j) (flushed (+ (* (gate-ba gate) x) (* (gate-bb gate) y)))))))
            (:turn (scale a (gate-aa gate)))
            (:keep (scale a (sqrt (gate-share gate))))))))
    (dotimes (i modes matrix)
      (dotimes (j modes)
        (setf (aref matrix i j) (svref (svref rows i) j))))))

(defun flushed (z)
  "The complex double-float Z with each part below 1e-120 set to 0, so that
no product of two of them underflows."
  (flet ((part (x) (if (< (abs x) 1d-120) 0d0 x)))
    (complex (part (realpart z)) (part (imagpart z)))))

(defun time-bin-matrix (machine)
  "The transfer matrix of the time-bin machine MACHINE, a fresh complex matrix
with a row and a column for each mode: entry [i, j] is the amplitude from input
mode j to output mode i, loss included.  Every layer that takes a network takes
it."
  (check-machine 'time-bin-matrix machine)
  (multiple-value-bind (gates all share) (unrolled machine)
    (gates-matrix gates all (modes machine) share)))

;;; ------------------------------------------------------------------
;;; Settings for a network
;;;
;;; What a row of emptied loops of the lengths L_1, L_2, ... can make of the bins
;;; is limited: no light arrives more than their sum early, nor by a number of
;;; bins that isn't a multiple of their greatest common divisor.  When each
;;; length divides the next, F. R. Rytter and J. E. Andersen ("Characterization
;;; and compilation of loop-based time-bin interferometers", arXiv:2612.35526v1)
;;; prove that these zeros and bounds on the ranks of some blocks are all, and
;;; their proof finds the settings.  The method below follows it: with P_h the
;;; network of the loops up to number h, each column of P_(h-1) for the bin i is
;;; chosen in the space of the bins i modulo L_h, orthogonal to the later columns
;;; of the target that the loops before h couldn't bring there; then P_h
;;; P_(h-1)+, which is one loop, is taken apart entry by entry.  The page
;;; docs/time-bins.md says what of this was checked, and how.
;;;
;;; A phase on a loop's input goes through its switches: S(theta, phi) after the
;;; phases p and q is the phases p and q after S(theta, phi + p - q).  So phases
;;; that one loop leaves on its outputs move through all later ones to the outputs
;;; of the whole, where no detector sees them; and the row turned round, L_1 last,
;;; is the same problem for J U+ J, J the reversal of the bins.
;;;
;;; Rounding grows from one loop to the next, so the settings are then refined by
;;; Levenberg-Marquardt steps on the distance to the target, whose best phases on
;;; the outputs are taken out of the residual and of its derivatives.  Where the
;;; lengths don't divide, or the target can't be made, the same steps are a search
;;; from several starts.

(defun closest-phases (made target)
  "The phase factor for each row of TARGET, a vector, that brings it closest to
MADE."
  (let* ((n (array-dimension target 0)) (phases (make-array n)))
    (dotimes (i n phases)
      (let* ((overlap (loop for j below n sum (* (conjugate (aref target i j)) (aref made i j)))) (size (abs overlap)))
        (setf (svref phases i) (if (< size 1d-100) #C(1d0 0d0) (flushed (coerce (/ overlap size) '(complex double-float)))))))))

(defun network-distance (made target)
  "The Frobenius distance of the network MADE from the unitary TARGET with the best
phase on each output, over the norm of TARGET."
  (let ((n (array-dimension target 0)) (phases (closest-phases made target)) (sum 0d0))
    (dotimes (i n (sqrt (/ sum n)))
      (dotimes (j n)
        (incf sum (squared-size (- (aref made i j) (* (svref phases i) (aref target i j)))))))))

(defun switches-of (lengths bins)
  "The pairs of bins that the switches of loops of LENGTHS meet in BINS bins, a
vector of (EARLIER . LATER) in the order of the loops."
  (coerce (loop for length in lengths
                nconc (loop for b from length below bins collect (cons (- b length) b)))
          'simple-vector))

(defun switched (switches angles bins)
  "The network of SWITCHES at ANGLES, a vector with THETA and PHI for each."
  (let ((m (identity-matrix bins)))
    (loop for (a . b) across switches
          for k from 0 by 2
          for theta = (aref angles k) for phi = (aref angles (1+ k))
          for c = (quiet (cos theta)) for z = (* (quiet (sin theta)) (phase-factor phi))
          do (dotimes (j bins)
               (let ((x (aref m a j)) (y (aref m b j)))
                 (setf (aref m a j) (flushed (- (* c x) (* (conjugate z) y)))
                       (aref m b j) (flushed (+ (* z x) (* c y)))))))
    m))

;;; The exact method.  A vector is a simple vector of complex double-floats.  One
;;; whose part in a space is shorter than ROOM counts as having none there: a ROOM
;;; too large blurs networks that are nearly the identity, and one too small takes
;;; the rounding of long rows for light, so BEST-ANGLES tries several.

(defun inner-product (x y)
  "The inner product of the vectors X and Y, X conjugated."
  (let ((sum #C(0d0 0d0)))
    (dotimes (i (length x) sum) (incf sum (* (conjugate (svref x i)) (svref y i))))))

(defun without (vector basis count)
  "VECTOR less its parts along the first COUNT of the orthonormal vectors BASIS,
taken off twice, since the first pass leaves the rounding of large parts."
  (let ((v (copy-seq vector)))
    (loop repeat 2
          do (dotimes (k count)
               (let* ((b (aref basis k)) (z (flushed (inner-product b v))))
                 (dotimes (i (length v)) (setf (svref v i) (flushed (- (svref v i) (* z (svref b i)))))))))
    v))

(defun norm (v)
  "The length of the vector V."
  (sqrt (loop for z across v sum (squared-size z))))

(defun add-direction (v basis)
  "Add V, orthogonal to BASIS, to it, scaled to the length 1."
  (let ((scale (/ (norm v))))
    (vector-push-extend (map 'simple-vector (lambda (z) (* scale z)) v) basis)))

(defun column (matrix j &optional (rows nil some))
  "Column J of MATRIX as a vector, only on ROWS when given and 0 elsewhere."
  (let ((v (make-array (array-dimension matrix 0) :initial-element #C(0d0 0d0))))
    (if some
        (dolist (i rows v) (setf (svref v i) (aref matrix i j)))
        (dotimes (i (length v) v) (setf (svref v i) (aref matrix i j))))))

(defun class-columns (target above class reach room)
  "The columns for the bins CLASS, those of one residue, of the network of the
loops before one, as a vector of vectors: ABOVE is the network up to that loop
and REACH the sum of the lengths before it.  NIL when there is no ROOM for one."
  (let* ((bins (array-dimension target 0))
         (barred (make-array 8 :adjustable t :fill-pointer 0))
         ;; how many of BARRED the columns from bin k on span
         (counts (make-array (1+ bins) :initial-element 0))
         (found (make-array (length class) :adjustable t :fill-pointer 0)))
    (loop for k from (1- bins) downto 0
          do (let ((v (without (column target k class) barred (length barred))))
               (when (> (norm v) room) (add-direction v barred))
               (setf (svref counts k) (length barred))))
    (flet ((clear (v bin)
             (without (without v barred (svref counts (min bins (+ bin reach 1)))) found (length found))))
      (loop for bin in class
            for before = nil then last
            for last = bin
            do (let ((v (and before (clear (column above before) bin))))
                 (when (or (null v) (< (norm v) room))
                   ;; nothing is asked of this column: take the bin with most room
                   (setf v (loop with best = nil
                                 for i in class
                                 for e = (make-array bins :initial-element #C(0d0 0d0))
                                 do (setf (svref e i) #C(1d0 0d0))
                                    (let ((w (clear e bin)))
                                      (when (or (null best) (> (norm w) (norm best))) (setf best w)))
                                 finally (return best))))
                 (when (< (norm v) room) (return-from class-columns nil))
                 (add-direction v found))))
    found))

(defun one-loop-angles (network length)
  "The angles, a list, of the switches of one loop of LENGTH that make NETWORK up
to a phase on each output, and those phases, a vector."
  (let* ((h (copy-matrix network)) (bins (array-dimension h 0)) (angles '()))
    (loop for a from 0 below (- bins length)
          for b = (+ a length)
          do (let* ((x (aref h a a)) (y (aref h a b))
                    (n (sqrt (+ (squared-size x) (squared-size y))))
                    (turn (if (> (abs x) 1d-100) (flushed (/ x (abs x))) #C(1d0 0d0)))
                    (c (if (< n 1d-100) 1d0 (/ (abs x) n)))
                    ;; row A behind the switch is a phase times (c, -conj z)
                    (z (if (< n 1d-100) #C(0d0 0d0) (flushed (- (conjugate (/ (flushed (/ y turn)) n)))))))
               (push (atan (abs z) c) angles)
               (push (if (< (abs z) 1d-100) 0d0 (phase z)) angles)
               ;; take the switch off
               (dotimes (i bins)
                 (let ((s (aref h i a)) (r (aref h i b)))
                   (setf (aref h i a) (flushed (- (* c s) (* z r)))
                         (aref h i b) (flushed (+ (* (conjugate z) s) (* c r))))))))
    (values (nreverse angles)
            (let ((phases (make-array bins)))
              (dotimes (i bins phases)
                (let ((z (aref h i i))) (setf (svref phases i) (if (< (abs z) 1d-100) #C(1d0 0d0) (flushed (/ z (abs z)))))))))))

(defun dividing-angles (target lengths room)
  "The angles, a vector, at which the switches of loops of LENGTHS, each of which
divides the next, make TARGET up to a phase on each output, and those phases, a
vector; or NIL when there is no ROOM for it."
  (let* ((bins (array-dimension target 0)) (above (identity-matrix bins)) (loops '()))
    (loop for h from (1- (length lengths)) downto 1
          for length = (nth h lengths)
          for reach = (reduce #'+ lengths :end h)
          do (let ((before (make-complex-matrix bins bins)))
               (dotimes (r length)
                 (let* ((class (loop for i from r below bins by length collect i))
                        (columns (class-columns target above class reach room)))
                   (unless columns (return-from dividing-angles nil))
                   (loop for j in class for v across columns
                         do (dotimes (i bins) (setf (aref before i j) (svref v i))))))
               (push (matrix* (adjoint above) before) loops)
               (setf above before)))
    (push (matrix* (adjoint above) target) loops)
    (let ((phases (make-array bins :initial-element #C(1d0 0d0))) (angles '()))
      (loop for network in loops for length in lengths
            do (let ((turned (copy-matrix network)))
                 (dotimes (i bins)
                   (dotimes (j bins) (setf (aref turned i j) (flushed (* (aref turned i j) (svref phases j))))))
                 (multiple-value-bind (own left) (one-loop-angles turned length)
                   (setf angles (append angles own) phases left))))
      (values (map 'parts (lambda (x) (coerce x 'double-float)) angles) phases))))

(defun dividing-p (lengths)
  "True when each of LENGTHS divides the next."
  (loop for (a b) on lengths always (or (null b) (zerop (mod b a)))))

(defun turned-round (target)
  "J U+ J for the unitary U, TARGET, and J the reversal of the bins."
  (let* ((n (array-dimension target 0)) (result (make-complex-matrix n n)))
    (dotimes (i n result)
      (dotimes (j n)
        (setf (aref result i j) (conjugate (aref target (- n j 1) (- n i 1))))))))

(defun exact-angles (target lengths &optional (room 1d-7))
  "The angles at which loops of LENGTHS make TARGET, by DIVIDING-ANGLES on the row
or on the row turned round; NIL when neither divides or there is no ROOM."
  (cond ((dividing-p lengths) (values (dividing-angles target lengths room)))
        ((dividing-p (reverse lengths))
         (multiple-value-bind (angles phases) (dividing-angles (turned-round target) (reverse lengths) room)
           (when angles
             ;; The switches of the row turned round are these backwards, each the
             ;; inverse of its own with its bins exchanged: THETA and -PHI.  The
             ;; phases on its outputs are now on the inputs, and go through.
             (let* ((bins (length phases)) (switches (switches-of lengths bins)) (turned (make-parts (length angles))))
               (flet ((input-phase (bin) (- (phase (svref phases (- bins bin 1))))))
                 (loop for (a . b) across switches
                       for to from 0 by 2
                       for k = (- (length angles) to 2)
                       do (setf (aref turned to) (aref angles k)
                                (aref turned (1+ to)) (+ (- (aref angles (1+ k))) (input-phase a) (- (input-phase b))))))
               turned))))))

;;; Refining

(defun phase-free-residual (switches angles target)
  "MADE less TARGET with its best phases, row by row in real and imaginary parts, a
vector; its squared length; and TARGET with those phases."
  (let* ((bins (array-dimension target 0)) (made (switched switches angles bins))
         (phases (closest-phases made target)) (fitted (make-complex-matrix bins bins))
         (r (make-parts (* 2 bins bins))) (cost 0d0) (k -1))
    (declare (type parts r) (type double-float cost) (type fixnum k))
    (dotimes (i bins)
      (dotimes (j bins)
        (let* ((u (flushed (* (svref phases i) (aref target i j)))) (z (flushed (- (aref made i j) u))))
          (setf (aref fitted i j) u
                (aref r (incf k)) (realpart z)
                (aref r (incf k)) (imagpart z))
          (incf cost (squared-size z)))))
    (values r cost fitted)))

(defun residual-derivatives (switches angles fitted)
  "The derivatives of PHASE-FREE-RESIDUAL by each of ANGLES, one after another in a
vector, without their parts along the phases of FITTED's rows."
  (let* ((bins (array-dimension fitted 0)) (count (length switches)) (size (* 2 bins bins))
         (jacobian (make-parts (* size (length angles))))
         ;; the rows of a switch's two bins behind it, and the columns of what follows
         (rows (make-array count))
         (after (identity-matrix bins)) (before (identity-matrix bins)))
    (flet ((entries (k)
             (values (quiet (cos (aref angles (* 2 k)))) (quiet (sin (aref angles (* 2 k))))
                     (phase-factor (aref angles (1+ (* 2 k))))))
           (row (m i) (let ((v (make-array bins))) (dotimes (j bins v) (setf (svref v j) (aref m i j))))))
      (dotimes (k count)
        (destructuring-bind (a . b) (svref switches k)
          (setf (svref rows k) (cons (row before a) (row before b)))
          (multiple-value-bind (c s e) (entries k)
            (let ((z (* s e)))
              (dotimes (j bins)
                (let ((x (aref before a j)) (y (aref before b j)))
                  (setf (aref before a j) (flushed (- (* c x) (* (conjugate z) y)))
                        (aref before b j) (flushed (+ (* z x) (* c y))))))))))
      (loop for k from (1- count) downto 0
            do (destructuring-bind (a . b) (svref switches k)
                 (multiple-value-bind (c s e) (entries k)
                   (destructuring-bind (row-a . row-b) (svref rows k)
                     (flet ((fill-in (column aa ab ba bb)
                              ;; AFTER's two columns times [[AA, AB], [BA, BB]] times the two rows
                              (let ((x (make-array bins)) (y (make-array bins)) (at (* column size)))
                                (declare (type fixnum at))
                                (dotimes (j bins)
                                  (setf (svref x j) (flushed (+ (* aa (svref row-a j)) (* ab (svref row-b j))))
                                        (svref y j) (flushed (+ (* ba (svref row-a j)) (* bb (svref row-b j))))))
                                (dotimes (i bins)
                                  (let ((p (aref after i a)) (q (aref after i b)) (along 0d0) (start at))
                                    (declare (type double-float along) (type fixnum start))
                                    (dotimes (j bins)
                                      (let ((d (flushed (+ (* p (svref x j)) (* q (svref y j))))))
                                        (setf (aref jacobian at) (realpart d) (aref jacobian (1+ at)) (imagpart d))
                                        (incf at 2)
                                        ;; the part along i times the row of FITTED
                                        (incf along (imagpart (* (conjugate (aref fitted i j)) d)))))
                                    (setf along (quiet along))
                                    (dotimes (j bins)
                                      (let* ((u (aref fitted i j))
                                             (d (flushed (complex (+ (aref jacobian start) (* along (imagpart u)))
                                                                  (- (aref jacobian (1+ start)) (* along (realpart u)))))))
                                        (setf (aref jacobian start) (realpart d) (aref jacobian (1+ start)) (imagpart d))
                                        (incf start 2))))))))
                       (let ((ie (* #C(0d0 1d0) e)))
                         (fill-in (* 2 k) (- s) (- (* c (conjugate e))) (* c e) (- s))
                         (fill-in (1+ (* 2 k)) 0d0 (- (* s (conjugate ie))) (* s ie) 0d0))))
                   ;; AFTER takes the switch in on its right
                   (let ((z (* s e)))
                     (dotimes (i bins)
                       (let ((p (aref after i a)) (q (aref after i b)))
                         (setf (aref after i a) (flushed (+ (* c p) (* z q)))
                               (aref after i b) (flushed (- (* c q) (* (conjugate z) p)))))))))))
    jacobian))

(defun refined-angles (switches angles target iterations)
  "ANGLES after at most ITERATIONS Levenberg-Marquardt steps toward TARGET, and
the squared length of the residual they leave."
  (let ((count (length angles)) (damping 1d-3))
    (multiple-value-bind (r cost fitted) (phase-free-residual switches angles target)
      (loop repeat iterations
            until (< cost 1d-28)
            do (multiple-value-bind (jtj jtr) (normal-equations (residual-derivatives switches angles fitted) r)
                 (loop repeat 10
                       do (let ((damped (make-array (list count count) :element-type 'double-float)))
                            (dotimes (i (array-total-size damped))
                              (setf (row-major-aref damped i) (row-major-aref jtj i)))
                            (dotimes (a count)
                              (incf (aref damped a a) (* damping (+ (aref jtj a a) 1d-6))))
                            (let ((step (solve-real damped jtr)))
                              (when step
                                (let ((trial (map 'parts #'+ angles step)))
                                  (multiple-value-bind (r2 cost2 fitted2) (phase-free-residual switches trial target)
                                    (when (< cost2 cost)
                                      (setf angles trial r r2 fitted fitted2 damping (max 1d-15 (/ damping 10)))
                                      ;; a gain that small is the end of it
                                      (when (> cost2 (* cost (- 1 1d-6)))
                                        (return-from refined-angles (values angles cost2)))
                                      (setf cost cost2)
                                      (return))))))
                            (setf damping (* damping 10)))
                       finally (return-from refined-angles (values angles cost)))))
      (values angles cost))))

(defconstant +turn+ #.(* 2 (coerce pi 'double-float))
  "A full turn, in radians.")

(defun within-a-turn (angles)
  "ANGLES, a vector, each less its whole turns, from 0 up to a turn."
  (map 'parts (lambda (x) (mod x +turn+)) angles))

(defconstant +search-seed+ 280800
  "The seed of the random stream that gives a search its starts, always the same.")

(defun best-angles (target lengths iterations starts)
  "Angles at which the switches of loops of LENGTHS come close to TARGET: the exact
ones, refined, or the best of STARTS searches; and the distance they leave."
  (let* ((bins (array-dimension target 0)) (switches (switches-of lengths bins)) (target (copy-matrix target)))
    (dotimes (k (array-total-size target)) (setf (row-major-aref target k) (flushed (row-major-aref target k))))
    (flet ((distance (angles) (network-distance (switched switches angles bins) target)))
      (let ((exact (loop with best = nil and nearest = 1d-12
                         for room in '(1d-7 1d-10 1d-13)
                         for angles = (exact-angles target lengths room)
                         for left = (and angles (distance angles))
                         when (and left (or (null best) (< left nearest)))
                           do (setf best angles nearest left)
                         until (and left (< left 1d-12))
                         finally (return best))))
        (when exact
          (setf exact (within-a-turn (refined-angles switches exact target iterations)))
          (let ((distance (distance exact)))
            (when (< distance 1d-6) (return-from best-angles (values exact distance)))))
        (let* ((stream (make-random-stream +search-seed+)) (best (or exact (make-parts (* 2 (length switches))))) (nearest (distance best)))
          (loop repeat starts
                until (< nearest 1d-10)
                do (let ((angles (make-parts (* 2 (length switches)))))
                     (dotimes (i (length angles)) (setf (aref angles i) (* +turn+ (stream-uniform stream))))
                     (setf angles (within-a-turn (refined-angles switches angles target iterations)))
                     (let ((distance (distance angles)))
                       (when (< distance nearest) (setf best angles nearest distance)))))
          (values best nearest))))))

(defun check-row (operator lengths bins)
  "Signal ARGUMENT-ERROR unless LENGTHS are the lengths of loops for BINS bins."
  (unless (and lengths (proper-list-p lengths) (every (lambda (l) (typep l `(integer 1 ,(1- bins)))) lengths))
    (argument-fail operator 'lengths lengths
                   (format nil "a list of one or more loop lengths, integers from 1 below ~D" bins))))

(defun check-effort (operator iterations starts)
  "Signal ARGUMENT-ERROR unless ITERATIONS and STARTS are numbers of steps and of
searches."
  (unless (typep iterations '(integer 0 10000))
    (argument-fail operator 'iterations iterations "an integer from 0 to 10000"))
  (unless (typep starts '(integer 0 10000))
    (argument-fail operator 'starts starts "an integer from 0 to 10000")))

(defun time-bin-settings (unitary lengths &key (iterations 100) (starts 10))
  "Settings at which a row of emptied delay loops of LENGTHS, a list in the order
light meets them, makes of its bins the network UNITARY, a unitary complex matrix
with a row for each bin: a list with the settings of each loop, as
MAKE-DELAY-LOOP takes them; and how far the loops are from UNITARY then: the
Frobenius distance, with the best phase on each output, which no detector sees,
over the norm of UNITARY.

When each length divides the next, or each the one before, and the loops can make
UNITARY, the settings are found exactly, and refined by at most ITERATIONS
Levenberg-Marquardt steps, 100 by default, against rounding.  Otherwise they are
searched for by such steps, from STARTS random starts, 10 by default and the same
in every call: the best are returned, with no promise that there are no better
ones.  Loops shorter than the bins less one in total can't make every network, so
look at the distance."
  (unless (and (complex-matrix-p unitary) (= (array-dimension unitary 0) (array-dimension unitary 1))
               (> (array-dimension unitary 0) 1))
    (argument-fail 'time-bin-settings 'unitary unitary "a square complex matrix of 2 rows or more"))
  (ensure-unitary unitary :operator 'time-bin-settings)
  (let ((bins (array-dimension unitary 0)))
    (check-row 'time-bin-settings lengths bins)
    (check-effort 'time-bin-settings iterations starts)
    (multiple-value-bind (angles distance) (best-angles unitary lengths iterations starts)
      (values (loop with k = 0
                    for length in lengths
                    collect (loop repeat (- bins length)
                                  collect (list (aref angles k) (aref angles (1+ k)))
                                  do (incf k 2)))
              distance))))

(defun time-bin-machine-phases (machine)
  "The settings of the switches of the time-bin machine MACHINE as a fresh vector:
THETA and PHI of every setting of every loop, in the order of the stages and, in
each loop, of the bins."
  (check-machine 'time-bin-machine-phases machine)
  (coerce (loop for stage in (time-bin-machine-stages machine)
                when (delay-loop-p stage)
                  append (loop for setting in (delay-loop-settings stage) append setting))
          'simple-vector))

(defun time-bin-machine-at (machine phases)
  "The time-bin machine MACHINE with its switches set to PHASES, a sequence of
angles from -1000 to 1000 in the order of TIME-BIN-MACHINE-PHASES."
  (check-machine 'time-bin-machine-at machine)
  (let ((count (length (time-bin-machine-phases machine))) (at 0))
    (unless (and (or (vectorp phases) (proper-list-p phases)) (= (length phases) count) (every #'angle-p phases))
      (argument-fail 'time-bin-machine-at 'phases phases
                     (format nil "a sequence of ~D angles from -1000 to 1000" count)))
    (let ((phases (map 'vector (lambda (x) (coerce x 'double-float)) phases)))
      (flet ((set-loop (loop)
               (%make-delay-loop :length (delay-loop-length loop) :rail (delay-loop-rail loop)
                                 :ends (delay-loop-ends loop) :phase (delay-loop-phase loop)
                                 :switch-transmission (delay-loop-switch-transmission loop)
                                 :trip-transmission (delay-loop-trip-transmission loop)
                                 :settings (loop repeat (length (delay-loop-settings loop))
                                                 collect (list (aref phases at) (aref phases (1+ at)))
                                                 do (incf at 2)))))
        (%make-time-bin-machine
         :name (time-bin-machine-name machine) :bins (time-bin-machine-bins machine)
         :rails (time-bin-machine-rails machine) :transmission (time-bin-machine-transmission machine)
         :sources (time-bin-machine-sources machine)
         :stages (loop for stage in (time-bin-machine-stages machine)
                       collect (if (delay-loop-p stage) (set-loop stage) stage)))))))

(defun programmable-p (machine)
  "True when TIME-BIN-SETTINGS is for machines like MACHINE: one rail, and nothing
on it but one or more emptied loops."
  (and (= 1 (time-bin-machine-rails machine))
       (time-bin-machine-stages machine)
       (every (lambda (stage) (and (delay-loop-p stage) (eq (delay-loop-ends stage) :emptied)))
              (time-bin-machine-stages machine))))

(defun program-time-bins (machine unitary &key (iterations 100) (starts 10))
  "The time-bin machine MACHINE, which has one rail and on it nothing but emptied
loops, set to make UNITARY of its bins, as far as its loops can; and how far they
are from it, as TIME-BIN-SETTINGS says, which also takes ITERATIONS and STARTS.
The phases of the loops' trips are made up for.  The settings and the distance
are those without loss: loss that differs from path to path changes the network
further."
  (check-machine 'program-time-bins machine)
  (unless (programmable-p machine)
    (argument-fail 'program-time-bins 'machine machine "a machine of one rail with nothing but emptied loops"))
  (let ((bins (time-bin-machine-bins machine)) (stages (time-bin-machine-stages machine)))
    (unless (and (complex-matrix-p unitary) (equal (array-dimensions unitary) (list bins bins)))
      (argument-fail 'program-time-bins 'unitary unitary (format nil "a ~D x ~:*~D complex matrix" bins)))
    (ensure-unitary unitary :operator 'program-time-bins)
    (check-effort 'program-time-bins iterations starts)
    (multiple-value-bind (angles distance)
        (best-angles unitary (mapcar #'delay-loop-length stages) iterations starts)
      ;; TURNED holds how far each bin's light is turned against the settings'
      (let ((turned (make-array bins :initial-element 0d0)) (k 1))
        (dolist (stage stages)
          (dotimes (b bins)
            (let ((a (- b (delay-loop-length stage))))
              (unless (minusp a)
                (setf (aref angles k) (+ (aref angles k) (- (svref turned b) (svref turned a))))
                (incf k 2))
              (incf (svref turned b) (delay-loop-phase stage))))))
      (values (time-bin-machine-at machine (within-a-turn angles)) distance))))

;;; ------------------------------------------------------------------
;;; Light described bin by bin
;;;
;;; Squeezing by r at the phase phi and then a displacement by beta make of the
;;; vacuum the state proportional to exp(A a+^2 / 2 + B a+) |0>, A = e^(i phi)
;;; tanh r and B = beta - A conj(beta), since the operator (a - beta) - A (a+ -
;;; conj beta) sends it to 0 (the conventions are the Gaussian layer's).  So its
;;; amplitudes follow sqrt(n + 1) c_(n+1) = B c_n + A sqrt(n) c_(n-1).  Taking
;;; one photon away is the lowering operator, c_n <- sqrt(n + 1) c_(n+1), which a
;;; mirror that reflects next to nothing and a detector that sees one photon
;;; behind it do in the limit (M. Dakna, T. Anhut, T. Opatrny, L. Knoll and D.-G.
;;; Welsch, "Generating Schroedinger-cat-like states by means of conditional
;;; measurements on a beam splitter", Phys. Rev. A 55, 3184, 1997).
;;;
;;; Such light has no largest number of photons, so it is cut.  The state that is
;;; left overlaps with the whole one by the share F of the weight that is kept,
;;; and no measurement tells the two apart better than their trace distance,
;;; sqrt(1 - F): so much at most may any set of outcomes gain or lose.
;;;   The same holds each time that something is left out later, and what comes
;;; after can only bring two states nearer, so the distances add up at most.  The
;;; sampler may therefore leave out, at each of S switches, the smallest amplitudes
;;; that weigh (1 - F) / S^2 together: S distances of sqrt(1 - F) / S.  That keeps
;;; the states of bright light small, and twice sqrt(1 - F) bounds it all.

(defconstant +longest-expansion+ 4000
  "The photons up to which a bin's amplitudes are worked out before they are cut.")

(defstruct (bin-light (:constructor %make-bin-light) (:copier nil))
  "Light that is a product over a machine's modes, and pure in each.  See
MAKE-BIN-LIGHT."
  (descriptions '() :type list :read-only t)
  (amplitudes '() :type list :read-only t)
  (cut 0d0 :type double-float :read-only t)
  (error-bound 0d0 :type double-float :read-only t))

(setf (documentation 'bin-light-p 'function) "True when the argument is light described bin by bin."
      (documentation 'bin-light-descriptions 'function) "The entries of the light, a list with one for each mode: a number of photons, or a property list with every figure, as MAKE-BIN-LIGHT takes them."
      (documentation 'bin-light-amplitudes 'function) "The amplitudes of the light as it was cut, a list with a vector for each mode: entry n is for n photons."
      (documentation 'bin-light-cut 'function) "The largest weight that was to be left out of each mode's light."
      (documentation 'bin-light-error-bound 'function) "The most by which what is left out, here and later at the switches, can change the probability of any set of outcomes.")

(defmethod print-object ((light bin-light) stream)
  (print-unreadable-object (light stream :type t :identity t)
    (format stream "~D mode~:P, at most ~D photon~:P in one" (length (bin-light-amplitudes light))
            (loop for a in (bin-light-amplitudes light) maximize (1- (length a))))))

(defun squared-size (z)
  "The squared modulus of Z, 0 for one below 1e-300."
  (let ((size (abs z))) (if (< size 1d-150) 0d0 (* size size))))

(defun expansion (squeezing phase displacement subtracted)
  "The amplitudes for 0, 1, ... photons of the vacuum squeezed and displaced, with
SUBTRACTED photons taken away, a vector, not normalised; they are worked out
until what is left out is below 1e-18 of the weight, or to
+LONGEST-EXPANSION+."
  (let* ((a (* (tanh squeezing) (phase-factor phase)))
         (b (- displacement (* a (conjugate displacement))))
         (terms (list #C(1d0 0d0)))
         (weight 1d0))
    ;; once each pair of terms is below 1e-24 of the weight, so is the rest
    ;; together below 1e-18, for the squeezing allowed
    (loop with before = 0d0 and last = #C(1d0 0d0)
          for n from 0 below +longest-expansion+
          for next = (flushed (/ (+ (* b last) (* a (sqrt (coerce n 'double-float)) before)) (sqrt (coerce (1+ n) 'double-float))))
          do (push next terms)
             (incf weight (squared-size next))
             (shiftf before last next)
          until (and (> n (+ 8 (* 4 subtracted) (* 4 (abs b) (abs b))))
                     (< (* (expt (1+ n) subtracted) (+ (squared-size before) (squared-size last))) (* 1d-24 weight))))
    (let ((amplitudes (coerce (nreverse terms) 'simple-vector)))
      (loop repeat subtracted
            do (setf amplitudes (coerce (loop for n from 1 below (length amplitudes)
                                              collect (* (sqrt (coerce n 'double-float)) (svref amplitudes n)))
                                        'simple-vector)))
      amplitudes)))

(defun cut-amplitudes (amplitudes cut)
  "The vector AMPLITUDES up to the fewest photons that leave out at most the
share CUT of its weight, normalised; and the share left out.  NIL when the vector
is dark."
  (let* ((sizes (map 'vector #'squared-size amplitudes))
         (whole (reduce #'+ sizes))
         (left 0d0)
         (last (1- (length amplitudes))))
    (when (plusp whole)
      (loop while (<= (+ left (svref sizes last)) (* cut whole))
            do (incf left (svref sizes last)) (decf last))
      (let ((scale (/ (sqrt (- whole left)))))
        (values (map 'simple-vector (lambda (z) (flushed (* scale z))) (subseq amplitudes 0 (1+ last)))
                (/ left whole))))))

(defun bin-amplitudes (description cut)
  "The canonical form of DESCRIPTION, one mode's light as MAKE-BIN-LIGHT takes it,
its amplitudes cut by CUT, and the weight left out."
  (flet ((fail (expected) (argument-fail 'make-bin-light 'descriptions description expected))
         (amplitude (z)
           (complex (coerce (realpart z) 'double-float) (coerce (imagpart z) 'double-float)))
         (amplitude-p (z)
           (and (numberp z) (<= -1000 (realpart z) 1000) (<= -1000 (imagpart z) 1000))))
    (cond ((typep description '(integer 0 1000))
           (values description
                   (let ((v (make-array (1+ description) :initial-element #C(0d0 0d0))))
                     (setf (svref v description) #C(1d0 0d0))
                     v)
                   0d0))
          ((and (proper-list-p description) (= (length description) 2) (eq (first description) :amplitudes)
                (proper-list-p (second description)) (<= 1 (length (second description)) 1001)
                (every #'amplitude-p (second description)))
           (let ((given (mapcar #'amplitude (second description))))
             (multiple-value-bind (amplitudes left) (cut-amplitudes (coerce given 'simple-vector) cut)
               (unless amplitudes (fail "amplitudes that aren't all 0"))
               (values (list :amplitudes given) amplitudes left))))
          ((and (consp description) (proper-list-p description) (evenp (length description))
                (loop for key in description by #'cddr
                      always (member key '(:squeezing :phase :displacement :subtracted))))
           (destructuring-bind (&key (squeezing 0) (phase 0) (displacement 0) (subtracted 0)) description
             (unless (and (realp squeezing) (<= -2 squeezing 2))
               (fail "a :SQUEEZING from -2 to 2"))
             (unless (angle-p phase)
               (fail "a :PHASE from -1000 to 1000"))
             (unless (and (amplitude-p displacement) (<= (abs displacement) 5))
               (fail "a :DISPLACEMENT of modulus at most 5"))
             (unless (typep subtracted '(integer 0 20))
               (fail "a :SUBTRACTED number of photons from 0 to 20"))
             (when (and (plusp subtracted) (< (abs squeezing) 1/1000000) (< (abs displacement) 1/1000000))
               (fail "light to take photons from: a squeezing or a displacement of at least 1e-6"))
             (let ((squeezing (if (< (abs squeezing) 1d-30) 0d0 (coerce squeezing 'double-float)))
                   (phase (coerce phase 'double-float))
                   (displacement (flushed (amplitude displacement))))
               (multiple-value-bind (amplitudes left)
                   (cut-amplitudes (expansion squeezing phase displacement subtracted) cut)
                 (values (list :squeezing squeezing :phase phase :displacement displacement :subtracted subtracted)
                         amplitudes left)))))
          (t (fail "a number of photons, or a property list of :SQUEEZING, :PHASE, :DISPLACEMENT and :SUBTRACTED, or of :AMPLITUDES")))))

(defun make-bin-light (descriptions &key (cut 1/10000000000))
  "Light described bin by bin: DESCRIPTIONS is a list with an entry for each mode
of a machine, whose light is independent of the others' and pure.  An entry is

- an integer, for so many photons;
- a property list of any of :SQUEEZING (from -2 to 2) and :PHASE, of the vacuum,
  :DISPLACEMENT (a number of modulus at most 5) after it, and :SUBTRACTED, the
  number of photons (from 0 to 20) then taken away by the lowering operator, with
  the conventions of SQUEEZE and DISPLACE; or
- (:AMPLITUDES LIST), the amplitudes for 0, 1, ... photons, normalised here.

Light that has no largest number of photons is cut: a mode keeps the fewest that
leave out at most CUT of its weight, a real from 0 to 1/100, 1e-10 by default.
TIME-BIN-SAMPLES leaves out a little more on the way, and BIN-LIGHT-ERROR-BOUND
says how much all of it can matter.  With a CUT of 0 only what rounds to nothing
is left out."
  (unless (and (proper-list-p descriptions) descriptions)
    (argument-fail 'make-bin-light 'descriptions descriptions "a list with an entry for each mode"))
  (unless (and (realp cut) (<= 0 cut 1/100))
    (argument-fail 'make-bin-light 'cut cut "a real from 0 to 1/100"))
  (let ((cut (if (< cut 1d-30) 0d0 (coerce cut 'double-float))) (out 0d0))
    ;; OUT is 1 less the product of what the modes keep, without the cancellation
    (loop for description in descriptions
          for (own amplitudes left) = (multiple-value-list (bin-amplitudes description cut))
          collect own into canonical
          collect amplitudes into all
          do (setf out (+ out (* left (- 1 out))))
          finally (return (%make-bin-light :descriptions canonical :amplitudes all :cut cut :error-bound (* 2 (sqrt out)))))))

(defun check-bin-light (operator light)
  "Signal ARGUMENT-ERROR unless LIGHT is light described bin by bin."
  (unless (bin-light-p light)
    (argument-fail operator 'light light "light described bin by bin (MAKE-BIN-LIGHT)")))

(defun bin-light-modes (light)
  "The number of modes that LIGHT, described bin by bin, is for."
  (check-bin-light 'bin-light-modes light)
  (length (bin-light-amplitudes light)))

;;; ------------------------------------------------------------------
;;; Sampling as the light goes through
;;;
;;; What has left a loop meets nothing any more, and neither does lost light.  A
;;; detector's reading of either commutes with everything that comes later, so it
;;; can be drawn at once, and forgotten: the counts keep exactly the law they
;;; have when all detectors are read at the end.  Light that is a product over
;;; the modes and pure in each stays pure, given what was drawn, so what has to
;;; be kept is one pure state of the light on its way: the bins inside the loops
;;; and the one at the switches.  With n photons in F of them it has C(n + F - 1,
;;; n) amplitudes when the number is certain, and at most C(n + F, n), however
;;; many bins have passed.  (The idea is not new.  S. Novak et al., "Boundaries
;;; for quantum advantage with single photons and loop-based time-bin
;;; interferometers", Quantum 9, 1915, 2025, sample such machines in this way.)
;;;
;;; A state is a list of amplitudes by photon numbers.  The numbers of all the
;;; places are packed into one integer, WIDTH bits a place.  The integers of a
;;; state all differ, and their order is that in which they were made, so that
;;; nothing depends on how a hash table is walked.
;;;
;;; A switch on two places keeps the sum T of their photons, so the amplitudes
;;; fall into groups of T + 1 that differ only there, each multiplied by one
;;; (T + 1) x (T + 1) matrix.  With a+ and b+ the creation operators of the
;;; switch's inputs, |n, m> = (sqrt(n) a+ |n - 1, m> + sqrt(m) b+ |n, m - 1>) / T
;;; for n + m = T, which gives that matrix from the one for T - 1.  Its terms are
;;; not alternating binomial sums, which lose digits from about 40 photons on.

(defvar *amplitude-limit* 1000000
  "The most amplitudes a state of the light inside a time-bin machine may have
while TIME-BIN-SAMPLES follows it; past it the function signals
PHOTON-LIMIT-EXCEEDED.  An integer from 1 to 100000000.  Each switch passes
over all of them, so a state of this size takes about a second at each.")

(defconstant +negligible-weight+ 1d-30
  "The squared size below which an amplitude of a normalised state is left out
whatever the light.  A state of N amplitudes then moves by at most sqrt(N) times
1e-15 at a switch, less than rounding moves it.")

(defstruct (state (:copier nil))
  "The light on its way: the first COUNT of KEYS, photon numbers packed into
integers, and the parts RE and IM of their amplitudes."
  (keys #() :type simple-vector)
  (re #.(make-array 0 :element-type 'double-float) :type parts)
  (im #.(make-array 0 :element-type 'double-float) :type parts)
  (count 0 :type (unsigned-byte 32)))

(defun light-state (amplitudes)
  "The state of one place with AMPLITUDES, a sequence of numbers, for 0, 1, ...
photons."
  (let* ((present (loop for z across (coerce amplitudes 'simple-vector)
                        for n from 0
                        unless (zerop z) collect (cons n z)))
         (count (length present)))
    (make-state :keys (map 'simple-vector #'car present) :count count
                :re (map 'parts (lambda (e) (quiet (coerce (realpart (cdr e)) 'double-float))) present)
                :im (map 'parts (lambda (e) (quiet (coerce (imagpart (cdr e)) 'double-float))) present))))

(defun fitting-photons (places)
  "The most photons of which every state over PLACES places has at most
*AMPLITUDE-LIMIT* amplitudes: the largest n with C(n + PLACES, n) at most that."
  (loop with ways = 1
        for n from 0
        do (setf ways (/ (* ways (+ n 1 places)) (1+ n)))
        until (> ways *amplitude-limit*)
        finally (return n)))

(defun photons-that-fit (machine)
  "The photons up to which every input stays within *AMPLITUDE-LIMIT* while it goes
through MACHINE."
  (multiple-value-bind (gates all share) (unrolled machine)
    (declare (ignore all share))
    (fitting-photons (nth-value 1 (schedule gates (modes machine))))))

(defun most-photons-in (state width)
  "The most photons that any amplitude of STATE is for."
  (loop for i below (state-count state)
        maximize (loop for key = (svref (state-keys state) i) then (ash key (- width))
                       until (zerop key) sum (ldb (byte width 0) key))))

(defun check-amplitudes (operator count places width &rest states)
  "Signal PHOTON-LIMIT-EXCEEDED from OPERATOR when the COUNT amplitudes that
STATES together grow to are past *AMPLITUDE-LIMIT*: their photons are then more
than those of which every state over PLACES would fit."
  (when (> count *amplitude-limit*)
    (error 'photon-limit-exceeded :operator operator :limit (fitting-photons places)
                                  :photons (loop for state in states sum (most-photons-in state width)))))

(defun joined-state (operator state light shift width places)
  "STATE and the state LIGHT of one more of the PLACES, whose numbers start at bit
SHIFT."
  (let* ((n (state-count state)) (m (state-count light)) (count (* n m)))
    (check-amplitudes operator count places width state light)
    (let ((keys (make-array count)) (re (make-parts count)) (im (make-parts count)) (i -1))
      (declare (type fixnum i) (type parts re im))
      (dotimes (b m)
        (let ((key (ash (svref (state-keys light) b) shift))
              (x (aref (state-re light) b)) (y (aref (state-im light) b)))
          (declare (type double-float x y))
          (dotimes (a n)
            (let ((p (aref (state-re state) a)) (q (aref (state-im state) a)))
              (declare (type double-float p q))
              (incf i)
              (setf (svref keys i) (+ key (svref (state-keys state) a))
                    (aref re i) (quiet (- (* x p) (* y q)))
                    (aref im i) (quiet (+ (* x q) (* y p))))))))
      (make-state :keys keys :re re :im im :count count))))

(defun fuller-split (gate total less)
  "How GATE, a :SPLIT, sends TOTAL photons on: the parts of a matrix, column by
column, whose entry [k, n] is the amplitude for k photons in A behind it when n
of them were in A before.  LESS is a list of the parts for one photon fewer."
  (let* ((size (1+ total)) (re (make-parts (* size size))) (im (make-parts (* size size))))
    (declare (type (integer 1 100000) size) (type parts re im))
    (if (zerop total)
        (setf (aref re 0) 1d0)
        (destructuring-bind (less-re less-im) less
          (declare (type parts less-re less-im))
          (flet ((add (column source root z-a z-b)
                   ;; one more photon, ROOT (Z-A a+ + Z-B b+), on the column SOURCE of LESS
                   (declare (type (integer 0 100000) column source) (type double-float root))
                   (let ((a-re (realpart z-a)) (a-im (imagpart z-a)) (b-re (realpart z-b)) (b-im (imagpart z-b))
                         (to (* column size)) (from (* source total)))
                     (declare (type double-float a-re a-im b-re b-im) (type fixnum to from))
                     (dotimes (k total)
                       (let* ((x (aref less-re (+ from k))) (y (aref less-im (+ from k)))
                              (up (* root (sqrt (coerce (1+ k) 'double-float))))
                              (stay (* root (sqrt (coerce (- total k) 'double-float)))))
                         (declare (type double-float x y up stay))
                         (incf (aref re (+ to k 1)) (* up (- (* a-re x) (* a-im y))))
                         (incf (aref im (+ to k 1)) (* up (+ (* a-re y) (* a-im x))))
                         (incf (aref re (+ to k)) (* stay (- (* b-re x) (* b-im y))))
                         (incf (aref im (+ to k)) (* stay (+ (* b-re y) (* b-im x)))))))))
            (loop for n from 0 to total
                  for m = (- total n)
                  do (when (plusp n)
                       (add n (1- n) (/ (sqrt (coerce n 'double-float)) total) (gate-aa gate) (gate-ba gate)))
                     (when (plusp m)
                       (add n n (/ (sqrt (coerce m 'double-float)) total) (gate-ab gate) (gate-bb gate)))))
          ;; entries that no amplitude could make count
          (dotimes (i (* size size))
            (when (< (abs (aref re i)) 1d-60) (setf (aref re i) 0d0))
            (when (< (abs (aref im i)) 1d-60) (setf (aref im i) 0d0)))))
    (list re im)))

(defun split-state (operator state gate shift-a shift-b width places spare)
  "STATE behind GATE, a :SPLIT, on the two of its PLACES whose numbers start at
the bits SHIFT-A and SHIFT-B, less its smallest amplitudes, of the weight SPARE
at most."
  (let* ((count (state-count state)) (keys (state-keys state)) (re (state-re state)) (im (state-im state))
         (groups (make-hash-table))     ; from a key with all T photons in A to its place in TOTALS
         (bases (make-array count)) (totals (make-array count)) (starts (make-array count))
         (of (make-array count)) (in-a (make-array count))
         (made 0) (size 0) (most 0))
    (declare (type parts re im) (type fixnum made size most))
    ;; the groups, each with room for its T + 1 amplitudes
    (dotimes (i count)
      (let* ((key (svref keys i))
             (n (ldb (byte width shift-a) key))
             (m (ldb (byte width shift-b) key))
             (rest (- key (ash n shift-a) (ash m shift-b)))
             (total (+ n m))
             (group (+ rest (ash total shift-a)))
             (known (gethash group groups)))
        (declare (type fixnum n m total))
        (unless known
          (setf known made
                (gethash group groups) made
                (svref bases made) rest (svref totals made) total (svref starts made) size)
          (incf made)
          (incf size (1+ total))
          (setf most (max most total)))
        (setf (svref of i) known (svref in-a i) n)))
    (check-amplitudes operator size places width state)
    (let ((from-re (make-parts size)) (from-im (make-parts size))
          (matrices (make-array (1+ most)))
          (new-keys (make-array size)) (new-re (make-parts size)) (new-im (make-parts size)) (new 0)
          (least (max +negligible-weight+ (/ spare size))))
      (declare (type parts from-re from-im new-re new-im) (type fixnum new) (type double-float least))
      (loop for total from 0 to most
            for matrix = (fuller-split gate total nil) then (fuller-split gate total matrix)
            do (setf (svref matrices total) matrix))
      (dotimes (i count)
        (let ((at (+ (the fixnum (svref starts (svref of i))) (the fixnum (svref in-a i)))))
          (setf (aref from-re at) (aref re i) (aref from-im at) (aref im i))))
      (dotimes (g made)
        (let* ((total (svref totals g)) (start (svref starts g)) (rest (svref bases g))
               (matrix (svref matrices total)) (m-re (first matrix)) (m-im (second matrix)) (side (1+ total)))
          (declare (type fixnum total start side) (type parts m-re m-im))
          (dotimes (k side)
            (let ((x 0d0) (y 0d0))
              (declare (type double-float x y))
              (loop for n of-type fixnum from 0 below side
                    for at of-type fixnum = k then (+ at side)
                    do (let ((p (aref from-re (+ start n))) (q (aref from-im (+ start n)))
                             (u (aref m-re at)) (v (aref m-im at)))
                         (incf x (- (* u p) (* v q)))
                         (incf y (+ (* u q) (* v p)))))
              (when (> (+ (* x x) (* y y)) least)
                (setf (svref new-keys new) (+ rest (ash k shift-a) (ash (- total k) shift-b))
                      (aref new-re new) (quiet x) (aref new-im new) (quiet y))
                (incf new))))))
      (make-state :keys new-keys :re new-re :im new-im :count new))))

(defun turned-state (state factor shift width)
  "STATE with the place at bit SHIFT turned by the phase of FACTOR, a complex
number of modulus 1."
  (let ((re (copy-seq (state-re state))) (im (copy-seq (state-im state))))
    (declare (type parts re im))
    (dotimes (i (state-count state))
      (let ((z (* (complex (aref re i) (aref im i)) (expt factor (ldb (byte width shift) (svref (state-keys state) i))))))
        (setf (aref re i) (quiet (realpart z)) (aref im i) (quiet (imagpart z)))))
    (make-state :keys (state-keys state) :re re :im im :count (state-count state))))

(defun most-at (state shift width)
  "The most photons STATE has in the place at bit SHIFT."
  (loop for i below (state-count state) maximize (ldb (byte width shift) (svref (state-keys state) i))))

(defun lost-share (n lost share)
  "The probability that LOST of N photons are lost when each is kept with
probability SHARE, or 0 when it is below 1e-100."
  (let ((ways 1) (kept (- n lost)) (gone (- 1 share)))
    (flet ((logarithm (x times) (cond ((zerop times) 0d0) ((zerop x) -1d6) (t (* times (log x))))))
      (loop for k from 0 below lost do (setf ways (/ (* ways (- n k)) (1+ k))))
      (let* ((powers (+ (logarithm share kept) (logarithm gone lost)))
             (whole (+ powers (loop for k from 0 below lost sum (log (/ (coerce (- n k) 'double-float) (1+ k)))))))
        (cond ((< whole -230) 0d0)
              ;; so many photons that a power would underflow, or WAYS overflow
              ((< powers -600) (exp whole))
              (t (* ways (expt share kept) (expt gone lost))))))))

(defstruct (choice (:copier nil))
  "A photon number to draw: the vector WEIGHTS of the probabilities of 0, 1, ...;
BRANCH, a function from a number to the state after it, normalised; and the MODE
whose detector reads it, or NIL when none does."
  (weights #() :type parts)
  (branch #'identity :type function)
  (mode nil))

(defun choice-at (state shift width chance left &optional mode)
  "The CHOICE at the place at bit SHIFT of STATE, for MODE.  CHANCE is a function
from the photons there and a number drawn, no larger, to the probability of the
second given the first, and LEFT one from the two to the photons that stay
there."
  (let* ((most (most-at state shift width))
         (chances (make-array (list (1+ most) (1+ most)) :initial-element 0d0))
         (weights (make-parts (1+ most)))
         (keys (state-keys state)) (re (state-re state)) (im (state-im state)))
    (declare (type parts weights re im))
    (dotimes (n (1+ most))
      (dotimes (k (1+ n)) (setf (aref chances n k) (coerce (funcall chance n k) 'double-float))))
    (dotimes (i (state-count state))
      (let ((n (ldb (byte width shift) (svref keys i)))
            (w (+ (* (aref re i) (aref re i)) (* (aref im i) (aref im i)))))
        (declare (type fixnum n) (type double-float w))
        (dotimes (k (1+ n))
          (let ((c (aref chances n k)))
            (declare (type double-float c))
            (when (> c 0d0) (incf (aref weights k) (* c w)))))))
    (make-choice :weights weights :mode mode
                 :branch (lambda (drawn) (branch-state state shift width chances (aref weights drawn) left drawn)))))

(defun branch-state (state shift width chances weight left drawn)
  "STATE after DRAWN was drawn, with the probability WEIGHT, at the place at bit
SHIFT: see CHOICE-AT, which makes CHANCES a table."
  (let* ((keys (state-keys state)) (re (state-re state)) (im (state-im state))
         (scale (/ (sqrt (max 1d-290 weight))))
         (count (loop for i below (state-count state)
                      count (let ((n (ldb (byte width shift) (svref keys i)))) (and (>= n drawn) (plusp (aref chances n drawn))))))
         (new-keys (make-array count)) (new-re (make-parts count)) (new-im (make-parts count)) (new 0))
    (declare (type fixnum drawn new) (type double-float scale) (type parts re im new-re new-im))
    (dotimes (i (state-count state))
      (let* ((key (svref keys i)) (n (ldb (byte width shift) key)))
        (declare (type fixnum n))
        (when (and (>= n drawn) (plusp (aref chances n drawn)))
          (let ((factor (* scale (sqrt (the double-float (aref chances n drawn))))))
            (declare (type double-float factor))
            (setf (svref new-keys new) (+ key (ash (- (funcall left n drawn) n) shift))
                  (aref new-re new) (quiet (* factor (aref re i)))
                  (aref new-im new) (quiet (* factor (aref im i))))
            (incf new)))))
    (make-state :keys new-keys :re new-re :im new-im :count new)))

(defun reading (state shift width mode)
  "The CHOICE of what the detector of MODE counts at the place at bit SHIFT of
STATE, where nothing is left then."
  (choice-at state shift width (lambda (n k) (if (= n k) 1 0)) (constantly 0) mode))

(defun losing (state share shift width)
  "The CHOICE of how many photons leave the place at bit SHIFT of STATE through a
loss that keeps each with probability SHARE."
  (choice-at state shift width (lambda (n k) (lost-share n k share)) #'-))

;;; The gates of a machine, with a place for each mode from its first gate to its
;;; last, are worked out once for all samples.

(defun schedule (gates modes)
  "GATES as a list of moves: (:ENTER PLACE MODE) before the first gate of one of
the first MODES modes, (:GATE GATE PLACE-A PLACE-B), and (:READ PLACE MODE) after
its last, MODE being NIL for a place that no detector reads.  A place is taken
again once it was read.  The second value is the number of places."
  (let ((last (make-hash-table)) (places (make-hash-table)) (free '()) (used 0) (moves '()))
    (flet ((modes-of (gate)
             (if (eq (gate-kind gate) :split) (list (gate-a gate) (gate-b gate)) (list (gate-a gate))))
           (enter (mode)
             (unless (gethash mode places)
               (let ((place (if free (pop free) (1- (incf used)))))
                 (setf (gethash mode places) place)
                 (when (< mode modes) (push (list :enter place mode) moves)))))
           (leave (mode)
             (let ((place (gethash mode places)))
               (push (list :read place (and (< mode modes) mode)) moves)
               (setf free (sort (cons place free) #'<)))))
      (loop for gate in gates for i from 0
            do (dolist (mode (modes-of gate)) (setf (gethash mode last) i)))
      (loop for gate in gates for i from 0
            do (let ((own (modes-of gate)))
                 (mapc #'enter own)
                 (push (list :gate gate (gethash (first own) places) (gethash (or (second own) (first own)) places)) moves)
                 (dolist (mode own) (when (= i (gethash mode last)) (leave mode)))))
      ;; the modes that meet nothing
      (dotimes (mode modes)
        (unless (gethash mode places) (enter mode) (leave mode))))
    (values (nreverse moves) used)))

(defun after-move (operator move state lights share width places spare)
  "What the MOVE of SCHEDULE, of its PLACES, makes of STATE: a state, or a CHOICE
when something is to be drawn.  LIGHTS is a vector of the states of the modes, or
NIL for the dark ones, SHARE what a loss in front leaves of them, and SPARE the
weight that a switch may leave out."
  (destructuring-bind (kind . rest) move
    (ecase kind
      (:enter
       (destructuring-bind (place mode) rest
         (let ((light (svref lights mode)))
           (flet ((joined (light) (joined-state operator state light (* place width) width places)))
             (cond ((null light) state)
                   ((= share 1) (joined light))
                   (t (let ((choice (losing light share 0 width)))
                        (make-choice :weights (choice-weights choice)
                                     :branch (lambda (k) (joined (funcall (choice-branch choice) k)))))))))))
      (:gate
       (destructuring-bind (gate place-a place-b) rest
         (let ((a (* place-a width)) (b (* place-b width)))
           (ecase (gate-kind gate)
             (:split (split-state operator state gate a b width places spare))
             (:turn (turned-state state (gate-aa gate) a width))
             (:keep (losing state (gate-share gate) a width))))))
      (:read
       (destructuring-bind (place mode) rest
         (reading state (* place width) width mode))))))

(defun followed (operator moves places lights share width spare pick)
  "What detectors count in each mode, a list, for LIGHTS, a vector of the states
of the modes or NIL for the dark ones, after a loss that keeps SHARE of all of
them and SCHEDULE's MOVES on its PLACES, where each switch may leave out the
weight SPARE.  PICK draws an index of a vector of weights."
  (let ((counts (make-list (length lights) :initial-element 0))
        (state (light-state '(1))))
    (dolist (move moves counts)
      (let ((next (after-move operator move state lights share width places spare)))
        (if (choice-p next)
            (let ((k (funcall pick (choice-weights next))))
              (when (choice-mode next) (setf (nth (choice-mode next) counts) k))
              (setf state (funcall (choice-branch next) k)))
            (setf state next))))))

(defun every-count (operator moves places lights share width spare)
  "The probabilities of everything that detectors can count when FOLLOWED goes
every way at each choice: a hash table by pattern."
  (let ((table (make-hash-table :test #'equal)) (counts (make-list (length lights) :initial-element 0)))
    (labels ((walk (moves state chance)
               (if (null moves)
                   (incf (gethash (copy-list counts) table 0d0) chance)
                   (let ((next (after-move operator (first moves) state lights share width places spare)))
                     (if (choice-p next)
                         (loop for w across (choice-weights next)
                               for k from 0
                               ;; what is left out sums to nothing that rounding would show
                               when (> (* chance w) 1d-20)
                                 do (when (choice-mode next) (setf (nth (choice-mode next) counts) k))
                                    (walk (rest moves) (funcall (choice-branch next) k) (* chance w)))
                         (walk (rest moves) next chance))))))
      (walk moves (light-state '(1)) 1d0))
    table))

(defun photon-lights (counts)
  "The states of COUNTS photons in each mode, a list, for FOLLOWED; and the bits
that a number of them needs."
  (values (map 'simple-vector
               (lambda (n) (and (plusp n) (light-state (append (make-list n :initial-element 0) '(1)))))
               counts)
          (max 1 (integer-length (reduce #'+ counts)))))

(defun lights-of (input moves)
  "The states of the modes of INPUT, a Fock state or light described bin by bin,
for FOLLOWED; the bits that a number of its photons needs; and the weight that
each switch of MOVES may leave out.  With S switches, each may leave out what is
at the distance BIN-LIGHT-ERROR-BOUND / 2 S from the whole."
  (if (bin-light-p input)
      (let ((amplitudes (bin-light-amplitudes input))
            (switches (count-if (lambda (move) (and (eq (first move) :gate) (eq (gate-kind (second move)) :split))) moves)))
        (values (map 'simple-vector (lambda (v) (and (> (length v) 1) (light-state v))) amplitudes)
                (max 1 (integer-length (loop for v in amplitudes sum (1- (length v)))))
                (expt (/ (bin-light-error-bound input) 2 (max 1 switches)) 2)))
      (multiple-value-bind (lights width) (photon-lights input)
        (values lights width 0d0))))

(defun followed-photons (operator moves places counts share pick)
  "FOLLOWED for photons in one internal state, COUNTS of them in each mode, a
list."
  (multiple-value-bind (lights width) (photon-lights counts)
    (followed operator moves places lights share width 0d0 pick)))

(defun column-chances (matrix mode)
  "The probabilities, a vector, that a photon alone in the input MODE of the
transfer MATRIX arrives in each mode, and last that it is lost."
  (let* ((modes (array-dimension matrix 0)) (chances (make-parts (1+ modes))) (left 1d0))
    (dotimes (i modes)
      (let ((p (expt (abs (aref matrix i mode)) 2)))
        (setf (aref chances i) (if (< p 1d-30) 0d0 p))
        (decf left p)))
    (setf (aref chances modes) (max 0d0 (if (< left 1d-15) 0d0 left)))
    chances))

;;; A photon source's pulses fall into groups in orthogonal internal states
;;; (src/sources.lisp), which don't interfere: the counts of the groups add up.
;;; One is the photons in the shared state, and goes through as above; a photon
;;; alone in its state arrives in bin i with the probability |T[i, j]|^2; and two
;;; of one pulse, alone together, are a group of two.  The loss that all modes
;;; share is taken out in front, so that the source's photons are drawn as they
;;; are left by it, given that enough are.

(defun source-drawer (operator moves places source share matrix)
  "A function of a uniform source that draws what number-resolving detectors
count for one run of the photon source SOURCE, after a loss that keeps SHARE and
SCHEDULE's MOVES on PLACES, which alone have the transfer matrix that MATRIX, a
function of no arguments, returns."
  (check-kept operator source share 'input)
  (let* ((modes (photon-source-modes source))
         (draw (run-drawer source share))
         (alone (and (or (< (photon-source-overlap source) 1) (plusp (photon-source-g2 source)))
                     (let ((matrix (funcall matrix)) (columns (make-array modes :initial-element nil)))
                       (dolist (mode (photon-source-inputs source) columns)
                         (setf (svref columns mode) (column-chances matrix mode)))))))
    (lambda (uniform)
      (let ((counts (make-list modes :initial-element 0)))
        (dolist (group (funcall draw uniform) counts)
          (cond ((null group))
                ((and alone (null (rest group)))
                 (let ((mode (draw-index (svref alone (first group)) uniform)))
                   (when (< mode modes) (incf (nth mode counts)))))
                (t (let ((sent (make-list modes :initial-element 0)))
                     (dolist (mode group) (incf (nth mode sent)))
                     (map-into counts #'+ counts
                               (followed-photons operator moves places sent 1
                                                 (lambda (weights) (draw-index weights uniform))))))))))))

(defconstant +most-draws+ 1000000
  "The draws one sample may take before the source's rule counts as one the
detectors can't meet.")

(defun check-light (operator machine input detection &rest kinds)
  "Signal an error from OPERATOR unless INPUT is light of one of KINDS, predicates,
for as many modes as MACHINE has, DETECTION a detection type, and
*AMPLITUDE-LIMIT* a limit above the photons in each mode of a Fock state, since a
switch can make one amplitude more than them."
  (check-machine operator machine)
  (unless (some (lambda (kind) (funcall kind input)) kinds)
    (argument-fail operator 'input input
                   (if (member 'photon-source-p kinds)
                       "a Fock state, a photon source or light described bin by bin"
                       "a Fock state or light described bin by bin")))
  (let ((modes (modes machine))
        (size (cond ((photon-source-p input) (photon-source-modes input))
                    ((bin-light-p input) (bin-light-modes input))
                    (t (length input)))))
    (unless (= size modes)
      (error 'dimension-mismatch :operator operator :expected (list modes) :actual (list size))))
  (unless (member detection (detection-types))
    (argument-fail operator 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
  (unless (typep *amplitude-limit* '(integer 1 100000000))
    (argument-fail operator '*amplitude-limit* *amplitude-limit* "an integer from 1 to 100000000"))
  (when (fock-state-p input)
    (let ((most (reduce #'max input)))
      (when (and (plusp most) (>= most *amplitude-limit*))
        (error 'photon-limit-exceeded :operator operator :photons most :limit (1- *amplitude-limit*))))))

(defun time-bin-samples (machine input count &key (detection :number-resolving)
                                               (random-state *random-state*) uniform)
  "COUNT samples, as a fresh list of patterns, of what detectors of the type
DETECTION report behind the time-bin machine MACHINE for the light INPUT: a Fock
state, a list of the photons in each of the machine's modes, whose photons are
identical; a photon source of as many modes, whose rule on the fewest photons
holds as for SOURCE-SAMPLES; or light described bin by bin (MAKE-BIN-LIGHT),
which is sampled as it was cut.

The samples are exact, and drawn as the light goes through: only the state of the
light inside the loops is kept, so many bins cost no more than few of them do,
each.  That state grows with the photons that can be inside at once and with the
loops' lengths; past *AMPLITUDE-LIMIT* amplitudes the function signals
PHOTON-LIMIT-EXCEEDED, and no sample is ever left out silently.

Uniform numbers come from UNIFORM, a function of no arguments returning reals
in [0, 1), when given, and otherwise from RANDOM-STATE, a random state or a
random stream; with a stream, each sample has a SUBSTREAM of its own."
  (check-light 'time-bin-samples machine input detection 'fock-state-p 'photon-source-p 'bin-light-p)
  (unless (typep count `(integer 0 (,array-dimension-limit)))
    (argument-fail 'time-bin-samples 'count count
                   (format nil "a non-negative integer below ~D" array-dimension-limit)))
  (multiple-value-bind (gates all share) (unrolled machine)
    (multiple-value-bind (moves places) (schedule gates (modes machine))
      (let ((fewest (if (photon-source-p input) (photon-source-fewest-photons input) 0))
            (run (if (photon-source-p input)
                     (source-drawer 'time-bin-samples moves places input share
                                    (lambda () (gates-matrix gates all (modes machine) 1d0)))
                     (multiple-value-bind (lights width spare) (lights-of input moves)
                       (lambda (uniform)
                         (followed 'time-bin-samples moves places lights share width spare
                                   (lambda (weights) (draw-index weights uniform))))))))
        (multiple-value-bind (stream any-order) (sample-sources 'time-bin-samples random-state uniform)
          (list-tasks (lambda (i)
                        (loop with uniform = (funcall stream i)
                              repeat +most-draws+
                              for pattern = (detect-pattern (funcall run uniform) detection)
                              when (>= (reduce #'+ pattern) fewest)
                                return pattern
                              finally (argument-fail 'time-bin-samples 'input input
                                                     "a source whose FEWEST-PHOTONS the detectors can report behind this machine")))
                      count (* 3000 (length moves)) :in-order (not any-order)))))))

(defun pattern-before-p (a b)
  "True when the pattern A comes before the pattern B of as many modes: fewer
photons first, then the larger count in the earliest mode where they differ."
  (let ((photons-a (reduce #'+ a)) (photons-b (reduce #'+ b)))
    (if (/= photons-a photons-b)
        (< photons-a photons-b)
        (loop for x in a for y in b when (/= x y) return (> x y)))))

(defun time-bin-distribution (machine input &key (detection :number-resolving))
  "The exact distribution of what detectors of the type DETECTION report behind
the time-bin machine MACHINE for the light INPUT, a Fock state of identical
photons or light described bin by bin, as it was cut: a fresh list of (pattern .
probability) in pattern order, without the patterns that never come up.  The
second value is a bound on the change that the cut can make to the probability of
any set of patterns, BIN-LIGHT-ERROR-BOUND, or 0 for a Fock state.

It goes every way that TIME-BIN-SAMPLES can go, so it is for small machines and
few photons: the ways are as many as the patterns times the ways in which photons
can be lost.  For a photon source take SOURCE-DISTRIBUTION with the machine's
TIME-BIN-MATRIX."
  (check-light 'time-bin-distribution machine input detection 'fock-state-p 'bin-light-p)
  (multiple-value-bind (gates all share) (unrolled machine)
    (declare (ignore all))
    (multiple-value-bind (moves places) (schedule gates (modes machine))
      (multiple-value-bind (lights width spare) (lights-of input moves)
        (let ((entries '()))
          (maphash (lambda (pattern p) (push (cons pattern p) entries))
                   (every-count 'time-bin-distribution moves places lights share width spare))
          (values (detect-distribution (sort entries #'pattern-before-p :key #'car) detection)
                  (if (bin-light-p input) (bin-light-error-bound input) 0d0)))))))

;;; ------------------------------------------------------------------
;;; Presets: the shapes of ORCA Computing's processors, as published

(defun row-of-loops (bins lengths)
  "Emptied loops of LENGTHS for BINS bins, their switches at 0."
  (loop for length in lengths collect (make-delay-loop length (make-list (- bins length) :initial-element 0))))

(defun orca-pt-1-machine (&key (transmission 1))
  "A time-bin machine of the published shape of ORCA Computing's PT-1: 8 bins and
two loops of length 1, with 14 switch settings, all 0 until TIME-BIN-MACHINE-AT or
PROGRAM-TIME-BINS sets them.  No loss of it was found published, so TRANSMISSION,
1 by default, is the user's to set, and so is the loss of each loop, by making a
machine like it."
  (let ((paper "Slysz et al., arXiv:2508.16297 v2")
        (share (check-share 'orca-pt-1-machine 'transmission transmission)))
    (make-time-bin-machine
     8 (row-of-loops 8 '(1 1))
     :name "ORCA PT-1" :transmission share
     :sources (list (list :bins 8 :published (joined paper ": 8 optical modes, up to 4 photons"))
                    (list :loops 2 :published (joined paper ": two delay lines of equal length"))
                    (list :loop-length 1 :derived
                          (joined paper ": 14 beam-splitter settings, and two loops of length L have 2 (8 - L)"))
                    (list :switch-phases 0 :assumption "the published examples set angles only")
                    (list :transmission share :assumption "not published")))))

(defun orca-pt-2-machine (&key (bins 48) (transmission 0.3d0))
  "A time-bin machine of the published shape of ORCA Computing's PT-2: BINS bins,
an integer from 3 to 48 and 48 by default, and loops of 1 and 2 bins, with their
switches at 0 until TIME-BIN-MACHINE-AT or PROGRAM-TIME-BINS sets them.

The one loss published is \"roughly 70%\" for the whole system, at 16 bins, so
TRANSMISSION is 0.3 by default, whatever BINS: longer trains may keep another
share, and so may other loops, since the paper with that figure describes both as
one bin long.  How it divides between the source, the loops and the detector is not
published, and the machine puts all of it in front.  A detector that counts up to 6
photons in a bin is published too, and not modelled."
  (unless (typep bins '(integer 3 48))
    (argument-fail 'orca-pt-2-machine 'bins bins "an integer from 3 to 48"))
  (let* ((bins-paper "Wijayasiri et al., arXiv:2611.13671 v1")
         (loss-paper "Kailasanathan et al., arXiv:2508.21438 v2")
         (share (check-share 'orca-pt-2-machine 'transmission transmission))
         (published (and (= share 0.3d0) (= bins 16))))
    (make-time-bin-machine
     bins (row-of-loops bins '(1 2))
     :name "ORCA PT-2" :transmission share
     :sources (list (list :bins bins (if (= bins 48) :published :assumption)
                          (joined bins-paper ": 48 output modes; fewer are a shorter train"))
                    (list :loop-lengths '(1 2) :published bins-paper)
                    (list :switch-phases 0 :assumption "the published examples set angles only")
                    (list :transmission share (if published :published :assumption)
                          (joined loss-paper ": losses of roughly 70%, for the whole system at 16 bins, with each delay line said to be as long as the time between photons"))
                    (list :photons-resolved 6 :published
                          (joined loss-paper ": by one detector at the output; not modelled"))))))
