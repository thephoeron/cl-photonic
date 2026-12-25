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

(defun check-machine (operator machine)
  "Signal ARGUMENT-ERROR unless MACHINE is a time-bin machine."
  (unless (time-bin-machine-p machine)
    (argument-fail operator 'machine machine "a time-bin machine (MAKE-TIME-BIN-MACHINE)")))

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

(defun phase-factor (angle)
  "e^(i ANGLE) for a double-float ANGLE."
  (complex (cos angle) (sin angle)))

(defun switch-gate (back new setting)
  "The gate of a loop's switch at SETTING, (THETA PHI), when the light BACK from
the loop meets the light NEW: BACK's number then goes to what leaves."
  (destructuring-bind (theta phi) setting
    (let ((c (cos theta)) (s (sin theta)))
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
                  collect (make-gate :a a :b (1+ a) :aa (aref m 0 0) :ab (aref m 0 1)
                                     :ba (aref m 1 0) :bb (aref m 1 1)))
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
          (setf share (* share own))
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
