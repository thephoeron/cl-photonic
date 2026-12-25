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

(defconstant +negligible-amplitude+ 1d-15
  "The size below which an amplitude of a normalised state is left out.  A state
of N amplitudes loses at most the length sqrt(N) times this at a switch, less
than rounding costs it.")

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
  (let* ((present (loop for z being the elements of (coerce amplitudes 'simple-vector)
                        for n from 0
                        unless (zerop z) collect (cons n z)))
         (count (length present)))
    (make-state :keys (map 'simple-vector #'car present) :count count
                :re (map 'parts (lambda (e) (coerce (realpart (cdr e)) 'double-float)) present)
                :im (map 'parts (lambda (e) (coerce (imagpart (cdr e)) 'double-float)) present))))

(defun fitting-photons (places)
  "The most photons of which every state over PLACES places has at most
*AMPLITUDE-LIMIT* amplitudes: the largest n with C(n + PLACES, n) at most that."
  (loop with ways = 1
        for n from 0
        do (setf ways (/ (* ways (+ n 1 places)) (1+ n)))
        until (> ways *amplitude-limit*)
        finally (return n)))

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
                    (aref re i) (- (* x p) (* y q))
                    (aref im i) (+ (* x q) (* y p)))))))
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

(defun split-state (operator state gate shift-a shift-b width places)
  "STATE behind GATE, a :SPLIT, on the two of its PLACES whose numbers start at
the bits SHIFT-A and SHIFT-B."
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
          (new-keys (make-array size)) (new-re (make-parts size)) (new-im (make-parts size)) (new 0))
      (declare (type parts from-re from-im new-re new-im) (type fixnum new))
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
              (when (> (+ (* x x) (* y y)) #.(expt 1d-15 2))
                (setf (svref new-keys new) (+ rest (ash k shift-a) (ash (- total k) shift-b))
                      (aref new-re new) x (aref new-im new) y)
                (incf new))))))
      (make-state :keys new-keys :re new-re :im new-im :count new))))

(defun turned-state (state factor shift width)
  "STATE with the place at bit SHIFT turned by the phase of FACTOR, a complex
number of modulus 1."
  (let ((re (copy-seq (state-re state))) (im (copy-seq (state-im state))))
    (declare (type parts re im))
    (dotimes (i (state-count state))
      (let ((z (* (complex (aref re i) (aref im i)) (expt factor (ldb (byte width shift) (svref (state-keys state) i))))))
        (setf (aref re i) (realpart z) (aref im i) (imagpart z))))
    (make-state :keys (state-keys state) :re re :im im :count (state-count state))))

(defun most-at (state shift width)
  "The most photons STATE has in the place at bit SHIFT."
  (loop for i below (state-count state) maximize (ldb (byte width shift) (svref (state-keys state) i))))

(defun lost-share (n lost share)
  "The probability that LOST of N photons are lost when each is kept with
probability SHARE."
  (let ((ways 1))
    (loop for k from 0 below lost do (setf ways (/ (* ways (- n k)) (1+ k))))
    (* ways (expt share (- n lost)) (expt (- 1 share) lost))))

(defun drawn-state (state shift width pick chance left)
  "One photon number drawn at the place at bit SHIFT of STATE, and the state after
it, normalised.  CHANCE is a function from the photons there and a number drawn
to the probability of the one given the other, and LEFT one from the two to the
photons that stay there; PICK draws an index of a vector of weights."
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
    (let* ((drawn (funcall pick weights))
           (scale (/ (sqrt (max 1d-290 (aref weights drawn)))))
           (count (loop for i below (state-count state)
                        count (let ((n (ldb (byte width shift) (svref keys i)))) (and (>= n drawn) (plusp (aref chances n drawn))))))
           (new-keys (make-array count)) (new-re (make-parts count)) (new-im (make-parts count)) (new 0))
      (declare (type fixnum drawn new) (type double-float scale) (type parts new-re new-im))
      (dotimes (i (state-count state))
        (let* ((key (svref keys i)) (n (ldb (byte width shift) key)))
          (declare (type fixnum n))
          (when (and (>= n drawn) (plusp (aref chances n drawn)))
            (let ((factor (* scale (sqrt (the double-float (aref chances n drawn))))))
              (declare (type double-float factor))
              (setf (svref new-keys new) (+ key (ash (- (funcall left n drawn) n) shift))
                    (aref new-re new) (* factor (aref re i))
                    (aref new-im new) (* factor (aref im i)))
              (incf new)))))
      (values drawn (make-state :keys new-keys :re new-re :im new-im :count new)))))

(defun read-state (state shift width pick)
  "The photons a detector counts at the place at bit SHIFT of STATE, and the state
without them."
  (drawn-state state shift width pick (lambda (n k) (if (= n k) 1 0)) (constantly 0)))

(defun kept-state (state share shift width pick)
  "STATE after a loss that keeps each photon of the place at bit SHIFT with
probability SHARE."
  (nth-value 1 (drawn-state state shift width pick (lambda (n k) (lost-share n k share)) #'-)))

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

(defun followed (operator moves places lights share width pick)
  "What detectors count in each mode, a list, for LIGHTS, a vector of the states
of the modes or NIL for the dark ones, after a loss that keeps SHARE of all of
them and SCHEDULE's MOVES on its PLACES.  PICK draws an index of a vector of
weights."
  (let ((counts (make-array (length lights) :initial-element 0))
        (state (light-state '(1))))
    (dolist (move moves (coerce counts 'list))
      (destructuring-bind (kind . rest) move
        (ecase kind
          (:enter
           (destructuring-bind (place mode) rest
             (let ((light (svref lights mode)))
               (when light
                 (setf state (joined-state operator state
                                           (if (= share 1) light (kept-state light share 0 width pick))
                                           (* place width) width places))))))
          (:gate
           (destructuring-bind (gate place-a place-b) rest
             (let ((a (* place-a width)) (b (* place-b width)))
               (setf state (ecase (gate-kind gate)
                             (:split (split-state operator state gate a b width places))
                             (:turn (turned-state state (gate-aa gate) a width))
                             (:keep (kept-state state (gate-share gate) a width pick)))))))
          (:read
           (destructuring-bind (place mode) rest
             (multiple-value-bind (count after) (read-state state (* place width) width pick)
               (setf state after)
               (when mode (setf (svref counts mode) count))))))))))

(defun followed-photons (operator moves places counts share pick)
  "FOLLOWED for photons in one internal state, COUNTS of them in each mode, a
list."
  (followed operator moves places
            (map 'simple-vector (lambda (n) (and (plusp n) (light-state (append (make-list n :initial-element 0) '(1))))) counts)
            share (max 1 (integer-length (reduce #'+ counts))) pick))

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

(defun time-bin-samples (machine input count &key (detection :number-resolving)
                                               (random-state *random-state*) uniform)
  "COUNT samples, as a fresh list of patterns, of what detectors of the type
DETECTION report behind the time-bin machine MACHINE for the light INPUT: a Fock
state, a list of the photons in each of the machine's modes, whose photons are
identical; or a photon source of as many modes, whose rule on the fewest photons
holds as for SOURCE-SAMPLES.

The samples are exact, and drawn as the light goes through: only the state of the
light inside the loops is kept, so many bins cost no more than few of them do,
each.  That state grows with the photons that can be inside at once and with the
loops' lengths; past *AMPLITUDE-LIMIT* amplitudes the function signals
PHOTON-LIMIT-EXCEEDED, and no sample is ever left out silently.

Uniform numbers come from UNIFORM, a function of no arguments returning reals
in [0, 1), when given, and otherwise from RANDOM-STATE, a random state or a
random stream; with a stream, each sample has a SUBSTREAM of its own."
  (check-machine 'time-bin-samples machine)
  (let* ((modes (modes machine))
         (size (cond ((fock-state-p input) (length input))
                     ((photon-source-p input) (photon-source-modes input))
                     (t (argument-fail 'time-bin-samples 'input input "a Fock state or a photon source"))))
         (fewest (if (photon-source-p input) (photon-source-fewest-photons input) 0)))
    (unless (= size modes)
      (error 'dimension-mismatch :operator 'time-bin-samples :expected (list modes) :actual (list size)))
    (unless (typep count `(integer 0 (,array-dimension-limit)))
      (argument-fail 'time-bin-samples 'count count
                     (format nil "a non-negative integer below ~D" array-dimension-limit)))
    (unless (member detection (detection-types))
      (argument-fail 'time-bin-samples 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
    (unless (typep *amplitude-limit* '(integer 1 100000000))
      (argument-fail 'time-bin-samples '*amplitude-limit* *amplitude-limit* "an integer from 1 to 100000000"))
    (multiple-value-bind (gates all share) (unrolled machine)
      (multiple-value-bind (moves places) (schedule gates modes)
        (let ((run (if (photon-source-p input)
                       (source-drawer 'time-bin-samples moves places input share
                                      (lambda () (gates-matrix gates all modes 1d0)))
                       (lambda (uniform)
                         (followed-photons 'time-bin-samples moves places input share
                                           (lambda (weights) (draw-index weights uniform)))))))
          (multiple-value-bind (stream any-order) (sample-sources 'time-bin-samples random-state uniform)
            (list-tasks (lambda (i)
                          (loop with uniform = (funcall stream i)
                                repeat +most-draws+
                                for pattern = (detect-pattern (funcall run uniform) detection)
                                when (>= (reduce #'+ pattern) fewest)
                                  return pattern
                                finally (argument-fail 'time-bin-samples 'input input
                                                       "a source whose FEWEST-PHOTONS the detectors can report behind this machine")))
                        count (* 3000 (length moves)) :in-order (not any-order))))))))
