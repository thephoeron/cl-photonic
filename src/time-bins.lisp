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
                  (aref new-re new) (* factor (aref re i))
                  (aref new-im new) (* factor (aref im i)))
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
                               when (> (* chance w) 1d-24)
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
*AMPLITUDE-LIMIT* a limit."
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
    (argument-fail operator '*amplitude-limit* *amplitude-limit* "an integer from 1 to 100000000")))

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
