;;;; src/devices.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; The device protocol (notes/BUILD-PLAN.md, M8).
;;;;
;;;; F8.1  Generic functions every vendor architecture implements: a
;;;;       device's modes and detection, whether it is simulated, its phase
;;;;       setting, programming it to a unitary or a mesh, injecting an
;;;;       input, detecting samples, characterising it, and its exact output
;;;;       distribution when it has one.  An operation a device's
;;;;       architecture lacks signals UNSUPPORTED-OPERATION.
;;;; F8.2  A simulated device on a processor of the hardware layer, with the
;;;;       detector model set by the user; MAKE-QUIX-DEVICE puts it on the
;;;;       QuiX 20-mode preset.  Its samples are those of the sampling layer
;;;;       through the processor's transfer matrix, loss included.
;;;; F8.3  Raw sample records, the protocol's main output (decision D3):
;;;;       each keeps the detection pattern of every mode, the detector
;;;;       model, the device, its phase setting, a calibration reference, a
;;;;       timestamp, the input and whether the device was simulated; and
;;;;       the probability table computed from records.
;;;;
;;;; Since 0.2.0 (ROADMAP.md) a device also says which operations it
;;;; supports, whether it can be programmed to any unitary, and its photon and
;;;; time limits, so that a caller can ask first.  Since 0.5.0 a simulated
;;;; device also takes a photon source as its input.
;;;;
;;;; Since 0.7.0 the protocol has PROGRAM-FEED-FORWARD, for devices whose
;;;; detectors decide mid-run what the light left goes through, and a
;;;; simulated device of that kind, FEED-FORWARD-DEVICE.
;;;;
;;;; Since 0.8.0 there is a simulated device of delay loops, TIME-BIN-DEVICE, and
;;;; a kind of input for light described bin by bin.
;;;;
;;;; A record of threshold detection shows only click or no click in each
;;;; mode, so a count above one is lost: bunched occupations appear in the
;;;; records only with number-resolving detection.

(in-package #:cl-photonic/devices)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted
or circular list."
  (and (listp object) (handler-case (list-length object) (type-error () nil)) t))

(defmacro as-operator ((operator) &body body)
  "Run BODY with the ARGUMENT-ERROR, DIMENSION-MISMATCH, NOT-UNITARY and
PHOTON-LIMIT-EXCEEDED errors and METHOD-SUBSTITUTED warnings of the
layers below signalled again as OPERATOR's, with the same details."
  (let ((op (gensym "OPERATOR")))
    `(let ((,op ,operator))
       (handler-bind ((method-substituted
                        (lambda (c)
                          (unless (eq (photonic-condition-operator c) ,op)
                            (warn 'method-substituted :operator ,op
                                                      :requested (method-substituted-requested c)
                                                      :used (method-substituted-used c)
                                                      :reason (method-substituted-reason c))
                            (muffle-warning c)))))
         (handler-case (progn ,@body)
           (argument-error (c)
             (argument-fail ,op (argument-error-name c) (argument-error-value c)
                            (argument-error-expected c)))
           (dimension-mismatch (c)
             (error 'dimension-mismatch :operator ,op :expected (dimension-mismatch-expected c)
                                        :actual (dimension-mismatch-actual c)))
           (not-unitary (c)
             (error 'not-unitary :operator ,op :deviation (not-unitary-deviation c)
                                 :tolerance (not-unitary-tolerance c)))
           (photon-limit-exceeded (c)
             (error 'photon-limit-exceeded :operator ,op :photons (photon-limit-exceeded-photons c)
                                           :limit (photon-limit-exceeded-limit c))))))))

(defun unsupported (operator device)
  "Signal UNSUPPORTED-OPERATION from OPERATOR for DEVICE."
  (error 'unsupported-operation :operator operator :device (device-name device) :operation operator))

(defun not-a-device (operator device)
  "Signal ARGUMENT-ERROR from OPERATOR: DEVICE, which reached a method
specialised on T, is not a device."
  (argument-fail operator 'device device "a device"))

;;; ------------------------------------------------------------------
;;; F8.1  The protocol

(defclass device ()
  ((name :initarg :name :initform "" :reader device-name
         :documentation "The device's name, a string."))
  (:documentation "A photonic device: the class every vendor architecture's
devices specialise.  A method left undefined for a subclass signals
UNSUPPORTED-OPERATION."))

(defmethod device-name ((device t))
  (not-a-device 'device-name device))

(setf (documentation 'device-name 'function) "The name of DEVICE, a string.")

(defgeneric device-modes (device)
  (:documentation "The number of modes of DEVICE.")
  (:method ((device t)) (not-a-device 'device-modes device))
  (:method ((device device)) (unsupported 'device-modes device)))

(defgeneric device-detection (device)
  (:documentation "The detector model of DEVICE: :NUMBER-RESOLVING or :THRESHOLD.")
  (:method ((device t)) (not-a-device 'device-detection device))
  (:method ((device device)) (unsupported 'device-detection device)))

(defgeneric device-simulated-p (device)
  (:documentation "True when DEVICE is simulated, false when it is a live device.")
  (:method ((device t)) (not-a-device 'device-simulated-p device))
  (:method ((device device)) (unsupported 'device-simulated-p device)))

(defgeneric device-phases (device)
  (:documentation "The phase setting of DEVICE: a fresh vector of its drives.")
  (:method ((device t)) (not-a-device 'device-phases device))
  (:method ((device device)) (unsupported 'device-phases device)))

(defgeneric device-calibration (device)
  (:documentation "The calibration reference in effect on DEVICE, a property list.")
  (:method ((device t)) (not-a-device 'device-calibration device))
  (:method ((device device)) (unsupported 'device-calibration device)))

(defgeneric set-phases (device drives)
  (:documentation "Set DEVICE's phase setting to DRIVES; returns a fresh vector of them.")
  (:method ((device t) drives) (declare (ignore drives)) (not-a-device 'set-phases device))
  (:method ((device device) drives) (declare (ignore drives)) (unsupported 'set-phases device)))

(defgeneric program-device (device target &key iterations)
  (:documentation "Set DEVICE's phases to realise TARGET, a unitary or a
mesh; returns the drives and how far the device is from TARGET.")
  (:method ((device t) target &key iterations)
    (declare (ignore target iterations)) (not-a-device 'program-device device))
  (:method ((device device) target &key iterations)
    (declare (ignore target iterations)) (unsupported 'program-device device)))

(defgeneric program-feed-forward (device steps)
  (:documentation "Set what DEVICE's detectors decide while the light is on
its way, after the network that SET-PHASES or PROGRAM-DEVICE gives it: STEPS is
a list of property lists as MAKE-ADAPTIVE-PROGRAM takes them, each network a
unitary one, and stays set until the next call; with () the device has no
feed-forward, as at first.  The phases between the modes that wait are those
of the network the device was programmed to.  Returns a fresh list of the
steps.  The device's own phases, DEVICE-PHASES, are those of the first network
alone, and each sample record's are those of its own run.")
  (:method ((device t) steps) (declare (ignore steps)) (not-a-device 'program-feed-forward device))
  (:method ((device device) steps) (declare (ignore steps)) (unsupported 'program-feed-forward device)))

(defgeneric inject (device input &key gram)
  (:documentation "Set the light DEVICE takes: the Fock state INPUT, with
the photons' internal states given by GRAM as for the photons layer, or,
on a device whose DEVICE-INPUT-TYPES include :GAUSSIAN, the Gaussian
state INPUT of the gaussian layer, or, where they include :SOURCE, the
photon source INPUT of the sources layer, or, where they include :BINS, the
light INPUT described bin by bin of the time-bins layer, all three with no GRAM.
Returns INPUT.")
  (:method ((device t) input &key gram)
    (declare (ignore input gram)) (not-a-device 'inject device))
  (:method ((device device) input &key gram)
    (declare (ignore input gram)) (unsupported 'inject device)))

(defgeneric detect (device count &key random-state uniform)
  (:documentation "COUNT runs of DEVICE with its injected input, as a fresh
list of sample records.")
  (:method ((device t) count &key random-state uniform)
    (declare (ignore count random-state uniform)) (not-a-device 'detect device))
  (:method ((device device) count &key random-state uniform)
    (declare (ignore count random-state uniform)) (unsupported 'detect device)))

(defgeneric characterise-device (device &key photons detector-noise random-state uniform)
  (:documentation "Characterise DEVICE: returns its estimated |T| and the
calibration reference it now records.")
  (:method ((device t) &key photons detector-noise random-state uniform)
    (declare (ignore photons detector-noise random-state uniform))
    (not-a-device 'characterise-device device))
  (:method ((device device) &key photons detector-noise random-state uniform)
    (declare (ignore photons detector-noise random-state uniform))
    (unsupported 'characterise-device device)))

(defgeneric exact-distribution (device)
  (:documentation "The exact distribution of what DEVICE's detectors report
for its injected input, when the device can compute it.  For a Gaussian
input a device may return as the second value the sum of bounds on the
rounding errors of the table's probabilities.")
  (:method ((device t)) (not-a-device 'exact-distribution device))
  (:method ((device device)) (unsupported 'exact-distribution device)))

;;; ------------------------------------------------------------------
;;; Asking a device what it supports (ROADMAP.md, 0.2.0)

(defparameter *protocol-operations*
  '((device-modes . 1) (device-detection . 1) (device-simulated-p . 1) (device-phases . 1)
    (device-calibration . 1) (set-phases . 2) (program-device . 2) (program-feed-forward . 2)
    (inject . 2) (detect . 2) (characterise-device . 1) (exact-distribution . 1))
  "The protocol's operations that a device may leave out, each with its
number of required arguments, in the order the protocol defines them.")

(defun %implemented-p (operation arity device)
  "True when calling OPERATION, which takes ARITY required arguments, on
DEVICE would run a primary method other than the class DEVICE's own, the
one that signals UNSUPPORTED-OPERATION.  Every argument after DEVICE is
taken to be NIL, so a method that specialises one of them isn't seen."
  (let ((function (fdefinition operation))
        (others (1- arity)))
    (not (eq (find '() (compute-applicable-methods function (cons device (make-list others)))
                   :key #'method-qualifiers)
             (find-method function '() (cons (find-class 'device)
                                             (make-list others :initial-element (find-class t))))))))

(defgeneric device-operations (device)
  (:documentation "The protocol operations DEVICE supports, as a fresh list
of their names in the protocol's order; the others signal
UNSUPPORTED-OPERATION.  DEVICE-NAME and the five queries DEVICE-OPERATIONS,
DEVICE-UNIVERSAL-P, DEVICE-PHOTON-LIMIT, DEVICE-TIME-LIMIT and
DEVICE-INPUT-TYPES answer on every device, so they aren't listed.

By default an operation is listed when DEVICE's class, or a superclass
below DEVICE, has a primary method for it.  A class whose methods
specialise an argument after the device, or signal UNSUPPORTED-OPERATION
themselves, needs its own method here.")
  (:method ((device t)) (not-a-device 'device-operations device))
  (:method ((device device))
    (loop for (operation . arity) in *protocol-operations*
          when (%implemented-p operation arity device)
            collect operation)))

(defgeneric device-universal-p (device)
  (:documentation "True when DEVICE's design lets PROGRAM-DEVICE realise any
unitary on its modes, up to phases that photon counting can't see and the
device's own imperfections.  False, the default, also when a device doesn't
say.")
  (:method ((device t)) (not-a-device 'device-universal-p device))
  (:method ((device device)) nil))

(defgeneric device-photon-limit (device &key gram)
  (:documentation "The number of photons up to which DEVICE takes every
input, whatever modes they are in, for every operation it supports: a
non-negative integer, or NIL, the default, when it declares none.  GRAM is
as for INJECT: NIL for indistinguishable photons.  Past the limit an
operation may still work, and otherwise signals PHOTON-LIMIT-EXCEEDED.")
  (:method ((device t) &key gram) (declare (ignore gram)) (not-a-device 'device-photon-limit device))
  (:method ((device device) &key gram) (declare (ignore gram)) nil))

(defgeneric device-time-limit (device)
  (:documentation "The longest one call of DETECT may run on DEVICE, in
seconds: a positive real, or NIL, the default, when it declares none.")
  (:method ((device t)) (not-a-device 'device-time-limit device))
  (:method ((device device)) nil))

(defgeneric device-input-types (device)
  (:documentation "The kinds of light INJECT takes on DEVICE, as a fresh list
of keywords: :FOCK for Fock states, the default and the only kind before
0.3.0, :GAUSSIAN for Gaussian states of the gaussian layer, since 0.5.0
:SOURCE for photon sources of the sources layer, and since 0.8.0 :BINS for light
described bin by bin, of the time-bins layer.")
  (:method ((device t)) (not-a-device 'device-input-types device))
  (:method ((device device)) (list :fock)))

;;; ------------------------------------------------------------------
;;; F8.2  The simulated device

(defclass simulated-device (device)
  ((processor :initarg :processor :reader simulated-device-processor
              :documentation "The hardware layer's processor the device simulates.")
   (detection :initarg :detection :reader %detection)
   (phases :initarg :phases :accessor %phases)
   (input :initform nil :accessor %input)
   (gram :initform nil :accessor %gram)
   (calibration :initform nil :accessor %calibration)
   (calibrations :initform 0 :accessor %calibrations)
   (clock :initarg :clock :reader %clock))
  (:documentation "A device simulated on a processor of the hardware layer.
See MAKE-SIMULATED-DEVICE."))

(setf (documentation 'simulated-device-processor 'function)
      "The hardware layer's processor a simulated device simulates.")

(defun drive-vector (operator processor drives)
  "DRIVES as a fresh vector of double-floats, checked against PROCESSOR."
  (as-operator (operator) (transfer-matrix processor drives))
  (map 'vector (lambda (d) (coerce d 'double-float)) drives))

(defun timestamp (operator device)
  "The device's clock's time, a non-negative integer."
  (let ((time (funcall (%clock device))))
    (unless (typep time '(integer 0))
      (argument-fail operator 'clock (%clock device) "a function returning a universal time"))
    time))

(defun default-name (processor)
  "\"Simulated \" and the name of PROCESSOR, or \"Simulated device\" when it has none."
  (let ((name (processor-name processor)))
    (joined "Simulated " (if (string= name "") "device" name))))

(defun make-simulated-device (processor &key name (detection :number-resolving) phases
                                             (clock #'get-universal-time))
  "A simulated device on PROCESSOR, a processor of the hardware layer, with
detectors of the type DETECTION (:NUMBER-RESOLVING, the default, or
:THRESHOLD), named NAME (a string; by default \"Simulated \" and the
processor's name, or \"Simulated device\" for a processor without one), with
its phases at PHASES (a sequence of one drive per element; by default
all 0).  CLOCK, a function of no arguments returning a universal time,
stamps its records and calibrations.  The device
starts with the calibration reference (:ID 0 :METHOD :MODEL :PROCESSOR
name): the model itself, not a measurement."
  (unless (processor-p processor)
    (argument-fail 'make-simulated-device 'processor processor "a processor of the hardware layer"))
  (unless (or (null name) (stringp name))
    (argument-fail 'make-simulated-device 'name name "NIL or a string"))
  (unless (member detection (detection-types))
    (argument-fail 'make-simulated-device 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
  (unless (functionp clock)
    (argument-fail 'make-simulated-device 'clock clock "a function returning a universal time"))
  (let ((device (make-instance 'simulated-device
                               :name (or name (default-name processor))
                               :processor processor
                               :detection detection
                               :phases (drive-vector 'make-simulated-device processor
                                                     (or phases (make-list (processor-element-count processor)
                                                                           :initial-element 0)))
                               :clock clock)))
    (setf (%calibration device) (list :id 0 :method :model :processor (processor-name processor)))
    device))

(defun make-quix-device (&key (detection :number-resolving) (clock #'get-universal-time))
  "A simulated device on the hardware layer's QuiX 20-mode preset, named
\"Simulated QuiX 20-mode processor\", with detectors of the type
DETECTION.  The preset models the chip alone, without detectors, so the
detector model is the user's choice."
  (make-simulated-device (quix-20-mode-processor) :name "Simulated QuiX 20-mode processor"
                                                  :detection detection :clock clock))

(defun make-quandela-device (name &key detection (clock #'get-universal-time))
  "A simulated device on the hardware layer's model of the chip of one of
Quandela's processors, NAME as for QUANDELA-PROCESSOR: :ASCELLA, :ALTAIR,
:BELENOS or :MOSAIQ-24.  Its name is \"Simulated Quandela \" and the
processor's.  DETECTION defaults to :THRESHOLD for Ascella, as published, and
to :NUMBER-RESOLVING for the others; Belenos mixes both kinds, which a
simulated device can't.

Inject QUANDELA-SOURCE's photon source for the machine's light, with its loss
and errors; a Fock state is ideal light that only the chip dims."
  (let* ((processor (as-operator ('make-quandela-device) (quandela-processor name)))
         (label (processor-name processor)))
    (make-simulated-device processor
                           :name (joined "Simulated " (subseq label 0 (search " (" label)))
                           :detection (or detection
                                          (if (eq (second (find :detectors (processor-sources processor) :key #'first))
                                                  :threshold)
                                              :threshold
                                              :number-resolving))
                           :clock clock)))

(defmethod device-modes ((device simulated-device))
  (processor-modes (simulated-device-processor device)))

(defmethod device-detection ((device simulated-device))
  (%detection device))

(defmethod device-simulated-p ((device simulated-device))
  t)

(defmethod device-phases ((device simulated-device))
  (copy-seq (%phases device)))

(defmethod device-calibration ((device simulated-device))
  (copy-list (%calibration device)))

(defmethod set-phases ((device simulated-device) drives)
  (setf (%phases device) (drive-vector 'set-phases (simulated-device-processor device) drives))
  (copy-seq (%phases device)))

(defun device-matrix (device)
  "The transfer matrix of DEVICE at its phase setting."
  (transfer-matrix (simulated-device-processor device) (%phases device)))

(defmethod program-device ((device simulated-device) target &key (iterations 20))
  "Program a simulated device: a mesh by MESH-DRIVES, a unitary by
PROGRAM-UNITARY with ITERATIONS steps.  Returns the drives and their
programming distance to TARGET (to the mesh's unitary for a mesh)."
  (let ((processor (simulated-device-processor device)))
    (multiple-value-bind (drives distance)
        (as-operator ('program-device)
          (if (mesh-p target)
              (let ((drives (mesh-drives processor target)))
                (values drives (programming-distance processor drives (mesh-unitary target))))
              (program-unitary processor target :iterations iterations)))
      (values (set-phases device drives) distance))))

(defmethod inject ((device simulated-device) input &key gram)
  "Inject a Fock state, with or without GRAM, or a Gaussian state or a photon
source of the device's modes, without GRAM."
  (let ((modes (device-modes device)))
    (cond ((and (gaussian-state-p input) (= (gaussian-modes input) modes))
           (when gram
             (argument-fail 'inject 'gram gram "NIL: a Gaussian input takes no Gram matrix"))
           (setf (%input device) input (%gram device) nil))
          ((and (photon-source-p input) (= (photon-source-modes input) modes))
           (when gram
             (argument-fail 'inject 'gram gram "NIL: a photon source gives its photons' overlap itself"))
           (setf (%input device) input (%gram device) nil))
          ((and (fock-state-p input) (= (length input) modes))
           ;; No samples, but every check of the input and GRAM the sampler makes.
           (handler-bind ((method-substituted #'muffle-warning))
             (as-operator ('inject) (lossy-boson-samples (device-matrix device) input 0 :gram gram)))
           (setf (%input device) (copy-list input) (%gram device) gram))
          (t (argument-fail 'inject 'input input
                            (format nil "a Fock state, a Gaussian state or a photon source of ~D modes" modes))))
    input))

(defun record-input (input)
  "INPUT as a sample record keeps it: a fresh copy of a Fock state, and any other
light as it is, since nothing changes it."
  (if (listp input) (copy-list input) input))

(defun injected-input (operator device)
  "DEVICE's injected input, or an ARGUMENT-ERROR from OPERATOR."
  (or (%input device)
      (argument-fail operator 'device device "a device with an input injected (INJECT)")))

(defun records (device patterns phases)
  "A sample record of DEVICE for each of PATTERNS, all of now: PHASES is a
function from a pattern to the phases of its run."
  (let ((detection (%detection device)) (time (timestamp 'detect device)))
    (mapcar (lambda (pattern)
              (let ((pattern (detect-pattern pattern detection)))
                (%make-sample-record :pattern pattern
                                     :detection detection
                                     :device (device-name device)
                                     :phases (copy-seq (funcall phases pattern))
                                     :calibration (copy-list (%calibration device))
                                     :timestamp time
                                     :input (record-input (%input device))
                                     :simulated-p t)))
            patterns)))

(defun network-samples (matrix input gram count detection random-state uniform)
  "COUNT samples of INPUT, with the photons' internal states GRAM, through the
transfer matrix MATRIX, by the layer that INPUT belongs to.  Those of a Fock state
are counts, whatever the DETECTION."
  (cond ((gaussian-state-p input)
         (gaussian-samples (apply-network input matrix) count
                           :detection detection :random-state random-state :uniform uniform))
        ((photon-source-p input)
         (source-samples matrix input count :detection detection :random-state random-state :uniform uniform))
        (t (lossy-boson-samples matrix input count :gram gram :random-state random-state :uniform uniform))))

(defmethod detect ((device simulated-device) count &key (random-state *random-state*) uniform)
  (let ((input (injected-input 'detect device)))
    (records device
             (as-operator ('detect)
               (network-samples (device-matrix device) input (%gram device) count (%detection device)
                                random-state uniform))
             (constantly (%phases device)))))

(defmethod characterise-device ((device simulated-device)
                                &key photons (detector-noise 0) (random-state *random-state*) uniform)
  "Characterise a simulated device by the hardware layer's CHARACTERISE at
its phase setting, and record the calibration reference (:ID n :METHOD
:CHARACTERISED :TIMESTAMP time :PHOTONS photons :DETECTOR-NOISE noise),
n counting the device's characterisations from 1."
  (let* ((moduli (as-operator ('characterise-device)
                   (characterise (simulated-device-processor device) (%phases device)
                                 :photons photons :detector-noise detector-noise
                                 :random-state random-state :uniform uniform)))
         (time (timestamp 'characterise-device device)))
    (setf (%calibration device)
          (list :id (incf (%calibrations device)) :method :characterised :timestamp time
                :photons photons :detector-noise detector-noise))
    (values moduli (copy-list (%calibration device)))))

(defmethod exact-distribution ((device simulated-device))
  "For a Fock state, every pattern the detectors can report; for a photon
source, every one of the runs it keeps.  For a
Gaussian state on threshold detectors, every click pattern, and as the
second value the sum of the bounds on their rounding errors.  A Gaussian
state on number-resolving detectors has no end of patterns, so the device
signals UNSUPPORTED-OPERATION, whose description points to the gaussian
layer's GAUSSIAN-DISTRIBUTION with a photon cap."
  (network-distribution device (device-matrix device)))

(defun network-distribution (device matrix)
  "The exact distribution of what DEVICE's detectors report for its injected
input behind the transfer matrix MATRIX, as EXACT-DISTRIBUTION on a simulated
device describes it."
  (let ((input (injected-input 'exact-distribution device)))
    (cond ((photon-source-p input)
           (as-operator ('exact-distribution)
             (source-distribution matrix input :detection (%detection device))))
          ((not (gaussian-state-p input))
           (as-operator ('exact-distribution)
             (detect-distribution (lossy-output-distribution matrix input :gram (%gram device))
                                  (%detection device))))
          ((eq (%detection device) :threshold)
           (as-operator ('exact-distribution)
             (gaussian-distribution (apply-network input matrix) :detection :threshold)))
          (t (error 'unsupported-operation
                    :operator 'exact-distribution :device (device-name device)
                    :operation (joined "EXACT-DISTRIBUTION of a Gaussian input on number-resolving "
                                       "detectors, whose patterns never end; for the table up to a "
                                       "photon cap, with the probability left out, call "
                                       "GAUSSIAN-DISTRIBUTION with :PHOTONS on the state after "
                                       "the device's transfer matrix (APPLY-NETWORK)"))))))

(defmethod device-input-types ((device simulated-device))
  "Fock states, Gaussian states and photon sources."
  (list :fock :gaussian :source))

(defmethod device-universal-p ((device simulated-device))
  "True: both of the hardware layer's layouts, Clements and Reck, realise
any unitary."
  t)

(defmethod device-photon-limit ((device simulated-device) &key gram)
  "*PHOTON-LIMIT* for indistinguishable photons.  With GRAM, no more than
*DISTINGUISHABILITY-LIMIT*, which bounds EXACT-DISTRIBUTION and any input
with two photons in one mode that partly overlap."
  (if gram
      (min *photon-limit* *distinguishability-limit*)
      *photon-limit*))

;;; ------------------------------------------------------------------
;;; A simulated device with feed-forward (ROADMAP.md, 0.7.0)
;;;
;;; The device's processor is the first network.  A control unit then reads
;;; detectors and sets the phase shifters of one more mesh for each step.  Such
;;; a mesh, on k modes with the phase shifters before the beam splitters, has
;;; k (k - 1) of them and gives any unitary up to a phase on each of its outputs.
;;; So does a processor of the :PS-THEN-TBS convention; one of :TBS-THEN-PS gives
;;; it up to phases on its inputs, which photons can't tell.  An output's phase
;;; doesn't matter when the mode is read next.  When a later step takes the
;;; mode, its mesh is set to undo the phase, so what the light meets is the
;;; networks as they were asked for.
;;;
;;; So the simulation runs the networks asked for, behind the processor's
;;; transfer matrix with its outputs' phases taken off, and only the phases
;;; written into the records follow each mesh.  The later meshes are ideal.

(defclass feed-forward-device (simulated-device)
  ((control :initarg :control :reader feed-forward-device-control
            :documentation "The hardware layer's control unit that reads the detectors and sets the meshes.")
   (steps :initform '() :accessor %steps
          :documentation "The steps set, property lists as MAKE-ADAPTIVE-PROGRAM takes them.")
   (turns :initform nil :accessor %turns
          :documentation "The phase of each output of the processor against the network it was
programmed to, a vector of complex numbers of modulus 1, or NIL for none."))
  (:documentation "A simulated device whose detectors decide, mid-run, what
the light left goes through.  See MAKE-FEED-FORWARD-DEVICE."))

(setf (documentation 'feed-forward-device-control 'function)
      "The hardware layer's control unit of a feed-forward device.")

(defun make-feed-forward-device (processor &key name (detection :number-resolving) phases
                                                (clock #'get-universal-time) (control (make-control-unit)))
  "A simulated device with feed-forward: MAKE-SIMULATED-DEVICE's on PROCESSOR
with NAME, DETECTION, PHASES and CLOCK, and CONTROL, a control unit of the
hardware layer, by default one without limits or delay.  Until
PROGRAM-FEED-FORWARD gives it steps, it does what that device does, bit for
bit."
  (unless (control-unit-p control)
    (argument-fail 'make-feed-forward-device 'control control "a control unit (MAKE-CONTROL-UNIT)"))
  (change-class (as-operator ('make-feed-forward-device)
                  (make-simulated-device processor :name name :detection detection :phases phases :clock clock))
                'feed-forward-device :control control))

(defun step-shifters (step)
  "The number of phase shifters that STEP's mesh has."
  (let ((modes (length (getf step :to))))
    (* modes (1- modes))))

(defun check-control (control steps)
  "Signal ARGUMENT-ERROR from PROGRAM-FEED-FORWARD unless CONTROL has the inputs
and the outputs that STEPS need: an input for each mode read before the last
network is chosen, and an output for each phase shifter of the meshes."
  (let ((inputs (loop for step in steps
                      for read = (length (getf step :read))
                      sum read into total
                      when (getf step :to) maximize total))
        (outputs (loop for step in steps sum (step-shifters step))))
    (flet ((check (needed limit what)
             (when (and limit (> needed limit))
               (argument-fail 'program-feed-forward 'steps steps
                              (format nil "steps that need at most the control unit's ~D ~A, not ~D" limit what needed)))))
      (check (or inputs 0) (control-unit-inputs control) "inputs, one for each mode read")
      (check outputs (control-unit-outputs control)
             "outputs, k (k - 1) for a network of k modes"))))

(defmethod program-feed-forward ((device feed-forward-device) steps)
  "Set the steps of a simulated device, as long as its control unit can read
the modes and set the phase shifters they need."
  (let ((steps (as-operator ('program-feed-forward)
                 (adaptive-program-steps
                  (make-adaptive-program (identity-matrix (device-modes device)) steps)))))
    (check-control (feed-forward-device-control device) steps)
    (setf (%steps device) steps)
    (mapcar #'copy-list steps)))

(defmethod set-phases :after ((device feed-forward-device) drives)
  "The network is now what the phases give."
  (declare (ignore drives))
  (setf (%turns device) nil))

(defmethod program-device ((device feed-forward-device) target &key (iterations 20))
  "Also work out the phase of each output of the processor against TARGET, for
the meshes of the steps to undo."
  (multiple-value-prog1 (call-next-method device target :iterations iterations)
    (when (eq (processor-convention (simulated-device-processor device)) :ps-then-tbs)
      (setf (%turns device)
            (output-turns (device-matrix device) (if (mesh-p target) (mesh-unitary target) target))))))

(defun output-turns (transfer target)
  "The phase, as a complex number of modulus 1, that takes each row of TARGET
closest to that of TRANSFER; 1 where they share no light."
  (let ((n (array-dimension target 0)))
    (map 'vector
         (lambda (overlap) (if (> (abs overlap) 1d-120) (/ overlap (abs overlap)) #C(1d0 0d0)))
         (loop for i below n
               collect (loop for j below n
                             sum (* (flushed (aref transfer i j)) (conjugate (flushed (aref target i j)))))))))

(defun flushed (z)
  "The complex double-float Z with each part below 1e-120 set to 0."
  (flet ((part (x) (if (< (abs x) 1d-120) 0d0 x)))
    (complex (part (realpart z)) (part (imagpart z)))))

(defun first-network (device)
  "The transfer matrix of DEVICE's processor without its outputs' phases
against the network it was programmed to."
  (let ((transfer (device-matrix device)) (turns (%turns device)))
    (when turns
      (setf transfer (copy-matrix transfer))
      (dotimes (i (array-dimension transfer 0))
        (dotimes (j (array-dimension transfer 1))
          (setf (aref transfer i j) (* (conjugate (aref turns i)) (flushed (aref transfer i j)))))))
    transfer))

(defun remembered (operator network size)
  "The step function NETWORK, called once for each record, whose results are
checked to be NIL or unitary matrices of SIZE rows."
  (let ((known (make-hash-table :test #'equal)))
    (lambda (record)
      (multiple-value-bind (chosen found) (gethash record known)
        (if found
            chosen
            (setf (gethash (copy-list record) known)
                  (let ((matrix (funcall network record)))
                    (when (and (complex-matrix-p matrix) (equal (array-dimensions matrix) (list size size)))
                      (ensure-unitary matrix :operator operator))
                    matrix)))))))

(defun running-program (operator device)
  "The adaptive program that DEVICE runs, its control unit's delay included,
and its steps, whose functions are the caller's, called once for each record."
  (let* ((waits (control-unit-transmission (feed-forward-device-control device)))
         (steps (mapcar (lambda (step)
                          (destructuring-bind (&key read transmission to network) step
                            (if network
                                (list :read read :transmission (* waits transmission) :to to
                                      :network (remembered operator network (length to)))
                                step)))
                        (%steps device))))
    (values (as-operator (operator)
              (make-adaptive-program (first-network device) steps :detection (%detection device)))
            steps)))

(defun mesh-setting (unitary)
  "The phases, in radians, that set an ideal mesh to UNITARY, and the phase that
it leaves on each output, a vector of complex numbers of modulus 1."
  (let ((modes (array-dimension unitary 0)))
    (if (< modes 2)
        (values #() (vector (conjugate (aref unitary 0 0))))
        (let* ((processor (make-processor modes :convention :ps-then-tbs))
               (drives (mesh-drives processor (clements-decomposition unitary :convention :ps-then-tbs))))
          (values drives (output-turns (transfer-matrix processor drives) unitary))))))

(defun run-phases (device steps)
  "A function from what DEVICE's detectors report to the phases of that run:
the processor's drives, and after them the phases of each of STEPS' meshes."
  (let ((known (make-hash-table :test #'equal))
        (drives (%phases device))
        (first-turns (loop for turn across (or (%turns device) #())
                           for mode from 0
                           collect (cons mode turn))))
    (labels ((after (pattern steps record turns)
               ;; TURNS holds, by mode, a phase that a mesh left
               (if (null steps)
                   '()
                   (destructuring-bind (&key read to network &allow-other-keys) (first steps)
                     (let ((record (append record (mapcar (lambda (m) (nth m pattern)) read))))
                       (if (null network)
                           (after pattern (rest steps) record turns)
                           (let ((size (length to)) (chosen (funcall network record)))
                             (multiple-value-bind (phases left)
                                 (mesh-setting (turned-back (or chosen (identity-matrix size)) to turns))
                               (cons phases
                                     (after pattern (rest steps) record
                                            (append (map 'list #'cons to left) turns))))))))))
             (read-modes () (loop for step in steps append (getf step :read))))
      (let ((modes (read-modes)))
        (lambda (pattern)
          (let ((record (mapcar (lambda (m) (nth m pattern)) modes)))
            (or (gethash record known)
                (setf (gethash record known)
                      (apply #'concatenate 'simple-vector drives (after pattern steps '() first-turns))))))))))

(defun turned-back (matrix modes turns)
  "MATRIX on MODES behind the inverse of the phases that TURNS, an alist by
mode whose first entries count, holds."
  (let ((result (copy-matrix matrix)))
    (loop for mode in modes
          for j from 0
          for turn = (cdr (assoc mode turns))
          when turn
            do (dotimes (i (length modes))
                 (setf (aref result i j) (* (flushed (aref result i j)) (conjugate turn)))))
    result))

(defmethod detect ((device feed-forward-device) count &key (random-state *random-state*) uniform)
  "With steps set, each record's phases are those of its own run: the
processor's drives, and then for each step with a network the phases of its
mesh, in radians.  Counted photons or clicks of a Gaussian state can't be drawn
then, so the device signals UNSUPPORTED-OPERATION."
  (let ((input (injected-input 'detect device)))
    (cond ((null (%steps device)) (call-next-method))
          ((gaussian-state-p input)
           (error 'unsupported-operation
                  :operator 'detect :device (device-name device)
                  :operation (joined "DETECT of a Gaussian input with feed-forward; for single "
                                     "outcomes and tables, call ADAPTIVE-PROBABILITY and "
                                     "ADAPTIVE-DISTRIBUTION")))
          (t (multiple-value-bind (program steps) (running-program 'detect device)
               (records device
                        (as-operator ('detect)
                          (adaptive-samples program input count :gram (%gram device) :random-state random-state
                                                                :uniform uniform))
                        (run-phases device steps)))))))

(defmethod exact-distribution ((device feed-forward-device))
  "With steps set, the distribution over all their paths.  As without them, a
Gaussian state's photon counts have no end, so the device signals
UNSUPPORTED-OPERATION for them."
  (let ((input (injected-input 'exact-distribution device)))
    (if (or (null (%steps device))
            (and (gaussian-state-p input) (eq (%detection device) :number-resolving)))
        (call-next-method)
        (let ((program (running-program 'exact-distribution device)))
          (as-operator ('exact-distribution) (adaptive-distribution program input :gram (%gram device)))))))

(defmethod device-photon-limit ((device feed-forward-device) &key gram)
  "That of a simulated device, and with steps set no more than
*DISTINGUISHABILITY-LIMIT*, which bounds EXACT-DISTRIBUTION with loss."
  (declare (ignore gram))
  (if (%steps device)
      (min (call-next-method) *distinguishability-limit*)
      (call-next-method)))

;;; ------------------------------------------------------------------
;;; A simulated device of delay loops (ROADMAP.md, 0.8.0)
;;;
;;; The device is a machine of the time-bins layer, whose phases are the settings
;;; of its switches.  Photons, photon sources and light described bin by bin are
;;; sampled as they go through its loops; what that sampler doesn't take, photons
;;; with a Gram matrix and Gaussian states, goes through the machine's transfer
;;; matrix, as on every simulated device.  It has no processor of the hardware
;;; layer, so its class stands beside SIMULATED-DEVICE, not under it.

(defclass time-bin-device (device)
  ((machine :initarg :machine :accessor %machine
            :documentation "The time-bins layer's machine, with its switches as they are set now.")
   (detection :initarg :detection :reader %detection
              :documentation "What the detectors report: :NUMBER-RESOLVING or :THRESHOLD.")
   (input :initform nil :accessor %input
          :documentation "The light injected, or NIL.")
   (gram :initform nil :accessor %gram
         :documentation "The Gram matrix of the photons injected, or NIL.")
   (calibration :initarg :calibration :accessor %calibration
                :documentation "The calibration reference in effect, a property list.")
   (clock :initarg :clock :reader %clock
          :documentation "A function of no arguments returning a universal time."))
  (:documentation "A device simulated on a processor of delay loops.  See
MAKE-TIME-BIN-DEVICE."))

(defun make-time-bin-device (machine &key name (detection :number-resolving) (clock #'get-universal-time))
  "A simulated device on MACHINE, a machine of the time-bins layer, whose modes
are the bins of its rails and whose phases are the settings of its switches, as
TIME-BIN-MACHINE-PHASES orders them.  It has detectors of the type DETECTION
(:NUMBER-RESOLVING, the default, or :THRESHOLD) and is named NAME, a string, by
default \"Simulated \" and the machine's name, or \"Simulated time-bin device\" for
a machine without one.  CLOCK stamps its records, as for MAKE-SIMULATED-DEVICE.

It takes Fock states, Gaussian states, photon sources and light described bin by
bin, :BINS among its input types.  PROGRAM-DEVICE is for machines of one rail with
nothing but emptied loops, and signals ARGUMENT-ERROR for a network that the loops
can't make: it never sets them to another one.  The device can't be
characterised, and has no feed-forward."
  (unless (time-bin-machine-p machine)
    (argument-fail 'make-time-bin-device 'machine machine "a machine of the time-bins layer"))
  (unless (or (null name) (stringp name))
    (argument-fail 'make-time-bin-device 'name name "NIL or a string"))
  (unless (member detection (detection-types))
    (argument-fail 'make-time-bin-device 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
  (unless (functionp clock)
    (argument-fail 'make-time-bin-device 'clock clock "a function returning a universal time"))
  (let ((label (time-bin-machine-name machine)))
    (make-instance 'time-bin-device
                   :name (or name (joined "Simulated " (if (string= label "") "time-bin device" label)))
                   :machine machine :detection detection :clock clock
                   :calibration (list :id 0 :method :model :processor label))))

(defun time-bin-device-machine (device)
  "The time-bins layer's machine that DEVICE, a time-bin device, simulates, with
its switches as they are set now."
  (unless (typep device 'time-bin-device)
    (argument-fail 'time-bin-device-machine 'device device "a time-bin device"))
  (%machine device))

(defmethod device-modes ((device time-bin-device))
  (time-bin-machine-modes (%machine device)))

(defmethod device-detection ((device time-bin-device))
  (%detection device))

(defmethod device-simulated-p ((device time-bin-device))
  t)

(defmethod device-phases ((device time-bin-device))
  (time-bin-machine-phases (%machine device)))

(defmethod device-calibration ((device time-bin-device))
  (copy-list (%calibration device)))

(defmethod device-input-types ((device time-bin-device))
  "Fock states, Gaussian states, photon sources and light described bin by bin."
  (list :fock :gaussian :source :bins))

(defmethod device-operations ((device time-bin-device))
  "The operations that the class has methods for, and PROGRAM-DEVICE only when
the machine is one that PROGRAM-TIME-BINS takes."
  (if (programmable-p (%machine device))
      (call-next-method)
      (remove 'program-device (call-next-method))))

(defmethod device-universal-p ((device time-bin-device))
  "True for a machine of one rail with nothing but emptied loops of length 1, at
least one fewer than its bins: they contain a triangle of beam splitters."
  (let ((machine (%machine device)))
    (and (programmable-p machine)
         (every (lambda (loop) (= 1 (delay-loop-length loop))) (time-bin-machine-stages machine))
         (>= (length (time-bin-machine-stages machine)) (1- (time-bin-machine-bins machine))))))

(defmethod device-photon-limit ((device time-bin-device) &key gram)
  "The photons up to which every input stays within *AMPLITUDE-LIMIT* while it
goes through the loops, and within *PHOTON-LIMIT*, which bounds
EXACT-DISTRIBUTION; with GRAM within *DISTINGUISHABILITY-LIMIT* too, as on a
simulated device.  DETECT goes far beyond it for photons spread over the bins."
  (min *photon-limit*
       (if gram *distinguishability-limit* (photons-that-fit (%machine device)))))

(defmethod set-phases ((device time-bin-device) drives)
  (setf (%machine device) (as-operator ('set-phases) (time-bin-machine-at (%machine device) drives)))
  (device-phases device))

(defparameter *made-distance* 1d-6
  "The distance from a target, as TIME-BIN-SETTINGS measures it, up to which a
time-bin device counts it as made.")

(defmethod program-device ((device time-bin-device) target &key (iterations 100))
  "Set the switches of a time-bin device by PROGRAM-TIME-BINS with ITERATIONS steps
to make TARGET, a unitary or a mesh, whose unitary is taken.  Returns the drives and
their distance from TARGET, which is at most 1e-6: for a target that the loops
aren't found to make, it signals ARGUMENT-ERROR and leaves the device as it was."
  (let ((machine (%machine device)))
    (unless (programmable-p machine)
      (unsupported 'program-device device))
    (multiple-value-bind (programmed distance)
        (as-operator ('program-device)
          (program-time-bins machine (if (mesh-p target) (mesh-unitary target) target) :iterations iterations))
      (when (> distance *made-distance*)
        (argument-fail 'program-device 'target target
                       (format nil "a network that the device's loops can make; the nearest found is at a distance of ~,3E"
                               distance)))
      (setf (%machine device) programmed)
      (values (device-phases device) distance))))

(defmethod inject ((device time-bin-device) input &key gram)
  "Inject a Fock state, with or without GRAM, or a Gaussian state, a photon source
or light described bin by bin of the device's modes, without GRAM."
  (let ((modes (device-modes device)))
    (cond ((and (fock-state-p input) (= (length input) modes))
           ;; no samples, but every check of the input and GRAM
           (handler-bind ((method-substituted #'muffle-warning))
             (when gram
               (as-operator ('inject) (lossy-boson-samples (identity-matrix modes) input 0 :gram gram)))))
          ((not (or (and (gaussian-state-p input) (= (gaussian-modes input) modes))
                    (and (photon-source-p input) (= (photon-source-modes input) modes))
                    (and (bin-light-p input) (= (bin-light-modes input) modes))))
           (argument-fail 'inject 'input input
                          (format nil "a Fock state, a Gaussian state, a photon source or light described bin by bin, of ~D modes" modes)))
          (gram
           (argument-fail 'inject 'gram gram "NIL: only a Fock state takes a Gram matrix")))
    (setf (%input device) (record-input input) (%gram device) gram)
    input))

(defun by-matrix-p (input gram)
  "True when a time-bin device sends INPUT through its machine's matrix."
  (or gram (gaussian-state-p input)))

(defmethod detect ((device time-bin-device) count &key (random-state *random-state*) uniform)
  (let ((input (injected-input 'detect device)))
    (records device
             (as-operator ('detect)
               (if (by-matrix-p input (%gram device))
                   (network-samples (time-bin-matrix (%machine device)) input (%gram device) count
                                    (%detection device) random-state uniform)
                   (time-bin-samples (%machine device) input count :detection (%detection device)
                                                                   :random-state random-state :uniform uniform)))
             (constantly (device-phases device)))))

(defmethod exact-distribution ((device time-bin-device))
  "For light described bin by bin, TIME-BIN-DISTRIBUTION's, whose second value
bounds what its cut can change; for any other input, that of the machine's
matrix, as on a simulated device."
  (let ((input (injected-input 'exact-distribution device)))
    (if (bin-light-p input)
        (as-operator ('exact-distribution)
          (time-bin-distribution (%machine device) input :detection (%detection device)))
        (network-distribution device (time-bin-matrix (%machine device))))))

;;; ------------------------------------------------------------------
;;; F8.3  Sample records

(defstruct (sample-record (:constructor %make-sample-record) (:copier nil))
  "One run of a device: what its detectors reported, and where, when and
how.  See MAKE-SAMPLE-RECORD."
  (pattern '() :type list :read-only t)
  (detection :number-resolving :read-only t)
  (device "" :type string :read-only t)
  (phases #() :type simple-vector :read-only t)
  (calibration '() :type list :read-only t)
  (timestamp 0 :type integer :read-only t)
  (input '() :type (or list gaussian-state photon-source bin-light) :read-only t)
  (simulated-p t :read-only t))

(setf (documentation 'sample-record-pattern 'function) "What the detectors reported in each mode: counts for number-resolving detection, 1 or 0 for threshold detection."
      (documentation 'sample-record-detection 'function) "The detector model: :NUMBER-RESOLVING or :THRESHOLD."
      (documentation 'sample-record-device 'function) "The name of the device that made the record."
      (documentation 'sample-record-phases 'function) "The device's phase setting, a vector of its drives."
      (documentation 'sample-record-calibration 'function) "The calibration reference in effect, a property list."
      (documentation 'sample-record-timestamp 'function) "When the record was made, a universal time."
      (documentation 'sample-record-input 'function) "The input injected: a Fock state, a Gaussian state, a photon source or light described bin by bin."
      (documentation 'sample-record-simulated-p 'function) "True when a simulated device made the record, false for a live one.")

(setf (documentation 'sample-record-p 'function) "True when the argument is a sample record.")

(defun make-sample-record (&key pattern (detection :number-resolving) (device "") (phases #())
                                (calibration '()) (timestamp 0) input (simulated-p t))
  "A sample record, for a device implementation to return from DETECT:
PATTERN, a list of non-negative integers (each 0 or 1 for :THRESHOLD
detection); DETECTION; DEVICE, a string; PHASES, a sequence of reals,
kept as a vector of double-floats; CALIBRATION, a property list;
TIMESTAMP, a universal time; INPUT, a Fock state, a Gaussian state, a photon
source or light described bin by bin, of as many modes as PATTERN; and
SIMULATED-P, true or false."
  (unless (fock-state-p pattern)
    (argument-fail 'make-sample-record 'pattern pattern "a list of non-negative integers"))
  (unless (member detection (detection-types))
    (argument-fail 'make-sample-record 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
  (when (and (eq detection :threshold) (notevery (lambda (n) (<= n 1)) pattern))
    (argument-fail 'make-sample-record 'pattern pattern "a list of 0s and 1s, for threshold detection"))
  (unless (stringp device)
    (argument-fail 'make-sample-record 'device device "a string"))
  (unless (and (or (vectorp phases) (proper-list-p phases))
               (every (lambda (p)
                        (and (realp p) (<= (- most-positive-double-float) p most-positive-double-float)))
                      phases))
    (argument-fail 'make-sample-record 'phases phases "a sequence of reals of double-float range"))
  (unless (and (proper-list-p calibration) (evenp (length calibration)))
    (argument-fail 'make-sample-record 'calibration calibration "a property list"))
  (unless (typep timestamp '(integer 0))
    (argument-fail 'make-sample-record 'timestamp timestamp "a universal time"))
  (unless (eql (length pattern)
               (cond ((gaussian-state-p input) (gaussian-modes input))
                     ((photon-source-p input) (photon-source-modes input))
                     ((bin-light-p input) (bin-light-modes input))
                     ((fock-state-p input) (length input))))
    (argument-fail 'make-sample-record 'input input
                   "a Fock state, a Gaussian state, a photon source or light described bin by bin, of as many modes as PATTERN"))
  (%make-sample-record :pattern (copy-list pattern) :detection detection :device device
                       :phases (map 'simple-vector (lambda (d) (coerce d 'double-float)) phases)
                       :calibration (copy-list calibration) :timestamp timestamp
                       :input (record-input input) :simulated-p (and simulated-p t)))

(defun records-distribution (records)
  "The probability table of RECORDS, a non-empty list of sample records of
one detector model and as many modes: each pattern reported, with the
fraction of the records that report it, in pattern order, as the
sampling layer's SAMPLE-DISTRIBUTION gives it."
  (unless (and (consp records) (proper-list-p records) (every #'sample-record-p records)
               (let ((first (first records)))
                 (every (lambda (r) (and (eq (sample-record-detection r) (sample-record-detection first))
                                         (= (length (sample-record-pattern r))
                                            (length (sample-record-pattern first)))))
                        records)))
    (argument-fail 'records-distribution 'records records
                   "a non-empty list of sample records of one detector model and as many modes"))
  (sample-distribution (mapcar #'sample-record-pattern records)))
