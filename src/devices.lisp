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

(defgeneric inject (device input &key gram)
  (:documentation "Set the light DEVICE takes: the Fock state INPUT, with
the photons' internal states given by GRAM as for the photons layer, or,
on a device whose DEVICE-INPUT-TYPES include :GAUSSIAN, the Gaussian
state INPUT of the gaussian layer, or, where they include :SOURCE, the
photon source INPUT of the sources layer, both with no GRAM.  Returns
INPUT.")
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
    (device-calibration . 1) (set-phases . 2) (program-device . 2) (inject . 2) (detect . 2)
    (characterise-device . 1) (exact-distribution . 1))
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
0.3.0, :GAUSSIAN for Gaussian states of the gaussian layer, and, since
0.5.0, :SOURCE for photon sources of the sources layer.")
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
  "INPUT as a sample record keeps it: a fresh copy of a Fock state, a
Gaussian state or a photon source as it is, since nothing changes one."
  (if (listp input) (copy-list input) input))

(defun injected-input (operator device)
  "DEVICE's injected input, or an ARGUMENT-ERROR from OPERATOR."
  (or (%input device)
      (argument-fail operator 'device device "a device with an input injected (INJECT)")))

(defmethod detect ((device simulated-device) count &key (random-state *random-state*) uniform)
  (let ((input (injected-input 'detect device)))
    (let* ((detection (%detection device))
           (patterns (as-operator ('detect)
                       (cond ((gaussian-state-p input)
                              (gaussian-samples (apply-network input (device-matrix device)) count
                                                :detection detection :random-state random-state
                                                :uniform uniform))
                             ((photon-source-p input)
                              (source-samples (device-matrix device) input count
                                              :detection detection :random-state random-state
                                              :uniform uniform))
                             (t (lossy-boson-samples (device-matrix device) input count
                                                     :gram (%gram device) :random-state random-state
                                                     :uniform uniform)))))
           (time (timestamp 'detect device))
           (phases (%phases device)))
      (mapcar (lambda (pattern)
                (%make-sample-record :pattern (detect-pattern pattern detection)
                                     :detection detection
                                     :device (device-name device)
                                     :phases (copy-seq phases)
                                     :calibration (copy-list (%calibration device))
                                     :timestamp time
                                     :input (record-input input)
                                     :simulated-p t))
              patterns))))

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
  (let ((input (injected-input 'exact-distribution device)))
    (cond ((photon-source-p input)
           (as-operator ('exact-distribution)
             (source-distribution (device-matrix device) input :detection (%detection device))))
          ((not (gaussian-state-p input))
           (as-operator ('exact-distribution)
             (detect-distribution (lossy-output-distribution (device-matrix device) input
                                                             :gram (%gram device))
                                  (%detection device))))
          ((eq (%detection device) :threshold)
           (as-operator ('exact-distribution)
             (gaussian-distribution (apply-network input (device-matrix device)) :detection :threshold)))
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
  (input '() :type (or list gaussian-state photon-source) :read-only t)
  (simulated-p t :read-only t))

(setf (documentation 'sample-record-pattern 'function) "What the detectors reported in each mode: counts for number-resolving detection, 1 or 0 for threshold detection."
      (documentation 'sample-record-detection 'function) "The detector model: :NUMBER-RESOLVING or :THRESHOLD."
      (documentation 'sample-record-device 'function) "The name of the device that made the record."
      (documentation 'sample-record-phases 'function) "The device's phase setting, a vector of its drives."
      (documentation 'sample-record-calibration 'function) "The calibration reference in effect, a property list."
      (documentation 'sample-record-timestamp 'function) "When the record was made, a universal time."
      (documentation 'sample-record-input 'function) "The input injected: a Fock state, a Gaussian state or a photon source."
      (documentation 'sample-record-simulated-p 'function) "True when a simulated device made the record, false for a live one.")

(setf (documentation 'sample-record-p 'function) "True when the argument is a sample record.")

(defun make-sample-record (&key pattern (detection :number-resolving) (device "") (phases #())
                                (calibration '()) (timestamp 0) input (simulated-p t))
  "A sample record, for a device implementation to return from DETECT:
PATTERN, a list of non-negative integers (each 0 or 1 for :THRESHOLD
detection); DETECTION; DEVICE, a string; PHASES, a sequence of reals,
kept as a vector of double-floats; CALIBRATION, a property list;
TIMESTAMP, a universal time; INPUT, a Fock state, a Gaussian state or a
photon source of as many modes as PATTERN; and SIMULATED-P, true or false."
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
                     ((fock-state-p input) (length input))))
    (argument-fail 'make-sample-record 'input input
                   "a Fock state, a Gaussian state or a photon source of as many modes as PATTERN"))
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
