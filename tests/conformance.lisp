;;;; tests/conformance.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the conformance suite (ROADMAP.md, 0.2.0).  Devices that keep the
;;; protocol's promises must pass it, and a device that breaks one promise
;;; must fail the test that states it.

(defsuite conformance :parent all :documentation "The conformance suite of the device protocol: simulated devices and a device written outside the library pass it, and devices broken in one way each fail the test aimed at that way.")

(defparameter *conformance-tests*
  (mapcar #'test-name (list-tests 'cl-photonic/conformance:device-conformance))
  "The names of the conformance suite's tests.")

(defun outcomes (report status)
  "The names of REPORT's tests that ended with one of STATUS, a list."
  (loop for result in (report-results report)
        when (member (result-status result) status)
          collect (result-name result)))

(defparameter *feed-forward-tests*
  '("FEED-FORWARD-CAN-BE-TAKEN-BACK" "FEED-FORWARD-DISTRIBUTION-IS-ONE" "FEED-FORWARD-FOLLOWS-THE-READING"
    "FEED-FORWARD-RECORDS-ARE-COMPLETE" "FEED-FORWARD-SAMPLES-FIT-THE-DISTRIBUTION")
  "The names of the tests that devices without feed-forward skip.")

(defparameter *bins-tests*
  '("BINS-DISTRIBUTION-IS-ONE" "BINS-RECORDS-ARE-COMPLETE" "BINS-SAMPLES-FIT-THE-DISTRIBUTION")
  "The names of the tests that devices skip which don't take light described bin
by bin.")

(defun expect-conformance (description make-device skipped &rest keys &key feed-forward bins &allow-other-keys)
  "Expect the devices MAKE-DEVICE makes to pass the conformance suite, with
the tests named by the strings SKIPPED and no others skipped, but for those of
*FEED-FORWARD-TESTS*, skipped unless FEED-FORWARD, and those of *BINS-TESTS*,
skipped unless BINS.  The other KEYS are passed to CHECK-DEVICE."
  (setf keys (copy-list keys)
        skipped (union skipped (append (if feed-forward '() *feed-forward-tests*) (if bins '() *bins-tests*))
                       :test #'string=))
  (remf keys :feed-forward)
  (remf keys :bins)
  (let ((report (apply #'cl-photonic/conformance:check-device make-device :stream nil keys)))
    (expect-equal '() (outcomes report '(:failed :errored :exited)) :description (format nil "~A: nothing fails" description))
    (expect-equal (sort (copy-list skipped) #'string<)
                  (sort (mapcar #'symbol-name (outcomes report '(:skipped))) #'string<)
                  :description (format nil "~A: what is skipped" description))))

;;; ------------------------------------------------------------------
;;; Devices that conform

(deftest simulated-devices-conform (:suite conformance :claim "Simulated devices pass the conformance suite with both layouts, conventions and detector models, with loss and with one to three photons, and with coupler errors at a tolerance that allows for them, Gaussian input included; only the time limit, which they don't declare, is skipped, and with number-resolving detectors the fit of Gaussian samples, which has no table to compare with")
  (flet ((conforms (description processor detection &rest keys)
           (apply #'expect-conformance description
                  (lambda () (make-simulated-device processor :detection detection))
                  (if (eq detection :threshold)
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT")
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION"))
                  :trials 5 :runs 500 :seed 1 keys)))
    (conforms "three modes" (make-processor 3) :number-resolving :photons 3)
    (conforms "clicks, Reck, phase shifters first"
              (make-processor 3 :layout :reck :convention :ps-then-tbs) :threshold)
    (conforms "loss" (make-processor 2 :facet-loss 1 :propagation-loss 1/10 :path-lengths 2 :excess-loss 3/10)
              :number-resolving)
    (conforms "coupler errors" (make-processor 2 :coupler-errors '(0.01d0 0.01d0)) :number-resolving
              :photons 1 :tolerance 0.05d0)))

(deftest the-quix-device-conforms (:suite conformance :claim "The simulated device on QuiX's 20-mode preset passes the conformance suite")
  (expect-conformance "QuiX" #'make-quix-device
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION")
                      :trials 1 :runs 200 :photons 1 :seed 1))

(deftest the-altair-device-conforms (:suite conformance :claim "The simulated device on Quandela's 20-mode Altair preset passes the conformance suite")
  (expect-conformance "Altair" (lambda () (make-quandela-device :altair))
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION")
                      :trials 1 :runs 200 :photons 1 :seed 1))

(deftest feed-forward-devices-conform (:suite conformance :claim "Simulated devices with feed-forward pass the conformance suite, its tests of feed-forward included, with both layouts, conventions and detector models, with loss, and behind QuiX's control unit, whose delay costs light; one whose control unit reads nothing has those tests skipped that need a step")
  (flet ((conforms (description control &rest keys &key (layout :clements) (convention :tbs-then-ps)
                                                     (detection :number-resolving) (loss 0) &allow-other-keys)
           (setf keys (copy-list keys))
           (dolist (key '(:layout :convention :detection :loss)) (remf keys key))
           (apply #'expect-conformance description
                  (lambda ()
                    (make-feed-forward-device
                     (make-processor 3 :layout layout :convention convention :excess-loss loss)
                     :detection detection :control control))
                  (if (eq detection :threshold)
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT")
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION"))
                  :trials 5 :runs 500 :seed 1 keys)))
    (conforms "three modes" (make-control-unit) :feed-forward t)
    (conforms "phase shifters first, with loss, behind QuiX's unit" (quix-control-unit)
              :convention :ps-then-tbs :loss 1/2 :feed-forward t)
    (conforms "clicks, Reck" (make-control-unit :inputs 1 :outputs 2)
              :layout :reck :convention :ps-then-tbs :detection :threshold :feed-forward t)
    (conforms "a unit without inputs" (make-control-unit :inputs 0))))

(deftest time-bin-devices-conform (:suite conformance :claim "Simulated devices of delay loops pass the conformance suite, its tests of light described bin by bin included: a universal one, one of loops 1 and 2 with loss and phases, one that clicks, and one of two rails, which can't be programmed and has the tests of that skipped")
  (flet ((conforms (description machine detection &rest skipped)
           (expect-conformance description (lambda () (make-time-bin-device machine :detection detection))
                               (append '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "CHARACTERISATION-IS-RECORDED")
                                       (if (eq detection :threshold) '() '("GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION"))
                                       skipped)
                               :trials 5 :runs 400 :seed 1 :bins t))
         (balanced (length count &rest options)
           (apply #'make-delay-loop length (make-list count :initial-element 0.8d0) options)))
    (conforms "universal" (make-time-bin-machine 3 (list (balanced 1 2) (balanced 1 2))) :number-resolving)
    (conforms "loops 1 and 2"
              (make-time-bin-machine 4 (list (balanced 1 3 :switch-transmission 0.9 :phase 1)
                                             (balanced 2 2 :trip-transmission 0.8)))
              :number-resolving "PROGRAMMING-REACHES-THE-TARGET" "PROGRAMMED-PHOTONS-GO-WHERE-SENT")
    (conforms "clicks" (make-time-bin-machine 3 (list (balanced 1 2)) :transmission 0.7) :threshold
              "PROGRAMMING-REACHES-THE-TARGET" "PROGRAMMED-PHOTONS-GO-WHERE-SENT")
    (conforms "two rails"
              (make-time-bin-machine 2 (list (make-rail-network (beam-splitter 1/2)) (balanced 1 2 :rail 1 :ends :open)
                                             (make-rail-network (beam-splitter 1/2)))
                                     :rails 2)
              :number-resolving "PROGRAMMING-REACHES-THE-TARGET" "PROGRAMMED-PHOTONS-GO-WHERE-SENT")))

(defclass fixed-chip (device)
  ((input :initform nil :accessor fixed-chip-input
          :documentation "The Fock state injected."))
  (:documentation "A device written outside the library, as a vendor's driver
would be: three modes that send each photon on to the next mode, with no
phases to set, two photons at most and a time limit."))

(defmethod device-modes ((device fixed-chip))
  "Three modes."
  3)

(defmethod device-detection ((device fixed-chip))
  "Detectors that count photons."
  :number-resolving)

(defmethod device-simulated-p ((device fixed-chip))
  "Said to be live, so that it is checked as a live device is."
  nil)

(defmethod device-photon-limit ((device fixed-chip) &key gram)
  "Two photons, whatever their internal states."
  (declare (ignore gram))
  2)

(defmethod device-time-limit ((device fixed-chip))
  "A minute."
  60)

(defmethod inject ((device fixed-chip) input &key gram)
  "Take a Fock state of three modes and at most two photons."
  (declare (ignore gram))
  (unless (and (fock-state-p input) (= (length input) 3))
    (error 'argument-error :operator 'inject :name 'input :value input :expected "a Fock state of 3 modes"))
  (when (> (photon-count input) 2)
    (error 'photon-limit-exceeded :operator 'inject :photons (photon-count input) :limit 2))
  (setf (fixed-chip-input device) input))

(defmethod detect ((device fixed-chip) count &key random-state uniform)
  "COUNT records of the injected input, moved on by one mode."
  (declare (ignore random-state uniform))
  (unless (typep count '(integer 0))
    (error 'argument-error :operator 'detect :name 'count :value count :expected "a non-negative integer"))
  (destructuring-bind (a b c) (fixed-chip-input device)
    (loop repeat count
          collect (make-sample-record :pattern (list c a b) :device (device-name device) :timestamp 3975000000
                                      :input (fixed-chip-input device) :simulated-p nil))))

(deftest a-device-from-outside-conforms (:suite conformance :claim "A device class written with the protocol's exports alone, that can't be programmed, passes the conformance suite, its time limit included, with the tests of what it doesn't support skipped; a device that supports nothing passes with everything else skipped")
  (expect-conformance "a fixed chip" (lambda () (make-instance 'fixed-chip :name "Fixed chip"))
                      '("PHASES-ARE-KEPT" "PROGRAMMING-REACHES-THE-TARGET" "PROGRAMMED-PHOTONS-GO-WHERE-SENT"
                        "DISTRIBUTION-IS-ONE" "SAMPLES-FIT-THE-DISTRIBUTION" "SIMULATED-SAMPLES-REPLAY"
                        "CHARACTERISATION-IS-RECORDED" "GAUSSIAN-RECORDS-ARE-COMPLETE"
                        "GAUSSIAN-DISTRIBUTION-IS-ONE" "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION"
                        "SOURCE-RECORDS-ARE-COMPLETE" "SOURCE-DISTRIBUTION-IS-ONE" "SOURCE-SAMPLES-FIT-THE-DISTRIBUTION")
                      :trials 5 :runs 10 :seed 1)
  (expect-conformance "a bare device" (lambda () (make-instance 'stub-device :name "Stub"))
                      (set-difference (mapcar #'symbol-name *conformance-tests*)
                                      '("QUERIES-ANSWER" "OPERATIONS-ARE-AS-DECLARED" "DESCRIPTION-IS-STEADY"
                                        "INPUT-TYPES-ANSWER")
                                      :test #'string=)
                      :trials 1 :seed 1))

;;; ------------------------------------------------------------------
;;; Devices that don't

(defclass broken-device (feed-forward-device)
  ((fault :initarg :fault :reader broken-device-fault
          :documentation "Which promise the device breaks, a keyword of *FAULTS*.")
   (asked :initform 0 :accessor broken-device-asked
          :documentation "How often its number of modes was asked for.")
   (records :initform '() :accessor broken-device-records
            :documentation "The records it returned last."))
  (:documentation "A simulated device with feed-forward and one fault."))

(defun make-broken-device (fault &optional (detection :number-resolving) (modes 2))
  "A simulated device of MODES modes with FAULT and detectors of the type
DETECTION.  Of two modes, its feed-forward isn't tested."
  (change-class (make-feed-forward-device (make-processor modes :convention :ps-then-tbs) :detection detection)
                'broken-device :fault fault))

(defun faulty-p (device fault)
  "True when FAULT is the fault of DEVICE."
  (eq (broken-device-fault device) fault))

(defmethod device-name ((device broken-device))
  "Not a string, with the fault :NAME."
  (if (faulty-p device :name) 'chip (call-next-method)))

(defmethod device-operations ((device broken-device))
  "One operation too many, twice over, or too few, with three faults."
  (let ((operations (call-next-method)))
    (case (broken-device-fault device)
      (:unknown-operation (cons 'make-processor operations))
      (:repeated-operation (cons 'detect operations))
      (:hidden-operation (remove 'detect operations))
      (:misnamed-refusal (remove 'device-calibration operations))
      (t operations))))

(defmethod device-calibration ((device broken-device))
  "Out of date with the fault :CALIBRATION; refused as another operation with
:MISNAMED-REFUSAL."
  (case (broken-device-fault device)
    (:calibration '(:id 0))
    (:misnamed-refusal (error 'unsupported-operation :operator 'device-calibration :device "Another" :operation 'detect))
    (t (call-next-method))))

(defmethod device-photon-limit ((device broken-device) &key gram)
  "Negative, with the fault :PHOTON-LIMIT."
  (declare (ignore gram))
  (if (faulty-p device :photon-limit) -1 (call-next-method)))

(defmethod device-time-limit ((device broken-device))
  "Zero, or too short to keep, with two faults."
  (case (broken-device-fault device)
    (:time-limit 0)
    (:slow 1/100)
    (t (call-next-method))))

(defmethod device-input-types ((device broken-device))
  "One kind twice, with the fault :INPUT-TYPES."
  (if (faulty-p device :input-types) (list :fock :fock) (call-next-method)))

(defmethod device-modes ((device broken-device))
  "One more every time, with the fault :MODES."
  (if (faulty-p device :modes) (incf (broken-device-asked device)) (call-next-method)))

(defmethod device-phases ((device broken-device))
  "The device's own vector, with the fault :SHARED-PHASES."
  (if (faulty-p device :shared-phases) (cl-photonic/devices::%phases device) (call-next-method)))

(defmethod program-device ((device broken-device) target &key (iterations 20))
  "Honest about missing the target, or not, or wrong about the drives, with
three faults."
  (case (broken-device-fault device)
    (:off-target (values (nth-value 0 (call-next-method)) 1/2))
    (:secretly-off-target (call-next-method) (values (set-phases device '(1 1)) 0d0))
    ;; the meshes of the steps no longer undo the phases of the first network's outputs
    (:forgotten-turns (multiple-value-prog1 (call-next-method)
                        (setf (cl-photonic/devices::%turns device) nil)))
    (:drives (values (vector 7d0 7d0) (nth-value 1 (call-next-method device target :iterations iterations))))
    (t (call-next-method))))

(defmethod program-feed-forward ((device broken-device) steps)
  "Deaf to its detectors, or unable to let go of its steps, with two faults."
  (case (broken-device-fault device)
    (:deaf (call-next-method device
                             (loop for step in steps
                                   collect (let ((network (getf step :network)) (nothing (make-list (length (getf step :read))
                                                                                                    :initial-element 0)))
                                             (list* :network (lambda (record) (declare (ignore record)) (funcall network nothing))
                                                    step)))))
    (:keeps-its-steps (when steps (call-next-method)))
    (t (call-next-method))))

(defmethod inject ((device broken-device) input &key gram)
  "Refuses a second photon, returns nothing, or changes the last records,
with three faults."
  (declare (ignore gram))
  (case (broken-device-fault device)
    (:refuses-photons (if (and (fock-state-p input) (> (photon-count input) 1))
                          (error 'photon-limit-exceeded :operator 'inject :photons (photon-count input) :limit 1)
                          (call-next-method)))
    (:returns-nothing (call-next-method) nil)
    (:changes-records (dolist (record (broken-device-records device))
                        (incf (first (sample-record-pattern record))))
     (call-next-method))
    (t (call-next-method))))

(defun altered-record (record &key (pattern (sample-record-pattern record)) (name (sample-record-device record))
                                (phases (sample-record-phases record)))
  "A copy of RECORD with another PATTERN, device NAME or PHASES."
  (make-sample-record :pattern pattern :detection (sample-record-detection record) :device name
                      :phases phases :calibration (sample-record-calibration record)
                      :timestamp (sample-record-timestamp record) :input (sample-record-input record)
                      :simulated-p (sample-record-simulated-p record)))

(defmethod detect ((device broken-device) count &key (random-state *random-state*) uniform)
  "Records missing, misnamed, with photons too many or too few, drawn anew
each time, late or refused, or with another Gaussian input, source or phases,
with eleven faults."
  (flet ((altered (function)
           (mapcar function (call-next-method))))
    (case (broken-device-fault device)
      (:claimed-operation (error 'unsupported-operation :operator 'detect :device (device-name device) :operation 'detect))
      (:slow (sleep 1/20) (call-next-method))
      (:drops-a-record (rest (call-next-method)))
      (:record-name (altered (lambda (record) (altered-record record :name "Another"))))
      (:dark-counts (altered (lambda (record)
                               (altered-record record :pattern (mapcar #'1+ (sample-record-pattern record))))))
      (:loses-photons (altered (lambda (record)
                                 (altered-record record :pattern (mapcar (constantly 0) (sample-record-pattern record))))))
      (:numbered-phases (let ((number 0))
                          (altered (lambda (record) (altered-record record :phases (vector (incf number)))))))
      (:unseeded (call-next-method device count :random-state random-state :uniform nil))
      (:any-count (if (integerp count) (call-next-method device (abs count) :uniform uniform) '()))
      (:gaussian-input (altered (lambda (record)
                                  (if (gaussian-state-p (sample-record-input record))
                                      (make-sample-record :pattern (sample-record-pattern record)
                                                          :detection (sample-record-detection record)
                                                          :device (sample-record-device record)
                                                          :timestamp (sample-record-timestamp record)
                                                          :input (vacuum-state 2))
                                      record))))
      (:source-input (altered (lambda (record)
                                (if (photon-source-p (sample-record-input record))
                                    (make-sample-record :pattern (sample-record-pattern record)
                                                        :detection (sample-record-detection record)
                                                        :device (sample-record-device record)
                                                        :timestamp (sample-record-timestamp record)
                                                        :input (make-photon-source 2 '(0 1)))
                                    record))))
      (t (setf (broken-device-records device) (call-next-method))))))

(defmethod exact-distribution ((device broken-device))
  "Half the probabilities, with the fault :HALVED; a table of nothing but no
light for a Gaussian input on number-resolving detectors, with the fault
:GAUSSIAN-TABLE."
  (cond ((faulty-p device :halved)
         (mapcar (lambda (entry) (cons (car entry) (/ (cdr entry) 2))) (call-next-method)))
        ((faulty-p device :gaussian-table)
         (list (cons (list 0 0) 1)))
        (t (call-next-method))))

(defclass broken-loops (time-bin-device)
  ((fault :initarg :fault :reader broken-device-fault
          :documentation "Which promise the device breaks."))
  (:documentation "A simulated device of delay loops with one fault."))

(defmethod detect ((device broken-loops) count &key (random-state *random-state*) uniform)
  "Records without photons, or with other light than was injected, with two
faults."
  (declare (ignore random-state uniform))
  (let ((records (call-next-method)))
    (ecase (broken-device-fault device)
      (:loses-photons
       (mapcar (lambda (r) (altered-record r :pattern (mapcar (constantly 0) (sample-record-pattern r)))) records))
      (:bins-input
       (loop for r in records
             collect (make-sample-record :pattern (sample-record-pattern r) :detection (sample-record-detection r)
                                         :device (sample-record-device r) :phases (sample-record-phases r)
                                         :calibration (sample-record-calibration r) :input (make-bin-light '(0 0 0)))))
      ((nil :halved) records))))

(defmethod exact-distribution ((device broken-loops))
  "Half the probabilities, with the fault :HALVED."
  (let ((distribution (call-next-method)))
    (if (eq (broken-device-fault device) :halved)
        (mapcar (lambda (entry) (cons (car entry) (/ (cdr entry) 2))) distribution)
        distribution)))

(defun make-broken-loops (fault)
  "A simulated device of three bins and two loops of length 1 with FAULT."
  (change-class (make-time-bin-device
                 (make-time-bin-machine 3 (list (make-delay-loop 1 '(0.8d0 0.8d0)) (make-delay-loop 1 '(0.8d0 0.8d0)))))
                'broken-loops :fault fault))

(defparameter *loop-faults*
  '((:bins-input "BINS-RECORDS-ARE-COMPLETE")
    (:halved "BINS-DISTRIBUTION-IS-ONE")
    (:loses-photons "BINS-SAMPLES-FIT-THE-DISTRIBUTION"))
  "Each fault of a device of BROKEN-LOOPS, with the name of the conformance test
that must catch it.")

(defparameter *faults*
  '((:name "QUERIES-ANSWER")
    (:unknown-operation "QUERIES-ANSWER")
    (:repeated-operation "QUERIES-ANSWER")
    (:photon-limit "QUERIES-ANSWER")
    (:time-limit "QUERIES-ANSWER")
    (:hidden-operation "OPERATIONS-ARE-AS-DECLARED")
    (:claimed-operation "OPERATIONS-ARE-AS-DECLARED")
    (:misnamed-refusal "OPERATIONS-ARE-AS-DECLARED")
    (:modes "DESCRIPTION-IS-STEADY")
    (:shared-phases "PHASES-ARE-KEPT")
    (:off-target "PROGRAMMING-REACHES-THE-TARGET")
    (:drives "PROGRAMMING-REACHES-THE-TARGET")
    (:secretly-off-target "PROGRAMMED-PHOTONS-GO-WHERE-SENT")
    (:refuses-photons "INPUTS-WITHIN-THE-LIMIT-ARE-TAKEN")
    (:returns-nothing "INPUTS-WITHIN-THE-LIMIT-ARE-TAKEN")
    (:drops-a-record "RECORDS-ARE-COMPLETE")
    (:record-name "RECORDS-ARE-COMPLETE")
    (:dark-counts "RECORDS-ARE-COMPLETE")
    (:changes-records "RECORDS-DO-NOT-CHANGE")
    (:halved "DISTRIBUTION-IS-ONE")
    (:loses-photons "SAMPLES-FIT-THE-DISTRIBUTION")
    (:unseeded "SIMULATED-SAMPLES-REPLAY")
    (:slow "DETECTION-KEEPS-TO-THE-TIME-LIMIT")
    (:calibration "CHARACTERISATION-IS-RECORDED")
    (:any-count "BAD-ARGUMENTS-ARE-REFUSED")
    (:input-types "INPUT-TYPES-ANSWER")
    (:gaussian-input "GAUSSIAN-RECORDS-ARE-COMPLETE")
    (:gaussian-table "GAUSSIAN-DISTRIBUTION-IS-ONE")
    (:loses-photons "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION" :threshold)
    (:source-input "SOURCE-RECORDS-ARE-COMPLETE")
    (:halved "SOURCE-DISTRIBUTION-IS-ONE")
    (:loses-photons "SOURCE-SAMPLES-FIT-THE-DISTRIBUTION")
    (:deaf "FEED-FORWARD-FOLLOWS-THE-READING" :number-resolving 3)
    (:forgotten-turns "FEED-FORWARD-FOLLOWS-THE-READING" :number-resolving 3)
    (:numbered-phases "FEED-FORWARD-RECORDS-ARE-COMPLETE" :number-resolving 3)
    (:halved "FEED-FORWARD-DISTRIBUTION-IS-ONE" :number-resolving 3)
    (:loses-photons "FEED-FORWARD-SAMPLES-FIT-THE-DISTRIBUTION" :number-resolving 3)
    (:keeps-its-steps "FEED-FORWARD-CAN-BE-TAKEN-BACK" :number-resolving 3))
  "Each fault of a BROKEN-DEVICE, with the name of the conformance test that
must catch it, its detector model, when it isn't number-resolving, and its
number of modes, when it isn't 2.")

(deftest broken-devices-are-caught (:suite conformance :claim "A device with any one of the faults in *FAULTS* and *LOOP-FAULTS* fails the conformance test aimed at it; the same device without a fault passes; and every test of the suite is shown able to fail")
  (expect-conformance "without a fault" (lambda () (make-broken-device nil))
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION")
                      :trials 4 :runs 100 :seed 1)
  (expect-conformance "without a fault, clicks" (lambda () (make-broken-device nil :threshold))
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT") :trials 4 :runs 100 :seed 1)
  (expect-conformance "loops without a fault" (lambda () (make-broken-loops nil))
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "CHARACTERISATION-IS-RECORDED"
                        "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION")
                      :trials 4 :runs 100 :seed 1 :bins t)
  (expect-conformance "without a fault, three modes" (lambda () (make-broken-device nil :number-resolving 3))
                      '("DETECTION-KEEPS-TO-THE-TIME-LIMIT" "GAUSSIAN-SAMPLES-FIT-THE-DISTRIBUTION")
                      :trials 4 :runs 100 :seed 1 :feed-forward t)
  (loop for (fault name detection modes) in *faults*
        do (let ((report (cl-photonic/conformance:check-device (let ((fault fault)
                                                                     (detection (or detection :number-resolving))
                                                                     (modes (or modes 2)))
                                                                 (lambda () (make-broken-device fault detection modes)))
                                                               :stream nil :trials 4 :runs 100 :seed 1)))
             (expect (member name (mapcar #'symbol-name (outcomes report '(:failed :errored :exited))) :test #'string=)
                     (format nil "~S is caught by ~A" fault name))))
  (loop for (fault name) in *loop-faults*
        do (let ((report (cl-photonic/conformance:check-device (let ((fault fault)) (lambda () (make-broken-loops fault)))
                                                               :stream nil :trials 4 :runs 100 :seed 1)))
             (expect (member name (mapcar #'symbol-name (outcomes report '(:failed :errored :exited))) :test #'string=)
                     (format nil "~S is caught by ~A" fault name))))
  (expect-equal '() (set-difference (mapcar #'symbol-name *conformance-tests*)
                                    (mapcar #'second (append *faults* *loop-faults*))
                                    :test #'string=)
                :description "every test catches some fault"))

;;; ------------------------------------------------------------------
;;; Running it

(deftest check-device-arguments (:suite conformance :claim "CHECK-DEVICE signals ARGUMENT-ERROR for each argument it can't use; a function that returns something else than a device fails every test; the same seed gives the same draws; its report is printed to STREAM; and the suite run without a device skips every test")
  (flet ((maker () (make-simulated-device (make-processor 2)))
         (check (&rest arguments) (apply #'cl-photonic/conformance:check-device arguments)))
    (dolist (bad '((:make-device 42) (:tolerance -1) (:tolerance "close") (:photons -1) (:runs 0) (:trials 0)
                   (:seed 1/2)))
      (destructuring-bind (name value) bad
        (expect-equal (list (symbol-name name) "CHECK-DEVICE")
                      (handler-case (if (eq name :make-device)
                                        (check value)
                                        (check #'maker name value))
                        (argument-error (c) (list (symbol-name (argument-error-name c))
                                                  (symbol-name (photonic-condition-operator c)))))
                      :description (format nil "~S ~S" name value))))
    (expect-equal *conformance-tests* (outcomes (check (constantly :chip) :stream nil :trials 1) '(:errored)))
    (let* ((output (make-string-output-stream :element-type 'character))
           (report (check #'maker :stream output :trials 1 :runs 10 :seed 5)))
      (expect-equal 5 (report-seed report))
      (expect (contains (get-output-stream-string output) "cl-falsify") "the report is printed")))
  (expect-equal *conformance-tests*
                (outcomes (run 'cl-photonic/conformance:device-conformance :print nil) '(:skipped))))

(deftest every-conformance-export-is-covered (:suite conformance :claim "The conformance package exports CHECK-DEVICE and DEVICE-CONFORMANCE, both documented, and CL-PHOTONIC exports neither")
  (let ((package (find-package '#:cl-photonic/conformance)))
    (expect-equal '("CHECK-DEVICE" "DEVICE-CONFORMANCE") (sort (mapcar #'symbol-name (external-symbols package)) #'string<))
    (expect (stringp (documentation package t)) "the package has a docstring")
    (expect (stringp (documentation 'cl-photonic/conformance:check-device 'function)) "so has CHECK-DEVICE")
    (expect (stringp (suite-documentation (find-suite 'cl-photonic/conformance:device-conformance))) "and the suite")
    (dolist (s (external-symbols package))
      (expect (not (eq :external (nth-value 1 (find-symbol (symbol-name s) +top-package+))))
              (format nil "~S is not CL-PHOTONIC's" s)))))
