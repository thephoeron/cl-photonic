;;;; conformance/conformance.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Tests of the device protocol's promises, which any subclass of DEVICE
;;;; can be run through with CHECK-DEVICE.  Each test makes a device of its
;;;; own, uses only the protocol's exported operations, and is skipped, with
;;;; the reason, when the device doesn't support an operation it needs.
;;;; What a device declares through DEVICE-OPERATIONS, DEVICE-UNIVERSAL-P,
;;;; DEVICE-PHOTON-LIMIT, DEVICE-TIME-LIMIT and DEVICE-INPUT-TYPES decides
;;;; what it is held to.

(in-package #:cl-photonic/conformance)

;;; ------------------------------------------------------------------
;;; What is being checked, and how

(defvar *make-device* nil
  "The function of no arguments that makes the device under test, or NIL
outside CHECK-DEVICE.")

(defvar *tolerance* 1d-6
  "The largest programming distance allowed to a universal device.")

(defvar *photons* 2
  "The most photons the suite injects, when the device's limit allows them.")

(defvar *runs* 1000
  "How many runs are compared with the exact distribution in one trial.")

(defparameter *false-alarm-rate* 1d-6
  "The chance, at most, that one trial of SAMPLES-FIT-THE-DISTRIBUTION fails
for a device whose samples follow its exact distribution.")

(defparameter *operations*
  '(device-modes device-detection device-simulated-p device-phases device-calibration set-phases
    program-device program-feed-forward inject detect characterise-device exact-distribution)
  "Every operation of the protocol that a device may leave out, in the
order the suite calls them: INJECT comes before what needs an input.")

(defun %skip (control &rest arguments)
  "Skip the current test, for the reason CONTROL formats with ARGUMENTS."
  (invoke-restart 'skip-test (apply #'format nil control arguments)))

(defun %fresh-device (&rest operations)
  "A new device under test.  Skips the current test unless the device
supports every one of OPERATIONS."
  (unless *make-device*
    (%skip "no device to check: run this suite with CHECK-DEVICE"))
  (let ((device (funcall *make-device*)))
    (unless (typep device 'device)
      (error 'argument-error :operator 'check-device :name 'make-device :value device
                             :expected "a function that returns a device"))
    (dolist (operation operations device)
      (unless (%supports-p device operation)
        (%skip "the device doesn't support ~A" operation)))))

(defun %supports-p (device operation)
  "True when DEVICE lists OPERATION among its operations."
  (member operation (device-operations device)))

(defun %uniform (prng)
  "A function of no arguments returning double-floats in [0, 1) from PRNG."
  (lambda () (prng-float prng)))

(defun %seeds ()
  "A generator of seeds for a PRNG."
  (integers 0 (1- (expt 2 62))))

;;; ------------------------------------------------------------------
;;; Inputs and targets

(defun %photons (device &optional gram)
  "How many photons to inject into DEVICE: *PHOTONS*, or its limit for GRAM
when that is lower."
  (min *photons* (or (device-photon-limit device :gram gram) *photons*)))

(defun %random-input (prng modes photons)
  "A Fock state of PHOTONS photons, each in a mode drawn from PRNG."
  (make-fock-state modes (loop repeat photons collect (prng-below prng modes))))

(defun %random-permutation (prng modes)
  "The integers from 0 below MODES as a list in an order drawn from PRNG."
  (let ((order (loop for i below modes collect i)))
    (loop for i from (1- modes) downto 1
          do (rotatef (nth i order) (nth (prng-below prng (1+ i)) order)))
    order))

(defun %random-target (prng modes)
  "The identity, a random permutation or a Haar-random unitary on MODES
modes, as PRNG chooses."
  (case (prng-below prng 3)
    (0 (identity-matrix modes))
    (1 (permutation-matrix (%random-permutation prng modes)))
    (t (random-unitary modes :uniform (%uniform prng)))))

(defun %prepare (device prng)
  "Program DEVICE to a random unitary, when it can realise any, and inject
a random input.  Returns the input."
  (let ((modes (device-modes device)))
    (when (and (device-universal-p device) (%supports-p device 'program-device))
      (program-device device (random-unitary modes :uniform (%uniform prng))))
    (inject device (%random-input prng modes (%photons device)))))

(defun %detect (device count prng)
  "COUNT runs of DEVICE, with every draw from PRNG if DEVICE is simulated."
  (if (and (%supports-p device 'device-simulated-p) (device-simulated-p device))
      (detect device count :uniform (%uniform prng))
      (detect device count)))

;;; ------------------------------------------------------------------
;;; The suite: what a device says about itself

(defsuite device-conformance
  :documentation "What every device of cl-photonic's protocol promises.  Run it with CHECK-DEVICE.")

(deftest queries-answer
    (:suite device-conformance
     :claim "The device has a string for a name; DEVICE-OPERATIONS lists operations of the protocol, each once; its photon limits are NIL or non-negative integers, and its time limit is NIL or a positive real")
  (let ((device (%fresh-device)))
    (expect (stringp (device-name device)) "the name is a string")
    (let ((operations (device-operations device)))
      (expect-equal '() (set-difference operations *operations*) :description "only the protocol's operations")
      (expect-equal (length operations) (length (remove-duplicates operations)) :description "each once"))
    (dolist (gram (list nil (uniform-gram-matrix 2 1/2)))
      (expect (typep (device-photon-limit device :gram gram) '(or null (integer 0)))
              (format nil "the photon limit~:[~; for partly distinguishable photons~]" gram)))
    (expect (typep (device-time-limit device) '(or null (real (0)))) "the time limit")))

(defun %call (operation device modes)
  "Call OPERATION on DEVICE with arguments that suit a device of MODES modes."
  (ecase operation
    ((device-modes device-detection device-simulated-p device-phases device-calibration
      characterise-device exact-distribution)
     (funcall operation device))
    (set-phases (set-phases device (if (%supports-p device 'device-phases) (device-phases device) #())))
    (program-device (program-device device (identity-matrix modes)))
    (program-feed-forward (program-feed-forward device '()))
    (inject (inject device (make-fock-state modes)))
    (detect (detect device 1))))

(deftest operations-are-as-declared
    (:suite device-conformance
     :claim "No operation the device lists signals UNSUPPORTED-OPERATION; every other one does, naming the operation and the device")
  (let* ((device (%fresh-device))
         (modes (if (%supports-p device 'device-modes) (device-modes device) 2)))
    (dolist (operation *operations*)
      (let ((refusal (handler-case (progn (%call operation device modes) nil)
                       (unsupported-operation (c) c)
                       ;; Refused for another reason, so not unsupported.
                       (photonic-error () nil))))
        (cond ((%supports-p device operation)
               (expect (null refusal) (format nil "~A is supported, as listed" operation)))
              (refusal
               (expect-equal (list operation (device-name device))
                             (list (unsupported-operation-operation refusal) (unsupported-operation-device refusal))
                             :description (format nil "~A's refusal names it and the device" operation)))
              (t (expect refusal (format nil "~A isn't listed, so it signals UNSUPPORTED-OPERATION" operation))))))))

(deftest description-is-steady
    (:suite device-conformance
     :claim "The number of modes is a positive integer, the detector model is one of DETECTION-TYPES, and both, and whether the device is simulated, are the same when asked again")
  (let ((device (%fresh-device)))
    (when (%supports-p device 'device-modes)
      (expect (typep (device-modes device) '(integer 1)) "a positive number of modes")
      (expect-equal (device-modes device) (device-modes device)))
    (when (%supports-p device 'device-detection)
      (expect (member (device-detection device) (detection-types)) "a known detector model")
      (expect-equal (device-detection device) (device-detection device)))
    (when (%supports-p device 'device-simulated-p)
      (expect-equal (not (device-simulated-p device)) (not (device-simulated-p device))))))

;;; ------------------------------------------------------------------
;;; Phases and programming

(deftest phases-are-kept
    (:suite device-conformance
     :claim "SET-PHASES to the device's own phases returns them and leaves them set, and changing a vector the device returned doesn't change the device")
  (let* ((device (%fresh-device 'device-phases 'set-phases))
         (phases (copy-seq (device-phases device))))
    (expect (equalp phases (set-phases device phases)) "SET-PHASES returns the phases")
    (expect (equalp phases (device-phases device)) "the device keeps them")
    (when (plusp (length phases))
      (flet ((spoil (returned from)
               (incf (aref returned 0))
               (expect (equalp phases (device-phases device)) (format nil "~A returned a copy" from))
               (set-phases device phases)))
        (spoil (device-phases device) 'device-phases)
        (spoil (set-phases device phases) 'set-phases)))))

(deftest programming-reaches-the-target
    (:suite device-conformance
     :claim "A universal device programs the identity, permutations and Haar-random unitaries to within the tolerance; any device's PROGRAM-DEVICE, when it takes a target, returns the drives it set and a non-negative distance")
  (with-factors ((seed (%seeds)))
    (let* ((device (%fresh-device 'device-modes 'program-device))
           (target (%random-target (make-prng seed) (device-modes device)))
           (universal (device-universal-p device)))
      (multiple-value-bind (drives distance)
          (handler-bind ((photonic-error (lambda (c)
                                           (unless universal
                                             (%skip "the device isn't universal, and refused the target: ~A" c)))))
            (program-device device target))
        (observe :distance distance)
        (when (%supports-p device 'device-phases)
          (expect (equalp drives (device-phases device)) "it returns the drives it set"))
        (expect (typep distance '(real 0)) "the distance is a non-negative real")
        (when universal
          (expect (<= distance *tolerance*) (format nil "distance ~A" distance)))))))

(deftest programmed-photons-go-where-sent
    (:suite device-conformance
     :claim "On a universal device programmed to a permutation, a photon entering a mode is found in the mode it is sent to or lost: its exact probability of being anywhere else is at most the tolerance squared times the number of modes, whatever distance the device reports")
  (with-factors ((seed (%seeds)))
    (let* ((device (%fresh-device 'device-modes 'program-device 'inject 'exact-distribution))
           (modes (device-modes device))
           (prng (make-prng seed))
           (order (%random-permutation prng modes))
           (from (prng-below prng modes)))
      (unless (device-universal-p device)
        (%skip "the device isn't universal"))
      (when (zerop (%photons device))
        (%skip "the device takes no photons"))
      (program-device device (permutation-matrix order))
      (inject device (make-fock-state modes (list from)))
      (let* ((allowed (list (make-fock-state modes) (make-fock-state modes (list (nth from order)))))
             (stray (loop for (pattern . probability) in (exact-distribution device)
                          unless (member pattern allowed :test #'equal)
                            sum probability)))
        (observe :stray stray)
        (expect (<= stray (+ (* modes (expt *tolerance* 2)) 1d-12))
                (format nil "probability ~A of being elsewhere" stray))))))

;;; ------------------------------------------------------------------
;;; Inputs

(deftest inputs-within-the-limit-are-taken
    (:suite device-conformance
     :claim "INJECT returns an input within the device's photon limit, bunched or not, and the device then detects it and gives its exact distribution, where it supports them; of one photon past a declared limit, INJECT returns the input or signals PHOTON-LIMIT-EXCEEDED")
  (with-factors ((seed (%seeds)) (partial (booleans)))
    (let* ((device (%fresh-device 'device-modes 'inject))
           (modes (device-modes device))
           (prng (make-prng seed))
           (limit (device-photon-limit device :gram (and partial (uniform-gram-matrix 1 1)))))
      (flet ((take (photons)
               (let ((input (%random-input prng modes photons)))
                 (expect-equal input (inject device input :gram (and partial (uniform-gram-matrix photons 1/2)))
                               :description (format nil "INJECT returns its input of ~D photons" photons)))))
        (handler-bind ((photonic-error (lambda (c)
                                         (unless limit
                                           (%skip "the device declares no photon limit, and refused the input: ~A" c)))))
          (let ((most (if limit (min limit *photons*) *photons*)))
            (take (prng-below prng (1+ most)))
            (take most))
          (when (%supports-p device 'detect)
            (expect-equal 1 (length (%detect device 1 prng)) :description "it detects the input"))
          (when (%supports-p device 'exact-distribution)
            (expect (consp (exact-distribution device)) "it gives the input's exact distribution")))
        (when limit
          (handler-case (take (1+ limit))
            (photon-limit-exceeded (c)
              (expect-equal (1+ limit) (photon-limit-exceeded-photons c)))))))))

;;; ------------------------------------------------------------------
;;; Sample records

(defun %record-fields (record)
  "Copies of what RECORD holds, as a list."
  (list (copy-list (sample-record-pattern record)) (sample-record-detection record) (sample-record-device record)
        (copy-seq (sample-record-phases record)) (copy-list (sample-record-calibration record))
        (sample-record-timestamp record) (copy-list (sample-record-input record))
        (sample-record-simulated-p record)))

(deftest records-are-complete
    (:suite device-conformance
     :claim "DETECT returns as many sample records as asked, each a pattern of the device's modes with the device's name, detector model, phases, calibration and simulated flag and the injected input; a simulated device detects no more photons than it was given")
  (with-factors ((seed (%seeds)) (count (integers 0 5)))
    (let* ((device (%fresh-device 'device-modes 'inject 'detect))
           (prng (make-prng seed))
           (input (%prepare device prng))
           (records (%detect device count prng)))
      (expect-equal count (length records))
      (expect (every #'sample-record-p records) "all sample records")
      (dolist (record records)
        (let ((pattern (sample-record-pattern record)))
          (expect-equal (device-modes device) (length pattern) :description "a count for each mode")
          (expect-equal input (sample-record-input record))
          (expect-equal (device-name device) (sample-record-device record))
          (expect (typep (sample-record-timestamp record) '(integer 0)) "a universal time")
          (when (%supports-p device 'device-detection)
            (expect-equal (device-detection device) (sample-record-detection record)))
          (when (eq (sample-record-detection record) :threshold)
            (expect (every (lambda (n) (<= n 1)) pattern) "clicks are 0 or 1"))
          (when (%supports-p device 'device-phases)
            (expect (equalp (device-phases device) (sample-record-phases record)) "the device's phases"))
          (when (%supports-p device 'device-calibration)
            (expect-equal (device-calibration device) (sample-record-calibration record)))
          (when (%supports-p device 'device-simulated-p)
            (expect-equal (not (device-simulated-p device)) (not (sample-record-simulated-p record)))
            (when (device-simulated-p device)
              (expect (<= (photon-count pattern) (photon-count input)) "no photons from nowhere"))))))))

(deftest records-do-not-change
    (:suite device-conformance
     :claim "Programming, injecting, detecting and characterising after DETECT change none of the records it returned")
  (with-factors ((seed (%seeds)))
    (let* ((device (%fresh-device 'device-modes 'inject 'detect))
           (prng (make-prng seed)))
      (%prepare device prng)
      (let* ((records (%detect device 3 prng))
             (before (mapcar #'%record-fields records)))
        (%prepare device prng)
        (%detect device 3 prng)
        (when (%supports-p device 'characterise-device)
          (characterise-device device))
        (expect (equalp before (mapcar #'%record-fields records)) "the records are as they were")))))

;;; ------------------------------------------------------------------
;;; Distributions and samples

(deftest distribution-is-one
    (:suite device-conformance
     :claim "EXACT-DISTRIBUTION gives each pattern of the device's modes at most once, none with more photons than were injected, with probabilities of at least 0 that sum to 1 within 1e-9")
  (with-factors ((seed (%seeds)))
    (let* ((device (%fresh-device 'device-modes 'inject 'exact-distribution))
           (input (%prepare device (make-prng seed)))
           (distribution (exact-distribution device))
           (patterns (mapcar #'car distribution)))
      (expect (every (lambda (p) (and (fock-state-p p) (= (length p) (device-modes device)))) patterns)
              "patterns of the device's modes")
      (expect (every (lambda (p) (<= (photon-count p) (photon-count input))) patterns) "no photons from nowhere")
      (expect-equal (length patterns) (length (remove-duplicates patterns :test #'equal)) :description "each once")
      (expect (every (lambda (entry) (typep (cdr entry) '(real 0))) distribution) "no negative probability")
      (expect (< (abs (- 1 (reduce #'+ distribution :key #'cdr))) 1d-9) "they sum to 1"))))

(defun %tally (patterns)
  "A hash table, under EQUAL, of how often each of PATTERNS occurs."
  (let ((table (make-hash-table :test #'equal)))
    (dolist (pattern patterns table)
      (incf (gethash pattern table 0)))))

(defun %log-factorials (n)
  "A vector of the logarithms of the factorials of 0 to N."
  (let ((logs (make-array (1+ n) :initial-element 0d0)))
    (loop for k from 1 to n
          do (setf (aref logs k) (+ (aref logs (1- k)) (log (float k 1d0)))))
    logs))

(defun %binomial-tail (low high probability logs)
  "The probability of LOW to HIGH successes in as many trials as LOGS, from
%LOG-FACTORIALS, covers, each with PROBABILITY, strictly between 0 and 1."
  (let ((n (1- (length logs)))
        (log-p (log probability))
        (log-q (log (- 1 probability))))
    (loop for k from low to high
          for term = (+ (aref logs n) (- (aref logs k)) (- (aref logs (- n k))) (* k log-p) (* (- n k) log-q))
          ;; Some Lisps trap the underflow of EXP; such terms don't matter.
          when (> term -700)
            sum (exp term))))

(defun %consistent-p (count probability alpha logs)
  "True when neither tail of the binomial distribution makes COUNT less
likely than ALPHA, for as many runs as LOGS covers: neither COUNT or fewer
nor COUNT or more occurrences.  PROBABILITY may be off by 1e-9 either way."
  (let ((n (1- (length logs)))
        (lower (- probability 1d-9))
        (upper (+ probability 1d-9)))
    (and (or (>= upper 1) (>= (%binomial-tail count n upper logs) alpha))
         (or (<= lower 0) (>= (%binomial-tail 0 count lower logs) alpha)))))

(deftest samples-fit-the-distribution
    (:suite device-conformance
     :claim "How often each pattern occurs among the device's samples is consistent with its exact probability, by the exact binomial test with a chance of a false alarm of at most 1e-6 a trial, and no pattern outside the distribution occurs")
  (with-factors ((seed (%seeds)))
    (let* ((device (%fresh-device 'device-modes 'inject 'detect 'exact-distribution))
           (prng (make-prng seed)))
      (%prepare device prng)
      (let* ((distribution (exact-distribution device))
             (alpha (/ *false-alarm-rate* (* 2 (length distribution))))
             (logs (%log-factorials *runs*))
             (counts (%tally (mapcar #'sample-record-pattern (%detect device *runs* prng)))))
        (loop for (pattern . probability) in distribution
              do (let ((count (gethash pattern counts 0)))
                   (expect (%consistent-p count probability alpha logs)
                           (format nil "~S: ~D of ~D runs, probability ~A" pattern count *runs* probability))
                   (remhash pattern counts)))
        (expect-equal 0 (hash-table-count counts) :description "no pattern outside the distribution")))))

(deftest simulated-samples-replay
    (:suite device-conformance
     :claim "A simulated device given the same UNIFORM sequence returns the same patterns")
  (with-factors ((seed (%seeds)))
    (let ((device (%fresh-device 'device-modes 'device-simulated-p 'inject 'detect)))
      (unless (device-simulated-p device)
        (%skip "the device isn't simulated"))
      (%prepare device (make-prng seed))
      (flet ((patterns ()
               (mapcar #'sample-record-pattern (%detect device 10 (make-prng (1+ seed))))))
        (expect-equal (patterns) (patterns))))))

(deftest detection-keeps-to-the-time-limit
    (:suite device-conformance
     :claim "One call of DETECT returns within the device's declared time limit")
  (with-factors ((seed (%seeds)))
    (let* ((device (%fresh-device 'device-modes 'inject 'detect))
           (prng (make-prng seed))
           (limit (or (device-time-limit device) (%skip "the device declares no time limit"))))
      (%prepare device prng)
      (let ((start (get-internal-real-time)))
        (%detect device *runs* prng)
        (let ((seconds (/ (- (get-internal-real-time) start) internal-time-units-per-second)))
          (observe :seconds (float seconds 1d0))
          (expect (<= seconds limit) (format nil "~,3F seconds" seconds)))))))

;;; ------------------------------------------------------------------
;;; Gaussian input (ROADMAP.md, 0.3.0)

(defparameter *input-types* '(:fock :gaussian :source :bins)
  "Every kind of input a device may declare in DEVICE-INPUT-TYPES.")

(defparameter *click-table-modes* 10
  "The most modes for which the suite checks a table of every click pattern.")

(defun %gaussian-device (&rest operations)
  "A new device under test that takes Gaussian states.  Skips the current
test unless it declares them and supports every one of OPERATIONS."
  (let ((device (apply #'%fresh-device operations)))
    (unless (member :gaussian (device-input-types device))
      (%skip "the device doesn't take Gaussian states"))
    device))

(defun %random-gaussian (prng modes strength)
  "A Gaussian state of MODES modes: up to three modes squeezed by 0.2 to 1
times STRENGTH and displaced by at most STRENGTH, at phases drawn from
PRNG, then sent through a Haar-random unitary."
  (let ((state (vacuum-state modes)))
    (dotimes (mode (min modes 3))
      (setf state (displace (squeeze state mode (* strength (+ 0.2d0 (* 0.8d0 (prng-float prng))))
                                     :phase (* 2 pi (prng-float prng)))
                            mode (* strength (prng-float prng) (cis (* 2 pi (prng-float prng)))))))
    (apply-network state (random-unitary modes :uniform (%uniform prng)))))

(defun %prepare-gaussian (device prng &optional (strength 0.5d0))
  "Program DEVICE to a random unitary, when it can realise any, and inject
a random Gaussian state of STRENGTH (see %RANDOM-GAUSSIAN).  Returns the
state.  GAUSSIAN-RECORDS-ARE-COMPLETE gives number-resolving detectors
light of strength 0.3, so that a sample almost never needs more photons
than a mixed state's photon limit allows; clicks have no such limit, and
the stronger default makes a faulty device's clicks easier to tell apart."
  (let ((modes (device-modes device)))
    (when (and (device-universal-p device) (%supports-p device 'program-device))
      (program-device device (random-unitary modes :uniform (%uniform prng))))
    (inject device (%random-gaussian prng modes strength))))

(defun %same-gaussian-p (a b)
  "True when A and B are Gaussian states with the same moments."
  (and (gaussian-state-p a) (gaussian-state-p b)
       (= (gaussian-modes a) (gaussian-modes b))
       (equalp (gaussian-mean a) (gaussian-mean b))
       (equalp (gaussian-number-matrix a) (gaussian-number-matrix b))
       (equalp (gaussian-pair-matrix a) (gaussian-pair-matrix b))))

(deftest input-types-answer
    (:suite device-conformance
     :claim "DEVICE-INPUT-TYPES lists kinds of input the protocol knows, :FOCK, :GAUSSIAN, :SOURCE and :BINS, each once and at least one")
  (let ((types (device-input-types (%fresh-device))))
    (expect (and (consp types) (subsetp types *input-types*)) "kinds the protocol knows")
    (expect-equal (length types) (length (remove-duplicates types)) :description "each once")))

(deftest gaussian-records-are-complete
    (:suite device-conformance
     :claim "For a Gaussian input, DETECT returns as many sample records as asked, each a pattern of the device's modes with the device's name and detector model and the injected state")
  (with-factors ((seed (%seeds)) (count (integers 0 5)))
    (let* ((device (%gaussian-device 'device-modes 'inject 'detect))
           (prng (make-prng seed))
           (state (%prepare-gaussian device prng
                                     (if (and (%supports-p device 'device-detection)
                                              (eq (device-detection device) :threshold))
                                         0.5d0
                                         0.3d0)))
           (records (%detect device count prng)))
      (expect-equal count (length records))
      (expect (every #'sample-record-p records) "all sample records")
      (dolist (record records)
        (let ((pattern (sample-record-pattern record)))
          (expect-equal (device-modes device) (length pattern) :description "a count for each mode")
          (expect (%same-gaussian-p state (sample-record-input record)) "the injected state")
          (expect-equal (device-name device) (sample-record-device record))
          (when (%supports-p device 'device-detection)
            (expect-equal (device-detection device) (sample-record-detection record)))
          (when (eq (sample-record-detection record) :threshold)
            (expect (every (lambda (n) (<= n 1)) pattern) "clicks are 0 or 1")))))))

(deftest gaussian-distribution-is-one
    (:suite device-conformance
     :claim "For a Gaussian input on threshold detectors, EXACT-DISTRIBUTION gives each click pattern of the device's modes once, with probabilities of at least 0 that sum to 1 within 1e-9; on number-resolving detectors, whose patterns never end, it signals UNSUPPORTED-OPERATION")
  (with-factors ((seed (%seeds)))
    (let* ((device (%gaussian-device 'device-modes 'device-detection 'inject 'exact-distribution))
           (modes (device-modes device)))
      (%prepare-gaussian device (make-prng seed))
      (if (eq (device-detection device) :number-resolving)
          (expect-signals unsupported-operation (exact-distribution device)
                          :description "no table of number-resolving patterns")
          (let* ((distribution (if (> modes *click-table-modes*)
                                   (%skip "~D modes have too many click patterns to check" modes)
                                   (exact-distribution device)))
                 (patterns (mapcar #'car distribution)))
            (expect-equal (expt 2 modes) (length patterns) :description "every click pattern")
            (expect (every (lambda (p) (and (fock-state-p p) (= (length p) modes) (every (lambda (n) (<= n 1)) p)))
                           patterns)
                    "click patterns of the device's modes")
            (expect-equal (length patterns) (length (remove-duplicates patterns :test #'equal))
                          :description "each once")
            (expect (every (lambda (entry) (typep (cdr entry) '(real 0))) distribution) "no negative probability")
            (expect (< (abs (- 1 (reduce #'+ distribution :key #'cdr))) 1d-9) "they sum to 1"))))))

(deftest gaussian-samples-fit-the-distribution
    (:suite device-conformance
     :claim "For a Gaussian input on threshold detectors, how often each click pattern occurs among the device's samples is consistent with its exact probability, by the exact binomial test with a chance of a false alarm of at most 1e-6 a trial")
  (with-factors ((seed (%seeds)))
    (let* ((device (%gaussian-device 'device-modes 'device-detection 'inject 'detect 'exact-distribution))
           (prng (make-prng seed)))
      (unless (eq (device-detection device) :threshold)
        (%skip "number-resolving detectors give no table of a Gaussian input to compare with"))
      (when (> (device-modes device) *click-table-modes*)
        (%skip "~D modes have too many click patterns to check" (device-modes device)))
      (%prepare-gaussian device prng)
      (let* ((distribution (exact-distribution device))
             (alpha (/ *false-alarm-rate* (* 2 (length distribution))))
             (logs (%log-factorials *runs*))
             (counts (%tally (mapcar #'sample-record-pattern (%detect device *runs* prng)))))
        (loop for (pattern . probability) in distribution
              do (let ((count (gethash pattern counts 0)))
                   (expect (%consistent-p count probability alpha logs)
                           (format nil "~S: ~D of ~D runs, probability ~A" pattern count *runs* probability))
                   (remhash pattern counts)))
        (expect-equal 0 (hash-table-count counts) :description "no pattern outside the distribution")))))

;;; ------------------------------------------------------------------
;;; Photon sources (ROADMAP.md, 0.5.0)

(defun %source-device (&rest operations)
  "A new device under test that takes photon sources.  Skips the current test
unless it declares them and supports every one of OPERATIONS."
  (let ((device (apply #'%fresh-device operations)))
    (unless (member :source (device-input-types device))
      (%skip "the device doesn't take photon sources"))
    device))

(defun %prepare-source (device prng)
  "Program DEVICE to a random unitary, when it can realise any, and inject a
random photon source: as many pulses as the suite injects photons, one at
least and each in a mode of its own, of 0.5 to 1 photons, with extra photons,
a partial overlap, and half the time a rule that keeps only the runs with a
photon.  Returns the source."
  (let* ((modes (device-modes device))
         (pulses (max 1 (min modes (%photons device)))))
    (when (and (device-universal-p device) (%supports-p device 'program-device))
      (program-device device (random-unitary modes :uniform (%uniform prng))))
    (inject device
            (make-photon-source modes (subseq (%random-permutation prng modes) 0 pulses)
                                :mean-photons (+ 1/2 (* 1/2 (prng-float prng)))
                                :g2 (* 0.4d0 (prng-float prng))
                                :overlap (prng-float prng)
                                :extra-photon (if (zerop (prng-below prng 2)) :distinguishable :identical)
                                :fewest-photons (prng-below prng 2)))))

(deftest source-records-are-complete
    (:suite device-conformance
     :claim "For a photon source, INJECT returns it, and DETECT returns as many sample records as asked, each a pattern of the device's modes with the device's name and detector model and the injected source, and no fewer photons than its rule; a simulated device detects at most two photons a pulse")
  (with-factors ((seed (%seeds)) (count (integers 0 5)))
    (let* ((device (%source-device 'device-modes 'inject 'detect))
           (prng (make-prng seed))
           (source (%prepare-source device prng))
           (records (%detect device count prng)))
      (expect-equal count (length records))
      (expect (every #'sample-record-p records) "all sample records")
      (dolist (record records)
        (let ((pattern (sample-record-pattern record)))
          (expect-equal (device-modes device) (length pattern) :description "a count for each mode")
          (expect (eq source (sample-record-input record)) "the injected source")
          (expect-equal (device-name device) (sample-record-device record))
          (expect (>= (photon-count pattern) (photon-source-fewest-photons source)) "a run its rule keeps")
          (when (and (%supports-p device 'device-simulated-p) (device-simulated-p device))
            (expect (<= (photon-count pattern) (* 2 (length (photon-source-inputs source)))) "no photons from nowhere"))
          (when (%supports-p device 'device-detection)
            (expect-equal (device-detection device) (sample-record-detection record)))
          (when (eq (sample-record-detection record) :threshold)
            (expect (every (lambda (n) (<= n 1)) pattern) "clicks are 0 or 1")))))))

(deftest source-distribution-is-one
    (:suite device-conformance
     :claim "For a photon source, EXACT-DISTRIBUTION gives each pattern of the device's modes at most once, none with fewer photons than its rule or more than two a pulse, with probabilities of at least 0 that sum to 1 within 1e-9")
  (with-factors ((seed (%seeds)))
    (let* ((device (%source-device 'device-modes 'inject 'exact-distribution))
           (source (%prepare-source device (make-prng seed)))
           (distribution (exact-distribution device))
           (patterns (mapcar #'car distribution)))
      (expect (every (lambda (p) (and (fock-state-p p) (= (length p) (device-modes device)))) patterns)
              "patterns of the device's modes")
      (expect (every (lambda (p) (<= (photon-source-fewest-photons source) (photon-count p)
                                     (* 2 (length (photon-source-inputs source)))))
                     patterns)
              "photons the source can give and its rule keeps")
      (expect-equal (length patterns) (length (remove-duplicates patterns :test #'equal)) :description "each once")
      (expect (every (lambda (entry) (typep (cdr entry) '(real 0))) distribution) "no negative probability")
      (expect (< (abs (- 1 (reduce #'+ distribution :key #'cdr))) 1d-9) "they sum to 1"))))

(deftest source-samples-fit-the-distribution
    (:suite device-conformance
     :claim "For a photon source, how often each pattern occurs among the device's samples is consistent with its exact probability, by the exact binomial test with a chance of a false alarm of at most 1e-6 a trial, and no pattern outside the distribution occurs")
  (with-factors ((seed (%seeds)))
    (let* ((device (%source-device 'device-modes 'inject 'detect 'exact-distribution))
           (prng (make-prng seed)))
      (%prepare-source device prng)
      (let* ((distribution (exact-distribution device))
             (alpha (/ *false-alarm-rate* (* 2 (length distribution))))
             (logs (%log-factorials *runs*))
             (counts (%tally (mapcar #'sample-record-pattern (%detect device *runs* prng)))))
        (loop for (pattern . probability) in distribution
              do (let ((count (gethash pattern counts 0)))
                   (expect (%consistent-p count probability alpha logs)
                           (format nil "~S: ~D of ~D runs, probability ~A" pattern count *runs* probability))
                   (remhash pattern counts)))
        (expect-equal 0 (hash-table-count counts) :description "no pattern outside the distribution")))))

;;; ------------------------------------------------------------------
;;; Light described bin by bin (ROADMAP.md, 0.8.0)

(defun %bins-device (&rest operations)
  "A new device under test that takes light described bin by bin.  Skips the
current test unless it declares it and supports every one of OPERATIONS."
  (let ((device (apply #'%fresh-device operations)))
    (unless (member :bins (device-input-types device))
      (%skip "the device doesn't take light described bin by bin"))
    device))

(defun %prepare-bins (device prng)
  "Program DEVICE to a random unitary, when it can realise any, and inject light
described bin by bin: as many bins as the suite injects photons, one at least,
hold a photon, a superposition of none, one and two, or light squeezed or
displaced by at most 0.15 of which half has lost a photon; the others are dark.
Returns the light."
  (let* ((modes (device-modes device))
         (lit (subseq (%random-permutation prng modes) 0 (max 1 (min modes (%photons device))))))
    (flet ((up-to (most) (* most (prng-float prng)))
           (turned (size) (* size (cis (* 2 pi (prng-float prng))))))
      (when (and (device-universal-p device) (%supports-p device 'program-device))
        (program-device device (random-unitary modes :uniform (%uniform prng))))
      (inject device
              (make-bin-light
               (loop for mode below modes
                     collect (cond ((not (member mode lit)) 0)
                                   (t (ecase (prng-below prng 3)
                                        (0 1)
                                        (1 (list :amplitudes (list 1 (turned (up-to 1)) (turned (up-to 1/2)))))
                                        (2 (list :squeezing (+ 1/20 (up-to 1/10)) :phase (up-to 6)
                                                 :displacement (turned (up-to 3/20)) :subtracted (prng-below prng 2)))))))
               :cut 1/10000)))))

(defun %most-photons (light)
  "The most photons that LIGHT, described bin by bin, holds as it was cut."
  (loop for amplitudes in (bin-light-amplitudes light) sum (1- (length amplitudes))))

(deftest bins-records-are-complete
    (:suite device-conformance
     :claim "For light described bin by bin, INJECT returns it, and DETECT returns as many sample records as asked, each a pattern of the device's modes with the device's name and detector model and the injected light; a simulated device detects no more photons than the light holds as it was cut")
  (with-factors ((seed (%seeds)) (count (integers 0 5)))
    (let* ((device (%bins-device 'device-modes 'inject 'detect))
           (prng (make-prng seed))
           (light (%prepare-bins device prng))
           (records (%detect device count prng)))
      (expect (bin-light-p light) "INJECT returns the light")
      (expect-equal count (length records))
      (expect (every #'sample-record-p records) "all sample records")
      (dolist (record records)
        (let ((pattern (sample-record-pattern record)))
          (expect-equal (device-modes device) (length pattern) :description "a count for each mode")
          (expect (eq light (sample-record-input record)) "the injected light")
          (expect-equal (device-name device) (sample-record-device record))
          (when (and (%supports-p device 'device-simulated-p) (device-simulated-p device))
            (expect (<= (photon-count pattern) (%most-photons light)) "no photons from nowhere"))
          (when (%supports-p device 'device-detection)
            (expect-equal (device-detection device) (sample-record-detection record)))
          (when (eq (sample-record-detection record) :threshold)
            (expect (every (lambda (n) (<= n 1)) pattern) "clicks are 0 or 1")))))))

(deftest bins-distribution-is-one
    (:suite device-conformance
     :claim "For light described bin by bin, EXACT-DISTRIBUTION gives each pattern of the device's modes at most once, with probabilities of at least 0 that sum to 1 within the light's error bound and 1e-9; and light with a photon in some of the modes and none in the others has the distribution of the Fock state, within 1e-9")
  (with-factors ((seed (%seeds)))
    (let* ((device (%bins-device 'device-modes 'inject 'exact-distribution))
           (prng (make-prng seed))
           (light (%prepare-bins device prng))
           (distribution (exact-distribution device))
           (patterns (mapcar #'car distribution)))
      (expect (every (lambda (p) (and (fock-state-p p) (= (length p) (device-modes device)))) patterns)
              "patterns of the device's modes")
      (expect-equal (length patterns) (length (remove-duplicates patterns :test #'equal)) :description "each once")
      (expect (every (lambda (entry) (typep (cdr entry) '(real 0))) distribution) "no negative probability")
      (expect (<= (abs (- 1 (reduce #'+ distribution :key #'cdr))) (+ (bin-light-error-bound light) 1d-9))
              "they sum to 1")
      (when (member :fock (device-input-types device))
        (let ((photons (%random-input prng (device-modes device) (%photons device))))
          (flet ((table (input)
                   (inject device input)
                   (exact-distribution device)))
            (let ((fock (table photons)) (bins (table (make-bin-light photons))))
              (expect (loop for (pattern . p) in (append fock bins)
                            always (<= (abs (- (or (cdr (assoc pattern fock :test #'equal)) 0)
                                               (or (cdr (assoc pattern bins :test #'equal)) 0)))
                                       1d-9))
                      "photons are photons, however they are described"))))))))

(deftest bins-samples-fit-the-distribution
    (:suite device-conformance
     :claim "For light described bin by bin, how often each pattern occurs among the device's samples is consistent with its exact probability, by the exact binomial test with a chance of a false alarm of at most 1e-6 a trial, and no pattern outside the distribution occurs")
  (with-factors ((seed (%seeds)))
    (let* ((device (%bins-device 'device-modes 'inject 'detect 'exact-distribution))
           (prng (make-prng seed)))
      (%prepare-bins device prng)
      (let* ((distribution (exact-distribution device))
             (alpha (/ *false-alarm-rate* (* 2 (length distribution))))
             (logs (%log-factorials *runs*))
             (counts (%tally (mapcar #'sample-record-pattern (%detect device *runs* prng)))))
        (loop for (pattern . probability) in distribution
              do (let ((count (gethash pattern counts 0)))
                   (expect (%consistent-p count probability alpha logs)
                           (format nil "~S: ~D of ~D runs, probability ~A" pattern count *runs* probability))
                   (remhash pattern counts)))
        (expect-equal 0 (hash-table-count counts) :description "no pattern outside the distribution")))))

;;; ------------------------------------------------------------------
;;; Feed-forward (ROADMAP.md, 0.7.0)

(defun %feed-forward-device (&rest operations)
  "A new device under test with feed-forward, which supports every one of
OPERATIONS.  Skips the current test for any other, and for one of fewer than
three modes: one to read and two to change."
  (let ((device (apply #'%fresh-device 'device-modes 'program-feed-forward 'inject operations)))
    (when (< (device-modes device) 3)
      (%skip "the device has fewer than three modes"))
    device))

(defun %set-steps (device steps)
  "Set the feed-forward STEPS of DEVICE.  Skips the current test when they are
more than the device can do."
  (handler-bind ((photonic-error (lambda (c) (%skip "the device refused the steps: ~A" c))))
    (program-feed-forward device steps)))

(defun %prepare-feed-forward (device prng)
  "Program DEVICE and inject light as %PREPARE does, and set one step: it reads
one mode, and sends two others through one of two Haar-random networks, the
first when it reads nothing.  Returns the input and the mode read."
  (destructuring-bind (read a b . rest) (%random-permutation prng (device-modes device))
    (declare (ignore rest))
    (let ((input (%prepare device prng))
          (dark (random-unitary 2 :uniform (%uniform prng)))
          (bright (random-unitary 2 :uniform (%uniform prng))))
      (%set-steps device (list (list :read (list read) :to (list a b)
                                     :network (lambda (record) (if (zerop (first record)) dark bright)))))
      (values input read))))

(deftest feed-forward-follows-the-reading
    (:suite device-conformance
     :claim "On a universal device, a photon meets a balanced beam splitter and another a random network W on one of its outputs and a third mode; with W undone when the other output shows the first photon, the second always comes out where it went in or is lost, and with W undone and a balanced beam splitter after it otherwise, two photons left never part: the exact probability of anything else is at most ten times the tolerance squared times the number of modes")
  (with-factors ((seed (%seeds)))
    (let* ((device (%feed-forward-device 'program-device 'exact-distribution))
           (modes (device-modes device))
           (prng (make-prng seed))
           (half (sqrt 0.5d0))
           (splitter (make-complex-matrix 2 2 :initial-contents (list (list half half) (list half (- half)))))
           (scrambler (random-unitary 2 :uniform (%uniform prng)))
           (undone (adjoint scrambler)))
      (unless (device-universal-p device)
        (%skip "the device isn't universal"))
      (when (< (%photons device) 2)
        (%skip "fewer than two photons"))
      (destructuring-bind (read a b . rest) (%random-permutation prng modes)
        (declare (ignore rest))
        (program-device device (matrix* (embed-unitary scrambler (list a b) modes)
                                        (embed-unitary splitter (list read a) modes)))
        (inject device (make-fock-state modes (list read b)))
        (%set-steps device (list (list :read (list read) :to (list a b)
                                       :network (lambda (record)
                                                  (if (plusp (first record)) undone (matrix* splitter undone))))))
        (let ((stray (loop for (pattern . probability) in (exact-distribution device)
                           when (and (plusp (nth a pattern))
                                     (or (plusp (nth read pattern)) (plusp (nth b pattern))))
                             sum probability)))
          (observe :stray stray)
          (expect (<= stray (+ (* 10 modes (expt *tolerance* 2)) 1d-12))
                  (format nil "probability ~A of going elsewhere" stray)))))))

(deftest feed-forward-records-are-complete
    (:suite device-conformance
     :claim "With a step set, DETECT returns as many sample records as asked, each a pattern of the device's modes with the device's name and the injected input, and records with the same reading have the same phases")
  (with-factors ((seed (%seeds)) (count (integers 0 9)))
    (let* ((device (%feed-forward-device 'detect))
           (prng (make-prng seed)))
      (multiple-value-bind (input read) (%prepare-feed-forward device prng)
        (let ((records (%detect device count prng))
              (phases (make-hash-table)))
          (expect-equal count (length records))
          (expect (every #'sample-record-p records) "all sample records")
          (dolist (record records)
            (let ((pattern (sample-record-pattern record)))
              (expect-equal (device-modes device) (length pattern) :description "a count for each mode")
              (expect-equal input (sample-record-input record))
              (expect-equal (device-name device) (sample-record-device record))
              (let ((dark (zerop (nth read pattern))))
                (expect (equalp (sample-record-phases record)
                                (or (gethash dark phases) (setf (gethash dark phases) (sample-record-phases record))))
                        "the same reading, the same phases")))))))))

(deftest feed-forward-distribution-is-one
    (:suite device-conformance
     :claim "With a step set, EXACT-DISTRIBUTION gives each pattern of the device's modes at most once, none with more photons than were injected, with probabilities of at least 0 that sum to 1 within 1e-9")
  (with-factors ((seed (%seeds)))
    (let* ((device (%feed-forward-device 'exact-distribution))
           (input (%prepare-feed-forward device (make-prng seed)))
           (distribution (exact-distribution device))
           (patterns (mapcar #'car distribution)))
      (expect (every (lambda (p) (and (fock-state-p p) (= (length p) (device-modes device)))) patterns)
              "patterns of the device's modes")
      (expect (every (lambda (p) (<= (photon-count p) (photon-count input))) patterns) "no photons from nowhere")
      (expect-equal (length patterns) (length (remove-duplicates patterns :test #'equal)) :description "each once")
      (expect (every (lambda (entry) (typep (cdr entry) '(real 0))) distribution) "no negative probability")
      (expect (< (abs (- 1 (reduce #'+ distribution :key #'cdr))) 1d-9) "they sum to 1"))))

(deftest feed-forward-samples-fit-the-distribution
    (:suite device-conformance
     :claim "With a step set, how often each pattern occurs among the device's samples is consistent with its exact probability, by the exact binomial test with a chance of a false alarm of at most 1e-6 a trial, and no pattern outside the distribution occurs")
  (with-factors ((seed (%seeds)))
    (let* ((device (%feed-forward-device 'detect 'exact-distribution))
           (prng (make-prng seed)))
      (%prepare-feed-forward device prng)
      (let* ((distribution (exact-distribution device))
             (alpha (/ *false-alarm-rate* (* 2 (length distribution))))
             (logs (%log-factorials *runs*))
             (counts (%tally (mapcar #'sample-record-pattern (%detect device *runs* prng)))))
        (loop for (pattern . probability) in distribution
              do (let ((count (gethash pattern counts 0)))
                   (expect (%consistent-p count probability alpha logs)
                           (format nil "~S: ~D of ~D runs, probability ~A" pattern count *runs* probability))
                   (remhash pattern counts)))
        (expect-equal 0 (hash-table-count counts) :description "no pattern outside the distribution")))))

(deftest feed-forward-can-be-taken-back
    (:suite device-conformance
     :claim "With its steps set to none, a device is as it was before it had any: its records have the device's phases, and its exact distribution is the same")
  (with-factors ((seed (%seeds)))
    (let* ((device (%feed-forward-device))
           (prng (make-prng seed))
           (exact (%supports-p device 'exact-distribution)))
      (%prepare device prng)
      (let ((before (and exact (exact-distribution device))))
        (destructuring-bind (read a b . rest) (%random-permutation prng (device-modes device))
          (declare (ignore rest))
          (%set-steps device (list (list :read (list read) :to (list a b)
                                         :network (constantly (random-unitary 2 :uniform (%uniform prng)))))))
        (expect-equal '() (program-feed-forward device '()) :description "no steps")
        (when exact
          (expect-equal before (exact-distribution device)))
        (when (and (%supports-p device 'detect) (%supports-p device 'device-phases))
          (dolist (record (%detect device 3 prng))
            (expect (equalp (device-phases device) (sample-record-phases record)) "the device's phases")))))))

;;; ------------------------------------------------------------------
;;; Characterisation and bad arguments

(deftest characterisation-is-recorded
    (:suite device-conformance
     :claim "CHARACTERISE-DEVICE returns a square matrix of the device's modes and the calibration reference that DEVICE-CALIBRATION then gives, a property list of which the caller has a copy")
  (let ((device (%fresh-device 'device-modes 'device-calibration 'characterise-device)))
    (multiple-value-bind (moduli reference) (characterise-device device)
      (expect (and (arrayp moduli)
                   (equal (array-dimensions moduli) (list (device-modes device) (device-modes device))))
              "a matrix of the device's modes")
      (expect (and (consp reference) (evenp (length reference))) "a property list")
      (expect-equal reference (device-calibration device))
      (when (consp reference)
        (let ((kept (copy-list reference)))
          (setf (first (device-calibration device)) :changed
                (first reference) :changed)
          (expect-equal kept (device-calibration device) :description "the caller has a copy"))))))

(defun %bad-calls (device modes)
  "Calls of DEVICE's operations with arguments no device of MODES modes can
take, each as a list of the operation, what is wrong and a function of no
arguments."
  (list (list 'set-phases "phases that aren't a sequence" (lambda () (set-phases device :phases)))
        (list 'program-device "a target that isn't a matrix" (lambda () (program-device device :target)))
        (list 'program-device "a target of the wrong size"
              (lambda () (program-device device (identity-matrix (1+ modes)))))
        (list 'program-device "a target that isn't unitary"
              (lambda () (program-device device (make-complex-matrix modes modes :initial-element 2))))
        (list 'program-feed-forward "steps that aren't a list" (lambda () (program-feed-forward device :steps)))
        (list 'program-feed-forward "a step that reads a mode the device doesn't have"
              (lambda () (program-feed-forward device (list (list :read (list modes))))))
        (list 'program-feed-forward "a mode read twice"
              (lambda () (program-feed-forward device (list (list :read '(0)) (list :read '(0))))))
        (list 'program-feed-forward "a network without a function"
              (lambda () (program-feed-forward device (list (list :read '(0) :to '(1) :network :network)))))
        (list 'inject "an input that isn't a Fock state" (lambda () (inject device :light)))
        (list 'inject "an input of too many modes" (lambda () (inject device (make-fock-state (1+ modes)))))
        (list 'inject "a negative photon count"
              (lambda () (inject device (cons -1 (make-list (1- modes) :initial-element 0)))))
        (list 'detect "a negative number of runs" (lambda () (detect device -1)))
        (list 'detect "a number of runs that isn't a number" (lambda () (detect device :many)))))

(deftest bad-arguments-are-refused
    (:suite device-conformance
     :claim "Phases, targets, feed-forward steps, inputs and run counts that no device can take signal a PHOTONIC-ERROR")
  (let* ((device (%fresh-device 'device-modes))
         (modes (device-modes device)))
    (when (%supports-p device 'inject)
      (inject device (make-fock-state modes)))
    (loop for (operation wrong call) in (%bad-calls device modes)
          when (%supports-p device operation)
            do (expect-signals photonic-error (funcall call) :description (format nil "~A given ~A" operation wrong)))))

;;; ------------------------------------------------------------------
;;; Running it

(defun %check-argument (name value type expected)
  "Signal ARGUMENT-ERROR from CHECK-DEVICE unless VALUE is of TYPE."
  (unless (typep value type)
    (error 'argument-error :operator 'check-device :name name :value value :expected expected)))

(defun check-device (make-device &key (tolerance 1d-6) (photons 2) (runs 1000) (trials 10) seed
                                      (stream *standard-output*))
  "Run the suite DEVICE-CONFORMANCE on the devices MAKE-DEVICE makes, print
its report to STREAM (or nothing when STREAM is NIL) and return the report,
which CL-FALSIFY:REPORT-PASSED-P judges.

MAKE-DEVICE is a function of no arguments that returns a device; each trial
calls it once.  TOLERANCE, a non-negative real, is the largest programming
distance allowed to a universal device.  PHOTONS, a non-negative integer,
is the most photons injected, when the device's limit allows them.  RUNS, a
positive integer, is how many runs each trial compares with the exact
distribution.  TRIALS, a positive integer, is how often each test is run,
and SEED, an integer, fixes every draw; without one, a fresh seed is drawn
and reported.

On a live device this sets its phases, injects light and takes runs:
choose RUNS and TRIALS for what they cost."
  (%check-argument 'make-device make-device 'function "a function of no arguments that returns a device")
  (%check-argument 'tolerance tolerance '(real 0) "a non-negative real")
  (%check-argument 'photons photons '(integer 0) "a non-negative integer")
  (%check-argument 'runs runs '(integer 1) "a positive integer")
  (%check-argument 'trials trials '(integer 1) "a positive integer")
  (%check-argument 'seed seed '(or null integer) "NIL or an integer")
  (let ((*make-device* make-device)
        (*tolerance* tolerance)
        (*photons* photons)
        (*runs* runs))
    ;; Two photons in one mode that partly overlap make a simulated device
    ;; sample from a table, and say so.
    (handler-bind ((method-substituted #'muffle-warning))
      (run 'device-conformance :stream (or stream *standard-output*) :print (and stream t)
                               :trials trials :seed seed))))
