;;;; src/adaptive.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Adaptive networks (ROADMAP.md, 0.7.0): feed-forward, where detectors read
;;;; some of the modes and what they report chooses the network the others go
;;;; through next.  docs/adaptive.md has the proofs in full.
;;;;
;;;; A program is a network U on M modes and then any number of steps.  A step
;;;; reads some modes, lets the others wait, and sends some of those through a
;;;; network that is a function of everything read so far.  At the end every
;;;; mode is read.
;;;;
;;;; One outcome.  Write r for all that the detectors report, and W(r) for the
;;;; one network made of the choices that r itself makes: W(r) = ... (1 + V(r_1))
;;;; U, 1 + V meaning V on modes not read yet and nothing on the others.  Then the
;;;; program reports r with the probability with which the fixed network W(r)
;;;; does.  Proof: with E(r_1) the projector on "the modes read first show r_1",
;;;; the run's amplitude is <r_2| V(r_1) E(r_1) U |in>.  V(r_1) acts on other
;;;; modes than E(r_1), so they commute, and the amplitude is <r_1, r_2| (1 +
;;;; V(r_1)) U |in>.  Repeat for each step.  The proof asks nothing of the input,
;;;; so it holds for any light.  It holds for lossy networks, whose lost light
;;;; goes to modes that nobody reads; for photons with internal states, which are
;;;; further modes that every V treats alike while detectors see totals; and for
;;;; clicks, which stand for all the counts they could be, since those all
;;;; follow the same path.
;;;;
;;;; So every probability here is one that a layer below computes, for the path's
;;;; own network.  The table over all r is that of no single network, but it sums
;;;; to 1: each V keeps the photons it is given, so the sum over the later
;;;; readings gives the chance of the earlier ones, whatever V is.
;;;;
;;;; Samples.  The first network is sampled by Clifford and Clifford's
;;;; algorithm.  Each later one is taken one beam splitter at a time.  Let x be
;;;; a sample of a network W, and W' be W and then a beam splitter on the modes a
;;;; and b.  Keep every count of x but those of a and b, whose sum is n, and draw
;;;; (k, n - k) afresh with chances proportional to P_W'(x with (k, n - k)).  The
;;;; result is a sample of W'.  Proof: the splitter changes neither the other
;;;; counts nor the sum, so these have the same joint law under W and W', and the
;;;; new pair is drawn from its law under W' given them.  Reading a mode fixes a
;;;; count that no later splitter touches.  S. Bravyi, D. Gosset and Y. Liu do
;;;; the same for the gates of qubit circuits ("How to simulate quantum
;;;; measurement without computing marginals", Phys. Rev. Lett. 128, 220503,
;;;; 2022).
;;;;
;;;; For N photons in the columns c_1 .. c_N of the network, a count pattern has
;;;; the probability |perm A|^2 / prod t! up to a constant factor, A holding a row
;;;; of the network for each photon counted.  So a splitter that meets n photons
;;;; takes n + 1 permanents of size N, which differ in n rows.  A phase, or a
;;;; swap of two modes, takes none.
;;;;   Loss.  A mode's photons are lost to a private mode of the vacuum, which
;;;; takes no permanent either: the chance that k of n arrive is C(n, k) t^k (1 -
;;;; t)^(n-k) whatever the others do, since the private mode's row is a multiple
;;;; of the mode's own.  That row stays as it was, one for each photon lost.  A
;;;; lossy network V = A D B+, A and B unitary and D its singular values, is then
;;;; splitters, losses and splitters.
;;;;   Internal states.  Photons in mode a in the internal state l are in the mode
;;;; (a, l) of a larger network, and the splitter acts on the pair (a, l), (b, l)
;;;; for each l alike: one draw for each.  Groups of photons that are orthogonal
;;;; to each other, as a photon source has them, don't interfere: each has a
;;;; probability of its own, and is drawn by itself.  The step's function sees
;;;; the total.
;;;;
;;;; A step's function is the caller's: it is called in the caller's thread
;;;; only, once for each record met, and must always give the same answer.

(in-package #:cl-photonic/adaptive)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted
or circular list."
  (and (listp object) (handler-case (list-length object) (type-error () nil)) t))

(defun square-matrix-p (object &optional size)
  "True when OBJECT is a square complex matrix, of SIZE rows when given."
  (and (complex-matrix-p object)
       (= (array-dimension object 0) (array-dimension object 1) (or size (array-dimension object 0)))))

;;; ------------------------------------------------------------------
;;; The program

(defclass adaptive-step ()
  ((read :initarg :read :reader step-read
         :documentation "The modes that detectors read, a list.")
   (transmission :initarg :transmission :reader step-transmission
                 :documentation "The probability that a photon in a mode not read yet outlives the wait.")
   (to :initarg :to :reader step-to
       :documentation "The modes the chosen network acts on, a list.")
   (network :initarg :network :reader step-network
            :documentation "The function from the record so far to the network, or NIL for a step without one."))
  (:documentation "One step of an adaptive program: modes are read, the others
wait, and some of them go through a network that depends on what was read."))

(defclass adaptive-program ()
  ((network :initarg :network :reader %network
            :documentation "The first network, a square complex matrix.")
   (steps :initarg :steps :reader %steps
          :documentation "The ADAPTIVE-STEPs, a list in order.")
   (detection :initarg :detection :reader %detection
              :documentation "What every detector reports: :NUMBER-RESOLVING or :THRESHOLD."))
  (:documentation "A network, and what detectors change of it while the light is
on its way.  It never changes.  See MAKE-ADAPTIVE-PROGRAM."))

(defun adaptive-program-p (object)
  "True when OBJECT is an adaptive program."
  (typep object 'adaptive-program))

(defun modes (program)
  "The number of modes of the adaptive program PROGRAM."
  (array-dimension (%network program) 0))

(defmethod print-object ((program adaptive-program) stream)
  (print-unreadable-object (program stream :type t :identity t)
    (format stream "~D mode~:P, ~D step~:P, ~(~A~)" (modes program) (length (%steps program)) (%detection program))))

(defun check-program (operator program)
  "Signal ARGUMENT-ERROR from OPERATOR unless PROGRAM is an adaptive program."
  (unless (adaptive-program-p program)
    (argument-fail operator 'program program "an adaptive program (MAKE-ADAPTIVE-PROGRAM)")))

(defun make-step (description unread)
  "The ADAPTIVE-STEP that DESCRIPTION, a plist of MAKE-ADAPTIVE-PROGRAM's,
stands for when the modes UNREAD haven't been read before it."
  (flet ((fail (expected) (argument-fail 'make-adaptive-program 'steps description expected))
         (mode-list-p (object among)
           (and (proper-list-p object)
                (every (lambda (m) (member m among)) object)
                (= (length object) (length (remove-duplicates object))))))
    (unless (and (proper-list-p description) (evenp (length description))
                 (loop for key in description by #'cddr
                       always (member key '(:read :transmission :to :network))))
      (fail "steps that are property lists of :READ, :TRANSMISSION, :TO and :NETWORK"))
    (destructuring-bind (&key read (transmission 1) to network) description
      (unless (and read (mode-list-p read unread))
        (fail "steps whose :READ is a list of one or more distinct modes not read before"))
      (unless (mode-list-p to (set-difference unread read))
        (fail "steps whose :TO is a list of distinct modes not read yet"))
      (unless (and (realp transmission) (<= 0 transmission 1))
        (fail "steps whose :TRANSMISSION is a real from 0 to 1"))
      (unless (if to (functionp network) (null network))
        (fail "steps whose :NETWORK is a function of the record, given with :TO and only then"))
      (make-instance 'adaptive-step
                     :read (copy-list read) :to (copy-list to) :network network
                     :transmission (if (< transmission 1/1000000000000000000000000000000)
                                       0d0
                                       (coerce transmission 'double-float))))))

(defun make-adaptive-program (network steps &key (detection :number-resolving))
  "A program for a machine with feed-forward: light goes through NETWORK, a
square complex matrix with singular values at most 1, and then through each of
STEPS, a list of property lists
  (:read MODES :transmission SHARE :to MODES :network FUNCTION).
A step's detectors read the modes :READ, which nothing touches again.  The
light in every other mode not read yet waits, and each of its photons outlives
that with probability :TRANSMISSION, 1 by default.  Then the modes :TO go
through the network that FUNCTION returns: a square complex matrix, entry
[a, b] the amplitude from the B-th of :TO to the A-th, or NIL for no change.
A step without :TO and :NETWORK only reads and waits.

FUNCTION is called with the record so far, a fresh list of what the detectors
reported for every mode read, in the order in which the steps list them.  Any
record the light might give can come up, however unlikely.  It must
return the same network whenever it is called with the same record.

After the last step every mode left is read.  DETECTION is what all detectors
report, :NUMBER-RESOLVING, photon counts (the default), or :THRESHOLD, 1 for a
click and 0 for none."
  (unless (square-matrix-p network)
    (argument-fail 'make-adaptive-program 'network network "a square complex matrix"))
  (without-common-loss 'make-adaptive-program 'network network)
  (unless (member detection (detection-types))
    (argument-fail 'make-adaptive-program 'detection detection "one of :NUMBER-RESOLVING or :THRESHOLD"))
  (unless (proper-list-p steps)
    (argument-fail 'make-adaptive-program 'steps steps "a list of steps, property lists"))
  (let ((unread (loop for m below (array-dimension network 0) collect m)))
    (make-instance 'adaptive-program
                   :network (copy-matrix network) :detection detection
                   :steps (loop for description in steps
                                for step = (make-step description unread)
                                do (setf unread (set-difference unread (step-read step)))
                                collect step))))

(defun adaptive-program-modes (program)
  "The number of modes of the adaptive program PROGRAM."
  (check-program 'adaptive-program-modes program)
  (modes program))

(defun adaptive-program-network (program)
  "The network PROGRAM sends light through first, as a fresh matrix."
  (check-program 'adaptive-program-network program)
  (copy-matrix (%network program)))

(defun adaptive-program-steps (program)
  "The steps of PROGRAM, as a fresh list of property lists that
MAKE-ADAPTIVE-PROGRAM takes."
  (check-program 'adaptive-program-steps program)
  (mapcar (lambda (step)
            (list :read (copy-list (step-read step)) :transmission (step-transmission step)
                  :to (copy-list (step-to step)) :network (step-network step)))
          (%steps program)))

(defun adaptive-program-detection (program)
  "What the detectors of PROGRAM report: :NUMBER-RESOLVING or :THRESHOLD."
  (check-program 'adaptive-program-detection program)
  (%detection program))

;;; ------------------------------------------------------------------
;;; The path of one record

(defun chosen-network (operator step record)
  "The network that STEP chooses after RECORD, checked, or NIL for no change."
  (when (step-to step)
    (let ((network (funcall (step-network step) (copy-list record))) (size (length (step-to step))))
      (when network
        (unless (square-matrix-p network size)
          (argument-fail operator 'network network
                         (format nil "a ~D x ~:*~D complex matrix, or NIL, from the function of a step" size)))
        (without-common-loss operator 'network network)
        network))))

(defun map-paths (function program reported)
  "Call FUNCTION for each step of PROGRAM with the step, the record of the modes
read up to it when the detectors report the pattern REPORTED, and the modes not
read then."
  (let ((record '()) (unread (loop for m below (modes program) collect m)))
    (dolist (step (%steps program))
      (setf record (append record (mapcar (lambda (m) (nth m reported)) (step-read step)))
            unread (remove-if (lambda (m) (member m (step-read step))) unread))
      (funcall function step record unread))))

(defun flushed (z)
  "The complex double-float Z with each part below 1e-120 set to 0, so that
no product of two of them underflows."
  (flet ((part (x) (if (< (abs x) 1d-120) 0d0 x)))
    (complex (part (realpart z)) (part (imagpart z)))))

(defun after-step (operator step record unread network)
  "NETWORK, and then what STEP does to the modes UNREAD after RECORD."
  (let ((chosen (chosen-network operator step record))
        (kept (sqrt (step-transmission step)))
        (result (copy-matrix network))
        (to (step-to step))
        (columns (array-dimension network 1)))
    (dotimes (c columns result)
      (dolist (m unread)
        (setf (aref result m c) (flushed (* kept (aref result m c)))))
      (when chosen
        (let ((light (mapcar (lambda (m) (aref result m c)) to)))
          (loop for m in to
                for a from 0
                do (setf (aref result m c)
                         (flushed (loop for z in light
                                        for b from 0
                                        sum (* z (flushed (aref chosen a b))))))))))))

(defun path-finder (operator program)
  "A function from a pattern the detectors of PROGRAM report to the one network
that acts as PROGRAM does on the runs that report it.  Each step's function is
called once for each record met."
  (let ((paths (make-hash-table :test #'equal)))
    (lambda (reported)
      (let ((network (%network program)))
        (map-paths (lambda (step record unread)
                     (setf network (or (gethash record paths)
                                       (setf (gethash record paths)
                                             (after-step operator step record unread network)))))
                   program reported)
        network))))

(defun check-pattern (operator name program pattern)
  "Signal an error from OPERATOR unless PATTERN is one that the detectors of
PROGRAM can report."
  (unless (and (fock-state-p pattern)
               (or (eq (%detection program) :number-resolving) (every (lambda (n) (<= n 1)) pattern)))
    (argument-fail operator name pattern
                   (if (eq (%detection program) :threshold)
                       "a list of 0s and 1s, for threshold detectors"
                       "a Fock state (a list of non-negative integers)")))
  (unless (= (length pattern) (modes program))
    (error 'dimension-mismatch :operator operator
                               :expected (list (modes program)) :actual (list (length pattern)))))

(defun adaptive-network (program pattern)
  "The one network that acts as PROGRAM does on the runs whose detectors report
PATTERN, a list of what they report for each mode, as a fresh matrix.  Only
the modes that the steps read decide which it is."
  (check-program 'adaptive-network program)
  (check-pattern 'adaptive-network 'pattern program pattern)
  (copy-matrix (funcall (path-finder 'adaptive-network program) pattern)))

;;; ------------------------------------------------------------------
;;; Probabilities
;;;
;;; What a kernel below needs of a path's network is prepared once for each
;;; path, in the caller's thread; the patterns are then numbered tasks.

(defun check-light (operator program light gram)
  "Signal an error from OPERATOR unless LIGHT is a Fock state, a photon source
or a Gaussian state of PROGRAM's modes, and GRAM is given with the first only.
Return the most photons it can hold, or NIL when there is no end to them."
  (multiple-value-bind (size photons)
      (cond ((fock-state-p light) (values (length light) (reduce #'+ light)))
            ((photon-source-p light) (values (photon-source-modes light) (most-photons light)))
            ((gaussian-state-p light) (gaussian-modes light))
            (t (argument-fail operator 'light light "a Fock state, a photon source or a Gaussian state")))
    (unless (= size (modes program))
      (error 'dimension-mismatch :operator operator :expected (list (modes program)) :actual (list size)))
    (if (listp light)
        (check-photons operator photons)
        (when gram (argument-fail operator 'gram gram "NIL, unless LIGHT is a Fock state")))
    (check-gram operator gram (or photons 0))
    photons))

(defun lossless-p (network)
  "True when the square matrix NETWORK is unitary."
  (<= (unitarity-deviation network) *unitarity-tolerance*))

(defun fock-kernel (operator light gram)
  "A function that prepares a path's network for the Fock state LIGHT, whose
photons have the Gram matrix GRAM or are identical: it returns a function from a
pattern of photon counts to its probability."
  (let* ((photons (reduce #'+ light))
         (states (or gram (uniform-gram-matrix photons 1)))
         (norm (input-norm light states)))
    (lambda (network)
      (let ((lost (unless (lossless-p network)
                    (check-photons operator photons *distinguishability-limit* '*distinguishability-limit* 20)
                    (lost-light (loss-dilation network) (length light)))))
        (lambda (pattern)
          (if (and (null gram) (or (null lost) (= photons (reduce #'+ pattern))))
              (probability network light pattern)
              (interference-probability network lost light pattern states norm)))))))

(defun table-of (patterns prepare finder detection work)
  "The probabilities of the count PATTERNS, an alist in their order: each by
the function that PREPARE makes of the network of its path, which FINDER gives
from what detectors of the type DETECTION report."
  (let* ((kernels (make-hash-table :test #'eq))
         (items (mapcar (lambda (pattern)
                          (let ((network (funcall finder (detect-pattern pattern detection))))
                            (cons pattern
                                  (or (gethash network kernels)
                                      (setf (gethash network kernels) (funcall prepare network))))))
                        patterns)))
    (mapcar-tasks (lambda (item) (cons (car item) (funcall (cdr item) (car item)))) items work)))

(defun counts-behind (program report photons)
  "The patterns of at most PHOTONS photons that the detectors of PROGRAM report
as REPORT, in pattern order."
  (if (eq (%detection program) :number-resolving)
      (and (<= (reduce #'+ report) photons) (list report))
      (let* ((clicks (loop for n in report for m from 0 when (plusp n) collect m))
             (more (- photons (length clicks))))
        (cond ((minusp more) '())
              ((null clicks) (list (copy-list report)))
              (t (mapcar (lambda (extra)
                           (let ((pattern (copy-list report)))
                             (loop for m in clicks for n in extra do (incf (nth m pattern) n))
                             pattern))
                         (output-patterns (length clicks) more :at-most t)))))))

(defun fock-table (operator program light gram &optional (report nil one))
  "The probabilities of the photon counts the Fock state LIGHT can give, an
alist in pattern order: of those that the detectors of PROGRAM report as
REPORT, when given.  Without loss, only counts of all its photons."
  (let* ((photons (reduce #'+ light))
         (modes (modes program))
         (finder (path-finder operator program))
         (prepare (fock-kernel operator light gram))
         (detection (%detection program))
         (work (+ 1000 (* photons (ash 1 (min 60 (if gram (* 2 photons) photons)))))))
    (flet ((table (patterns) (table-of patterns prepare finder detection work))
           (all-there-p (pattern) (= photons (reduce #'+ pattern))))
      (if one
          (let ((patterns (counts-behind program report photons)))
            (table (if (lossless-p (funcall finder report)) (remove-if-not #'all-there-p patterns) patterns)))
          (let ((whole (output-patterns modes photons)))
            (table (if (every (lambda (p) (lossless-p (funcall finder (detect-pattern p detection)))) whole)
                       whole
                       (output-patterns modes photons :at-most t))))))))

(defun source-table (operator program light &optional (report nil one))
  "The probabilities of the photon counts the photon source LIGHT can give, an
alist in pattern order, without its rule on the fewest photons but over the
probability that its pulses hold so many: of those that the detectors
of PROGRAM report as REPORT, when given."
  (let* ((finder (path-finder operator program))
         (detection (%detection program))
         (most (most-photons light))
         (patterns (if one
                       (counts-behind program report most)
                       (output-patterns (modes program) most :at-most t)))
         (table (make-hash-table :test #'equal))
         (paths '()))
    (check-photons operator most *distinguishability-limit* '*distinguishability-limit* 20)
    (dolist (pattern patterns)
      (let* ((network (funcall finder (detect-pattern pattern detection))) (path (assoc network paths :test #'eq)))
        (if path (push pattern (cdr path)) (push (list network pattern) paths))))
    (multiple-value-bind (f e) (kept-chance light 1d0)
      (loop for (network . patterns) in (reverse paths)
            do (multiple-value-bind (survival rest lossless) (light-path operator network light)
                 (loop for (pattern . p)
                         in (if (zerop survival)
                                (mapcar (lambda (p) (cons p (if (every #'zerop p) (scaled-back (/ f) (- e)) 0d0))) patterns)
                                (pattern-chances rest lossless light survival patterns f e))
                       do (setf (gethash pattern table) p)))))
    (mapcar (lambda (pattern) (cons pattern (gethash pattern table))) patterns)))

(defun kept-entries (operator program light entries)
  "ENTRIES, an alist of the counts of the photon source LIGHT, as what the
detectors of PROGRAM report of them, among the runs its rule keeps."
  (let* ((fewest (photon-source-fewest-photons light))
         (reported (detect-distribution entries (%detection program))))
    (if (zerop fewest)
        reported
        (let* ((kept (remove-if (lambda (e) (< (reduce #'+ (car e)) fewest)) reported))
               (sum (reduce #'+ kept :key #'cdr :initial-value 0d0)))
          (unless (plusp sum)
            (argument-fail operator 'light light
                           "a source whose FEWEST-PHOTONS the detectors can report behind this program"))
          (mapcar (lambda (e) (cons (car e) (/ (cdr e) sum))) kept)))))

(defun adaptive-probability (program light pattern &key gram)
  "The probability that the detectors of PROGRAM report PATTERN, one count or
click for each mode, when LIGHT enters it: a Fock state, a photon source or a
Gaussian state.  GRAM, for a Fock state only, is the Gram matrix of its
photons' internal states, as for OUTPUT-PROBABILITY.

This is the probability of PATTERN behind the one network that PATTERN's own
record chooses (ADAPTIVE-NETWORK), so it costs what one outcome of that
network does.  A source that keeps only the runs with enough photons is
the exception: which runs those are depends on every path, so its whole table
is computed.  Signals PHOTON-LIMIT-EXCEEDED as the layer of each kind of light
does; a Fock state through a lossy program is held to
*DISTINGUISHABILITY-LIMIT*."
  (check-program 'adaptive-probability program)
  (check-light 'adaptive-probability program light gram)
  (check-pattern 'adaptive-probability 'pattern program pattern)
  (flet ((total (entries) (reduce #'+ entries :key #'cdr :initial-value 0d0)))
    (cond ((gaussian-state-p light)
           (values (gaussian-probability
                    (apply-network light (funcall (path-finder 'adaptive-probability program) pattern))
                    pattern :detection (%detection program))))
          ((listp light) (total (fock-table 'adaptive-probability program light gram pattern)))
          ((zerop (photon-source-fewest-photons light))
           (total (source-table 'adaptive-probability program light pattern)))
          (t (pattern-probability (kept-entries 'adaptive-probability program light
                                                (source-table 'adaptive-probability program light))
                                  pattern)))))

(defun adaptive-distribution (program light &key gram photons)
  "The distribution of what the detectors of PROGRAM report, over all its
paths, when LIGHT enters it: a fresh list of (pattern . probability) in pattern
order.  LIGHT is a Fock state, whose photons can have the Gram matrix GRAM, a
photon source or a Gaussian state.  As in the layers of each kind of light, a
Fock state through a program without loss gives only patterns of all its
photons, and a source that keeps only the runs with enough photons gives the
probabilities among those.

Photon counts of a Gaussian state never end, so PHOTONS, the most to list, is
required for them and for nothing else.  The second value, for a Gaussian state only, is
then the probability left out, and for clicks a bound on the rounding error, as
GAUSSIAN-DISTRIBUTION's."
  (check-program 'adaptive-distribution program)
  (check-light 'adaptive-distribution program light gram)
  (let* ((detection (%detection program))
         (counted (and (gaussian-state-p light) (eq detection :number-resolving))))
    (unless (if counted (typep photons '(integer 0)) (null photons))
      (argument-fail 'adaptive-distribution 'photons photons
                     (if counted
                         "a non-negative integer, the most photons to list"
                         "NIL, unless photons of a Gaussian state are counted")))
    (cond ((gaussian-state-p light)
           (let* ((modes (modes program))
                  (finder (path-finder 'adaptive-distribution program))
                  (states (make-hash-table :test #'eq))
                  (patterns (if counted
                                (output-patterns modes photons :at-most t)
                                (remove-if-not (lambda (p) (every (lambda (n) (<= n 1)) p))
                                               (output-patterns modes modes :at-most t))))
                  (items (mapcar (lambda (pattern)
                                   (let ((network (funcall finder pattern)))
                                     (cons pattern (or (gethash network states)
                                                       (setf (gethash network states)
                                                             (apply-network light network))))))
                                 patterns))
                  (results (mapcar-tasks (lambda (item)
                                           (multiple-value-bind (p error)
                                               (gaussian-probability (cdr item) (car item) :detection detection)
                                             (list (car item) p (or error 0d0))))
                                         items (* 1000 modes modes)))
                  (entries (mapcar (lambda (r) (cons (first r) (second r))) results)))
             (values entries
                     (if counted
                         (max 0d0 (- 1 (reduce #'+ entries :key #'cdr :initial-value 0d0)))
                         (reduce #'+ results :key #'third :initial-value 0d0)))))
          ((listp light)
           (detect-distribution (fock-table 'adaptive-distribution program light gram) detection))
          (t (kept-entries 'adaptive-distribution program light
                           (source-table 'adaptive-distribution program light))))))

;;; ------------------------------------------------------------------
;;; Samples: a network as splitters, losses and swaps
;;;
;;; What one path does to the light is the same for every sample on it, so it is
;;; worked out once: a list of gates, each with the rows of the network before
;;; and after it.  A row holds a mode's amplitudes from every input mode.

(deftype row ()
  "One output mode's amplitudes from every input mode."
  '(simple-array (complex double-float) (*)))

(defstruct (gate (:copier nil))
  "One gate on the modes A and B: its KIND is :SPLIT, :SWAP, or :LOSE, for which A
alone counts and each photon in it stays with probability SHARE.  BEFORE and
AFTER are the network's rows, vectors of a ROW for each mode."
  (kind :split :type symbol)
  (a 0 :type fixnum)
  (b 0 :type fixnum)
  (share 1d0 :type double-float)
  (before #() :type simple-vector)
  (after #() :type simple-vector))

(defun mixed-rows (x row-x y row-y)
  "The row X ROW-X + Y ROW-Y."
  (let ((x (flushed x)) (y (flushed y)))
    (map 'row (lambda (p q) (flushed (+ (* x p) (* y q)))) row-x row-y)))

(defun with-rows (rows &rest replacements)
  "A copy of the vector ROWS with other rows in some modes, given by
REPLACEMENTS: a mode, its row, and so on."
  (let ((rows (copy-seq rows)))
    (loop for (mode row) on replacements by #'cddr
          do (setf (svref rows mode) row))
    rows))

(defconstant +closed+ 1d-15
  "The amplitude below which a beam splitter counts as passing no light on one
of its two ways.")

(defun splitter-gate (rows a b matrix)
  "The gate of the 2 x 2 unitary MATRIX on the modes A and B after ROWS, or NIL
when no photon changes its mode; and the rows after it."
  (destructuring-bind ((aa ab) (ba bb)) matrix
    (let ((after (with-rows rows
                   a (mixed-rows aa (svref rows a) ab (svref rows b))
                   b (mixed-rows ba (svref rows a) bb (svref rows b)))))
      (values (cond ((< (max (abs ab) (abs ba)) +closed+) nil)
                    (t (make-gate :kind (if (< (max (abs aa) (abs bb)) +closed+) :swap :split)
                                  :a a :b b :before rows :after after)))
              after))))

(defun loss-gate (rows mode share)
  "The gate that keeps each photon of MODE with probability SHARE, or NIL when
that is 1 but for rounding; and the rows after it."
  (if (> share (- 1 1d-15))
      (values nil rows)
      (let ((after (with-rows rows mode (mixed-rows (sqrt share) (svref rows mode) 0 (svref rows mode)))))
        (values (make-gate :kind :lose :a mode :b mode :share share :before rows :after after) after))))

(defun unitary-gates (rows modes unitary)
  "The gates that pass the MODES, a vector, through UNITARY after ROWS, a list,
and the rows after them."
  (let* ((mesh (clements-decomposition unitary :convention :ps-then-tbs))
         (gates '()))
    (loop for cell across (mesh-cells mesh)
          for m = (mesh-cell-mode cell)
          for matrix = (cell-matrix (mesh-cell-theta cell) (mesh-cell-phi cell) :convention :ps-then-tbs)
          do (multiple-value-bind (gate after)
                 (splitter-gate rows (svref modes m) (svref modes (1+ m))
                                (list (list (aref matrix 0 0) (aref matrix 0 1))
                                      (list (aref matrix 1 0) (aref matrix 1 1))))
               (when gate (push gate gates))
               (setf rows after)))
    ;; the phases that come last change no count
    (loop for phase across (mesh-phases mesh)
          for m across modes
          do (setf rows (with-rows rows m (mixed-rows (cis phase) (svref rows m) 0 (svref rows m)))))
    (values (nreverse gates) rows)))

(defun loss-gates (rows modes shares)
  "The gates that keep the photons of each of MODES with the probability in its
place in SHARES after ROWS, a list, and the rows after them."
  (values (loop for m in modes
                for share in shares
                for gate = (multiple-value-bind (gate after) (loss-gate rows m share)
                             (setf rows after)
                             gate)
                when gate collect gate)
          rows))

(defun ordered-eigenvectors (matrix)
  "The eigenvectors of the Hermitian matrix MATRIX, as the columns of a unitary
matrix, those of the largest eigenvalues first.  In that order a QR
decomposition of columns as long as the eigenvalues' roots is diagonal but for
rounding: one that is 0 but for rounding, with no direction to speak of, would
otherwise turn those after it."
  (multiple-value-bind (values vectors) (hermitian-eigensystem matrix)
    (let* ((size (length values))
           (order (stable-sort (loop for i below size collect i) #'> :key (lambda (i) (aref values i))))
           (result (make-complex-matrix size size)))
      (loop for from in order
            for to from 0
            do (dotimes (i size) (setf (aref result i to) (aref vectors i from))))
      result)))

(defun network-gates (rows modes network)
  "The gates that pass the MODES, a list, through NETWORK, whose singular values
are at most 1, after ROWS; and the rows after them."
  (let ((places (coerce modes 'simple-vector)) (size (length modes)) (all '()))
    (flet ((then (gates after) (setf all (append all gates) rows after))
           (shares (list) (mapcar (lambda (x) (min 1d0 (* x x))) list)))
      (multiple-value-bind (survival rest lossless) (without-common-loss 'adaptive-samples 'network network)
        (if lossless
            (progn (multiple-value-call #'then (loss-gates rows modes (make-list size :initial-element survival)))
                   (multiple-value-call #'then (unitary-gates rows places rest)))
            ;; V = A D B+: B from the eigenvectors of V+ V, A D the QR
            ;; decomposition of V B, whose columns are orthogonal
            (let ((b (ordered-eigenvectors (matrix* (adjoint network) network))))
              (multiple-value-bind (a r) (qr-decomposition (matrix* network b))
                (let ((sizes (loop for i below size collect (abs (aref r i i)))))
                  (loop for i from 0
                        for size in sizes
                        when (plusp size)
                          do (let ((phase (/ (aref r i i) size)))
                               (dotimes (j (array-dimension a 0))
                                 (setf (aref a j i) (* phase (aref a j i))))))
                  (multiple-value-call #'then (unitary-gates rows places (adjoint b)))
                  (multiple-value-call #'then (loss-gates rows modes (shares sizes)))
                  (multiple-value-call #'then (unitary-gates rows places a)))))))
      (values all rows))))

(defun step-gates (step record unread rows)
  "The gates of STEP after RECORD on the modes UNREAD after ROWS, and the rows
after them."
  (let ((chosen (chosen-network 'adaptive-samples step record)))
    (multiple-value-bind (waiting rows)
        (loss-gates rows unread (make-list (length unread) :initial-element (step-transmission step)))
      (if chosen
          (multiple-value-bind (gates rows) (network-gates rows (step-to step) chosen)
            (values (append waiting gates) rows))
          (values waiting rows)))))

;;; ------------------------------------------------------------------
;;; Samples: the photons of one run

(defstruct (group (:copier nil))
  "Photons that may interfere: COLUMNS, the input mode of each; STATES, their
internal states, vectors of DEPTH components, or NIL when all are in one state;
COUNTS, how many are in each mode and internal state now; and LOST, a list of
(row . internal state) for each photon that was lost, the row its mode had."
  (columns #() :type simple-vector)
  (states nil :type (or null simple-vector))
  (depth 1 :type fixnum)
  (counts (make-array '(0 1)) :type (simple-array t (* *)))
  (lost '() :type list))

(defun matrix-row (matrix i columns)
  "The first COLUMNS entries of row I of MATRIX, as a ROW."
  (let ((row (make-array columns :element-type '(complex double-float))))
    (dotimes (c columns row)
      (setf (aref row c) (flushed (aref matrix i c))))))

(defun first-group (unitary modes columns states uniform)
  "The GROUP of the photons in the input modes COLUMNS with the internal STATES
after UNITARY, whose modes from MODES on hold the light lost, by Clifford and
Clifford's algorithm."
  (multiple-value-bind (re im depth) (column-parts unitary columns states uniform)
    (let ((counts (make-array (list modes depth) :initial-element 0)) (lost '()))
      (dolist (drawn (clifford-clifford re im uniform))
        (multiple-value-bind (mode state) (floor drawn depth)
          (if (< mode modes)
              (incf (aref counts mode state))
              (push (cons (matrix-row unitary mode modes) state) lost))))
      (make-group :columns columns :states states :depth depth :counts counts :lost lost))))

(defun fill-photon (matrix i group row state)
  "Set row I of MATRIX to the amplitudes from the photons of GROUP to the mode
whose ROW it is and the internal state number STATE."
  (declare (type row row))
  (let ((columns (group-columns group)) (states (group-states group)))
    (dotimes (k (length columns))
      (let ((z (aref row (svref columns k))))
        (setf (aref matrix i k)
              (if states (flushed (* z (flushed (coerce (aref (svref states k) state) '(complex double-float))))) z))))))

(defun split-group (group gate uniform)
  "Draw anew how the photons of GROUP in the modes of GATE, a splitter, share
them, in each internal state."
  (let* ((a (gate-a gate)) (b (gate-b gate))
         (counts (group-counts group))
         (size (length (group-columns group)))
         (matrix (make-complex-matrix size size)))
    (dotimes (state (group-depth group))
      (let ((n (+ (aref counts a state) (aref counts b state))) (i 0))
        (when (plusp n)
          ;; the other photons' rows: the splitter has passed the internal
          ;; states up to this one
          (flet ((add (row state) (fill-photon matrix i group row state) (incf i)))
            (dotimes (l (group-depth group))
              (let ((rows (if (<= l state) (gate-after gate) (gate-before gate))))
                (dotimes (m (length rows))
                  (unless (and (= l state) (or (= m a) (= m b)))
                    (loop repeat (aref counts m l) do (add (svref rows m) l))))))
            (loop for (row . l) in (group-lost group) do (add row l)))
          (let ((sizes (make-array (1+ n) :element-type 'double-float)) (fixed i))
            (loop repeat n do (fill-photon matrix i group (svref (gate-after gate) b) state) (incf i))
            (loop for k from 0 to n
                  do (when (plusp k)
                       (fill-photon matrix (+ fixed k -1) group (svref (gate-after gate) a) state))
                     (setf (aref sizes k) (abs (permanent matrix :limit size))))
            (let* ((largest (max least-positive-normalized-double-float (reduce #'max sizes)))
                   (weights (make-array (1+ n) :element-type 'double-float)))
              (loop for k from 0 to n
                    for ways = 1 then (/ (* ways (- n k -1)) k) ; n over k
                    for x = (/ (aref sizes k) largest)
                    do (setf (aref weights k) (if (< x 1d-120) 0d0 (* ways x x))))
              (let ((k (draw-index weights uniform)))
                (setf (aref counts a state) k
                      (aref counts b state) (- n k))))))))))

(defun lose-photons (group gate uniform)
  "Draw which photons of GROUP in the mode of GATE, a loss, are lost."
  (let ((counts (group-counts group)) (mode (gate-a gate)))
    (dotimes (state (group-depth group))
      (loop repeat (aref counts mode state)
            unless (< (funcall uniform) (gate-share gate))
              do (decf (aref counts mode state))
                 (push (cons (svref (gate-before gate) mode) state) (group-lost group))))))

(defun pass-gate (group gate uniform)
  "Take the photons of GROUP through GATE."
  (ecase (gate-kind gate)
    (:split (split-group group gate uniform))
    (:lose (lose-photons group gate uniform))
    (:swap (let ((counts (group-counts group)))
             (dotimes (state (group-depth group))
               (rotatef (aref counts (gate-a gate) state) (aref counts (gate-b gate) state)))))))

(defun groups-report (groups modes detection)
  "What detectors of the type DETECTION report for the photons of GROUPS in
MODES modes."
  (detect-pattern (loop for m below modes
                        collect (loop for group in groups
                                      sum (loop for l below (group-depth group)
                                                sum (aref (group-counts group) m l))))
                  detection))

;;; ------------------------------------------------------------------
;;; Samples

(defconstant +most-draws+ 1000000
  "The draws one sample may take before a source's rule counts as one the
detectors can't meet.")

(defstruct (run (:copier nil))
  "One run under way: the UNIFORM source it draws from, the GROUPS of its
photons, the RECORD of what its detectors reported, and the GATES it goes
through next."
  (uniform nil :type (or null function))
  (groups '() :type list)
  (record '() :type list)
  (gates '() :type list))

(defun map-runs (function list work in-order)
  "The values of FUNCTION on the elements of LIST, tasks of about WORK steps, one
after another in the caller's thread when IN-ORDER is true."
  (let ((items (coerce list 'simple-vector)))
    (list-tasks (lambda (i) (funcall function (svref items i))) (length items) work :in-order in-order)))

(defun light-drawer (operator light network gram)
  "How a run starts: a unitary that stands for NETWORK, less the loss that is
the same for every mode; and a function of a uniform source that draws the
photons that outlive that loss, a list of (input modes . internal states)."
  (multiple-value-bind (survival rest lossless) (without-common-loss operator 'network network)
    (values
     (if lossless rest (loss-dilation rest))
     (if (photon-source-p light)
         (progn
           (check-kept operator light survival 'light)
           (let ((draw (run-drawer light survival)))
             (lambda (uniform)
               (mapcar (lambda (modes) (list (coerce modes 'simple-vector))) (funcall draw uniform)))))
         (let ((columns (photon-modes light))
               (states (and gram (internal-states operator gram (reduce #'+ light)))))
           (lambda (uniform)
             (let ((kept (loop for k below (length columns)
                               when (or (= survival 1) (< (funcall uniform) survival)) collect k)))
               (list (cons (map 'simple-vector (lambda (k) (svref columns k)) kept)
                           (and states (map 'simple-vector (lambda (k) (svref states k)) kept)))))))))))

(defun gate-finder (first-rows)
  "A function from a record, the step that comes after it and the modes not read
yet to that step's gates.  FIRST-ROWS are the first network's rows.  Each step's
function is called once for each record met."
  (let ((met (make-hash-table :test #'equal)))
    (labels ((rows-after (record) (if record (cdr (gethash record met)) first-rows)))
      (lambda (record before step unread)
        (car (or (gethash record met)
                 (setf (gethash record met)
                       (multiple-value-call #'cons (step-gates step record unread (rows-after before))))))))))

(defun draw-runs (program uniforms start gates photons in-order)
  "The reports of one run for each of UNIFORMS, a list of uniform sources, in
their order.  START makes the groups of a run's photons from its source, and
GATES is GATE-FINDER's; a run has about PHOTONS photons."
  (let* ((modes (modes program))
         (detection (%detection program))
         (unread (loop for m below modes collect m))
         (work (sample-work photons))
         (runs (map-runs (lambda (uniform) (make-run :uniform uniform :groups (funcall start uniform)))
                         uniforms work in-order)))
    (dolist (step (%steps program))
      (setf unread (remove-if (lambda (m) (member m (step-read step))) unread))
      ;; the steps' functions, in the caller's thread
      (dolist (run runs)
        (let* ((report (groups-report (run-groups run) modes detection))
               (before (run-record run))
               (record (append before (mapcar (lambda (m) (nth m report)) (step-read step)))))
          (setf (run-record run) record
                (run-gates run) (funcall gates record before step unread))))
      (map-runs (lambda (run)
                  (dolist (gate (run-gates run))
                    (dolist (group (run-groups run))
                      (pass-gate group gate (run-uniform run)))))
                runs (* work (1+ (reduce #'max runs :key (lambda (run) (length (run-gates run))) :initial-value 0)))
                in-order))
    (map-runs (lambda (run) (groups-report (run-groups run) modes detection)) runs 1 in-order)))

(defun overlapping-samples (program light count gram source)
  "COUNT samples from the whole table, for photons of the Fock state LIGHT that
share an input mode and only partly overlap."
  (warn 'method-substituted
        :operator 'adaptive-samples :requested :clifford-clifford :used :table
        :reason "Clifford-Clifford sampling needs photons that share an input mode to have identical or orthogonal internal states")
  (let ((draw (table-sampler (adaptive-distribution program light :gram gram))))
    (loop for i below count collect (funcall draw (funcall source i)))))

(defun adaptive-samples (program light count &key gram (random-state *random-state*) uniform)
  "COUNT samples, as a fresh list of patterns, of what the detectors of PROGRAM
report when LIGHT enters it: a Fock state, whose photons can have the Gram
matrix GRAM, or a photon source.  Each run is a sample of its own: its
detectors choose its networks.

The samples are exact.  The first network costs what BOSON-SAMPLES takes, and
each beam splitter of a later one, when it meets n photons, n + 1 permanents of
as many photons as the group they interfere in has.  No run is rejected for what its
detectors chose; only a source that keeps the runs with enough photons draws
a run again when they report too few.

Uniform numbers come from UNIFORM, a function of no arguments returning reals
in [0, 1), when given, and otherwise from RANDOM-STATE, a random state or a
random stream; with a stream, each sample has a SUBSTREAM of its own.  Signals
PHOTON-LIMIT-EXCEEDED past *PHOTON-LIMIT* photons that may interfere.  For a
Gaussian state there is ADAPTIVE-DISTRIBUTION."
  (check-program 'adaptive-samples program)
  (when (gaussian-state-p light)
    (argument-fail 'adaptive-samples 'light light "a Fock state or a photon source"))
  (check-light 'adaptive-samples program light nil)
  (unless (typep count `(integer 0 (,array-dimension-limit)))
    (argument-fail 'adaptive-samples 'count count
                   (format nil "a non-negative integer below ~D" array-dimension-limit)))
  (when (and gram (photon-source-p light))
    (argument-fail 'adaptive-samples 'gram gram "NIL, unless LIGHT is a Fock state"))
  (multiple-value-bind (stream any-order) (sample-sources 'adaptive-samples random-state uniform)
    (let ((modes (modes program)))
      (multiple-value-bind (unitary draw) (light-drawer 'adaptive-samples light (%network program) gram)
        (when (and gram (not (orthonormal-modes-p (photon-modes light) gram)))
          (return-from adaptive-samples (overlapping-samples program light count gram stream)))
        (let* ((samples (make-array count :initial-element :missing))
               (uniforms (coerce (loop for i below count collect (funcall stream i)) 'simple-vector))
               (fewest (if (photon-source-p light) (photon-source-fewest-photons light) 0))
               (photons (if (photon-source-p light)
                            (max fewest (ceiling (* (photon-source-mean-photons light)
                                                    (length (photon-source-inputs light)))))
                            (reduce #'+ light)))
               (gates (gate-finder (coerce (loop for m below modes collect (matrix-row unitary m modes))
                                                   'simple-vector))))
          (flet ((start (uniform)
                   (loop for (columns . states) in (funcall draw uniform)
                         do (check-photons 'adaptive-samples (length columns))
                         when (plusp (length columns))
                           collect (first-group unitary modes columns states uniform))))
            (loop repeat +most-draws+
                  for missing = (loop for i below count when (eq (svref samples i) :missing) collect i)
                  while missing
                  do (loop for i in missing
                           for sample in (draw-runs program (mapcar (lambda (i) (svref uniforms i)) missing)
                                                    #'start gates photons (not any-order))
                           when (>= (reduce #'+ sample) fewest)
                             do (setf (svref samples i) sample)))
            (when (find :missing samples)
              (argument-fail 'adaptive-samples 'light light
                             "a source whose FEWEST-PHOTONS the detectors can report behind this program"))
            (coerce samples 'list)))))))
