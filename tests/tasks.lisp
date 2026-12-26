;;;; tests/tasks.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the internal tasks layer (ROADMAP.md, 0.6.0).  A runner here does
;;; its tasks one at a time, on one thread, in an order drawn from a seed.  A
;;; loop that reads what another of its tasks wrote, or a sum that depends on
;;; when its parts were ready, gives other bits in some order, on any Lisp, and
;;; the seed replays it.  Threads are tested in parallel-tests/.

(defclass shuffled-runner ()
  ((workers :initarg :workers :reader cl-photonic/tasks:runner-workers :documentation "The workers it claims to have.")
   (prng :initarg :prng :reader runner-prng :documentation "What it draws the order of the tasks from.")
   (loops :initform 0 :accessor runner-loops :documentation "The loops it was handed."))
  (:documentation "A runner that does its tasks in a drawn order, on the caller's thread."))

(defun drawn-order (prng count)
  "The integers below COUNT in an order drawn from PRNG, as a vector."
  (let ((order (make-array count)))
    (dotimes (i count) (setf (aref order i) i))
    (loop for i from (1- count) downto 1
          do (rotatef (aref order i) (aref order (prng-below prng (1+ i)))))
    order))

(defmethod cl-photonic/tasks:run-tasks ((runner shuffled-runner) function count)
  "Do every task, in a drawn order, then signal the error of the lowest number."
  (incf (runner-loops runner))
  (let ((values (make-array count)) (failed nil) (condition nil))
    (loop for i across (drawn-order (runner-prng runner) count)
          do (handler-case (let ((cl-photonic/tasks:*runner* nil))
                             (setf (aref values i) (funcall function i)))
               (error (c) (when (or (null failed) (< i failed)) (setf failed i condition c)))))
    (if failed (error condition) values)))

(defun call-shuffled (prng workers function)
  "The values of FUNCTION, called with every loop that can be handed out, however
small, going to a SHUFFLED-RUNNER; and the number of loops it was handed."
  (let* ((runner (make-instance 'shuffled-runner :workers workers :prng prng))
         (result (let ((cl-photonic/tasks:*runner* runner) (cl-photonic/tasks:*least-work* 0))
                   (funcall function))))
    (values result (runner-loops runner))))

(defun same-bits-p (a b)
  "True when A and B, numbers or lists and arrays of them, are the same, and
their floats have the same sign, exponent and digits."
  (cond ((and (floatp a) (floatp b))
         (and (= (float-sign a) (float-sign b))
              (equal (multiple-value-list (integer-decode-float a)) (multiple-value-list (integer-decode-float b)))))
        ((and (complexp a) (complexp b))
         (and (same-bits-p (realpart a) (realpart b)) (same-bits-p (imagpart a) (imagpart b))))
        ((and (consp a) (consp b))
         (loop for (x . more-a) on a
               for (y . more-b) on b
               unless (same-bits-p x y) return nil
               when (or (atom more-a) (atom more-b)) return (same-bits-p more-a more-b)))
        ((and (arrayp a) (arrayp b) (not (stringp a)))
         (and (equal (array-dimensions a) (array-dimensions b))
              (dotimes (i (array-total-size a) t)
                (unless (same-bits-p (row-major-aref a i) (row-major-aref b i)) (return nil)))))
        (t (equal a b))))

;;; ------------------------------------------------------------------
;;; The layer itself

(deftest map-tasks-keeps-the-order
    (:suite tasks :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "MAP-TASKS and LIST-TASKS give each task's value at its number, whether the caller's thread or a runner in any order does the tasks, and :IN-ORDER keeps the runner out")
  (with-factors ((count (integers 0 60)) (workers (integers 2 9)) (seed (integers 0 (1- (expt 2 32)))))
    (let ((expected (loop for i below count collect (* i i))) (prng (make-prng seed)))
      (flet ((square (i) (* i i)))
        (expect-equal expected (coerce (cl-photonic/tasks:map-tasks #'square count 1) 'list))
        (multiple-value-bind (values loops)
            (call-shuffled prng workers (lambda () (cl-photonic/tasks:list-tasks #'square count 1)))
          (expect-equal expected values)
          (expect-equal (if (> count 1) 1 0) loops :description "loops handed out"))
        (let ((order '()))
          (multiple-value-bind (values loops)
              (call-shuffled prng workers
                             (lambda () (cl-photonic/tasks:list-tasks (lambda (i) (push i order) (square i)) count 1 :in-order t)))
            (expect-equal expected values)
            (expect-equal 0 loops)
            (expect-equal (loop for i below count collect i) (reverse order))))))))

(deftest which-loop-is-handed-out
    (:suite tasks :claim "SPREAD-P hands out a loop only when there is a runner, two tasks or more and enough work, and then the outermost with a task for every worker, or with as many tasks as the loops inside")
  (let ((cl-photonic/tasks:*least-work* 1000))
    (expect (not (cl-photonic/tasks:spread-p 100 1000)) "no runner")
    (expect-equal 1 (cl-photonic/tasks:runner-workers nil))
    (let ((cl-photonic/tasks:*runner* (make-instance 'shuffled-runner :workers 4 :prng (make-prng 1))))
      (loop for (count work inner expected)
              in '((1 1000000 1 nil) (2 1000000 1 t) (4 249 1 nil) (4 250 1 t)
                   (4 1000 64 t) (3 1000 64 nil) (3 1000 3 t) (3 1000 4 nil) (1000 0 1 nil))
            do (expect-equal expected (and (cl-photonic/tasks:spread-p count work inner) t)
                             :description (format nil "~D tasks of ~D steps, ~D inside" count work inner))))))

(deftest one-level-of-tasks
    (:suite tasks :claim "Inside a task that a runner does, *RUNNER* is NIL, so its loops stay on its thread; in a loop that wasn't handed out, the loops inside can still be")
  (let ((prng (make-prng 7)))
    (flet ((nested (inner)
             (nth-value 1 (call-shuffled prng 4
                                         (lambda ()
                                           (cl-photonic/tasks:map-tasks
                                            (lambda (i) (cl-photonic/tasks:map-tasks (lambda (j) (+ i j)) 8 1))
                                            3 1 :inner inner))))))
      (expect-equal 1 (nested 1) :description "the outer loop only")
      (expect-equal 3 (nested 8) :description "each of the three inner loops"))))

(deftest trees-can-be-cut-anywhere
    (:suite tasks :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "FOLD-TASKS joins the parts along the tree that halves the range, whatever their number and the order of the tasks: with CONS for the join it returns that very tree")
  (with-factors ((count (integers 1 1200)) (workers (integers 2 9)) (seed (integers 0 (1- (expt 2 32)))))
    (labels ((tree (low high)
               (if (= 1 (- high low))
                   low
                   (let ((middle (floor (+ low high) 2)))
                     (cons (tree low middle) (tree middle high))))))
      (expect-equal (tree 0 count)
                    (call-shuffled (make-prng seed) workers
                                   (lambda () (cl-photonic/tasks:fold-tasks #'tree #'cons count)))))))

(deftest the-lowest-error-wins
    (:suite tasks :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "When several tasks signal errors, the caller gets that of the lowest number, with a runner as without")
  (with-factors ((count (integers 2 60)) (seed (integers 0 (1- (expt 2 32)))))
    (let* ((prng (make-prng seed))
           (bad (loop repeat (1+ (prng-below prng 3)) collect (prng-below prng count))))
      (flet ((attempt ()
               (handler-case (cl-photonic/tasks:map-tasks
                              (lambda (i) (if (member i bad) (error 'photon-limit-exceeded :photons i :limit 0) i)) count 1)
                 (photon-limit-exceeded (c) (photon-limit-exceeded-photons c)))))
        (expect-equal (reduce #'min bad) (attempt))
        (expect-equal (reduce #'min bad) (call-shuffled prng 4 #'attempt))))))

(deftest tasks-stay-internal
    (:suite tasks :claim "The tasks package uses only CL and imports nothing, every symbol it exports has a docstring, the top-level package exports none of them, and there is no runner by default")
  (let ((package (find-package '#:cl-photonic/tasks)))
    (expect-equal (list "COMMON-LISP") (package-uses package))
    (expect (stringp (documentation package t)))
    (expect (loop for s being the present-symbols of package always (eq (symbol-package s) package)))
    (dolist (s (external-symbols package))
      (expect (stringp (documentation s (if (boundp s) 'variable 'function))) (format nil "~S has a docstring" s))
      (expect (not (eq s (find-symbol (symbol-name s) +top-package+))) (format nil "~S stays internal" s)))
    (expect (null cl-photonic/tasks:*runner*))))

;;; ------------------------------------------------------------------
;;; Every loop of the library that is handed out
;;;
;;; Each job is a name and a function of no arguments that does the same
;;; computation every time it is called.

(defun first-photons (photons modes)
  "One photon in each of the first PHOTONS of MODES modes."
  (make-fock-state modes (loop for i below photons collect i)))

(defun table-jobs (seed)
  "Jobs over samples, patterns, dark modes, drives and points, small enough for
many trials, drawn from the stream of SEED."
  (let* ((stream (make-random-stream seed))
         (u (random-unitary 4 :random-state (substream stream 1)))
         (v (random-unitary 8 :random-state (substream stream 2)))
         (lossy (matrix* u (matrix-times-real u 9/10)))
         (input '(1 1 0 1))
         (gram (uniform-gram-matrix 3 1/2))
         (light (apply-network (displace (squeezed-vacuum '(1/2 1/3 0 1/4)) 2 1/5) lossy))
         (source (make-photon-source 4 '(0 2 3) :mean-photons 9/10 :g2 1/10 :overlap 9/10))
         (chosen (list (random-unitary 2 :random-state (substream stream 5)) (random-unitary 2 :random-state (substream stream 6))))
         (program (make-adaptive-program lossy (list (list :read '(1) :transmission 9/10 :to '(3 0)
                                                           :network (lambda (record) (nth (mod (first record) 2) chosen))))))
         (processor (make-processor 4 :coupler-errors (random-coupler-errors 4 1/20 :random-state (substream stream 3))))
         (bins (make-bin-light '(1 (:squeezing 4/10) 0 (:amplitudes (1 1)))))
         (loops (make-time-bin-machine 4 (list (make-delay-loop 1 '(7/10 8/10 9/10) :trip-transmission 9/10)
                                               (make-delay-loop 2 '(4/10 5/10))))))
    (flet ((draws () (substream stream 4)))
      (list
       (cons :samples (lambda () (boson-samples u input 9 :random-state (draws))))
       (cons :samples-of-differing-photons (lambda () (boson-samples u input 9 :gram gram :random-state (draws))))
       (cons :samples-with-loss (lambda () (lossy-boson-samples lossy input 9 :random-state (draws))))
       (cons :samples-of-a-source (lambda () (source-samples lossy source 9 :random-state (draws))))
       (cons :samples-of-counts (lambda () (gaussian-samples light 9 :random-state (draws))))
       (cons :samples-of-clicks (lambda () (gaussian-samples light 40 :detection :threshold :random-state (draws))))
       (cons :samples-of-a-program (lambda () (adaptive-samples program input 9 :gram gram :random-state (draws))))
       (cons :samples-of-a-source-in-a-program (lambda () (adaptive-samples program source 9 :random-state (draws))))
       (cons :samples-through-loops (lambda () (time-bin-samples loops input 9 :random-state (draws))))
       (cons :samples-of-a-source-through-loops (lambda () (time-bin-samples loops source 9 :random-state (draws))))
       (cons :samples-of-bins-through-loops (lambda () (time-bin-samples loops bins 9 :random-state (draws))))
       (cons :records-from-loops
             (lambda ()
               (let ((device (make-time-bin-device loops :clock (constantly 0))))
                 (inject device input)
                 (mapcar #'sample-record-pattern (detect device 9 :random-state (draws))))))
       (cons :samples-from-a-device
             (lambda ()
               (let ((device (make-simulated-device processor :clock (constantly 0))))
                 (inject device input)
                 (mapcar #'sample-record-pattern (detect device 9 :random-state (draws))))))
       (cons :records-of-feed-forward
             (lambda ()
               (let ((device (make-feed-forward-device processor :clock (constantly 0) :control (quix-control-unit))))
                 (program-feed-forward device (adaptive-program-steps program))
                 (inject device input)
                 (mapcar (lambda (record) (list (sample-record-pattern record) (sample-record-phases record)))
                         (detect device 9 :random-state (draws))))))
       (cons :table (lambda () (output-distribution u input)))
       (cons :table-of-differing-photons (lambda () (output-distribution u input :gram gram)))
       (cons :table-with-loss (lambda () (lossy-output-distribution lossy input)))
       (cons :table-with-uniform-loss (lambda () (uniform-loss-output-distribution u input 4/5)))
       (cons :table-of-counts (lambda () (multiple-value-list (gaussian-distribution light :photons 3))))
       (cons :table-of-clicks (lambda () (multiple-value-list (gaussian-distribution light :detection :threshold))))
       (cons :table-of-a-source (lambda () (source-distribution u source)))
       (cons :table-of-a-source-with-loss (lambda () (source-distribution lossy source)))
       (cons :table-of-a-program (lambda () (adaptive-distribution program input)))
       (cons :table-of-a-source-in-a-program (lambda () (adaptive-distribution program source)))
       (cons :table-of-counts-in-a-program (lambda () (multiple-value-list (adaptive-distribution program light :photons 2))))
       (cons :lost-photons (lambda () (lossy-output-probability lossy input '(1 0 0 0))))
       (cons :programming (lambda () (multiple-value-list (program-unitary processor u :iterations 2))))
       (cons :walk (lambda () (quantum-walk (cycle-graph 4) input '(1/2 1 3/2 2))))
       (cons :walk-on-a-processor
             (lambda () (quantum-walk (line-graph 4) '(1 0 0 1) '(1/2 1) :processor processor :iterations 1)))
       (cons :pairs (lambda () (loop-hafnian v)))))))

(defun matrix-times-real (matrix factor)
  "MATRIX with every entry times the real FACTOR, as a complex matrix."
  (let ((result (copy-matrix matrix)))
    (dotimes (i (array-total-size result) result)
      (setf (row-major-aref result i) (* (coerce factor 'double-float) (row-major-aref result i))))))

(defun sum-jobs (seed)
  "Jobs over the chunks of one sum, each of the smallest size with several."
  (let* ((stream (make-random-stream seed))
         (u (random-unitary 14 :random-state (substream stream 1)))
         (eight (first-photons 8 14)))
    (list
     (cons :glynn (lambda () (permanent u)))
     (cons :ryser (lambda () (permanent u :method :ryser)))
     (cons :sign-vectors (lambda () (loop-hafnian u :method :signs)))
     (cons :pairs (lambda () (hafnian u)))
     (cons :pairs-of-sign-vectors (lambda () (output-probability u eight eight :gram (uniform-gram-matrix 8 1/2))))
     (cons :outcome-of-a-source
           (lambda ()
             (source-probability u (make-photon-source 14 '(0 1 2 3 4 5 6 7) :mean-photons 9/10 :g2 1/50 :overlap 9/10)
                                 eight)))
     (cons :minors-in-a-sample
           (lambda () (boson-samples u (first-photons 13 14) 1 :random-state (substream stream 2))))
     (cons :minors-with-a-random-state
           ;; one shared source of numbers: the samples stay in order
           (lambda ()
             (boson-samples u (first-photons 13 14) 1 :uniform (let ((s (substream stream 3)))
                                                                 (lambda () (stream-uniform s)))))))))

(deftest any-order-gives-the-same-bits
    (:suite tasks :trials 20
     :claim "Samples, tables, programming and walks have the same bits when their tasks are done in a drawn order as when the caller's thread does them in turn; each hands out a loop")
  (with-factors ((seed (integers 0 (1- (expt 2 32)))) (workers (integers 2 9)))
    (loop for (name . job) in (table-jobs seed)
          do (multiple-value-bind (result loops) (call-shuffled (make-prng seed) workers job)
               (expect (same-bits-p (funcall job) result) (format nil "~A has the same bits" name))
               (when (< workers 5)
                 (expect (plusp loops) (format nil "~A hands out a loop" name)))))))

(deftest any-order-gives-the-same-sums
    (:suite tasks :trials 3
     :claim "Permanents, hafnians, one outcome's probability and the sums inside a sample have the same bits when their chunks are summed in a drawn order")
  (with-factors ((seed (integers 0 (1- (expt 2 32)))) (workers (integers 2 9)))
    (loop for (name . job) in (sum-jobs seed)
          do (multiple-value-bind (result loops) (call-shuffled (make-prng seed) workers job)
               (expect (same-bits-p (funcall job) result) (format nil "~A has the same bits" name))
               (expect (plusp loops) (format nil "~A hands out a loop" name))))))

(deftest shared-numbers-stay-in-order
    (:suite tasks :trials 20
     :claim "With a Common Lisp random state or a function for :UNIFORM, samples are drawn one after another, so a runner in any order gives those that one thread gives, and never calls the function out of turn")
  (with-factors ((seed (integers 0 (1- (expt 2 32)))))
    (let* ((u (random-unitary 4 :random-state (make-random-stream seed)))
           (state (make-random-state t))
           (light (apply-network (squeezed-vacuum '(1/2 1/3 0 1/4)) u))
           (source (make-photon-source 4 '(0 2 3) :mean-photons 9/10 :g2 1/10)))
      (flet ((numbers () (let ((s (make-random-stream seed))) (lambda () (stream-uniform s)))))
        (loop for (name . job)
                in (list (cons :random-state (lambda () (boson-samples u '(1 1 0 1) 9 :random-state (make-random-state state))))
                         (cons :uniform (lambda () (boson-samples u '(1 1 0 1) 9 :uniform (numbers))))
                         (cons :source (lambda () (source-samples u source 9 :uniform (numbers))))
                         (cons :loops
                               (lambda ()
                                 (time-bin-samples (make-time-bin-machine 4 (list (make-delay-loop 1 '(7/10 8/10 9/10))))
                                                   source 9 :uniform (numbers))))
                         (cons :program
                               (lambda ()
                                 (adaptive-samples
                                  (make-adaptive-program u (list (list :read '(2) :to '(0 1) :network (constantly (haar seed 2)))))
                                  source 9 :uniform (numbers))))
                         (cons :counts (lambda () (gaussian-samples light 9 :uniform (numbers))))
                         (cons :clicks (lambda () (gaussian-samples light 9 :detection :threshold :uniform (numbers)))))
              do (expect-equal (funcall job) (call-shuffled (make-prng seed) 4 job)
                               :description (format nil "~A" name)))))))

(deftest which-samples-can-be-in-any-order
    (:suite tasks :claim "SAMPLE-SOURCES says that samples can be drawn in any order for a random stream, and not for a random state or a :UNIFORM function")
  (flet ((any-order-p (&rest arguments)
           (nth-value 1 (apply #'cl-photonic/streams::sample-sources 'test arguments))))
    (expect-equal t (any-order-p (make-random-stream 1) nil))
    (expect-equal nil (any-order-p (make-random-stream 1) (constantly 1/2)))
    (expect-equal nil (any-order-p (make-random-state t) nil))))
