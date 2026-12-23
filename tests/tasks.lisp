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
