;;;; parallel/lparallel.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Numbered tasks on lparallel's threads (ROADMAP.md, 0.6.0).
;;;;
;;;; lparallel is only asked to run closures and to say when each is done: of
;;;; its symbols this uses *KERNEL*, MAKE-KERNEL, END-KERNEL, MAKE-CHANNEL,
;;;; SUBMIT-TASK and RECEIVE-RESULT.  Which numbers a closure takes, the order
;;;; of the results and what happens to errors are settled here, so no result
;;;; depends on how lparallel schedules.
;;;;
;;;; Variables.  A worker is another thread, so it doesn't see what the caller
;;;; has bound.  The library's own variables (*CARRIED-VARIABLES*) are bound
;;;; in each closure to the caller's values.
;;;;
;;;; Errors.  A closure goes through its block of numbers in order, stops at
;;;; the first error, and returns the number and the condition; nothing gets
;;;; past it to lparallel, which would call the debugger in the worker.  The
;;;; caller notes the lowest number known to have failed, and a closure whose
;;;; first number is above it does nothing.  So every number below the
;;;; lowest failure F is computed, and F itself, since only a failure below F
;;;; could leave it out: the caller signals F's condition, which is the one
;;;; its own thread would have met, whatever the timing.
;;;;
;;;; Memory.  Tasks write to different elements of one simple vector, and the
;;;; caller reads them after receiving the closure's result from lparallel's
;;;; queue, whose lock makes the earlier stores visible.  FAILED is written by
;;;; the caller alone; a worker that reads an old value of it only does work
;;;; that is then thrown away.

(in-package #:cl-photonic/parallel)

(defparameter *carried-variables*
  '(cl-photonic/permanents:*photon-limit*
    cl-photonic/photons:*distinguishability-limit*
    cl-photonic/hafnians:*hafnian-limit*
    cl-photonic/matrices:*unitarity-tolerance*
    cl-photonic/gaussian::*purity-tolerance*
    cl-photonic/meshes:*cell-convention*
    cl-photonic/time-bins:*amplitude-limit*)
  "The library's variables a caller may bind, which its workers must see.")

(defconstant +blocks-per-worker+ 8
  "The blocks a loop is cut into for each worker: several, since one task can
take much longer than another.")

(defclass thread-runner ()
  ((kernel :initarg :kernel :reader runner-kernel :documentation "lparallel's kernel: the threads.")
   (workers :initarg :workers :reader runner-workers :documentation "How many threads there are."))
  (:documentation "Runs numbered tasks on the threads of an lparallel kernel."))

(defun run-block (function low high results)
  "Set RESULTS from LOW below HIGH to the values of FUNCTION, in order.  Returns
NIL, or at the first error the number and the condition, as a cons."
  (let ((i low))
    (handler-case (loop while (< i high)
                        do (setf (svref results i) (funcall function i))
                           (incf i))
      (serious-condition (condition) (cons i condition)))))

(defmethod run-tasks ((runner thread-runner) function count)
  "The tasks in blocks of neighbours, each block one task of lparallel's."
  (let* ((results (make-array count))
         (blocks (min count (* +blocks-per-worker+ (runner-workers runner))))
         (failed (list count))          ; the lowest number known to have failed
         (condition nil)
         (values (mapcar #'symbol-value *carried-variables*))
         (channel (let ((lparallel:*kernel* (runner-kernel runner))) (lparallel:make-channel)))
         (done nil))
    (flet ((block-task (low high)
             (lambda ()
               (when (< low (the fixnum (car failed)))
                 (progv *carried-variables* values
                   (let ((*runner* nil))
                     (run-block function low high results)))))))
      (unwind-protect
           (progn
             (dotimes (b blocks)
               (lparallel:submit-task channel (block-task (floor (* b count) blocks)
                                                          (floor (* (1+ b) count) blocks))))
             (loop repeat blocks
                   do (let ((failure (lparallel:receive-result channel)))
                        (when (and failure (< (car failure) (car failed)))
                          (setf (car failed) (car failure)
                                condition (cdr failure)))))
             (setf done t))
        ;; left early, by an interrupt: the blocks not yet begun do nothing
        (unless done (setf (car failed) -1))))
    (when condition (error condition))
    results))

(defun ended-p (thread)
  "True when THREAD, of either of bordeaux-threads' two APIs, has ended."
  (not (if (typep thread 'bordeaux-threads-2:thread)
           (bordeaux-threads-2:thread-alive-p thread)
           (bordeaux-threads:thread-alive-p thread))))

(defun wait-for-thread (thread)
  "Return once THREAD has ended, whichever of bordeaux-threads' two APIs made
it.  The release of lparallel in Quicklisp makes its workers by the first,
and its newer sources by the second, whose threads the first's JOIN-THREAD
refuses.  The second's signals ABNORMAL-EXIT, once the thread is done, when a
condition got past every handler in it, even one that ends nothing, such as
a warning; that is no news here, since a worker's errors reach the caller as
a task's result.  Clozure CL and ECL let a thread be joined just before it
has ended, so what is left of it is waited out, for ten seconds at most.  In
Clozure CL the second join of a thread never returns, and lparallel's newer
sources have joined theirs already, so there such a thread is only waited
out."
  (if (typep thread 'bordeaux-threads-2:thread)
      #-ccl (handler-case (bordeaux-threads-2:join-thread thread)
              (bordeaux-threads-2:abnormal-exit () nil))
      #+ccl nil
      (bordeaux-threads:join-thread thread))
  (loop repeat 10000 until (ended-p thread) do (sleep 1/1000)))

#+ecl
(let ((lock (bordeaux-threads:make-lock "cl-photonic's first worker")) (made nil))
  (defun make-first-worker ()
    "The first time it is called, start one worker, give it one task and end
it.  In 8 of 1110 fresh ECLs (21.2.1), when the first workers of all
start together, one of them doesn't find itself among lparallel's workers,
an assertion fails and ECL is lost.  Why isn't known; the first call of a
generic function by several threads at once would explain it.  It was not
seen in 1900 fresh ECLs where a worker had run alone first."
    (bordeaux-threads:with-lock-held (lock)
      (unless made
        (let ((lparallel:*kernel* (lparallel:make-kernel 1 :name "cl-photonic")))
          (let ((channel (lparallel:make-channel)))
            (lparallel:submit-task channel (constantly nil))
            (lparallel:receive-result channel))
          (mapc #'wait-for-thread (lparallel:end-kernel :wait t)))
        (setf made t)))))

(defun call-with-thread-runner (count function)
  "Call FUNCTION with a THREAD-RUNNER of COUNT new threads, which have ended by
the time it returns or is left."
  #+ecl (make-first-worker)
  (let ((kernel (lparallel:make-kernel count :name "cl-photonic")))
    (unwind-protect (funcall function (make-instance 'thread-runner :kernel kernel :workers count))
      ;; END-KERNEL returns the threads when every worker is about to end, or,
      ;; in newer sources, has been joined, unless one before it signalled a
      ;; condition; so each is waited for here
      (mapc #'wait-for-thread
            (let ((lparallel:*kernel* kernel)) (lparallel:end-kernel :wait t))))))

(setf *make-runner* 'call-with-thread-runner)
