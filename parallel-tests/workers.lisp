;;;; parallel-tests/workers.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/parallel-tests)

;;; Tests of WITH-WORKERS that hold on every Lisp, with threads or without
;;; (ROADMAP.md, 0.6.0).  No test here or in threads.lisp passes or fails by
;;; how long something takes.

(defsuite all :documentation "Every test of cl-photonic/parallel.")
(defsuite workers :parent all :documentation "WITH-WORKERS on every Lisp: its arguments, its values, one worker, and a Lisp without threads.")
(defsuite threads :parent all :documentation "The library's loops on real threads: the same bits as one thread, errors, variables, and threads that run at the same time and end.")

(defmacro without-threads (&body body)
  "Run BODY as on a Lisp that can't load lparallel."
  `(let ((cl-photonic/parallel::*make-runner* nil)) ,@body))

(deftest workers-and-values (:suite workers :claim "WITH-WORKERS returns its body's values, binds the number of workers for the body alone, and with one worker leaves out any around it")
  (expect-equal 1 (worker-count))
  (without-threads
    (expect-equal '(1 2 3) (multiple-value-list (with-workers (1) (values 1 2 3))))
    (expect-equal 1 (with-workers (1) (worker-count))))
  (expect-equal '(:body 1) (multiple-value-list (call-with-workers 1 (lambda () (values :body (worker-count))))))
  (let ((cl-photonic/parallel::*make-runner*
          (lambda (count function) (funcall function (make-instance 'cl-photonic/tests::shuffled-runner :workers count)))))
    (expect-equal '(5 1 3 5)
                  (with-workers (5)
                    (list (worker-count) (with-workers (1) (worker-count))
                          (with-workers (3) (worker-count)) (worker-count)))))
  (expect-equal 1 (worker-count)))

(deftest workers-errors (:suite workers :claim "A number of workers that isn't an integer from 1 to 1024 signals ARGUMENT-ERROR from WITH-WORKERS before the body runs")
  (dolist (count (list 0 -1 1025 2.0 3/2 nil "4" 'four))
    (let ((ran nil))
      (expect-equal '(with-workers "COUNT")
                    (handler-case (with-workers (count) (setf ran t))
                      (argument-error (c) (list (photonic-condition-operator c) (symbol-name (argument-error-name c)))))
                    :description (format nil "~S workers" count))
      (expect (not ran)))))

(deftest a-lisp-without-threads (:suite workers :claim "Where lparallel doesn't load, WITH-WORKERS signals METHOD-SUBSTITUTED once, for two workers or more, and runs its body on one thread with the same results")
  (let ((warnings '()) (u (random-unitary 4 :random-state (make-random-stream 1))))
    (without-threads
      (capturing-substitutions (warnings)
        (expect-equal (list 1 (output-distribution u '(1 1 1 0)))
                      (with-workers (4) (list (worker-count) (output-distribution u '(1 1 1 0)))))
        (with-workers (1) t)))
    (expect-equal '((with-workers :workers :one-thread)) warnings)))

(deftest every-parallel-export-is-covered (:suite workers :claim "The parallel package exports WITH-WORKERS, CALL-WITH-WORKERS and WORKER-COUNT, each with a docstring")
  (let ((package (find-package '#:cl-photonic/parallel)))
    (expect-equal '("CALL-WITH-WORKERS" "WITH-WORKERS" "WORKER-COUNT")
                  (sort (mapcar #'symbol-name (external-symbols package)) #'string<))
    (expect (stringp (documentation package t)))
    (dolist (s '(with-workers call-with-workers worker-count))
      (expect (stringp (documentation s 'function)) (format nil "~S has a docstring" s)))))
