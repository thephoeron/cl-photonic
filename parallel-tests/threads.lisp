;;;; parallel-tests/threads.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/parallel-tests)

;;; Tests on real threads, for the Lisps that load lparallel.  That the order
;;; of the tasks can't matter is tested in tests/tasks.lisp, where a seed
;;; replays the order; here the order is the scheduler's, and the claims are
;;; the same bits, whatever it is.

(defmacro with-small-loops (&body body)
  "Run BODY with every loop worth handing out, however small."
  `(let ((cl-photonic/tasks:*least-work* 0)) ,@body))

(defun check-jobs (jobs counts)
  "Expect each of JOBS to give the bits of one thread with each number of
workers in COUNTS."
  (let ((expected (mapcar (lambda (job) (funcall (cdr job))) jobs)))
    (dolist (count counts)
      (with-workers (count)
        (with-small-loops
          (loop for (name . job) in jobs
                for result in expected
                do (expect (same-bits-p result (funcall job))
                           (format nil "~A with ~D workers" name count))))))))

(deftest threads-give-the-same-bits
    (:suite threads :trials 5
     :claim "Samples, tables, programming and walks have the same bits with 2, 3, 4 and 7 workers as with one thread")
  (with-factors ((seed (integers 0 (1- (expt 2 32)))))
    (check-jobs (table-jobs seed) '(2 3 4 7))))

(deftest threads-give-the-same-sums
    (:suite threads :trials 2
     :claim "Permanents, hafnians, one outcome's probability and the sums inside a sample have the same bits with 2, 3, 4 and 7 workers as with one thread")
  (with-factors ((seed (integers 0 (1- (expt 2 32)))))
    (check-jobs (sum-jobs seed) '(2 3 4 7))))

(deftest threads-run-at-the-same-time
    (:suite threads :claim "Two tasks can wait for each other: each says it has begun and then waits until the other has, which one thread could never finish")
  (let ((begun (list (bordeaux-threads:make-semaphore) (bordeaux-threads:make-semaphore))))
    (expect-equal '(t t)
                  (with-workers (2)
                    (with-small-loops
                      (cl-photonic/tasks:list-tasks
                       (lambda (i)
                         (bordeaux-threads:signal-semaphore (nth i begun))
                         ;; the limit only stops a broken runner from hanging
                         (and (bordeaux-threads:wait-on-semaphore (nth (- 1 i) begun) :timeout 60) t))
                       2 1))))))

(deftest threads-signal-the-first-error
    (:suite threads :trials 40
     :claim "When several tasks signal errors, the caller gets the one its own thread would have met first, in its own thread, and the workers can be used again")
  (with-factors ((count (integers 2 200)) (one (integers 0 199)) (other (integers 0 199)))
    (let ((bad (list (mod one count) (mod other count))) (here (bordeaux-threads:current-thread)) (seen nil))
      (with-workers (3)
        (with-small-loops
          (expect-equal (reduce #'min bad)
                        (handler-case
                            (handler-bind ((photon-limit-exceeded
                                             (lambda (c) (declare (ignore c)) (setf seen (bordeaux-threads:current-thread)))))
                              (cl-photonic/tasks:map-tasks
                               (lambda (i) (if (member i bad) (error 'photon-limit-exceeded :photons i :limit 0) i)) count 1))
                          (photon-limit-exceeded (c) (photon-limit-exceeded-photons c))))
          (expect (eq here seen) "the handler ran in the caller's thread")
          (expect-equal (loop for i below count collect i)
                        (cl-photonic/tasks:list-tasks #'identity count 1)))))))

(deftest a-samplers-errors
    (:suite threads :claim "A sampler's own error, a photon limit the caller has bound met by some samples only, comes out the same with workers as without")
  (let* ((source (make-photon-source 6 '(0 1 2 3 4 5) :mean-photons 1/2 :g2 1/10))
         (u (random-unitary 6 :random-state (make-random-stream 3))))
    (flet ((attempt ()
             (let ((*photon-limit* 4))
               (handler-case (source-samples u source 200 :random-state (make-random-stream 4))
                 (photon-limit-exceeded (c)
                   (list (photonic-condition-operator c) (photon-limit-exceeded-photons c)
                         (photon-limit-exceeded-limit c)))))))
      (let ((expected (attempt)))
        (expect-equal 'source-samples (first expected))
        (expect-equal expected (with-workers (4) (with-small-loops (attempt))))))))

(deftest workers-see-the-callers-variables
    (:suite threads :claim "A task sees the caller's binding of each of the library's variables, and no runner")
  (dolist (variable cl-photonic/parallel::*carried-variables*)
    (let ((value (list variable)))
      (with-workers (2)
        (with-small-loops
          (progv (list variable) (list value)
            (expect (every (lambda (seen) (eq value seen))
                           (cl-photonic/tasks:list-tasks (lambda (i) (declare (ignore i)) (symbol-value variable)) 9 1))
                    (format nil "~S is carried to the workers" variable)))
          (expect-equal '(1 1 1) (cl-photonic/tasks:list-tasks (lambda (i) (declare (ignore i)) (worker-count)) 3 1)))))))

(deftest no-variable-is-forgotten
    (:suite threads :claim "Every variable of the library's packages is one that is carried to the workers, or one of the few that no caller binds")
  (let ((expected (append '("*LEAST-WORK*" "*PROTOCOL-OPERATIONS*" "*PSIQUANTUM-COMPONENTS*"
                            "*QUANDELA-MACHINES*" "*QUANDELA-SOURCES*" "*RUNNER*")
                          (mapcar #'symbol-name cl-photonic/parallel::*carried-variables*)))
        (found '()))
    (dolist (package (cons (find-package '#:cl-photonic/tasks) cl-photonic/tests::+layer-packages+))
      (do-symbols (s package)
        (when (and (eq (symbol-package s) package) (boundp s) (not (constantp s))
                   (char= #\* (char (symbol-name s) 0)))
          (pushnew (symbol-name s) found :test #'string=))))
    (expect-equal (sort expected #'string<) (sort found #'string<))))

(defun our-threads ()
  "The number of living threads that WITH-WORKERS started."
  (count-if (lambda (thread)
              (and (bordeaux-threads:thread-alive-p thread)
                   (equal "cl-photonic" (bordeaux-threads:thread-name thread))))
            (bordeaux-threads:all-threads)))

(deftest threads-of-both-apis-are-waited-for
    (:suite threads :claim "A worker is waited for until it has ended, whether the first or the second of bordeaux-threads' APIs made it, also when it signals a condition that nothing handles")
  (dolist (make (list #'bordeaux-threads:make-thread #'bordeaux-threads-2:make-thread))
    (dolist (work (list (constantly nil) (lambda () (signal "a condition nothing handles"))))
      (let* ((begun (bordeaux-threads:make-semaphore))
             (go-on (bordeaux-threads:make-semaphore))
             (threads (loop repeat 3
                            collect (funcall make (lambda ()
                                                    (bordeaux-threads:signal-semaphore begun)
                                                    ;; the limit only stops a broken test from hanging
                                                    (bordeaux-threads:wait-on-semaphore go-on :timeout 60)
                                                    (funcall work))))))
        (loop repeat 3 do (bordeaux-threads:wait-on-semaphore begun :timeout 60))
        (expect (notany #'cl-photonic/parallel::ended-p threads) "the threads have begun and wait")
        (bordeaux-threads:signal-semaphore go-on :count 3)
        (expect-equal '(nil nil nil) (mapcar #'cl-photonic/parallel::wait-for-thread threads))
        (expect (every #'cl-photonic/parallel::ended-p threads) "they have ended")))))

(deftest threads-end-with-the-body
    (:suite threads :claim "The threads exist only while the body runs, also when it is left early or by an error, inner workers are others than those around, and lparallel's own kernel is left as it was")
  (let ((kernel lparallel:*kernel*))
    (expect-equal 0 (our-threads))
    (expect-equal '(3 5 3) (with-workers (3) (list (our-threads) (with-workers (2) (our-threads)) (our-threads))))
    (expect-equal 0 (our-threads))
    (expect-equal :left (block early (with-workers (2) (return-from early :left))))
    (expect-equal :error (handler-case (with-workers (2) (error "an error of the body")) (error () :error)))
    (expect-equal 0 (our-threads))
    (expect (eq kernel (with-workers (2) lparallel:*kernel*)) "the caller's kernel stays bound")
    (expect (eq kernel lparallel:*kernel*))))
