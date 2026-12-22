;;;; tests/stable.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the stable surface: the symbols that README.md names under
;;; "Stable surface", called just as it promises.  Changing one of these tests
;;; to fit the library is a breaking change.  Everything else the library
;;; exports is tested by its layer's suite.

(defsuite stable :parent all :documentation "The stable surface named in README.md: the calls open-blackfire's photonic back end makes, and what a device's author needs.")

(defparameter +stable-symbols+
  '((#:cl-photonic/conditions unsupported-operation)
    (#:cl-photonic/matrices make-complex-matrix identity-matrix matrix*)
    (#:cl-photonic/photons make-fock-state)
    (#:cl-photonic/hardware make-processor)
    (#:cl-photonic/devices device device-name device-modes device-detection program-device inject detect
     exact-distribution make-simulated-device sample-record-pattern make-sample-record))
  "The stable symbols, after the name of the layer package that exports them.")

(deftest stable-symbols-are-exported (:suite stable :claim "There are 17 stable symbols, each external in its layer's package and, as the same symbol, in CL-PHOTONIC")
  (expect-equal 17 (reduce #'+ +stable-symbols+ :key (lambda (entry) (length (rest entry)))))
  (loop for (package . symbols) in +stable-symbols+
        do (dolist (symbol symbols)
             (dolist (home (list package '#:cl-photonic))
               (expect-equal (list symbol :external)
                             (multiple-value-list (find-symbol (symbol-name symbol) (find-package home)))
                             :description (format nil "~A in ~A" symbol home))))))

(deftest stable-matrix-calls (:suite stable :claim "MAKE-COMPLEX-MATRIX of rows and columns and IDENTITY-MATRIX of a size return fresh two-dimensional arrays that take any complex double-float, of zeros and of the identity; MATRIX* returns the product of its arguments from left to right, fresh")
  (let ((zeros (make-complex-matrix 2 3))
        (identity (identity-matrix 2)))
    (expect-equal '(2 3) (array-dimensions zeros))
    (dotimes (i 6)
      (expect (zerop (row-major-aref zeros i)) "a zero"))
    (dotimes (i 2)
      (dotimes (j 2)
        (expect (= (if (= i j) 1 0) (aref identity i j)) "the identity")))
    (setf (aref identity 0 1) #C(0d0 2d0)
          (aref zeros 1 2) #C(1d0 -1d0))
    (expect (= #C(0 2) (aref identity 0 1)) "a caller may change the identity it was given")
    (expect (zerop (aref (identity-matrix 2) 0 1)) "which changes no other")
    ;; ((1 2i) (0 1)) and ((0 1) (1 0)) don't commute.
    (let ((exchange (make-complex-matrix 2 2)))
      (setf (aref exchange 0 1) #C(1d0 0d0) (aref exchange 1 0) #C(1d0 0d0))
      (let ((product (matrix* identity exchange)))
        (expect-equal '(#C(0d0 2d0) #C(1d0 0d0) #C(1d0 0d0) #C(0d0 0d0))
                      (loop for i below 4 collect (row-major-aref product i)))
        (expect (= #C(0 2) (aref (matrix* exchange identity exchange) 1 0)) "of three")
        (setf (aref product 0 0) #C(9d0 0d0))
        (expect (= 1 (aref identity 0 0)) "the product is fresh")))))

(deftest stable-device-calls (:suite stable :claim "As open-blackfire calls them: a simulated device on a processor of a number of modes, with either detector model, is a DEVICE with a string for a name; programmed to a unitary it returns the drives and a distance below 1e-9; it takes a Fock state made from a list of occupied modes, returns as many records as asked whose patterns replay for one UNIFORM sequence, and gives the exact distribution over every pattern it can report, those of probability zero included")
  (dolist (detection '(:number-resolving :threshold))
    (let* ((device (make-simulated-device (make-processor 3) :detection detection))
           (exchange (make-complex-matrix 3 3)))
      (setf (aref exchange 0 1) #C(1d0 0d0) (aref exchange 1 0) #C(1d0 0d0) (aref exchange 2 2) #C(1d0 0d0))
      (expect (typep device 'device) "a device")
      (expect (stringp (device-name device)) "a name")
      (expect-equal (list 3 detection) (list (device-modes device) (device-detection device)))
      (multiple-value-bind (drives distance) (program-device device exchange)
        (expect (typep drives 'vector) "the drives")
        (expect (< -1d-9 distance 1d-9) (format nil "distance ~A" distance)))
      (expect-equal '(1 0 1) (inject device (make-fock-state 3 '(0 2))))
      (flet ((patterns (&rest keys)
               (mapcar #'sample-record-pattern (apply #'detect device 4 keys))))
        ;; The exchange sends the photon in mode 0 to mode 1.
        (expect-equal '((0 1 1) (0 1 1) (0 1 1) (0 1 1)) (patterns))
        (expect-equal '((0 1 1) (0 1 1) (0 1 1) (0 1 1)) (patterns :random-state (make-random-state t)))
        (program-device device (haar 5 3))
        (expect-equal (patterns :random-state *random-state* :uniform (uniform-from 1))
                      (patterns :random-state *random-state* :uniform (uniform-from 1)))
        (program-device device exchange))
      (let ((distribution (exact-distribution device)))
        ;; Two photons or fewer in three modes, or as many clicks.
        (expect-equal (if (eq detection :threshold) 7 10) (length distribution) :description "every pattern")
        (expect (every #'consp distribution) "pairs of a pattern and its probability")
        (dolist (entry distribution)
          (expect (< (abs (- (if (equal (car entry) '(0 1 1)) 1 0) (cdr entry))) 1d-9)
                  (format nil "~S has probability ~A" (car entry) (cdr entry))))))))

(deftest stable-calls-of-a-device-author (:suite stable :claim "A subclass of DEVICE takes a :NAME, and an operation it has no method for signals UNSUPPORTED-OPERATION, an ERROR; MAKE-SAMPLE-RECORD makes a record from the pattern, detector model, device name, phases, calibration, timestamp, input and simulated flag, whose pattern SAMPLE-RECORD-PATTERN returns")
  (let ((stub (make-instance 'stub-device :name "Stub")))
    (expect-equal "Stub" (device-name stub))
    (expect-signals unsupported-operation (exact-distribution stub))
    (expect (subtypep 'unsupported-operation 'error) "an error"))
  (expect-equal '(0 1)
                (sample-record-pattern
                 (make-sample-record :pattern '(0 1) :detection :threshold :device "Stub" :phases '(0.5d0)
                                     :calibration '(:id 1) :timestamp 3975000000 :input '(1 0) :simulated-p nil))))
