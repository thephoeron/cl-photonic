;;;; tests/streams.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the streams layer (0.4.0): Threefry-4x32-20 against Random123's
;;; published vectors, the streams' own layout against numbers computed with
;;; Random123's C code, the numbers' uniformity within a stream and across
;;; substreams, and every function that takes a stream for :RANDOM-STATE.
;;; That samples drawn one substream each fit the exact distributions is
;;; tested in tests/sampling.lisp and tests/gaussian.lisp.
;;;
;;; SAME-ENTRIES-P, HAAR and the other helpers come from the files that
;;; tests/sampling.lisp names.

(defun numerators (stream count)
  "The next COUNT numbers of STREAM, each times 2^53, as integers."
  (loop repeat count collect (rational (* (stream-uniform stream) (scale-float 1d0 53)))))

(deftest threefry-vectors (:suite streams :claim "THREEFRY gives the three published vectors of Threefry-4x32 with 20 rounds (Random123, tests/kat_vectors)")
  (let ((ones #xFFFFFFFF))
    (loop for (key counter output)
            in `(((0 0 0 0) (0 0 0 0) (#x9C6CA96A #xE17EAE66 #xFC10ECD4 #x5256A7D8))
                 ((,ones ,ones ,ones ,ones) (,ones ,ones ,ones ,ones)
                  (#x2A881696 #x57012287 #xF6C7446E #xA16A6732))
                 ((#xA4093822 #x299F31D0 #x082EFA98 #xEC4E6C89)
                  (#x243F6A88 #x85A308D3 #x13198A2E #x03707344)
                  (#x59CD1DBB #xB8879579 #x86B5D00C #xAC8B6D84)))
          do (expect-equal output (multiple-value-list
                                   (apply #'cl-photonic/streams::threefry (append key counter)))))))

(deftest stream-numbers-known (:suite streams :claim "A stream, a substream and a fork give the numbers computed with Random123's C code from the layout in src/streams.lisp, on every Lisp")
  (let ((stream (make-random-stream 1)))
    (expect-equal '(6506535081780440 1141782358163936 4318797056622618 7848613234125493) (numerators stream 4))
    (expect-equal '(3260861727266041 8453961184967747) (numerators (substream stream 5) 2)))
  (expect-equal '(8566203133349667 7662560075872498)
                (numerators (cl-photonic/streams::fork (make-random-stream 1)) 2))
  (expect-equal '(6074343256094014 938605726815408)
                (numerators (substream (make-random-stream #xFEDCBA98765432100123456789ABCDEF) (expt 2 32)) 2)))

(deftest streams-are-functions-of-key-and-position
    (:suite streams :trials 100 :evidence (:max-failure-rate 1/30)
     :claim "Equal seeds give equal numbers; a substream depends on its stream's key and its index, not on what was drawn before; making one changes nothing; forks made one after another differ; every number is a multiple of 2^-53 in [0, 1)")
  (with-factors ((seed (integers 0 (1- (expt 2 128)))) (index (integers 0 (1- (expt 2 64)))) (drawn (integers 0 9)))
    (let ((a (make-random-stream seed)) (b (make-random-stream seed)))
      (dotimes (i drawn)
        (let ((x (stream-uniform a)))
          (expect (and (typep x 'double-float) (<= 0 x) (< x 1) (integerp (* (rational x) (expt 2 53)))))))
      (expect-equal (numerators (substream a index) 3) (numerators (substream b index) 3))
      (dotimes (i drawn) (stream-uniform b))
      (expect-equal (numerators a 5) (numerators b 5))
      (expect (/= (stream-uniform (substream a index)) (stream-uniform (substream a (mod (1+ index) (expt 2 64))))))
      (let ((first (cl-photonic/streams::fork a)) (second (cl-photonic/streams::fork a)))
        (expect (/= (stream-uniform first) (stream-uniform second)))))))

(deftest stream-numbers-are-uniform
    (:suite streams :trials 1
     :claim "The numbers of one stream, pairs of neighbours in it, the first numbers of consecutive substreams, and those of consecutive seeds, each fit the uniform distribution on 64 bins by Pearson's test, 12800 draws a case, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (integers 0 (1- (expt 2 64)))))
    (let* ((stream (make-random-stream seed))
           (bins (loop for b below 64 collect (cons (list b) (/ 1d0 64)))))
      (flet ((bin (x) (list (floor (* 64 x))))
             (pair (x y) (list (+ (* 8 (floor (* 8 x))) (floor (* 8 y))))))
        (check-chi-squared
         (list (list :one-stream (loop repeat 12800 collect (bin (stream-uniform stream))) bins)
               (list :neighbours (loop repeat 12800
                                       collect (let ((x (stream-uniform stream))) (pair x (stream-uniform stream))))
                     bins)
               (list :substreams (loop for i below 12800
                                       collect (pair (stream-uniform (substream stream (* 2 i)))
                                                     (stream-uniform (substream stream (1+ (* 2 i))))))
                     bins)
               (list :seeds (loop for i below 12800 collect (bin (stream-uniform (make-random-stream (+ seed i))))) bins)))))))

(deftest streams-drive-every-random-function (:suite streams :claim "Each of the eleven functions that take :RANDOM-STATE accepts a random stream: the same seed gives the same result, another seed another, and a second call with the same stream moves on")
  (let* ((u (haar 3 4))
         (input '(1 1 1 0))
         (p (make-processor 3 :facet-loss 1))
         (drives '(1 2 3 4 5 6))
         (squeezed (squeezed-vacuum '(0.5d0 0.7d0)))
         (dots (make-photon-source 4 '(0 2 3) :mean-photons 0.8d0 :g2 0.1d0 :overlap 0.7d0))
         (device (make-simulated-device (make-processor 4))))
    (program-device device u)
    (inject device input)
    (loop for (name function)
            in (list (list 'random-unitary (lambda (s) (random-unitary 3 :random-state s)))
                     (list 'random-coupler-errors (lambda (s) (random-coupler-errors 3 1/20 :random-state s)))
                     (list 'characterise (lambda (s) (characterise p drives :photons 1d4 :random-state s)))
                     (list 'reconstruct-transfer-matrix
                           (lambda (s) (reconstruct-transfer-matrix p drives :photons 1d4 :random-state s)))
                     (list 'boson-samples (lambda (s) (boson-samples u input 20 :random-state s)))
                     (list 'lossy-boson-samples
                           (lambda (s) (lossy-boson-samples (scaled u 9/10) input 20 :random-state s)))
                     (list 'gaussian-samples (lambda (s) (gaussian-samples squeezed 40 :random-state s)))
                     (list 'source-samples (lambda (s) (source-samples u dots 20 :random-state s)))
                     (list 'time-bin-samples
                           (lambda (s)
                             (time-bin-samples (make-time-bin-machine 4 (list (make-delay-loop 1 '(0.7 0.8 0.9)))) input 20 :random-state s)))
                     (list 'adaptive-samples
                           (lambda (s)
                             (adaptive-samples (make-adaptive-program u (list (list :read '(0) :to '(1 2)
                                                                                    :network (constantly (balanced)))))
                                               input 20 :random-state s)))
                     (list 'detect (lambda (s) (mapcar #'sample-record-pattern (detect device 20 :random-state s))))
                     (list 'detect-with-feed-forward
                           (lambda (s)
                             (let ((device (make-feed-forward-device (make-processor 4))))
                               (program-device device u)
                               (program-feed-forward device (list (list :read '(0) :to '(1 2) :network (constantly (balanced)))))
                               (inject device input)
                               (mapcar #'sample-record-pattern (detect device 20 :random-state s)))))
                     (list 'characterise-device (lambda (s) (characterise-device device :photons 1d4 :random-state s))))
          do (let* ((stream (make-random-stream 11))
                    (first (funcall function stream))
                    (second (funcall function stream)))
               (expect-equal first (funcall function (make-random-stream 11)) :test #'equalp
                             :description (format nil "~S, the same seed" name))
               (expect (not (equalp first second)) (format nil "~S, the stream moves on" name))
               (expect (not (equalp first (funcall function (make-random-stream 12))))
                       (format nil "~S, another seed" name))))))

(deftest samples-have-their-own-substreams
    (:suite streams :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "Drawn with a random stream, sample i is a function of the stream and of i alone: asking for fewer samples gives the first of them, by both methods, with and without loss, for Gaussian states and photon sources, through a program that chooses its networks, and through delay loops for photons, sources and light described bin by bin")
  (with-factors ((seed (seeds)) (few (integers 0 6)) (method (one-of '(:clifford-clifford :table))))
    (let* ((u (haar (mod seed (expt 2 40)) 4))
           (state (squeezed-vacuum '(0.4d0 0.6d0)))
           (dots (make-photon-source 4 '(0 1 3) :mean-photons 0.8d0 :g2 0.1d0 :overlap 0.7d0 :fewest-photons 2))
           (bins (make-bin-light '(1 (:squeezing 0.4d0) 0 (:amplitudes (1 1)))))
           (machine (make-time-bin-machine 4 (list (make-delay-loop 1 '(0.7 0.8 0.9) :trip-transmission 0.9)
                                                   (make-delay-loop 2 '(0.4 0.5))))))
      (dolist (function (list (lambda (count s) (time-bin-samples machine '(1 0 1 1) count :random-state s))
                              (lambda (count s) (time-bin-samples machine dots count :random-state s))
                              (lambda (count s) (time-bin-samples machine bins count :random-state s))
                              (lambda (count s) (source-samples u dots count :random-state s))
                              (lambda (count s) (boson-samples u '(1 1 0 0) count :method method :random-state s))
                              (lambda (count s) (lossy-boson-samples (scaled u 9/10) '(1 0 1 0) count :method method :random-state s))
                              (lambda (count s) (gaussian-samples state count :random-state s))
                              (lambda (count s)
                                (adaptive-samples (make-adaptive-program (scaled u 9/10)
                                                                         (list (list :read '(1) :transmission 1/2 :to '(0 3)
                                                                                     :network (lambda (record) (and (equal record '(1)) (balanced))))))
                                                  dots count :random-state s))))
        (expect-equal (subseq (funcall function 6 (make-random-stream seed)) 0 few)
                      (funcall function few (make-random-stream seed)))))))

(deftest stream-samples-fit
    (:suite streams :trials 1
     :claim "Samples drawn one substream each fit the exact distributions by Pearson's test: three photons in four modes, with and without loss, two partially distinguishable photons, and a squeezed pair past which counts above 6 share one bin; 4000 samples a case, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (integers 0 (1- (expt 2 64)))))
    (let* ((stream (make-random-stream seed))
           (u (random-unitary 4 :random-state stream))
           (lossy (scaled (random-unitary 4 :random-state stream) 9/10))
           (gram (uniform-gram-matrix 2 1/2))
           (state (apply-network (squeezed-vacuum '(0.4d0 0.3d0)) (random-unitary 2 :random-state stream))))
      (multiple-value-bind (counts left) (gaussian-distribution state :photons 6)
        (check-chi-squared
         (list (list :lossless (boson-samples u '(1 1 1 0) 4000 :random-state stream) (output-distribution u '(1 1 1 0)))
               (list :lossy (lossy-boson-samples lossy '(1 0 1 1) 4000 :random-state stream)
                     (lossy-output-distribution lossy '(1 0 1 1)))
               (list :partial (boson-samples u '(1 1 0 0) 4000 :gram gram :random-state stream)
                     (output-distribution u '(1 1 0 0) :gram gram))
               (list :gaussian (mapcar (lambda (s) (if (> (reduce #'+ s) 6) :beyond s))
                                       (gaussian-samples state 4000 :random-state stream))
                     (append counts (list (cons :beyond left))))))))))

(deftest samples-known-on-every-lisp (:suite streams :claim "Six samples of three photons through a fixed network of four modes, and of a squeezed pair, from the seed 2026 are the same on every Lisp")
  (let ((u (make-complex-matrix 4 4)))
    ;; the four-mode Fourier transform, whose entries are exact
    (dotimes (i 4)
      (dotimes (j 4)
        (setf (aref u i j) (aref #(#C(0.5d0 0d0) #C(0d0 0.5d0) #C(-0.5d0 0d0) #C(0d0 -0.5d0)) (mod (* i j) 4)))))
    (expect-equal '((1 2 0 0) (1 1 0 1) (1 0 1 1) (0 0 0 3) (0 1 1 1) (0 1 0 2))
                  (boson-samples u '(1 1 1 0) 6 :random-state (make-random-stream 2026)))
    (expect-equal '((0 2) (0 0) (0 2) (0 0) (2 0) (0 0))
                  (gaussian-samples (squeezed-vacuum '(0.8d0 0.8d0)) 6 :random-state (make-random-stream 2026)))))

(deftest streams-argument-errors (:suite streams :claim "The streams functions reject wrong seeds, streams and indices, and the functions that draw reject what is neither a random state nor a stream, with ARGUMENT-ERROR; a stream prints with its key")
  (dolist (seed (list -1 (expt 2 128) 1/2 1d0 nil))
    (expect-argument-error (seed make-random-stream) (make-random-stream seed)))
  (let ((stream (make-random-stream 0)))
    (dolist (index (list -1 (expt 2 64) 0.5 'a))
      (expect-argument-error (index substream) (substream stream index)))
    (expect-argument-error (stream substream) (substream 5 0))
    (expect-argument-error (stream stream-uniform) (stream-uniform *random-state*))
    (expect-argument-error (random-state boson-samples)
                           (boson-samples (identity-matrix 2) '(1 0) 1 :random-state 7))
    (expect-argument-error (random-state random-unitary) (random-unitary 2 :random-state nil))
    (expect (random-stream-p stream))
    (expect (not (random-stream-p *random-state*)))
    (expect-equal 0d0 (funcall (lambda (s) (random-unitary 1 :random-state s :uniform (constantly 1/2))
                                 (coerce (- (stream-uniform s) (stream-uniform (make-random-stream 0))) 'double-float))
                               stream)
                  :description ":UNIFORM, when given, is used and the stream left alone")
    (expect (search ", 1 drawn" (princ-to-string stream)))
    (stream-uniform stream)
    (expect (search "key 00000000000000000000000000000000, 2 drawn" (princ-to-string stream)))))

(deftest every-streams-export-is-covered (:suite streams :claim "Every symbol the streams package exports is one this suite tests; the layer imports nothing, and each layer that draws imports one function of it, but for the one whose search has a stream of its own")
  (let ((named '(random-stream random-stream-p make-random-stream substream stream-uniform)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/streams))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (s (rest named))
      (expect (stringp (documentation s 'function)) (format nil "~S has a docstring" s))))
  (expect (loop for s being the present-symbols of '#:cl-photonic/streams
                always (eq (symbol-package s) (find-package '#:cl-photonic/streams))))
  (flet ((imported (layer)
           (sort (loop for s being the present-symbols of layer
                       when (eq (symbol-package s) (find-package '#:cl-photonic/streams))
                         collect (symbol-name s))
                 #'string<)))
    (dolist (layer +layer-packages+)
      (expect-equal (cond ((member (package-name layer) '("CL-PHOTONIC/MATRICES" "CL-PHOTONIC/HARDWARE") :test #'string=)
                           (list "UNIFORM-SOURCE"))
                          ((member (package-name layer) '("CL-PHOTONIC/SAMPLING" "CL-PHOTONIC/GAUSSIAN" "CL-PHOTONIC/SOURCES" "CL-PHOTONIC/ADAPTIVE")
                                   :test #'string=)
                           (list "SAMPLE-SOURCES"))
                          ;; this one also draws the random starts of its search, from a stream of its own
                          ((string= (package-name layer) "CL-PHOTONIC/TIME-BINS")
                           (list "MAKE-RANDOM-STREAM" "SAMPLE-SOURCES" "STREAM-UNIFORM"))
                          (t '()))
                    (if (eq layer (find-package '#:cl-photonic/streams)) '() (imported layer))
                    :description (package-name layer)))))
