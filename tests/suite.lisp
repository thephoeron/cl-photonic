;;;; tests/suite.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; The cl-falsify suites for cl-photonic.  Run them with
;;; (asdf:test-system "cl-photonic"), or (cl-falsify:run 'cl-photonic/tests:all).
;;;
;;; Property tests run 150 trials and ask for a failure rate below 1/50:
;;; (trials-needed 1/50) is 149 failure-free trials at the default 95%
;;; confidence, so a pass bounds the rate below 2%.  A pass corroborates a
;;; claim; it never proves it.

(defsuite all :documentation "Every test of cl-photonic.")
(defsuite conditions :parent all :documentation "The condition hierarchy: classes, slots, readers, reports and signalling.")
(defsuite packages :parent all :documentation "The conditions package, the layer packages and the top-level package.")
(defsuite streams :parent all :documentation "The streams layer (0.4.0): the generator against published vectors, streams and substreams, their uniformity, and every function that draws from one.")
(defsuite tasks :parent all :documentation "Numbered tasks (0.6.0): which loops are handed out, in what order the results come back, trees cut anywhere, errors, and every loop of the library done in a drawn order.")
(defsuite matrices :parent all :documentation "The matrices layer (M2): the complex matrix core, Householder QR, unitarity checks and Haar-random unitaries.")
(defsuite meshes :parent all :documentation "The meshes layer (M3): cell conventions, mesh structure and layouts, rebuilding unitaries, the Clements and Reck decompositions, permutations and hostile arguments.")
(defsuite permanents :parent all :documentation "The permanents layer (M4): Ryser's and Glynn's formulas against the naive permanent, their symmetries, the photon limit and hostile arguments.")
(defsuite hafnians :parent all :documentation "The hafnians layer (0.3.0): both methods against an exact enumeration of matchings, against the permanent, their symmetries, the size limit and hostile arguments.")
(defsuite gaussian :parent all :documentation "The Gaussian layer (0.3.0): photon-counting and click probabilities against the Fock basis, the operations, quadratures, sampling, limits and hostile arguments.")
(defsuite photons :parent all :documentation "The photons layer (M5): Fock states and patterns, amplitudes and probabilities against a Fock-space model, detection, loss by dilation and the uniform shortcut, partial distinguishability, ancillas, heralding, postselection, limits and hostile arguments.")
(defsuite sampling :parent all :documentation "The sampling layer (M6): Clifford-Clifford sampling, partially distinguishable and lossy sampling by label sampling and dilation, the table method, chi-squared tests against the exact distributions, limits and hostile arguments.")
(defsuite sources :parent all :documentation "The sources layer (0.5.0): pulsed single-photon sources against every set of photons they can hold, their Hong-Ou-Mandel visibility, loss, the runs with enough photons, samples, limits and hostile arguments.")
(defsuite heralding :parent all :documentation "The heralding layer (0.7.0): photon-pair sources against a sum over every number of pairs and against the Gaussian layer, weak pumping, many tries against every pattern of heralds, heralded light in a network, limits and hostile arguments.")
(defsuite adaptive :parent all :documentation "The adaptive layer (0.7.0): programs with feed-forward against taking their steps one after another, for Fock states, photon sources and Gaussian states, with loss and internal states; the law the sampler draws from, and its samples; what a step's function is asked; limits and hostile arguments.")
(defsuite entanglement :parent all :documentation "The entanglement layer (0.7.0): fidelities from photon counts against the overlap of the qubits' own state, the published generators of Bell and GHZ states with their chances and their outcomes that never occur, fusion against projections, limits and hostile arguments.")
(defsuite hardware :parent all :documentation "The hardware layer (M7): processor descriptions, one cell's known answers, loss, unitarity without loss, realising the meshes layer's meshes, programming under coupler errors, the QuiX and Alquor presets, characterisation with and without noise, amplitude fidelity, reconstruction, limits and hostile arguments.")
(defsuite time-bins :parent all :documentation "The time-bins layer (0.8.0): machines of delay loops against a model of the fibre, followed tick by tick.")
(defsuite devices :parent all :documentation "The device layer (M8): the device protocol and its unsupported operations, the simulated device against the photons and sampling layers, programming, injection, detection and characterisation, sample records and their probability tables, the QuiX device, limits and hostile arguments.")
(defsuite quandela :parent all :documentation "The Quandela presets (0.5.0): their figures and devices, and Ascella's published results against what its published source and chip figures predict.")
(defsuite comparisons :parent all :documentation "The model of 0.7.0 against published experiments with heralded photons and heralded states, from their source figures alone, and a qubit rotated by measurement, exactly and by samples on a device.")
(defsuite reports :parent all :documentation "The reports layer (M9): the Hong-Ou-Mandel dip against its closed form, interference across a programmed unitary against the photons layer, continuous-time quantum walks against their Fourier form, plain-data reports and their written form, phase settings, limits and hostile arguments.")

;;; Generators.

(defun operators ()
  "Values of a condition's operator slot: NIL (not known) or a symbol."
  (one-of '(nil make-unitary compile-mesh permanent sample set-phases :keyword-op)))

(defun slot-values ()
  "Values stored in a condition's slots: integers, floats, strings, symbols,
lists, NIL and strings with characters outside ASCII."
  (make-generator (lambda (prng)
                    (case (prng-below prng 7)
                      (0 nil)
                      (1 (- (prng-below prng 2001) 1000))
                      (2 (prng-float prng))
                      (3 (draw (string-of :alphabet "abcXYZ -" :min-length 0 :max-length 8) prng))
                      (4 (draw (one-of '(ryser glynn clifford-clifford :threshold :number-resolving)) prng))
                      (5 (list (prng-below prng 64) (prng-below prng 64)))
                      (t (coerce (list (code-char 955) (code-char 8364) #\x) '(simple-array character (*))))))
                  "slot values"))

(defmacro with-plain-printing (&body body)
  "Run BODY with *PACKAGE* the tests package and the pretty printer off, so
that symbols print without a package prefix and no report breaks a line."
  `(let ((*package* (find-package '#:cl-photonic/tests)) (*print-pretty* nil)) ,@body))

(defun report-of (condition)
  "The text CONDITION's report prints, with plain printing (WITH-PLAIN-PRINTING)."
  (with-plain-printing (princ-to-string condition)))

(defun contains (haystack needle)
  "True when the string NEEDLE occurs in the string HAYSTACK."
  (and (search needle haystack) t))

;;; The packages, as the library defines them.

(defparameter +conditions-package+ (find-package '#:cl-photonic/conditions))

(defparameter +layer-packages+
  (mapcar #'find-package '(#:cl-photonic/streams #:cl-photonic/matrices #:cl-photonic/meshes #:cl-photonic/permanents
                           #:cl-photonic/hafnians #:cl-photonic/photons #:cl-photonic/gaussian
                           #:cl-photonic/sampling #:cl-photonic/sources #:cl-photonic/heralding
                           #:cl-photonic/adaptive #:cl-photonic/entanglement
                           #:cl-photonic/hardware #:cl-photonic/time-bins #:cl-photonic/devices
                           #:cl-photonic/reports))
  "The layer packages: the eight of notes/BUILD-PLAN.md in its order, with
the two layers of 0.3.0 (ROADMAP.md), hafnians after permanents and
Gaussian states after photons, the streams of 0.4.0 before them all,
the sources of 0.5.0 after sampling, the heralding, adaptive and entanglement
layers of 0.7.0 after them, and the time bins of 0.8.0 after the hardware.")

(defparameter +top-package+ (find-package '#:cl-photonic))

(defun external-symbols (package)
  "PACKAGE's external symbols, as a fresh list."
  (let ((symbols '()))
    (do-external-symbols (s package) (push s symbols))
    symbols))

(defun kernel-imports (&rest names)
  "NAMES and the names of the arithmetic a kernel layer imports from the
matrices layer (src/package.lisp), sorted."
  (sort (append names (list "PARTS" "MAKE-PARTS" "PART-EXPONENT" "LARGER-EXPONENT"
                            "SCALED-PART" "SCALED-BACK" "SUM-TERMS"))
        #'string<))

(defun check-chunks (kernel terms chunk)
  "Expect the sum KERNEL computes, a function of a first term and a count of
terms that returns the two parts of their sum, to come out the same however
it is cut: started afresh at many terms, within 1e-13 of the sum of the
sizes; and in chunks of CHUNK terms computed from the last to the first,
exactly."
  (let* ((step (max 1 (floor terms 256)))
         (sum-re 0d0) (sum-im 0d0) (size 0d0))
    (loop for first from 0 below terms by step
          do (multiple-value-bind (re im) (funcall kernel first step)
               (incf sum-re re)
               (incf sum-im im)
               (incf size (+ (abs re) (abs im)))))
    (multiple-value-bind (re im) (funcall kernel 0 terms)
      (expect (<= (+ (abs (- re sum-re)) (abs (- im sum-im))) (* 1d-13 size))
              (format nil "~D starts: ~S ~S, one run ~S ~S" (ceiling terms step) sum-re sum-im re im)))
    (let* ((chunks (max 1 (floor terms chunk)))
           (values (make-array chunks)))
      (loop for i from (1- chunks) downto 0
            do (setf (aref values i) (multiple-value-list (funcall kernel (* i chunk) (min chunk terms)))))
      (expect-equal (multiple-value-list
                     (cl-photonic/matrices::sum-chunks (lambda (i) (values-list (aref values i))) chunks))
                    (multiple-value-list (cl-photonic/matrices::sum-terms kernel terms 1 chunk))
                    :description (format nil "~D chunks from the last" chunks)))))
