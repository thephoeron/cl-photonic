;;;; tests/time-bins.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the time-bins layer (ROADMAP.md, 0.8.0).  The reference is a model
;;; of the fibre: one photon goes in, and its amplitude is followed tick by tick,
;;; through a ring of slots that turns by one at each tick.  It knows nothing of
;;; bins that take the numbers of others, which is what the layer rests on.
;;;
;;; The helpers come from tests/matrices.lisp, tests/photons.lisp,
;;; tests/sampling.lisp, tests/sources.lisp and tests/gaussian.lisp, as those
;;; files' headers say.

;;; ------------------------------------------------------------------
;;; The reference: a photon in the fibre
;;;
;;; The light is a list of ticks, each the list of the rails' amplitudes.

(defun rail-out (rail light)
  "The amplitudes on RAIL of LIGHT, tick by tick."
  (mapcar (lambda (tick) (nth rail tick)) light))

(defun fibre (length switches keep-pass keep-trip phase light)
  "What leaves a loop of LENGTH, tick by tick, when LIGHT comes in: a switch, set
to the next of SWITCHES, (theta phi), at each tick, in front of a ring of slots."
  (let ((ring (make-list length :initial-element 0))
        (pass (sqrt keep-pass))
        (trip (* (sqrt keep-trip) (cis phase))))
    (loop for new in light
          for (theta phi) in switches
          for back = (pop ring)
          collect (* pass (- (* (cos theta) back) (* (cis (- phi)) (sin theta) new)))
          do (setf ring (append ring (list (* pass trip (+ (* (cis phi) (sin theta) back) (* (cos theta) new)))))))))

(defun behind-loop (loop bins light)
  "LIGHT, of BINS ticks, behind the delay loop LOOP."
  (let* ((rail (delay-loop-rail loop))
         (length (delay-loop-length loop))
         (dark (make-list length :initial-element 0))
         (exchange (make-list length :initial-element '(0 0)))
         (new (rail-out rail light))
         (out (if (eq (delay-loop-ends loop) :open)
                  (fibre length (delay-loop-settings loop) (delay-loop-switch-transmission loop)
                         (delay-loop-trip-transmission loop) (delay-loop-phase loop) new)
                  ;; LENGTH ticks to fill the loop, and LENGTH more to empty it
                  (nthcdr length
                          (fibre length (append exchange (delay-loop-settings loop) exchange)
                                 (delay-loop-switch-transmission loop) (delay-loop-trip-transmission loop)
                                 (delay-loop-phase loop) (append new dark))))))
    (assert (= bins (length out)))
    (mapcar (lambda (tick z) (loop for x in tick for r from 0 collect (if (= r rail) z x))) light out)))

(defun behind-network (stage light)
  "LIGHT behind the network across rails STAGE."
  (let* ((networks (rail-network-networks stage)) (transmission (rail-network-transmission stage)))
    (loop for tick in light
          for m = (first networks) then (if (rest networks) (progn (pop networks) (first networks)) m)
          collect (loop for r below (length tick)
                        collect (* (sqrt (if (listp transmission) (nth r transmission) transmission))
                                   (loop for x in tick for q from 0 sum (* (aref m r q) x)))))))

(defun fibre-matrix (machine)
  "The transfer matrix of MACHINE, one photon at a time."
  (let* ((bins (time-bin-machine-bins machine)) (rails (time-bin-machine-rails machine)) (modes (* bins rails))
         (matrix (make-complex-matrix modes modes)))
    (dotimes (j modes matrix)
      (let ((light (loop for b below bins
                         collect (loop for r below rails
                                       collect (if (= j (+ r (* rails b))) (sqrt (time-bin-machine-transmission machine)) 0)))))
        (dolist (stage (time-bin-machine-stages machine))
          (setf light (if (delay-loop-p stage) (behind-loop stage bins light) (behind-network stage light))))
        (loop for tick in light
              for b from 0
              do (loop for z in tick for r from 0
                       do (setf (aref matrix (+ r (* rails b)) j) (coerce z '(complex double-float)))))))))

;;; ------------------------------------------------------------------
;;; Random machines

(defun random-turn (prng)
  "A uniform angle from 0 to 2 pi."
  (* 2 (coerce pi 'double-float) (prng-float prng)))

(defun some-share (prng lossy)
  "1, or with LOSSY, two times in three, a share from 0.4 to 1."
  (if (and lossy (plusp (prng-below prng 3))) (+ 0.4d0 (* 0.6d0 (prng-float prng))) 1))

(defun random-loop (prng bins length &key (rail 0) (ends :emptied) lossy (phase 0))
  "A delay loop of LENGTH for a machine of BINS with random settings: one in
eight of them open, shut or balanced."
  (make-delay-loop length
                   (loop repeat (if (eq ends :open) bins (- bins length))
                         collect (list (if (zerop (prng-below prng 8))
                                           (* 1/4 (coerce pi 'double-float) (prng-below prng 4))
                                           (random-turn prng))
                                       (random-turn prng)))
                   :rail rail :ends ends :phase phase
                   :switch-transmission (some-share prng lossy) :trip-transmission (some-share prng lossy)))

(defun random-machine (prng bins rails loops &key lossy (ends '(:emptied :open)) (longest (1- bins)))
  "A machine with LOOPS random delay loops of at most LONGEST bins, whose ends are
drawn from ENDS, and with several rails a random network in front of each loop and
behind the last."
  (flet ((network ()
           (make-rail-network (if (zerop (prng-below prng 2))
                                  (haar (prng-below prng 1000000) rails)
                                  (loop repeat bins collect (haar (prng-below prng 1000000) rails)))
                              :transmission (if (zerop (prng-below prng 2))
                                                (some-share prng lossy)
                                                (loop repeat rails collect (some-share prng lossy))))))
    (make-time-bin-machine
     bins
     (append (loop repeat loops
                   when (> rails 1) collect (network)
                   collect (random-loop prng bins (1+ (prng-below prng longest))
                                        :rail (prng-below prng rails) :lossy lossy :phase (random-turn prng)
                                        :ends (nth (prng-below prng (length ends)) ends)))
             (when (> rails 1) (list (network))))
     :rails rails :transmission (some-share prng lossy))))

;;; ------------------------------------------------------------------
;;; The matrix

(deftest loops-are-networks-on-bins
    (:suite time-bins :trials 150 :evidence (:max-failure-rate 1/50)
     :claim "For 1 to 3 rails, 2 to 7 bins and 1 to 3 loops of any lengths, emptied or open, with and without loss and phases, TIME-BIN-MATRIX is the matrix of one photon followed tick by tick through a model of the fibre, within 1e-14 an entry")
  (with-factors ((rails (integers 1 3)) (bins (integers 2 7)) (loops (integers 1 3)) (lossy (one-of '(nil t))) (seed (seeds)))
    (let ((machine (random-machine (make-prng seed) bins rails loops :lossy lossy)))
      (expect (close-p (time-bin-matrix machine) (fibre-matrix machine) 1d-14) (format nil "~S" machine)))))

(deftest a-comparison-with-the-fibre-can-fail
    (:suite time-bins :claim "The comparison of the matrix with the fibre sees one switch turned by 1e-6, two loops in the wrong order and a loop that is open and not emptied")
  (let* ((settings (lambda (n) (loop for k below n collect (list (+ 0.4d0 (* 0.3d0 k)) (* 0.7d0 k)))))
         (one (make-delay-loop 1 (funcall settings 5)))
         (two (make-delay-loop 2 (funcall settings 4)))
         (matrix (time-bin-matrix (make-time-bin-machine 6 (list one two))))
         (turned (make-delay-loop 1 (cons '(0.400001d0 0) (rest (delay-loop-settings one))))))
    (expect (close-p matrix (fibre-matrix (make-time-bin-machine 6 (list one two))) 1d-14))
    (dolist (stages (list (list turned two) (list two one)
                          (list one (make-delay-loop 2 (funcall settings 6) :ends :open))))
      (expect (not (close-p matrix (fibre-matrix (make-time-bin-machine 6 stages)) 1d-8)) (format nil "~S" stages)))))

(deftest loops-reach-only-so-far
    (:suite time-bins :trials 100 :evidence (:max-failure-rate 1/33)
     :claim "Through 1 to 3 emptied loops on one rail no light arrives more bins early than the sum of their lengths, or by a number of bins that isn't a multiple of their greatest common divisor; without loss the matrix is unitary, and with loss its singular values are at most 1")
  (with-factors ((bins (integers 3 9)) (loops (integers 1 3)) (lossy (one-of '(nil t))) (seed (seeds)))
    (let* ((machine (random-machine (make-prng seed) bins 1 loops :lossy lossy :ends '(:emptied)))
           (lengths (mapcar #'delay-loop-length (time-bin-machine-stages machine)))
           (u (time-bin-matrix machine)))
      (dotimes (i bins)
        (dotimes (j bins)
          (when (or (> j (+ i (reduce #'+ lengths))) (plusp (mod (- i j) (reduce #'gcd lengths))))
            (expect (zerop (aref u i j)) (format nil "~S: from bin ~D to bin ~D" machine j i)))))
      (if lossy
          ;; its dilation exists only then
          (expect (complex-matrix-p (loss-dilation u)) (format nil "~S" machine))
          (expect (unitaryp u) (format nil "~S" machine))))))

(deftest loss-follows-the-trips
    (:suite time-bins :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "Behind one emptied loop of length L that keeps the share s a pass and d a trip, the amplitude from bin j to bin i is the lossless one times sqrt(d^n s^(n+1)) for n = (i - j)/L + 1 trips; and several loops that each keep q^L a trip make a factor sqrt(q^(i - j + S)) of it, S the sum of their lengths; both within 1e-14")
  (with-factors ((bins (integers 3 9)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (s (some-share prng t)) (d (some-share prng t)))
      (flet ((matrix (loops &optional (pass 1) (trip (constantly 1)))
               (time-bin-matrix
                (make-time-bin-machine bins (mapcar (lambda (l)
                                                      (make-delay-loop (delay-loop-length l) (delay-loop-settings l)
                                                                       :switch-transmission pass
                                                                       :trip-transmission (funcall trip (delay-loop-length l))))
                                                    loops))))
             (scaled-by (u share)
               (let ((u (copy-matrix u)))
                 (dotimes (i bins u)
                   (dotimes (j bins) (setf (aref u i j) (* (aref u i j) (sqrt (funcall share (- i j))))))))))
        (let* ((loops (loop repeat 3 collect (random-loop prng bins (1+ (prng-below prng (1- bins))))))
               (one (list (first loops))) (length (delay-loop-length (first loops)))
               (sum (reduce #'+ loops :key #'delay-loop-length)))
          (expect (close-p (matrix one s (constantly d))
                           (scaled-by (matrix one)
                                      (lambda (delay)
                                        (let ((n (1+ (floor delay length)))) (if (minusp n) 0 (* (expt d n) (expt s (1+ n)))))))
                           1d-14))
          (expect (close-p (matrix loops 1 (lambda (l) (expt d l)))
                           (scaled-by (matrix loops) (lambda (delay) (if (minusp (+ delay sum)) 0 (expt d (+ delay sum)))))
                           1d-14)))))))

(deftest phases-that-photons-cant-tell
    (:suite time-bins :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "For photons in Fock states, no phase of a single loop changes the distribution, and two loops of lengths 1 and 2 with their trips' phases x and 2x give the one without, within 1e-12, while a phase of the second alone changes it by more than 1e-4 in at least 9 cases of 10")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed)) (bins 5) (input '(1 1 0 1 0)) (x (+ 0.5d0 (* 5 (prng-float prng)))) (seen 0))
      (flet ((table (&rest loops) (output-distribution (time-bin-matrix (make-time-bin-machine bins loops)) input))
             (turned (loop phase &optional without)
               (make-delay-loop (delay-loop-length loop)
                                (mapcar (lambda (s) (if without (first s) s)) (delay-loop-settings loop))
                                :phase phase)))
        (let ((one (random-loop prng bins (1+ (prng-below prng 3)))))
          (expect (close-distributions-p (table one) (table (turned one x t)) 1d-12) (format nil "~S" one)))
        (dotimes (k 10)
          (let* ((one (random-loop prng bins 1)) (two (random-loop prng bins 2)) (table (table one two)))
            (expect (close-distributions-p table (table (turned one x) (turned two (* 2 x))) 1d-12))
            (unless (close-distributions-p table (table one (turned two x)) 1d-4) (incf seen))))
        (expect (>= seen 9) (format nil "~D of 10" seen))))))

;;; ------------------------------------------------------------------
;;; The sampler: its whole law
;;;
;;; The sampler draws by a function that picks an index of a vector of weights.
;;; Given the choices to make, and then always the first, it goes one way through;
;;; the product of the weights is the chance of that way, and the ways are all
;;; found by going back to each choice for the others.

(defun every-way (run)
  "The law of RUN, a function of a function that picks an index of a vector of
weights: a hash table from what it returns to its probability."
  (let ((table (make-hash-table :test #'equal)) (waiting (list '())))
    (loop while waiting
          do (let ((script (pop waiting)) (taken '()) (chance 1d0))
               (let ((result (funcall run
                                      (lambda (weights)
                                        (let ((sum (reduce #'+ weights))
                                              (pick (if script
                                                        (pop script)
                                                        (let ((there (loop for w across weights for i from 0
                                                                           when (> w 1d-16) collect i)))
                                                          (dolist (i (rest there))
                                                            (push (reverse (cons i taken)) waiting))
                                                          (first there)))))
                                          (assert (< (abs (- 1 sum)) 1d-10))
                                          (setf chance (* chance (/ (aref weights pick) sum)))
                                          (push pick taken)
                                          pick)))))
                 (incf (gethash result table 0d0) chance))))
    table))

(defun streaming-law (machine input)
  "The law of TIME-BIN-SAMPLES for the Fock state INPUT, as a hash table."
  (multiple-value-bind (gates all share) (cl-photonic/time-bins::unrolled machine)
    (declare (ignore all))
    (multiple-value-bind (moves places) (cl-photonic/time-bins::schedule gates (time-bin-machine-modes machine))
      (every-way (lambda (pick)
                   (cl-photonic/time-bins::followed-photons 'streaming-law moves places input share pick))))))

(deftest streaming-is-the-exact-law
    (:suite time-bins :trials 100 :evidence (:max-failure-rate 1/33)
     :claim "For 1 to 3 photons, some in one mode, in machines of up to 3 rails and 8 modes with 1 or 2 loops, emptied or open, with and without loss, the probabilities of every way through the sampler add up to LOSSY-OUTPUT-DISTRIBUTION of the machine's matrix, within 1e-12")
  (with-factors ((rails (integers 1 3)) (loops (integers 1 2)) (photons (integers 1 3)) (lossy (one-of '(nil t))) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (bins (+ 2 (prng-below prng (- (floor 8 rails) 1))))
           (photons (if (and lossy (> loops 1)) (min photons 2) photons))
           (machine (random-machine prng bins rails loops :lossy lossy :longest (min 3 (1- bins))))
           (input (random-input prng (* bins rails) photons)))
      (expect (table-matches-p (lossy-output-distribution (time-bin-matrix machine) input) (streaming-law machine input) 1d-12)
              (format nil "~S ~S" machine input)))))

(deftest many-photons-at-a-switch
    (:suite time-bins :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "The matrix by which a switch sends T photons on is unitary within 1e-12 for T up to 60, and for T up to 8 its entries are TRANSITION-AMPLITUDE's within 1e-13")
  (with-factors ((total (integers 0 60)) (few (integers 0 8)) (seed (seeds)))
    (let* ((u (haar seed 2))
           (gate (cl-photonic/time-bins::make-gate :aa (aref u 0 0) :ab (aref u 0 1) :ba (aref u 1 0) :bb (aref u 1 1))))
      (flet ((matrix (total)
               (let ((parts nil) (m (make-complex-matrix (1+ total) (1+ total))))
                 (loop for k from 0 to total do (setf parts (cl-photonic/time-bins::fuller-split gate k parts)))
                 (dotimes (k (1+ total) m)
                   (dotimes (n (1+ total))
                     (let ((at (+ k (* n (1+ total)))))
                       (setf (aref m k n) (complex (aref (first parts) at) (aref (second parts) at)))))))))
        (expect (< (unitarity-deviation (matrix total)) 1d-12) (format nil "~D photons: ~S" total (unitarity-deviation (matrix total))))
        (let ((m (matrix few)))
          (dotimes (k (1+ few))
            (dotimes (n (1+ few))
              (expect (<= (abs (- (aref m k n) (transition-amplitude u (list n (- few n)) (list k (- few k))))) 1d-13)
                      (format nil "~D photons, ~D to ~D" few n k)))))))))

(deftest streaming-samples-follow-the-table
    (:suite time-bins :trials 1
     :claim "Samples of 3 photons in machines of 5 and 6 modes, on one rail and two, with and without loss, counted and clicking, fit the exact distribution by Pearson's test: 4000 samples a case, 8 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let ((prng (make-prng seed)))
      (check-chi-squared
       (loop for (label rails lossy detection) in '((one-rail 1 nil :number-resolving) (one-rail-lossy 1 t :number-resolving)
                                                    (one-rail-clicks 1 nil :threshold) (one-rail-lossy-clicks 1 t :threshold)
                                                    (two-rails 2 nil :number-resolving) (two-rails-lossy 2 t :number-resolving)
                                                    (two-rails-clicks 2 nil :threshold) (two-rails-lossy-clicks 2 t :threshold))
             for bins = (if (= rails 1) 5 3)
             for machine = (random-machine prng bins rails 2 :lossy lossy :longest 2)
             for input = (random-input prng (* bins rails) 3)
             collect (list label
                           (time-bin-samples machine input +chi-squared-samples+ :detection detection
                                                                                 :uniform (lambda () (prng-float prng)))
                           (detect-distribution (lossy-output-distribution (time-bin-matrix machine) input) detection)))))))

(deftest a-state-too-large-is-refused
    (:suite time-bins :claim "A state that would pass *AMPLITUDE-LIMIT* signals PHOTON-LIMIT-EXCEEDED, with more photons than the limit it reports; every input of that many photons is sampled; and the state stays small for 200 bins with a photon in each")
  (let* ((balanced (/ (coerce pi 'double-float) 4))
         (machine (make-time-bin-machine 9 (list (make-delay-loop 1 (make-list 8 :initial-element balanced))
                                                 (make-delay-loop 2 (make-list 7 :initial-element balanced)))))
         (stream (make-random-stream 8)))
    (let* ((*amplitude-limit* 100)
           (limit (handler-case (progn (time-bin-samples machine '(3 3 3 3 3 3 3 3 3) 20 :random-state stream) nil)
                    (photon-limit-exceeded (c)
                      (expect-equal 'time-bin-samples (photonic-condition-operator c))
                      (expect (> (photon-limit-exceeded-photons c) (photon-limit-exceeded-limit c)))
                      (photon-limit-exceeded-limit c)))))
      ;; three bins in the loops and one at the switches: C(8, 4) is 70 and C(9, 5) 126
      (expect-equal 4 limit)
      (dotimes (m 9)
        (expect-equal 5 (length (time-bin-samples machine (loop for i below 9 collect (if (= i m) limit 0)) 5 :random-state stream)))))
    (dolist (bad '(0 1.5 100000001))
      (let ((*amplitude-limit* bad))
        (expect-argument-error (*amplitude-limit* time-bin-samples) (time-bin-samples machine '(1 1 1 1 1 1 1 1 1) 1))))
    (let ((*amplitude-limit* 1000) (ones (make-list 200 :initial-element 1)))
      (expect-equal '(200 200)
                    (mapcar (lambda (p) (reduce #'+ p))
                            (time-bin-samples (make-time-bin-machine 200 (list (make-delay-loop 1 (make-list 199 :initial-element 0.7d0))
                                                                               (make-delay-loop 2 (make-list 198 :initial-element 0.9d0))))
                                              ones 2 :random-state stream))))))

(deftest source-samples-follow-the-table
    (:suite time-bins :trials 1
     :claim "Samples of a photon source behind machines of 4 and 6 modes fit SOURCE-DISTRIBUTION through the machine's matrix by Pearson's test: for both kinds of extra photon, with and without loss, on one rail and two, counted and clicking, with and without a rule on the fewest photons: 4000 samples a case, 8 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let ((prng (make-prng seed)))
      (check-chi-squared
       (loop for (label rails lossy kind overlap fewest mean detection)
               in '((alike 1 nil :distinguishable 1 0 0.8d0 :number-resolving)
                    (extra 1 nil :distinguishable 0.6d0 0 0.9d0 :number-resolving)
                    (extra-alike 1 nil :identical 0.6d0 0 0.9d0 :number-resolving)
                    (lossy 1 t :distinguishable 0.7d0 0 1 :number-resolving)
                    (clicks 1 t :identical 0.5d0 0 1 :threshold)
                    (rare 1 t :distinguishable 0.7d0 3 0.05d0 :number-resolving)
                    (rare-clicks 1 nil :identical 0.7d0 2 0.05d0 :threshold)
                    (two-rails 2 t :distinguishable 0.7d0 0 1 :number-resolving))
             for bins = (if (= rails 1) 4 2)
             for machine = (random-machine prng bins rails 2 :lossy lossy :longest (if (= rails 1) 2 1))
             for source = (make-photon-source (* bins rails) '(0 1 3) :mean-photons mean :g2 0.2d0 :overlap overlap
                                                                      :extra-photon kind :fewest-photons fewest)
             collect (list label
                           (time-bin-samples machine source +chi-squared-samples+ :detection detection
                                                                                  :uniform (lambda () (prng-float prng)))
                           (source-distribution (time-bin-matrix machine) source :detection detection)))))))
