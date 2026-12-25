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

(defun close-p-real (x y tolerance)
  "True when the reals X and Y are within TOLERANCE."
  (<= (abs (- x y)) tolerance))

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
     :claim "For 1 to 3 rails, 2 to 7 bins and 1 to 3 loops of any lengths, emptied or open, with and without loss and phases, TIME-BIN-MATRIX is the matrix of one photon followed tick by tick through a model of the fibre, within 1e-14 an entry; and TIME-BIN-MACHINE-AT its own phases is the same machine to the bit")
  (with-factors ((rails (integers 1 3)) (bins (integers 2 7)) (loops (integers 1 3)) (lossy (one-of '(nil t))) (seed (seeds)))
    (let ((machine (random-machine (make-prng seed) bins rails loops :lossy lossy)))
      (expect (close-p (time-bin-matrix machine) (fibre-matrix machine) 1d-14) (format nil "~S" machine))
      (expect (equalp (time-bin-matrix machine)
                      (time-bin-matrix (time-bin-machine-at machine (time-bin-machine-phases machine))))
              (format nil "~S" machine)))))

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
                                        (let ((n (1+ (floor delay length)))) (if (minusp n) 0d0 (* (expt d n) (expt s (1+ n)))))))
                           1d-14))
          (expect (close-p (matrix loops 1 (lambda (l) (expt d l)))
                           (scaled-by (matrix loops) (lambda (delay) (if (minusp (+ delay sum)) 0d0 (expt d (+ delay sum)))))
                           1d-14)))))))

(deftest phases-that-photons-cant-tell
    (:suite time-bins :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "For photons in Fock states, no phase of a single loop changes the distribution, and two loops of lengths 1 and 2 with their trips' phases x and 2x give the one without, within 1e-12, while a phase of the second alone changes it by more than 1e-3 in at least one case of 10")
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
            (unless (close-distributions-p table (table one (turned two x)) 1d-3) (incf seen))))
        (expect (plusp seen) "the phase of the second loop alone")))))

;;; ------------------------------------------------------------------
;;; The sampler: its whole law
;;;
;;; TIME-BIN-DISTRIBUTION goes every way that the sampler can go, through the
;;; same moves with the same weights, so comparing it with the exact tables
;;; compares the sampler's law with them.  FOLLOWED-WAY checks that the sampler
;;; does go that way: it draws from a list of numbers instead of by chance.

(defun followed-way (machine input pattern)
  "What the sampler counts for the Fock state INPUT, without loss, when it draws the
counts of PATTERN in the order in which it reads the modes, and the product of the
weights it drew them with."
  (multiple-value-bind (gates all share) (cl-photonic/time-bins::unrolled machine)
    (declare (ignore all))
    (multiple-value-bind (moves places) (cl-photonic/time-bins::schedule gates (time-bin-machine-modes machine))
      (let ((chance 1d0)
            (numbers (loop for (kind nil mode) in moves when (eq kind :read) collect (nth mode pattern))))
        (values (cl-photonic/time-bins::followed-photons
                 'followed-way moves places input share
                 (lambda (weights)
                   (let ((k (pop numbers)))
                     (setf chance (* chance (if (< k (length weights)) (aref weights k) 0)))
                     (min k (1- (length weights))))))
                chance)))))

(deftest streaming-is-the-exact-law
    (:suite time-bins :trials 100 :evidence (:max-failure-rate 1/33)
     :claim "For 1 to 3 photons, some in one mode, in machines of up to 3 rails and 8 modes with 1 or 2 loops, emptied or open, with and without loss, TIME-BIN-DISTRIBUTION, the sampler's law, is LOSSY-OUTPUT-DISTRIBUTION of the machine's matrix, within 1e-12")
  (with-factors ((rails (integers 1 3)) (loops (integers 1 2)) (photons (integers 1 3)) (lossy (one-of '(nil t))) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (bins (+ 2 (prng-below prng (- (floor 8 rails) 1))))
           (photons (if (and lossy (> loops 1)) (min photons 2) photons))
           (machine (random-machine prng bins rails loops :lossy lossy :longest (min 3 (1- bins))))
           (input (random-input prng (* bins rails) photons)))
      (expect (table-matches-p (lossy-output-distribution (time-bin-matrix machine) input) (table-of (time-bin-distribution machine input)) 1d-12)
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
     :claim "Samples of a photon source behind machines of 4 and 6 modes fit SOURCE-DISTRIBUTION through the machine's matrix by Pearson's test: for no extra photon and both kinds of it, with and without loss, on one rail and two, counted and clicking, with and without a rule on the fewest photons: 4000 samples a case, 9 cases, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let ((prng (make-prng seed)))
      (check-chi-squared
       (loop for (label rails lossy kind overlap fewest mean detection)
               in '((ideal 1 nil :distinguishable 1 0 0.8d0 :number-resolving)
                    (alike 1 nil :distinguishable 1 0 0.8d0 :number-resolving)
                    (extra 1 nil :distinguishable 0.6d0 0 0.9d0 :number-resolving)
                    (extra-alike 1 nil :identical 0.6d0 0 0.9d0 :number-resolving)
                    (lossy 1 t :distinguishable 0.7d0 0 1 :number-resolving)
                    (clicks 1 t :identical 0.5d0 0 1 :threshold)
                    (rare 1 t :distinguishable 0.7d0 3 0.3d0 :number-resolving)
                    (rare-clicks 1 nil :identical 0.7d0 2 0.05d0 :threshold)
                    (two-rails 2 t :distinguishable 0.7d0 0 1 :number-resolving))
             for bins = (if (= rails 1) 4 2)
             ;; a run that keeps 3 photons is drawn again until one does, so there the loss is no more than this
             for machine = (if (eq label 'rare)
                               (make-time-bin-machine bins (list (make-delay-loop 1 '(0.7 (1.9 0.4) 2.5) :trip-transmission 0.8)
                                                                 (make-delay-loop 2 '(0.6 1.2) :switch-transmission 0.9))
                                                      :transmission 0.6)
                               (random-machine prng bins rails 2 :lossy lossy :longest (if (= rails 1) 2 1)))
             for source = (make-photon-source (* bins rails) '(0 1 3) :mean-photons mean :g2 (if (eq label 'ideal) 0 0.2d0) :overlap overlap
                                                                      :extra-photon kind :fewest-photons fewest)
             collect (list label
                           (time-bin-samples machine source +chi-squared-samples+ :detection detection
                                                                                  :uniform (lambda () (prng-float prng)))
                           (source-distribution (time-bin-matrix machine) source :detection detection)))))))

(deftest the-sampler-goes-the-ways-of-its-law
    (:suite time-bins :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "Without loss, the sampler made to count each pattern of the exact distribution in turn does so with a product of weights that is the pattern's probability, within 1e-12")
  (with-factors ((photons (integers 1 3)) (loops (integers 1 2)) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (machine (random-machine prng 5 1 loops :ends '(:emptied) :longest 2))
           (input (random-input prng 5 photons)))
      (loop for (pattern . p) in (time-bin-distribution machine input)
            do (multiple-value-bind (counts chance) (followed-way machine input pattern)
                 (expect-equal pattern counts)
                 (expect (<= (abs (- p chance)) 1d-12) (format nil "~S ~S: ~S and ~S" machine pattern p chance)))))))

;;; ------------------------------------------------------------------
;;; Light described bin by bin

(defun random-bins (prng modes &key subtracted (most 0.35d0))
  "Descriptions of the light of MODES modes: squeezed and displaced by up to MOST,
with SUBTRACTED, some with a photon or two taken away; and the figures as four
lists."
  (loop repeat modes
        for r = (* most (- (* 2 (prng-float prng)) 1))
        for phase = (random-turn prng)
        for beta = (* most (prng-float prng) (cis (random-turn prng)))
        for k = (if subtracted (prng-below prng 3) 0)
        collect (list :squeezing r :phase phase :displacement beta :subtracted k) into light
        collect r into rs collect phase into phases collect beta into betas collect k into ks
        finally (return (values light rs phases betas ks))))

(deftest bins-of-squeezed-light
    (:suite time-bins :trials 20 :evidence (:max-failure-rate 1/6)
     :claim "Squeezed and displaced light in 3 modes of a machine on one rail has the photon-counting probabilities of the Gaussian layer for up to 3 photons: with a cut of 1e-14 and no loss each within 1e-10; and with a cut of 1e-4, with and without loss, a set of patterns gains or loses at most what BIN-LIGHT-ERROR-BOUND says")
  (with-factors ((lossy (one-of '(nil t))) (loops (integers 1 2)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (machine (random-machine prng 3 1 loops :lossy lossy :longest 1 :ends '(:emptied))))
      (multiple-value-bind (bins rs phases betas) (random-bins prng 3 :most 0.15d0)
        (let ((state (prepared-state rs phases betas (time-bin-matrix machine))))
          (dolist (cut (if lossy '(1d-4) '(1d-4 1d-14)))
            (multiple-value-bind (distribution bound) (time-bin-distribution machine (make-bin-light bins :cut cut))
              (let ((table (table-of distribution)) (gained 0d0) (lost 0d0))
                (dolist (pattern (output-patterns 3 3 :at-most t))
                  (let ((d (- (gethash pattern table 0d0) (gaussian-probability state pattern))))
                    (if (plusp d) (incf gained d) (decf lost d))
                    (when (= cut 1d-14) (expect (< (abs d) 1d-10) (format nil "~S ~S: ~S" machine pattern d)))))
                (expect (<= (max gained lost) (+ bound 1d-12)) (format nil "~S: ~S and ~S, bound ~S" machine gained lost bound))))))))))

(defun lowered-norm (r phase beta k)
  "The squared norm of a^K D(BETA) S(R, PHASE) |0>: the mean of a+^K a^K, by the
loop hafnian of the moments (docs/gaussian.md)."
  (if (zerop k)
      1d0
      (let* ((n (expt (sinh r) 2)) (m (* (cosh r) (sinh r) (cis phase)))
             (matrix (make-complex-matrix (* 2 k) (* 2 k))))
        (dotimes (i (* 2 k))
          (dotimes (j (* 2 k))
            (setf (aref matrix i j)
                  (coerce (cond ((= i j) (if (< i k) (conjugate beta) beta))
                                ((and (< i k) (< j k)) (conjugate m))
                                ((and (>= i k) (>= j k)) m)
                                (t n))
                          '(complex double-float)))))
        (realpart (loop-hafnian matrix)))))

(defun hafnian-probability (unitary rs phases betas ks pattern)
  "The probability of the counts PATTERN behind UNITARY for modes squeezed by RS
at PHASES, displaced by BETAS and with KS photons taken away, by one loop
hafnian: its rows are the photons counted and those taken away (docs/time-bins.md)."
  (let* ((modes (length rs))
         (a (mapcar (lambda (r phase) (* (tanh r) (cis phase))) rs phases))
         (b (mapcar (lambda (a beta) (- beta (* a (conjugate beta)))) a betas))
         ;; a row of amplitudes from the modes for each photon counted or taken away
         (rows (append (loop for n in pattern for i from 0
                             append (loop repeat n collect (loop for j below modes collect (aref unitary i j))))
                       (loop for k in ks for i from 0
                             append (loop repeat k collect (loop for j below modes collect (if (= i j) 1 0))))))
         (size (length rows)) (matrix (make-complex-matrix size size))
         ;; the probability of the vacuum
         (dark (reduce #'* (mapcar (lambda (r a beta)
                                     (/ (exp (- (realpart (* a (expt (conjugate beta) 2))) (expt (abs beta) 2))) (cosh r)))
                                   rs a betas))))
    (loop for x in rows for i from 0
          do (loop for y in rows for j from 0
                   do (setf (aref matrix i j)
                            (coerce (if (= i j)
                                        (loop for u in x for z in b sum (* u z))
                                        (loop for u in x for v in y for z in a sum (* u v z)))
                                    '(complex double-float)))))
    (/ (* dark (expt (abs (loop-hafnian matrix)) 2))
       (reduce #'* (mapcar #'factorial pattern))
       (reduce #'* (mapcar #'lowered-norm rs phases betas ks)))))

(deftest bins-with-photons-taken-away
    (:suite time-bins :trials 20 :evidence (:max-failure-rate 1/6)
     :claim "Light squeezed, displaced and with 0 to 2 photons taken away from each of 3 modes, through a machine without loss, has the probabilities that one loop hafnian gives, for up to 3 photons, each within 1e-9 at a cut of 1e-14")
  (with-factors ((loops (integers 1 2)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (machine (random-machine prng 3 1 loops :longest 1 :ends '(:emptied)))
           (u (time-bin-matrix machine)))
      (multiple-value-bind (bins rs phases betas ks) (random-bins prng 3 :subtracted t :most 0.15d0)
        (let ((table (table-of (time-bin-distribution machine (make-bin-light bins :cut 1d-14)))))
          (dolist (pattern (output-patterns 3 3 :at-most t))
            (let ((p (gethash pattern table 0d0)) (q (hafnian-probability u rs phases betas ks pattern)))
              (expect (<= (abs (- p q)) 1d-9) (format nil "~S ~S: ~S and ~S" bins pattern p q)))))))))

(deftest a-weak-mirror-takes-a-photon-away
    (:suite time-bins :claim "Squeezed light whose two bins each lose one photon to a mirror that reflects R of it, as the Gaussian layer has it, comes near the light with a photon taken away as R falls: the largest difference between the two distributions behind a loop falls about in proportion, and is below 0.001 at R = 0.001")
  (let* ((machine (make-time-bin-machine 2 (list (make-delay-loop 1 '((0.7d0 0.3d0))))))
         (light (make-bin-light '((:squeezing 0.4 :subtracted 1) (:squeezing 0.3 :phase 1 :subtracted 1))))
         (table (table-of (time-bin-distribution machine light)))
         (patterns (output-patterns 2 4 :at-most t)))
    (flet ((largest-difference (r)
             ;; modes 0 and 1 are the bins, 2 and 3 what the mirrors reflect
             (let* ((mirror (beam-splitter r))
                    (mirrors (matrix* (embed-unitary mirror '(0 2) 4) (embed-unitary mirror '(1 3) 4)))
                    (state (apply-network (squeezed-vacuum '(0.4 0.3 0 0) :phases '(0 1 0 0))
                                          (matrix* (embed-unitary (time-bin-matrix machine) '(0 1) 4) mirrors)))
                    (heralded (mapcar (lambda (p) (gaussian-probability state (append p '(1 1)))) patterns))
                    (all (loop for p in (output-patterns 2 12 :at-most t) sum (gaussian-probability state (append p '(1 1))))))
               (loop for p in patterns for q in heralded
                     maximize (abs (- (/ q all) (gethash p table 0d0)))))))
      (let ((far (largest-difference 1/10)) (near (largest-difference 1/100)) (nearest (largest-difference 1/1000)))
        (expect (< 5 (/ far near) 20) (format nil "~S to ~S" far near))
        (expect (< 5 (/ near nearest) 20) (format nil "~S to ~S" near nearest))
        (expect (< nearest 1d-3) (format nil "~S" nearest))))))

;;; ------------------------------------------------------------------
;;; Settings

(defun row-machine (bins lengths settings &rest options)
  "A machine of BINS whose loops, of LENGTHS, have the SETTINGS, a list for each."
  (apply #'make-time-bin-machine bins (mapcar #'make-delay-loop lengths settings) options))

(defun random-row (prng bins lengths &key special)
  "The network of a row of loops of LENGTHS with random settings; with SPECIAL, one
in three each of open, shut and balanced switches without a phase."
  (time-bin-matrix
   (row-machine bins lengths
                (loop for length in lengths
                      collect (loop repeat (- bins length)
                                    collect (if special
                                                (* 1/4 (coerce pi 'double-float) (prng-below prng 3))
                                                (list (random-turn prng) (random-turn prng))))))))

(defun distance-by-output (made target)
  "The Frobenius distance of MADE from TARGET with the best phase on each row, over
TARGET's norm: from the overlaps of the rows alone."
  (let ((n (array-dimension target 0)) (sum 0d0))
    (dotimes (i n (sqrt (/ (max 0d0 sum) n)))
      (incf sum (- (loop for j below n sum (+ (expt (abs (aref made i j)) 2) (expt (abs (aref target i j)) 2)))
                   (* 2 (abs (loop for j below n sum (* (conjugate (aref target i j)) (aref made i j))))))))))

(deftest settings-are-found-when-lengths-divide
    (:suite time-bins :trials 100 :evidence (:max-failure-rate 1/33)
     :claim "For rows of 1 to 4 loops whose lengths each divide the next, or each the one before, and 5 to 12 bins, TIME-BIN-SETTINGS finds settings for every network such loops make, random ones and ones with switches open, shut or balanced: the machine set to them is within 1e-12 of it, the distance reported is that distance within 1e-7, and the exact method alone comes within 1e-8")
  (with-factors ((lengths (one-of '((1) (3) (1 1) (1 2) (2 4) (1 2 4) (1 3 3) (1 1 1 1) (1 1 2 4)))) (backwards (one-of '(nil t)))
                 (bins (integers 5 12)) (special (one-of '(nil t))) (seed (seeds)))
    (let* ((lengths (if backwards (reverse lengths) lengths))
           (target (random-row (make-prng seed) bins lengths :special special)))
      (multiple-value-bind (settings distance) (time-bin-settings target lengths :starts 0)
        (let ((made (time-bin-matrix (row-machine bins lengths settings))))
          (expect (< distance 1d-12) (format nil "~S, ~D bins: ~S" lengths bins distance))
          ;; refining would hide a fault of the exact method
          (let* ((angles (cl-photonic/time-bins::exact-angles target lengths))
                 (raw (cl-photonic/time-bins::network-distance
                       (cl-photonic/time-bins::switched (cl-photonic/time-bins::switches-of lengths bins) angles bins) target)))
            (expect (< raw 1d-8) (format nil "~S, ~D bins, not refined: ~S" lengths bins raw)))
          ;; the check by overlaps loses half the digits
          (expect (< (abs (- distance (distance-by-output made target))) 1d-7)
                  (format nil "~S, ~D bins: ~S and ~S" lengths bins distance (distance-by-output made target))))))))

(deftest settings-are-searched-for-otherwise
    (:suite time-bins :trials 12 :evidence (:max-failure-rate 1/3)
     :claim "For rows of lengths that don't divide, 2 and 3, 3 and 2, and 1, 3 and 2, on 6 or 7 bins, the search finds settings within 1e-9 of the network of random settings from its 10 starts")
  (with-factors ((lengths (one-of '((2 3) (3 2) (1 3 2)))) (bins (integers 6 7)) (seed (seeds)))
    (let ((distance (nth-value 1 (time-bin-settings (random-row (make-prng seed) bins lengths) lengths))))
      (expect (< distance 1d-9) (format nil "~S, ~D bins: ~S" lengths bins distance)))))

(deftest settings-of-nearly-nothing
    (:suite time-bins :trials 20 :evidence (:max-failure-rate 1/6)
     :claim "For switches that send only a 1e-3 to a 1e-8 of a random amplitude round, whose networks are nearly the identity, settings are found within 1e-12 on rows of loops 1 and 2, and on 5 loops of length 1")
  (with-factors ((lengths (one-of '((1 2) (2 1) (1 1 1 1 1)))) (size (one-of '(1d-3 1d-4 1d-5 1d-6 1d-8))) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (target (time-bin-matrix
                    (row-machine 6 lengths (loop for l in lengths
                                                 collect (loop repeat (- 6 l) collect (list (* size (random-turn prng)) (random-turn prng))))))))
      (let ((distance (nth-value 1 (time-bin-settings target lengths :starts 0))))
        (expect (< distance 1d-12) (format nil "~S" distance))))))

(deftest settings-of-exact-zeros
    (:suite time-bins :claim "Where a row or an entry of a network is exactly 0, as in permutations, nothing is divided by it: a loop of length 1 makes the network that shifts 4 bins by one, and the identity, exactly but for signs; and one that takes no loop's shape is left at a distance above 1, without an error")
  (let ((shift (permutation-matrix '(3 0 1 2))) (swap (permutation-matrix '(2 3 0 1))))
    (dolist (u (list shift (identity-matrix 4)))
      (multiple-value-bind (settings distance) (time-bin-settings u '(1) :starts 0)
        (expect (< (min distance (nth-value 1 (time-bin-settings u '(1 1 1) :starts 0))) 1d-15) (format nil "~S" settings))))
    (expect (> (nth-value 1 (time-bin-settings swap '(1) :starts 1)) 1))
    (expect-equal 6 (length (cl-photonic/time-bins::one-loop-angles swap 1)))
    (expect (close-p (identity-matrix 4)
                     (make-complex-matrix 4 4 :initial-contents
                                          (loop for i below 4
                                                collect (loop for j below 4
                                                              collect (if (= i j) (svref (cl-photonic/time-bins::closest-phases shift swap) i) 0))))
                     0))))

(deftest what-loops-can-make
    (:suite time-bins :trials 10 :evidence (:max-failure-rate 1/3)
     :claim "Loops of length 1, one fewer than the bins or more, make every one of 5 Haar-random networks of 5 bins within 1e-12, while loops of 1 and 2 are left at a distance above 0.05 from such a network of 6 bins, for which the exact method finds no room, and the search gives the same settings each time")
  (with-factors ((seed (seeds)))
    (let ((u (haar seed 5)) (v (haar seed 6)))
      (expect (< (nth-value 1 (time-bin-settings u '(1 1 1 1) :starts 0)) 1d-12))
      (expect (< (nth-value 1 (time-bin-settings u '(1 1 1 1 1) :starts 0)) 1d-12))
      (multiple-value-bind (settings distance) (time-bin-settings v '(1 2) :starts 1)
        (expect (> distance 0.05d0) (format nil "~S" distance))
        (expect (null (cl-photonic/time-bins::exact-angles v '(1 2))))
        (expect (null (cl-photonic/time-bins::exact-angles v '(2 1))))
        (expect-equal settings (time-bin-settings v '(1 2) :starts 1))))))

(deftest settings-of-forty-eight-bins
    (:suite time-bins :claim "The settings of loops 1 and 2 for a network of 48 bins that they make are found within 1e-13, and refining takes settings that are off by up to 0.01 to within 1e-13 of a network of 12 bins")
  (expect (< (nth-value 1 (time-bin-settings (random-row (make-prng 48) 48 '(1 2)) '(1 2) :starts 0)) 1d-13))
  (let* ((prng (make-prng 12)) (switches (cl-photonic/time-bins::switches-of '(1 2) 12))
         (angles (coerce (loop repeat (* 2 (length switches)) collect (random-turn prng)) '(simple-array double-float (*))))
         (target (cl-photonic/time-bins::switched switches angles 12))
         (off (map '(simple-array double-float (*)) (lambda (x) (+ x (* 0.02d0 (- (prng-float prng) 0.5d0)))) angles)))
    (flet ((distance (angles) (cl-photonic/time-bins::network-distance (cl-photonic/time-bins::switched switches angles 12) target)))
      (expect (> (distance off) 1d-3))
      (expect (< (distance (cl-photonic/time-bins::refined-angles switches off target 20)) 1d-13)))))

(deftest a-programmed-machine
    (:suite time-bins :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "PROGRAM-TIME-BINS sets a machine whose loops turn the light on their trips to a network that such loops make: without loss the distribution of three photons is the network's within 1e-10, the machine keeps its loss and phases, and TIME-BIN-MACHINE-AT its phases gives the same matrix")
  (with-factors ((lengths (one-of '((1) (1 2) (2 1)))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (bins 5) (target (random-row prng bins lengths)) (x (random-turn prng))
           (loops (lambda (share)
                    (loop for l in lengths for k from 1
                          collect (make-delay-loop l (make-list (- bins l) :initial-element 1) :phase (* k x)
                                                                                                :trip-transmission share))))
           (input (random-input prng bins 3)))
      (multiple-value-bind (machine distance) (program-time-bins (make-time-bin-machine bins (funcall loops 1) :name "a") target)
        (expect (< distance 1d-12))
        (expect (close-distributions-p (output-distribution target input)
                                       (output-distribution (time-bin-matrix machine) input) 1d-10))
        (expect-equal "a" (time-bin-machine-name machine))
        (expect (same-entries-p (time-bin-matrix machine)
                                (time-bin-matrix (time-bin-machine-at machine (time-bin-machine-phases machine))))))
      (let ((lossy (program-time-bins (make-time-bin-machine bins (funcall loops 0.5d0) :transmission 0.9d0) target)))
        (expect-equal (list 0.9d0 (mapcar (constantly 0.5d0) lengths))
                      (list (time-bin-machine-transmission lossy)
                            (mapcar #'delay-loop-trip-transmission (time-bin-machine-stages lossy))))))))

;;; ------------------------------------------------------------------
;;; Known answers, arguments that aren't fit, and the exports

(deftest time-bins-known
    (:suite time-bins :claim "One loop of length 1 on 3 bins has the matrix worked out by hand; its parts are read back as they were set; and a photon in bin 0 of 3 with balanced switches leaves at the start with chance 1/2, then 1/4 and 1/4")
  (let* ((quarter (/ (coerce pi 'double-float) 4))
         (loop (make-delay-loop 1 '(0.3d0 (0.5d0 0.7d0)) :switch-transmission 1/2 :trip-transmission 1/4 :phase 2))
         (machine (make-time-bin-machine 3 (list loop) :name "m" :transmission 1/2 :sources '((:a 1)))))
    (expect-equal '(1 ((0.3d0 0d0) (0.5d0 0.7d0)) 0 :emptied 0.5d0 0.25d0 2d0)
                  (list (delay-loop-length loop) (delay-loop-settings loop) (delay-loop-rail loop) (delay-loop-ends loop)
                        (delay-loop-switch-transmission loop) (delay-loop-trip-transmission loop) (delay-loop-phase loop)))
    (expect-equal (list "m" 3 1 3 (list loop) 0.5d0 '((:a 1)))
                  (list (time-bin-machine-name machine) (time-bin-machine-bins machine) (time-bin-machine-rails machine)
                        (time-bin-machine-modes machine) (time-bin-machine-stages machine)
                        (time-bin-machine-transmission machine) (time-bin-machine-sources machine)))
    (expect-equal '(0.3d0 0d0 0.5d0 0.7d0) (coerce (time-bin-machine-phases machine) 'list))
    ;; photon 0 leaves at the first switch, by cos, or stays, by sin, and so on
    (let* ((c (cos 0.3d0)) (s (sin 0.3d0)) (d (cos 0.5d0)) (e (* (cis 0.7d0) (sin 0.5d0))) (z (make-complex-matrix 3 3)))
      (setf (aref z 0 0) (coerce c '(complex double-float)) (aref z 0 1) (coerce (- s) '(complex double-float))
            (aref z 1 0) (coerce (* d s) '(complex double-float)) (aref z 1 1) (coerce (* d c) '(complex double-float))
            (aref z 1 2) (- (conjugate e))
            (aref z 2 0) (* e s) (aref z 2 1) (* e c) (aref z 2 2) (coerce d '(complex double-float)))
      (expect (close-p z (time-bin-matrix (make-time-bin-machine 3 (list (make-delay-loop 1 '(0.3d0 (0.5d0 0.7d0)))))) 1d-15)))
    (expect-equal '(((1 0 0) 1/2) ((0 1 0) 1/4) ((0 0 1) 1/4))
                  (loop for (pattern . p)
                          in (time-bin-distribution (make-time-bin-machine 3 (list (make-delay-loop 1 (list quarter quarter)))) '(1 0 0))
                        collect (list pattern (rationalize (/ (round (* p 1d12)) 1000000000000)))))
    (expect-equal '(((0 0 0) . 1d0)) (time-bin-distribution machine '(0 0 0)))
    (expect-equal '() (time-bin-samples machine '(1 0 0) 0))
    ;; a share too small to matter is none, and one rail has networks too, which are phases
    (expect-equal 0d0 (delay-loop-trip-transmission (make-delay-loop 1 '(0) :trip-transmission 1d-40)))
    (expect-equal '(((1 0 0) . 1d0))
                  (time-bin-distribution (make-time-bin-machine 3 (list (make-rail-network (make-complex-matrix 1 1 :initial-element #C(0 1))))) '(1 0 0)))))

(deftest time-bins-print
    (:suite time-bins :claim "A loop, a network across rails, a machine and light described bin by bin print their shapes")
  (flet ((text (object) (with-plain-printing (princ-to-string object))))
    (let ((loop (make-delay-loop 2 '(0 0) :rail 1)) (rails (make-rail-network (identity-matrix 2))))
      (expect (contains (text loop) "length 2, rail 1, 2 settings, emptied"))
      (expect (contains (text rails) "2 rails, the same network at every bin"))
      (expect (contains (text (make-rail-network (list (identity-matrix 1) (identity-matrix 1)))) "1 rail, a network for each of 2 bins"))
      (expect (contains (text (make-time-bin-machine 4 (list loop rails) :rails 2 :name "a")) "\"a\", 4 bins, 2 rails, 2 stages"))
      (expect (contains (text (make-bin-light '(0 3))) "2 modes, at most 3 photons in one")))))

(deftest orca-machines-known
    (:suite time-bins :claim "The machines of ORCA's published shapes: PT-1 has 8 bins, two loops of length 1 and 14 switches, PT-2 up to 48 bins, loops of 1 and 2 and a transmission of 0.3, called published at 16 bins alone; each figure in SOURCES says whether it is published, derived or assumed; and both run")
  (flet ((lengths (machine) (mapcar #'delay-loop-length (time-bin-machine-stages machine)))
         (switches (machine) (/ (length (time-bin-machine-phases machine)) 2))
         (status (machine key) (third (assoc key (time-bin-machine-sources machine)))))
    (let ((one (orca-pt-1-machine)) (two (orca-pt-2-machine)) (short (orca-pt-2-machine :bins 16)))
      (expect-equal '("ORCA PT-1" 8 (1 1) 14 1d0) (list (time-bin-machine-name one) (time-bin-machine-bins one) (lengths one)
                                                         (switches one) (time-bin-machine-transmission one)))
      (expect-equal '("ORCA PT-2" 48 (1 2) 93 0.3d0) (list (time-bin-machine-name two) (time-bin-machine-bins two) (lengths two)
                                                            (switches two) (time-bin-machine-transmission two)))
      (dolist (machine (list one two short))
        (dolist (entry (time-bin-machine-sources machine))
          (expect (and (keywordp (first entry)) (member (third entry) '(:published :derived :assumption)) (stringp (fourth entry)))
                  (format nil "~S" entry))))
      (expect-equal '(:assumption :assumption :published :assumption)
                    (mapcar (lambda (machine) (status machine :transmission)) (list one two short (orca-pt-2-machine :bins 16 :transmission 1))))
      (expect-equal '(:published :assumption) (list (status two :bins) (status short :bins)))
      (expect-equal '((0 1 0 1 0 1 0 1)) (time-bin-samples one '(0 1 0 1 0 1 0 1) 1))
      (expect-equal '(48) (mapcar #'length (time-bin-samples two (make-list 48 :initial-element 1) 1))))
    (dolist (bad '(2 49 1.5 nil)) (expect-argument-error (bins orca-pt-2-machine) (orca-pt-2-machine :bins bad)))
    (expect-argument-error (transmission orca-pt-2-machine) (orca-pt-2-machine :transmission 2))
    (expect-argument-error (transmission orca-pt-1-machine) (orca-pt-1-machine :transmission -1))))

(deftest time-bins-errors-known
    (:suite time-bins :claim "Each argument that can't be meant signals ARGUMENT-ERROR with the operator and the argument's name, and a network that isn't unitary NOT-UNITARY")
  (let* ((one (make-delay-loop 1 '(0 0))) (machine (make-time-bin-machine 3 (list one))) (light (make-bin-light '(1 0 0)))
         (i3 (identity-matrix 3)))
    (macrolet ((bad (name operator &rest forms)
                 `(progn ,@(loop for form in forms collect `(expect-argument-error (,name ,operator) ,form)))))
      (bad length make-delay-loop (make-delay-loop 0 '(0)))
      (bad settings make-delay-loop (make-delay-loop 1 0) (make-delay-loop 1 '(1001)) (make-delay-loop 1 '((0 0 0))) (make-delay-loop 1 '(#C(0 1))))
      (bad rail make-delay-loop (make-delay-loop 1 '(0) :rail -1))
      (bad ends make-delay-loop (make-delay-loop 1 '(0) :ends :shut))
      (bad switch-transmission make-delay-loop (make-delay-loop 1 '(0) :switch-transmission 2))
      (bad trip-transmission make-delay-loop (make-delay-loop 1 '(0) :trip-transmission -1))
      (bad phase make-delay-loop (make-delay-loop 1 '(0) :phase :pi))
      (bad network make-rail-network (make-rail-network '()) (make-rail-network 1))
      (bad transmission make-rail-network (make-rail-network i3 :transmission 2) (make-rail-network i3 :transmission '(1 1)))
      (bad bins make-time-bin-machine (make-time-bin-machine 0 '()))
      (bad rails make-time-bin-machine (make-time-bin-machine 3 '() :rails 65))
      (bad name make-time-bin-machine (make-time-bin-machine 3 '() :name :a))
      (bad sources make-time-bin-machine (make-time-bin-machine 3 '() :sources 1))
      (bad transmission make-time-bin-machine (make-time-bin-machine 3 '() :transmission 2))
      ;; a rail there isn't, no room for the loop, too few settings, too many, a network of other rails or bins
      (bad stages make-time-bin-machine
           (make-time-bin-machine 3 1) (make-time-bin-machine 3 '(1))
           (make-time-bin-machine 3 (list (make-delay-loop 1 '(0 0) :rail 1)))
           (make-time-bin-machine 3 (list (make-delay-loop 3 '())))
           (make-time-bin-machine 3 (list (make-delay-loop 1 '(0))))
           (make-time-bin-machine 3 (list (make-delay-loop 1 '(0 0) :ends :open)))
           (make-time-bin-machine 3 (list (make-rail-network i3)))
           (make-time-bin-machine 3 (list (make-rail-network (list (identity-matrix 1) (identity-matrix 1))))))
      (bad machine time-bin-matrix (time-bin-matrix one))
      (bad unitary time-bin-settings (time-bin-settings (make-complex-matrix 2 3) '(1)) (time-bin-settings (identity-matrix 1) '(1)))
      (bad lengths time-bin-settings (time-bin-settings i3 '()) (time-bin-settings i3 '(3)) (time-bin-settings i3 1))
      (bad iterations time-bin-settings (time-bin-settings i3 '(1) :iterations -1))
      (bad starts time-bin-settings (time-bin-settings i3 '(1) :starts 1/2))
      (bad phases time-bin-machine-at (time-bin-machine-at machine '(0 0 0)))
      (bad machine program-time-bins (program-time-bins (make-time-bin-machine 3 '()) i3)
           (program-time-bins (make-time-bin-machine 3 (list (make-delay-loop 1 '(0 0)) (make-rail-network (identity-matrix 1)))) i3)
           (program-time-bins (make-time-bin-machine 3 (list (make-delay-loop 1 '(0 0 0) :ends :open))) i3))
      (bad unitary program-time-bins (program-time-bins machine (identity-matrix 2)))
      (bad descriptions make-bin-light
           (make-bin-light '()) (make-bin-light '(-1)) (make-bin-light '((:squeezing 3))) (make-bin-light '((:displacement #C(4 4))))
           (make-bin-light '((:subtracted 21))) (make-bin-light '((:amplitudes (0 0)))) (make-bin-light '((:amplitudes (1) :phase 1)))
           (make-bin-light '((:light 1))) (make-bin-light '((:squeezing 0.1 :phase))) (make-bin-light '((:subtracted 1))))
      (bad cut make-bin-light (make-bin-light '(1) :cut 1/2))
      (bad light bin-light-modes (bin-light-modes '(1)))
      (bad input time-bin-samples (time-bin-samples machine '(1 -1 0) 1) (time-bin-samples machine (vacuum-state 3) 1))
      (bad input time-bin-distribution (time-bin-distribution machine (make-photon-source 3 '(0))))
      (bad count time-bin-samples (time-bin-samples machine light -1))
      (bad detection time-bin-samples (time-bin-samples machine light 1 :detection :clicks))
      (bad detection time-bin-distribution (time-bin-distribution machine light :detection :clicks)))
    (dolist (input (list '(1 0) (make-bin-light '(1)) (make-photon-source 2 '(0))))
      (expect-signals dimension-mismatch (time-bin-samples machine input 1)))
    (expect-signals dimension-mismatch (time-bin-distribution machine '(1 0)))
    (expect-signals photon-limit-exceeded (time-bin-samples machine (list 0 (expt 10 400) 0) 1))
    (let ((double (make-complex-matrix 3 3 :initial-element 1)))
      (expect-signals not-unitary (time-bin-settings double '(1)))
      (expect-signals not-unitary (program-time-bins machine double))
      (expect-signals not-unitary (make-rail-network double)))))

(deftest time-bins-strict-float-traps
    (:suite time-bins :claim "With underflow, overflow, invalid and divide-by-zero trapped, machines whose shares go down to 1e-30 and 0 and whose angles go from 1e-300 to 1000, on one rail and two, give their matrix, a distribution and samples of photons, sources and light described bin by bin; settings are found for permutations and for entries of 1e-110; and 500 photons lose their share by one switch")
  (let* ((prng (make-prng 4)) (uniform (lambda () (prng-float prng)))
         (angles (vector 0 1000 -1000 1d-300 (/ (coerce pi 'double-float) 2) 1d-160 1/2 1d-8 1d-30))
         (lights '((:squeezing 1d-25 :displacement 1d-3) (:squeezing 0.3 :subtracted 2) (:amplitudes (1 1d-200 1d-20)) 1)))
    (flet ((machine (share ends rails)
             (flet ((settings (count)
                      (loop repeat count collect (list (svref angles (prng-below prng 9)) (svref angles (prng-below prng 9))))))
               (make-time-bin-machine
                5 (append (if (= rails 2) (list (make-rail-network (haar 3 2) :transmission (list share 1))) '())
                          (loop for l in '(1 2)
                                collect (make-delay-loop l (settings (if (eq ends :open) 5 (- 5 l)))
                                                         :ends ends :phase 1d-300 :switch-transmission share :trip-transmission share)))
                :transmission share :rails rails))))
      (with-strict-float-traps
        (dolist (share '(1 0 1d-30 1d-12 1/2))
          (dolist (ends '(:emptied :open))
            (dolist (rails '(1 2))
              (let* ((machine (machine share ends rails)) (modes (* 5 rails)))
                (flet ((sampled (input) (expect-equal 5 (length (time-bin-samples machine input 5 :uniform uniform)))))
                  (time-bin-matrix machine)
                  (expect (close-p-real (loop for (nil . p) in (time-bin-distribution machine (loop for i below modes collect (if (< i 2) 2 0))) sum p)
                                        1 1d-12))
                  (sampled (loop for i below modes collect (if (< i 3) 12 0)))
                  (sampled (make-photon-source modes '(0 1 3) :mean-photons 1/2 :g2 1/10 :overlap 1d-20))
                  (sampled (make-bin-light (loop for i below modes collect (nth (mod i 4) lights)))))))))
        (dolist (light '((:squeezing 1d-300) (:displacement 1d-200) (:displacement #C(1d-59 1) :squeezing 1 :phase 1d-59)
                         (:squeezing 2 :displacement 5 :phase 1000 :subtracted 20) (:amplitudes (1d-140 1000)) (:amplitudes (1000 #C(1d-160 1d-200)))))
          (expect-equal 1 (bin-light-modes (make-bin-light (list light) :cut 0))))
        (dolist (u (list (permutation-matrix '(1 2 3 4 5 0)) (haar 4 6)
                         (time-bin-matrix (make-time-bin-machine 6 (list (make-delay-loop 1 '(1d-160 1d-200 1d-100 1d-8 1d-30))
                                                                         (make-delay-loop 2 '(1d-170 1.5 1d-9 0)))))
                         (let ((u (identity-matrix 6))) (setf (aref u 0 1) #C(1d-110 1d-130)) u)))
          (time-bin-settings u '(1 2) :starts 1 :iterations 20)
          (time-bin-settings u '(2 3) :starts 1 :iterations 5)
          (expect (< (nth-value 1 (time-bin-settings u '(1 1 1 1 1))) 1d-12)))
        ;; binomial weights whose powers would underflow
        (dolist (share '(0.5d0 0.3d0 1d-3))
          (expect (close-p-real (loop for lost from 0 to 1500 sum (cl-photonic/time-bins::lost-share 1500 lost share)) 1 1d-9)
                  (format nil "1500 photons, ~S" share)))
        (expect-equal 2 (length (time-bin-samples (make-time-bin-machine 2 (list (make-delay-loop 1 '(0.7) :trip-transmission 0.3)))
                                                  '(300 200) 2 :uniform uniform)))))))

(defun time-bins-hostile-calls (x)
  "One call of each time-bins operator with X in a place that wants something else."
  (let* ((one (make-delay-loop 1 '(0.1d0 0.2d0))) (machine (make-time-bin-machine 3 (list one))) (i3 (identity-matrix 3)))
    (list (lambda () (make-delay-loop x '(0))) (lambda () (make-delay-loop 1 x)) (lambda () (make-delay-loop 1 (list x)))
          (lambda () (make-delay-loop 1 (list (list 0 x)))) (lambda () (make-delay-loop 1 '(0) :rail x))
          (lambda () (make-delay-loop 1 '(0) :ends x)) (lambda () (make-delay-loop 1 '(0) :phase x))
          (lambda () (make-delay-loop 1 '(0) :switch-transmission x)) (lambda () (make-delay-loop 1 '(0) :trip-transmission x))
          (lambda () (make-rail-network x)) (lambda () (make-rail-network (list x)))
          (lambda () (make-rail-network i3 :transmission x)) (lambda () (make-rail-network i3 :transmission (list 1 x 1)))
          (lambda () (make-time-bin-machine x '())) (lambda () (make-time-bin-machine 3 x))
          (lambda () (make-time-bin-machine 3 (list x))) (lambda () (make-time-bin-machine 3 '() :rails x))
          (lambda () (make-time-bin-machine 3 '() :name x)) (lambda () (make-time-bin-machine 3 '() :transmission x))
          (lambda () (make-time-bin-machine 3 '() :sources x))
          (lambda () (time-bin-matrix x)) (lambda () (time-bin-machine-modes x)) (lambda () (time-bin-machine-phases x))
          (lambda () (time-bin-settings x '(1))) (lambda () (time-bin-settings i3 x)) (lambda () (time-bin-settings i3 (list 1 x)))
          (lambda () (time-bin-settings i3 '(1) :iterations x)) (lambda () (time-bin-settings i3 '(1) :starts x))
          (lambda () (time-bin-machine-at x '(0 0 0 0))) (lambda () (time-bin-machine-at machine x))
          (lambda () (time-bin-machine-at machine (list 0 0 0 x)))
          (lambda () (program-time-bins x i3)) (lambda () (program-time-bins machine x))
          (lambda () (program-time-bins machine i3 :iterations x)) (lambda () (program-time-bins machine i3 :starts x))
          (lambda () (make-bin-light x)) (lambda () (make-bin-light (list x))) (lambda () (make-bin-light '(1) :cut x))
          (lambda () (make-bin-light (list (list :squeezing x)))) (lambda () (make-bin-light (list (list :squeezing 0.1 :phase x))))
          (lambda () (make-bin-light (list (list :displacement x)))) (lambda () (make-bin-light (list (list :squeezing 0.1 :subtracted x))))
          (lambda () (make-bin-light (list (list :amplitudes x)))) (lambda () (make-bin-light (list (list :amplitudes (list 1 x)))))
          (lambda () (make-bin-light (list (list x 1)))) (lambda () (bin-light-modes x))
          (lambda () (time-bin-samples x '(1 0 0) 1)) (lambda () (time-bin-samples machine x 1))
          (lambda () (time-bin-samples machine (list 1 0 x) 1)) (lambda () (time-bin-samples machine '(1 0 0) x))
          (lambda () (time-bin-samples machine '(1 0 0) 1 :detection x))
          (lambda () (time-bin-samples machine '(1 0 0) 1 :random-state x))
          (lambda () (time-bin-samples machine '(1 0 0) 1 :uniform (constantly x)))
          (lambda () (let ((*amplitude-limit* x)) (time-bin-samples machine '(1 0 0) 1)))
          (lambda () (time-bin-distribution x '(1 0 0))) (lambda () (time-bin-distribution machine x))
          (lambda () (time-bin-distribution machine '(1 0 0) :detection x))
          (lambda () (orca-pt-1-machine :transmission x))
          (lambda () (orca-pt-2-machine :bins x)) (lambda () (orca-pt-2-machine :transmission x)))))

(deftest time-bins-hostile-arguments
    (:suite time-bins :claim "Every operator of the time-bins layer, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error; and none of them accepts a real beyond double-float range")
  (dolist (x (hostile-values))
    (loop for call in (time-bins-hostile-calls x)
          for i from 0
          do (expect-equal :fine
                           (handler-case (progn (funcall call) :fine)
                             (photonic-error () :fine)
                             (error (c) (list :other-error (type-of c))))
                           :description (let ((*print-circle* t)) (format nil "call ~D with ~S" i x)))))
  (expect-range-error (phase make-delay-loop) (x) (make-delay-loop 1 '(0) :phase x))
  (expect-range-error (settings make-delay-loop) (x) (make-delay-loop 1 (list x)))
  (expect-range-error (descriptions make-bin-light) (x) (make-bin-light (list (list :displacement x))))
  (expect-range-error (descriptions make-bin-light) (x) (make-bin-light (list (list :amplitudes (list 1 x))))))

(deftest every-time-bins-export-is-covered
    (:suite time-bins :claim "Every symbol the time-bins package exports is one this suite tests, with a docstring, and the layer imports only the symbols of the layers below that it needs")
  (let ((types '(delay-loop rail-network time-bin-machine bin-light))
        ;; DEFSTRUCT made these; ECL and CLISP keep no docstring set on them,
        ;; and CMUCL none on a structure type, so those checks run elsewhere.
        (struct-made '(delay-loop-p delay-loop-length delay-loop-settings delay-loop-rail delay-loop-ends
                       delay-loop-switch-transmission delay-loop-trip-transmission delay-loop-phase
                       rail-network-p rail-network-networks rail-network-transmission
                       time-bin-machine-p time-bin-machine-name time-bin-machine-bins time-bin-machine-rails
                       time-bin-machine-stages time-bin-machine-transmission time-bin-machine-sources
                       bin-light-p bin-light-descriptions bin-light-amplitudes bin-light-cut bin-light-error-bound))
        (functions '(make-delay-loop make-rail-network make-time-bin-machine time-bin-machine-modes time-bin-matrix
                     time-bin-settings time-bin-machine-phases time-bin-machine-at program-time-bins make-bin-light
                     bin-light-modes time-bin-samples time-bin-distribution orca-pt-1-machine orca-pt-2-machine)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/time-bins))) #'string<)
                  (sort (mapcar #'symbol-name (append types struct-made functions '(*amplitude-limit*))) #'string<))
    (dolist (s (append struct-made functions)) (expect (fboundp s) (format nil "~S is a function" s)))
    (dolist (s functions) (expect (stringp (documentation s 'function)) (format nil "~S has a docstring" s)))
    #-(or ecl clisp)
    (dolist (s struct-made) (expect (stringp (documentation s 'function)) (format nil "~S has a docstring" s)))
    #-cmucl
    (dolist (s types) (expect (stringp (documentation s 'structure)) (format nil "~S has a docstring" s)))
    (expect (stringp (documentation '*amplitude-limit* 'variable))))
  (expect-equal '("*UNITARITY-TOLERANCE*" "ADJOINT" "CELL-MATRIX" "CHECK-KEPT" "CLEMENTS-DECOMPOSITION"
                  "COMPLEX-MATRIX-P" "COPY-MATRIX" "DETECT-DISTRIBUTION" "DETECT-PATTERN" "DETECTION-TYPES"
                  "DRAW-INDEX" "ENSURE-UNITARY" "FOCK-STATE-P" "IDENTITY-MATRIX" "JOINED" "MAKE-COMPLEX-MATRIX"
                  "MAKE-PARTS" "MAKE-RANDOM-STREAM" "MATRIX*" "MESH-CELL-MODE" "MESH-CELL-PHI" "MESH-CELL-THETA"
                  "MESH-CELLS" "MESH-PHASES" "NORMAL-EQUATIONS" "PARTS" "PHOTON-SOURCE-FEWEST-PHOTONS"
                  "PHOTON-SOURCE-G2" "PHOTON-SOURCE-INPUTS" "PHOTON-SOURCE-MODES" "PHOTON-SOURCE-OVERLAP"
                  "PHOTON-SOURCE-P" "RUN-DRAWER" "SAMPLE-SOURCES" "SOLVE-REAL" "STREAM-UNIFORM"
                  "UNITARITY-DEVIATION")
                (sort (loop for s being the present-symbols of '#:cl-photonic/time-bins
                            when (member (symbol-package s) (remove (find-package '#:cl-photonic/time-bins) +layer-packages+))
                              collect (symbol-name s))
                      #'string<)))
