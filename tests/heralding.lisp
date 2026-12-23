;;;; tests/heralding.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the heralding layer (ROADMAP.md, 0.7.0).  Two references share no
;;; formula with the layer: a sum over every number of pairs in every Schmidt
;;; mode, each photon then seen or lost on its own; and the Gaussian layer,
;;; which holds the pairs as two-mode squeezed light and knows nothing of
;;; pairs.  Multiplexing is checked against a sum over every pattern of heralds.
;;;
;;; The helpers come from tests/matrices.lisp, tests/photons.lisp and
;;; tests/sampling.lisp, as that file's header says.

;;; ------------------------------------------------------------------
;;; Helpers

(defun arrivals (sent chance)
  "The probabilities that 0 to SENT of SENT photons arrive, each with
probability CHANCE."
  (loop for k from 0 to sent
        collect (* (binomial sent k) (expt chance k) (expt (- 1 chance) (- sent k)))))

(defun counted-pairs (weights h s most)
  "A table of the probabilities of w photons seen in the herald's arm and z in
the signal's, under the key (w z), summed over every number of pairs up to MOST
in each of the Schmidt modes WEIGHTS."
  (let ((table (make-hash-table :test 'equal)))
    (setf (gethash '(0 0) table) 1d0)
    (dolist (l weights table)
      (let ((next (make-hash-table :test 'equal)))
        (loop for n from 0 to most
              for chance = (* (- 1 l) (expt l n))
              do (loop for p in (arrivals n h)
                       for w from 0
                       do (loop for q in (arrivals n s)
                                for z from 0
                                for here = (* chance p q)
                                ;; so small a share would only underflow
                                when (> here 1d-40)
                                  do (maphash (lambda (key value)
                                                (incf (gethash (list (+ w (first key)) (+ z (second key))) next 0d0)
                                                     (* here value)))
                                              table))))
        (setf table next)))))

(defun heralded-reference (weights h s detection most)
  "The probability of the herald, and those of 0, 1, ... photons in the
signal of a heralded pulse, a list, from COUNTED-PAIRS."
  (let* ((counts (make-array (1+ (* most (length weights))) :initial-element 0d0)))
    (maphash (lambda (key value)
               (when (if (eq detection :threshold) (plusp (first key)) (= 1 (first key)))
                 (incf (aref counts (second key)) value)))
             (counted-pairs weights h s most))
    (let ((chance (reduce #'+ counts)))
      (values chance (map 'list (lambda (p) (/ p chance)) counts)))))

(defun moments (distribution)
  "The means of n and n (n - 1) under DISTRIBUTION, a list from n = 0."
  (values (loop for p in distribution for n from 0 sum (* n p))
          (loop for p in distribution for n from 0 sum (* n (1- n) p))))

(defun random-pairs (prng schmidt)
  "Arguments of a pair source of SCHMIDT Schmidt modes: its weights up to 0.06,
in decreasing order, and its two efficiencies, from 0.1 to 1, sometimes 1."
  (flet ((efficiency () (if (zerop (prng-below prng 4)) 1d0 (+ 0.1d0 (* 0.9d0 (prng-float prng))))))
    (values (sort (loop repeat schmidt collect (+ 0.001d0 (* 0.059d0 (prng-float prng)))) #'>)
            (efficiency) (efficiency))))

(defun near (a b tolerance)
  "True when A and B differ by at most TOLERANCE times 1 plus the size of B."
  (<= (abs (- a b)) (* tolerance (+ 1 (abs b)))))

(defun close-lists-p (a b tolerance)
  "True when the lists of reals A and B are as long and differ by at most
TOLERANCE anywhere."
  (and (= (length a) (length b)) (every (lambda (x y) (<= (abs (- x y)) tolerance)) a b)))

;;; ------------------------------------------------------------------
;;; What a heralded pulse holds

(deftest heralds-match-counted-pairs
    (:suite heralding :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "For 1 to 3 Schmidt modes, any efficiencies and both kinds of herald, the probability of a herald, the photon numbers of a heralded pulse, their mean and g2 are those of a sum over every number of pairs, within 1e-12")
  (with-factors ((schmidt (integers 1 3)) (detection (one-of (detection-types))) (seed (seeds)))
    (multiple-value-bind (weights h s) (random-pairs (make-prng seed) schmidt)
      (let ((source (make-pair-source :weights weights :herald-efficiency h :signal-efficiency s
                                      :herald-detection detection)))
        (multiple-value-bind (chance reference) (heralded-reference weights h s detection 13)
          (expect (near (herald-probability source) chance 1d-12) (format nil "~S: ~S" source chance))
          (loop for p in (heralded-distribution source 12)
                for q in reference
                for n from 0
                do (expect (near p q 1d-12) (format nil "~S, ~D photons: ~S and ~S" source n p q)))
          (multiple-value-bind (mean pairs) (moments reference)
            (expect (near (heralded-mean-photons source) mean 1d-12) (format nil "~S: mean ~S" source mean))
            (expect (near (heralded-g2 source) (/ pairs (* mean mean)) 1d-11)
                    (format nil "~S: g2 ~S and ~S" source (heralded-g2 source) (/ pairs (* mean mean))))))))))

(deftest heralds-match-squeezed-light
    (:suite heralding :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "The Gaussian state of a pair source, by SQUEEZE-PAIRS, gives the same probability of a herald and the same photon numbers of a heralded pulse, up to 3 photons, within 1e-11")
  (with-factors ((schmidt (integers 1 2)) (detection (one-of (detection-types))) (seed (seeds)))
    (multiple-value-bind (weights h s) (random-pairs (make-prng seed) schmidt)
      (let* ((source (make-pair-source :weights weights :herald-efficiency h :signal-efficiency s
                                       :herald-detection detection))
             (signal (loop for k below schmidt collect k))
             (heralds (loop for k below schmidt collect (+ schmidt k)))
             (state (squeeze-pairs (vacuum-state (* 2 schmidt)) source signal heralds))
             (dark (make-list schmidt :initial-element 0)))
        (flet ((heralded (pattern)
                 (if (eq detection :threshold)
                     (- (gaussian-probability (gaussian-marginal state signal) pattern)
                        (gaussian-probability state (append pattern dark)))
                     (loop for k below schmidt
                           sum (gaussian-probability
                                state (append pattern (loop for j below schmidt collect (if (= j k) 1 0))))))))
          (expect (near (herald-probability source)
                        (if (eq detection :threshold)
                            (- 1 (gaussian-probability (gaussian-marginal state heralds) dark))
                            (loop for pattern in (output-patterns schmidt 1)
                                  sum (gaussian-probability (gaussian-marginal state heralds) pattern)))
                        1d-11)
                  (format nil "~S" source))
          (loop for p in (heralded-distribution source 3)
                for n from 0
                do (expect (near (* p (herald-probability source))
                                 (reduce #'+ (mapcar #'heralded (output-patterns schmidt n)))
                                 1d-11)
                        (format nil "~S, ~D photons" source n))))))))

(deftest heralds-known-by-hand (:suite heralding :claim "A single Schmidt mode with perfect detectors gives a click's pulse n photons with probability (1 - l) l^(n-1) and a count of one exactly one photon; a thermal signal with no loss has g2 2 in the limit of a herald that sees little; two equal modes halve the purity; and weak pumping gives g2 2 (2 - h) l and the purity as overlap")
  (let ((click (make-pair-source :weights '(1/4))) (count (make-pair-source :weights '(1/4) :herald-detection :number-resolving)))
    (expect (< (abs (- (herald-probability click) 1/4)) 1d-15))
    (expect (< (abs (- (herald-probability count) 3/16)) 1d-15))
    (loop for p in (heralded-distribution click 6)
          for n from 0
          do (expect (< (abs (- p (if (zerop n) 0 (* 3/4 (expt 1/4 (1- n)))))) 1d-15) (format nil "~D photons" n)))
    (loop for p in (heralded-distribution count 4)
          for q in '(0 1 0 0 0)
          do (expect (< (abs (- p q)) 1d-15)))
    (expect-equal 0d0 (heralded-g2 count))
    (expect (< (abs (- (heralded-mean-photons click) 4/3)) 1d-15)))
  (expect (< (abs (- (heralded-g2 (make-pair-source :weights '(1/10 1/10 1/10 1/10 1/10 1/10 1/10 1/10)
                                                    :herald-efficiency 1/1000000 :herald-detection :number-resolving))
                     ;; the herald saw one photon of a pulse of thermal light in
                     ;; 8 modes: r = 1/9 each, one mode with one pair more
                     (let ((r 1/9) (m 8))
                       (/ (+ (* m (1+ m) r r) (* 2 m r (1+ r)) (* 2 r (1+ r)))
                          (expt (+ (* m r) 1 r) 2)))))
             1d-5))
  (let ((two (make-pair-source :weights '(1/1000000 1/1000000))))
    (expect (< (abs (- 1/2 (pair-source-purity two))) 1d-15))
    (expect (< (abs (- 1/2 (heralded-overlap two))) 1d-6)))
  (expect-equal '(1d0 1d0) (list (pair-source-purity (make-pair-source :pairs 0)) (pair-source-purity (make-pair-source :weights '(1/2 0))))
                :description "no light, and a mode without any")
  (dolist (h '(1 1/2 1/100))
    (let ((weak (make-pair-source :pairs 1d-9 :purity 1 :herald-efficiency h :signal-efficiency 1/2)))
      (expect (< (abs (- 1 (/ (heralded-g2 weak) (* 2 (- 2 h) 1d-9)))) 1d-7) (format nil "efficiency ~S" h))))
  (dolist (purity '(1/64 1/3 0.7d0 0.995d0 1))
    (let ((weak (make-pair-source :pairs 1d-12 :purity purity :herald-efficiency 0.3 :signal-efficiency 0.4)))
      (expect (< (abs (- purity (pair-source-purity weak))) 1d-12) (format nil "purity ~S" purity))
      (expect (< (abs (- purity (heralded-overlap weak))) 1d-10) (format nil "overlap ~S" purity)))))

(deftest pumping-as-asked
    (:suite heralding :trials 100 :evidence (:max-failure-rate 1/25)
     :claim "A source made from a mean number of pairs and a purity has that mean, from 1e-20 to 1000 pairs, and at weak pumping that purity, both to one part in 1e12, with the fewest Schmidt modes that allow the purity")
  (with-factors ((exponent (floats -20 3)) (purity (floats 0.02 1)))
    (let* ((pairs (expt 10 exponent)) (source (make-pair-source :pairs pairs :purity purity)))
      (expect (< (abs (- 1 (/ (pair-source-pairs source) pairs))) 1d-12) (format nil "~S pairs: ~S" pairs source))
      (expect-equal (ceiling (/ purity)) (length (pair-source-weights source)))
      (expect (equal (pair-source-weights source) (sort (pair-source-weights source) #'>)))
      (when (< pairs 1d-13)
        (expect (< (abs (- (pair-source-purity source) purity)) 1d-12) (format nil "purity ~S: ~S" purity source))))))

(deftest rare-heralds-keep-their-digits (:suite heralding :claim "However weak the pumping and poor the detectors, a heralded pulse keeps its numbers to one part in 1e12, with underflow trapped: the mean photon number tends to the signal's efficiency and g2 to 2 (2 - h) l")
  (with-strict-float-traps
    (dolist (l '(1d-9 1d-15 1d-25))
      (dolist (h '(1 0.1d0 1d-20))
        (dolist (detection (detection-types))
          (let* ((s 0.25d0)
                 (source (make-pair-source :weights (list l) :herald-efficiency h :signal-efficiency s
                                           :herald-detection detection)))
            (expect (< (abs (- 1 (/ (herald-probability source) (* l h)))) (+ 1d-12 (* 3 l)))
                    (format nil "~S: ~S" source (herald-probability source)))
            (expect (< (abs (- 1 (/ (heralded-mean-photons source) s))) (+ 1d-12 (* 3 l))) (format nil "~S" source))
            (expect (<= (abs (- (heralded-g2 source)
                                (if (eq detection :threshold) (* 2 (- 2 h) l) (* 4 (- 1 h) l))))
                        (+ (* 1d-12 l) (* 40 l l)))
                    (format nil "~S: g2 ~S" source (heralded-g2 source)))
            (expect (< (abs (- 1 (reduce #'+ (heralded-distribution source 8)))) 1d-12) (format nil "~S" source))))))))

(deftest overlap-is-of-the-heralded-state
    (:suite heralding :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "The overlap of single photons of two heralded pulses is the purity of the state such a photon is in: the sum over the Schmidt modes of its squared share, by counting pairs, within 1e-12")
  (with-factors ((schmidt (integers 1 3)) (detection (one-of (detection-types))) (seed (seeds)))
    (multiple-value-bind (weights h s) (random-pairs (make-prng seed) schmidt)
      (let* ((tables (mapcar (lambda (l) (counted-pairs (list l) h s 13)) weights))
             (shares
               ;; one photon in mode K's signal and none in the others', with a
               ;; herald: every split of the herald's count between the modes
               (loop for k below schmidt
                     collect (let ((seen (list 1d0)))
                               (loop for table in tables
                                     for j from 0
                                     do (setf seen
                                              (let ((sums (make-list (+ (length seen) 13) :initial-element 0d0)))
                                                (loop for a in seen
                                                      for u from 0
                                                      do (loop for w from 0 to 13
                                                               do (incf (nth (+ u w) sums)
                                                                        (* a (gethash (list w (if (= j k) 1 0)) table 0d0)))))
                                                sums)))
                               (if (eq detection :threshold) (reduce #'+ (rest seen)) (second seen)))))
             (total (reduce #'+ shares)))
        (expect (near (heralded-overlap (make-pair-source :weights weights :herald-efficiency h :signal-efficiency s
                                                          :herald-detection detection))
                      (reduce #'+ (mapcar (lambda (x) (expt (/ x total) 2)) shares))
                      1d-12)
                (format nil "~S" weights))))))

;;; ------------------------------------------------------------------
;;; Many tries, and heralded light in the layers that count

(deftest multiplexing-sums-over-herald-patterns
    (:suite heralding :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "For 1 to 6 tries and 0 to 3 lossy switches, HERALDED-SOURCE has the mean photon number and g2 of the kept pulse, and HERALD-PROBABILITY the chance of one, summed over every pattern of heralds: the first heralded pulse is kept, and nothing when there is none; within 1e-12")
  (with-factors ((tries (integers 1 6)) (switches (integers 0 3)) (detection (one-of (detection-types))) (seed (seeds)))
    (let ((prng (make-prng seed)))
      (multiple-value-bind (weights h s) (random-pairs prng 2)
        (let* ((transmission (- 1 (* 0.3d0 (prng-float prng))))
               (h (max h 0.5d0))
               (weights (mapcar (lambda (l) (max l 0.03d0)) weights))
               (source (make-pair-source :weights weights :herald-efficiency h :signal-efficiency s
                                         :herald-detection detection)))
          (multiple-value-bind (chance held) (heralded-reference weights h s detection 13)
            (let ((kept (make-array (length held) :initial-element 0d0)) (any 0d0))
              (dotimes (heralds (expt 2 tries))
                (let ((weight (loop with p = 1d0
                                    for i below tries
                                    do (setf p (* p (if (logbitp i heralds) chance (- 1 chance))))
                                    finally (return p))))
                  (cond ((zerop heralds) (incf (aref kept 0) weight))
                        (t (incf any weight)
                           (loop for p in held
                                 for n from 0
                                 do (loop for q in (arrivals n (expt transmission switches))
                                          for k from 0
                                          do (incf (aref kept k) (* weight p q))))))))
              (expect (near (herald-probability source :tries tries) any 1d-12) (format nil "~S" source))
              (multiple-value-bind (mean pairs) (moments (coerce kept 'list))
                (let ((g2 (/ pairs (* mean mean))))
                  (if (<= g2 0.499d0)
                      (let ((light (heralded-source 2 '(0) source :tries tries :switches switches
                                                                  :switch-transmission transmission)))
                        (expect (near (photon-source-mean-photons light) mean 1d-12) (format nil "~S: ~S" light mean))
                        (expect (near (photon-source-g2 light) g2 1d-11) (format nil "~S: ~S" light g2)))
                      (expect (or (<= g2 0.501d0)
                                  (handler-case (progn (heralded-source 2 '(0) source :tries tries :switches switches
                                                                                      :switch-transmission transmission)
                                                       nil)
                                    (argument-error () t)))
                              "too bright a pulse is refused")))))))))))

(deftest many-tries (:suite heralding :claim "The chance of a herald in N tries is 1 - (1 - p)^N in rational arithmetic, to one part in 1e12, for N up to a million and p down to 1e-20, and approaches 1")
  (dolist (l '(1d-20 1d-6 1d-3 0.3d0))
    (let ((source (make-pair-source :weights (list l))))
      (dolist (tries '(1 2 3 10 37))
        (let ((exact (- 1 (expt (- 1 (rational l)) tries))))
          (expect (< (abs (- 1 (/ (rational (herald-probability source :tries tries)) exact))) 1d-12)
                  (format nil "~S, ~D tries" l tries))))))
  (expect (< (abs (- 1 (/ (herald-probability (make-pair-source :weights '(1d-20)) :tries 1000000) 1d-14))) 1d-12))
  (expect (<= (- 1 1d-15) (herald-probability (make-pair-source :weights '(0.3d0)) :tries (expt 2 61)) 1)))

(deftest heralded-light-in-a-network
    (:suite heralding :trials 12 :evidence (:max-failure-rate 1/4)
     :claim "Two heralded pulses on a network give, by HERALDED-SOURCE and the sources layer, the probabilities of the full Gaussian state, heralds and all, but for the pulses of three photons or more, whose share bounds the difference")
  (with-factors ((detection (one-of (detection-types))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (u (haar (prng-below prng (expt 2 40)) 2))
           (source (make-pair-source :weights (list (+ 0.002d0 (* 0.03d0 (prng-float prng))))
                                     :herald-efficiency (+ 0.3d0 (* 0.7d0 (prng-float prng)))
                                     :signal-efficiency (+ 0.3d0 (* 0.7d0 (prng-float prng)))
                                     :herald-detection detection))
           (light (heralded-source 2 '(0 1) source))
           (whole (identity-matrix 4))
           ;; A pulse of n photons moves the numbers 0, 1 and 2 that carry its
           ;; mean and g2 by at most n^2 of its probability in all.
           (bound (* 2 (loop for p in (heralded-distribution source 12) for n from 0 when (> n 2) sum (* 2 n n p)))))
      (dotimes (i 2) (dotimes (j 2) (setf (aref whole i j) (aref u i j))))
      (let ((state (apply-network (squeeze-pairs (squeeze-pairs (vacuum-state 4) source '(0) '(2)) source '(1) '(3)) whole)))
        (dolist (pattern (output-patterns 2 2 :at-most t))
          (let ((full (/ (if (eq detection :threshold)
                             (- (+ (gaussian-probability (gaussian-marginal state '(0 1)) pattern)
                                   (gaussian-probability state (append pattern '(0 0))))
                                (gaussian-probability (gaussian-marginal state '(0 1 2)) (append pattern '(0)))
                                (gaussian-probability (gaussian-marginal state '(0 1 3)) (append pattern '(0))))
                             (gaussian-probability state (append pattern '(1 1))))
                         (expt (herald-probability source) 2))))
            (expect (<= (abs (- full (source-probability u light pattern))) (+ bound 1d-11))
                    (format nil "~S ~S: ~S and ~S, bound ~S" source pattern full
                            (source-probability u light pattern) bound))))))))

;;; ------------------------------------------------------------------
;;; Limits, hostile arguments and exports

(deftest heralding-limits (:suite heralding :claim "The layer refuses what its docstrings say it refuses: too many pairs, weights and purities out of range, two descriptions at once, heralds that never fire, signals that never arrive, pulses too bright for the sources layer, and mode lists that don't fit")
  (let ((source (make-pair-source :pairs 0.01)))
    (expect-argument-error (pairs make-pair-source) (make-pair-source))
    (expect-argument-error (pairs make-pair-source) (make-pair-source :pairs 1001))
    (expect-argument-error (purity make-pair-source) (make-pair-source :pairs 0.1 :purity 1/65))
    (expect-argument-error (weights make-pair-source) (make-pair-source :pairs 0.1 :weights '(0.1)))
    (expect-argument-error (weights make-pair-source) (make-pair-source :purity 1 :weights '(0.1)))
    (expect-argument-error (weights make-pair-source) (make-pair-source :weights '(1)))
    (expect-argument-error (weights make-pair-source) (make-pair-source :weights (make-list 65 :initial-element 0.1)))
    (expect-argument-error (herald-efficiency make-pair-source) (make-pair-source :pairs 0.1 :herald-efficiency 1.01))
    (expect-argument-error (signal-efficiency make-pair-source) (make-pair-source :pairs 0.1 :signal-efficiency -0.1))
    (expect-argument-error (herald-detection make-pair-source) (make-pair-source :pairs 0.1 :herald-detection nil))
    (expect-argument-error (tries herald-probability) (herald-probability source :tries 0))
    (expect-argument-error (photons heralded-distribution) (heralded-distribution source 201))
    (dolist (dark (list (make-pair-source :pairs 0) (make-pair-source :pairs 0.1 :herald-efficiency 0)))
      (expect-equal 0d0 (herald-probability dark))
      (expect-argument-error (source heralded-distribution) (heralded-distribution dark 1))
      (expect-argument-error (source heralded-mean-photons) (heralded-mean-photons dark))
      (expect-argument-error (source heralded-g2) (heralded-g2 dark))
      (expect-argument-error (source heralded-overlap) (heralded-overlap dark))
      (expect-argument-error (source heralded-source) (heralded-source 2 '(0) dark)))
    (let ((lost (make-pair-source :pairs 0.1 :signal-efficiency 0)))
      (expect (close-lists-p '(1 0 0) (heralded-distribution lost 2) 1d-15))
      (expect-equal 0d0 (heralded-mean-photons lost))
      (expect-argument-error (source heralded-g2) (heralded-g2 lost))
      (expect-argument-error (source heralded-overlap) (heralded-overlap lost))
      (expect-argument-error (source heralded-source) (heralded-source 2 '(0) lost)))
    (expect-argument-error (source heralded-source) (heralded-source 2 '(0) (make-pair-source :pairs 1)))
    (expect-argument-error (source heralded-source) (heralded-source 2 '(0) (make-pair-source :pairs 1d-3) :tries 1))
    (expect-argument-error (source heralded-source) (heralded-source 2 '(0) source :switches 1 :switch-transmission 0))
    (expect-argument-error (tries heralded-source) (heralded-source 2 '(0) source :tries 0))
    (expect-argument-error (switches heralded-source) (heralded-source 2 '(0) source :switches 1001))
    (expect-argument-error (switch-transmission heralded-source) (heralded-source 2 '(0) source :switch-transmission 2))
    (expect-argument-error (inputs heralded-source) (heralded-source 2 '(2) source))
    (expect-argument-error (extra-photon heralded-source) (heralded-source 2 '(0) source :extra-photon t))
    (expect-argument-error (fewest-photons heralded-source) (heralded-source 2 '(0) source :fewest-photons 3))
    (expect-argument-error (state squeeze-pairs) (squeeze-pairs 2 source '(0) '(1)))
    (expect-argument-error (signal-modes squeeze-pairs) (squeeze-pairs (vacuum-state 2) source '(0 1) '(1)))
    (expect-argument-error (herald-modes squeeze-pairs) (squeeze-pairs (vacuum-state 2) source '(0) '(2)))
    (expect-argument-error (herald-modes squeeze-pairs) (squeeze-pairs (vacuum-state 2) source '(0) '(0)))
    (expect (contains (with-plain-printing (princ-to-string source)) "purity 1.0000, threshold herald 1.0000"))))

(defun heralding-hostile-calls (x)
  "One call of each heralding operator with X in a place that wants something
else."
  (let ((s (make-pair-source :pairs 0.01 :purity 0.9)) (state (vacuum-state 4)))
    (list (lambda () (make-pair-source :pairs x)) (lambda () (make-pair-source :pairs 0.1 :purity x))
          (lambda () (make-pair-source :weights x)) (lambda () (make-pair-source :weights (list 0.1 x)))
          (lambda () (make-pair-source :pairs 0.1 :herald-efficiency x))
          (lambda () (make-pair-source :pairs 0.1 :signal-efficiency x))
          (lambda () (make-pair-source :pairs 0.1 :herald-detection x))
          (lambda () (pair-source-weights x)) (lambda () (pair-source-pairs x)) (lambda () (pair-source-purity x))
          (lambda () (pair-source-herald-efficiency x)) (lambda () (pair-source-signal-efficiency x))
          (lambda () (pair-source-herald-detection x))
          (lambda () (herald-probability x)) (lambda () (herald-probability s :tries x))
          (lambda () (heralded-distribution x 2)) (lambda () (heralded-distribution s x))
          (lambda () (heralded-mean-photons x)) (lambda () (heralded-g2 x)) (lambda () (heralded-overlap x))
          (lambda () (heralded-source x '(0) s)) (lambda () (heralded-source 2 x s)) (lambda () (heralded-source 2 '(0) x))
          (lambda () (heralded-source 2 '(0) s :tries x)) (lambda () (heralded-source 2 '(0) s :switches x))
          (lambda () (heralded-source 2 '(0) s :switch-transmission x :switches 1))
          (lambda () (heralded-source 2 '(0) s :extra-photon x)) (lambda () (heralded-source 2 '(0) s :fewest-photons x))
          (lambda () (squeeze-pairs x s '(0 1) '(2 3))) (lambda () (squeeze-pairs state x '(0 1) '(2 3)))
          (lambda () (squeeze-pairs state s x '(2 3))) (lambda () (squeeze-pairs state s '(0 1) x)))))

(deftest heralding-hostile-arguments (:suite heralding :claim "Every operator of the heralding layer, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error; and none of them accepts a real beyond double-float range")
  (expect (not (pair-source-p 1)))
  (dolist (x (hostile-values))
    (dolist (call (heralding-hostile-calls x))
      (expect-equal :fine
                    (handler-case (progn (funcall call) :fine)
                      (photonic-error () :fine)
                      (error (c) (list :other-error (type-of c))))
                    :description (let ((*print-circle* t)) (format nil "with ~S" x)))))
  (expect-range-error (pairs make-pair-source) (x) (make-pair-source :pairs x)))

(deftest every-heralding-export-is-covered (:suite heralding :claim "Every symbol the heralding package exports is one this suite tests, each function has a docstring, and the layer imports only the symbols of the layers below that it needs")
  (let ((named '(pair-source pair-source-p make-pair-source pair-source-weights pair-source-pairs pair-source-purity
                 pair-source-herald-efficiency pair-source-signal-efficiency pair-source-herald-detection
                 herald-probability heralded-distribution heralded-mean-photons heralded-g2 heralded-overlap
                 heralded-source squeeze-pairs)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/heralding))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (symbol (rest named))
      (expect (stringp (documentation symbol 'function)) (format nil "~S has a docstring" symbol)))
    (expect (stringp (documentation 'pair-source 'type))))
  (let ((source (make-pair-source :pairs 0.1 :herald-efficiency 0.5 :signal-efficiency 0.25 :herald-detection :number-resolving)))
    (expect-equal '(0.5d0 0.25d0 :number-resolving)
                  (list (pair-source-herald-efficiency source) (pair-source-signal-efficiency source)
                        (pair-source-herald-detection source))))
  (expect-equal '("APPLY-NETWORK" "DETECTION-TYPES" "GAUSSIAN-MODES" "GAUSSIAN-STATE-P" "IDENTITY-MATRIX"
                  "MAKE-PHOTON-SOURCE" "SQUEEZE")
                (sort (loop for s being the present-symbols of '#:cl-photonic/heralding
                            when (member (symbol-package s) (remove (find-package '#:cl-photonic/heralding) +layer-packages+))
                              collect (symbol-name s))
                      #'string<)))
