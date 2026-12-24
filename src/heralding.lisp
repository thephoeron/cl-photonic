;;;; src/heralding.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Heralded sources (ROADMAP.md, 0.7.0): pumped crystals and resonators that
;;;; make photons in pairs, one of which, the herald, is detected to announce
;;;; the other, the signal; what the signal holds then; and the choice of one
;;;; heralded pulse among many tries.  docs/heralding.md derives every formula.
;;;;
;;;; The source.  The pairs come in Schmidt modes.  Mode k makes n pairs with
;;;; probability (1 - l_k) l_k^n, l_k its weight.  The herald's detector sees
;;;; each photon of its arm with probability h, and each photon of the signal
;;;; arrives with probability s.  With d = 1 - h, the counts w of the herald
;;;; and z of the signal have the generating function
;;;;   G(w, z) = prod_k (1 - l_k) / (1 - l_k (d + h w) (1 - s + s z)),
;;;; since a pair contributes the factor (d + h w) (1 - s + s z) on its own.
;;;; A threshold herald fires with the counts of G(1, z) - G(0, z), and a
;;;; number-resolving one that sees one photon with those of dG/dw at w = 0.
;;;;
;;;; Moments.  Put, for a mode, r = l d s / (1 - l d) and R its sum, S = R^2 +
;;;; sum r^2.  G(0, z) has at z = 1 the logarithmic derivative R and the second
;;;; derivative S over its value; for G(1, z), d becomes 1.  Differences of
;;;; nearly equal numbers are written out as sums of positive ones: with x = l
;;;; h / (1 - l d), a threshold herald fires with probability P = 1 - prod (1 -
;;;; x), built up as P + x (1 - P); r at d = 1 less r at d is l s h / ((1 - l)
;;;; (1 - l d)).  So weak pumping costs no digits.
;;;;
;;;; Counts.  For one mode, with v = 1 - s, A = 1 / (1 - l v) and B = 1 / (1 -
;;;; l d v), the signal holds n photons with a dark herald with probability
;;;; (1 - l) (l s d)^n B^(n+1), and with a herald that fires
;;;;   (1 - l) (l s)^n (A^(n+1) - d^n B^(n+1)),
;;;;   A^(n+1) - d^n B^(n+1) = (A - B) sum_i A^i B^(n-i) + h (sum_(i<n) d^i) B^(n+1),
;;;;   A - B = l v h A B;
;;;; and with a herald that counts one photon, with rho = l s d B,
;;;;   (1 - l) l h B^2 (v (n + 1) rho^n + s n rho^(n-1)).
;;;; Modes are put together one at a time: together they are dark when both are,
;;;; and fire when the first does, or it is dark and the second does.
;;;;
;;;; Products of small numbers go to 0 at 1e-150, where some Lisps would trap
;;;; an underflow.

(in-package #:cl-photonic/heralding)

;;; ------------------------------------------------------------------
;;; Checking arguments

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

(defun check-share (operator name value)
  "VALUE, a real from 0 to 1, as a double-float; ARGUMENT-ERROR otherwise.  A
number below 1e-30 counts as 0."
  (unless (and (realp value) (<= 0 value 1))
    (argument-fail operator name value "a real from 0 to 1"))
  (if (< value 1/1000000000000000000000000000000) 0d0 (coerce value 'double-float)))

(defun proper-list-p (object)
  "True when OBJECT is a proper list: one that ends in NIL, not a dotted
or circular list."
  (and (listp object) (handler-case (list-length object) (type-error () nil)) t))

(defun check-mode-list (operator name modes size count)
  "Signal ARGUMENT-ERROR unless MODES is a list of COUNT distinct integers from
0 below SIZE."
  (unless (and (proper-list-p modes)
               (= (length modes) count)
               (every (lambda (m) (typep m `(integer 0 (,size)))) modes)
               (= count (length (remove-duplicates modes))))
    (argument-fail operator name modes
                   (format nil "a list of ~D distinct mode~:P from 0 below ~D" count size))))

(defun times (&rest factors)
  "The product of FACTORS, non-negative double-floats of ordinary size, or 0
once it falls below 1e-150."
  (let ((product 1d0))
    (dolist (x factors product)
      (setf product (if (or (< x 1d-150) (< (* product (max x 1d-150)) 1d-150)) 0d0 (* product x))))))

(defun power (x n)
  "X, from 0 to about 1, to the power of the integer N, by TIMES."
  (let ((product 1d0))
    (loop repeat n
          until (zerop product)
          do (setf product (times product x)))
    product))

(defun sum-over (function list)
  "The sum of FUNCTION's values on the elements of LIST, a double-float."
  (reduce #'+ list :key function :initial-value 0d0))

;;; ------------------------------------------------------------------
;;; The source

(defclass pair-source ()
  ((weights :initarg :weights :reader %weights
            :documentation "The Schmidt weights l_k, a list in decreasing order, each from 0 below 1.")
   (herald-efficiency :initarg :herald-efficiency :reader %herald-efficiency
                      :documentation "The probability h that the herald's detector sees a photon of its arm.")
   (signal-efficiency :initarg :signal-efficiency :reader %signal-efficiency
                      :documentation "The probability s that a photon of the signal arrives.")
   (herald-detection :initarg :herald-detection :reader %herald-detection
                     :documentation "The herald's detector: :THRESHOLD or :NUMBER-RESOLVING."))
  (:documentation "A source of photon pairs, one photon of each announcing the
other.  It never changes.  See MAKE-PAIR-SOURCE."))

(defun pair-source-p (object)
  "True when OBJECT is a pair source."
  (typep object 'pair-source))

(defun mean-pairs (weights)
  "The mean number of pairs a pulse for the Schmidt WEIGHTS."
  (sum-over (lambda (l) (/ l (- 1 l))) weights))

(defun weights-purity (weights)
  "The purity of a heralded photon at weak pumping for the Schmidt WEIGHTS: the
sum of their squares over the square of their sum, and 1 when all are 0."
  (let ((largest (reduce #'max weights)))
    (if (zerop largest)
        1d0
        (let ((shares (mapcar (lambda (l) (let ((x (/ l largest))) (if (< x 1d-100) 0d0 x))) weights)))
          (/ (sum-over (lambda (x) (* x x)) shares)
             (expt (sum-over #'identity shares) 2))))))

(defmethod print-object ((source pair-source) stream)
  (print-unreadable-object (source stream :type t :identity t)
    (format stream "~,3E pairs a pulse, purity ~,4F, ~(~A~) herald ~,4F, signal ~,4F"
            (mean-pairs (%weights source)) (weights-purity (%weights source)) (%herald-detection source)
            (%herald-efficiency source) (%signal-efficiency source))))

(defun check-source (operator source)
  "Signal ARGUMENT-ERROR from OPERATOR unless SOURCE is a pair source."
  (unless (pair-source-p source)
    (argument-fail operator 'source source "a pair source (MAKE-PAIR-SOURCE)")))

(defun purity-shares (purity)
  "The relative weights of the fewest Schmidt modes with the PURITY, from 1/64
to 1: one of share p, and k - 1 alike, where p^2 + (1 - p)^2 / (k - 1) = PURITY."
  (let ((k (max 1 (ceiling (- (/ purity) 1d-12)))))
    (if (= k 1)
        (list 1d0)
        (let* ((excess (max 0d0 (- (* k purity) 1)))
               (p (/ (+ 1 (sqrt (* (1- k) excess))) k)))
          (cons p (make-list (1- k) :initial-element (max 0d0 (/ (- 1 p) (1- k)))))))))

(defun pumped-weights (pairs shares)
  "The Schmidt weights in the proportions SHARES, the first the largest, whose
mean number of pairs is PAIRS: found by bisection on the largest weight."
  (let ((low 0d0) (high 1d0) (largest (first shares)))
    (flet ((weights (top) (mapcar (lambda (x) (* top (/ x largest))) shares)))
      ;; A pulse makes at least as many pairs as the largest weight says, so
      ;; that is at most PAIRS / (1 + PAIRS).
      (setf high (/ pairs (+ 1 pairs)))
      (loop repeat 200
            for middle = (/ (+ low high) 2)
            until (or (= middle low) (= middle high))
            do (if (< (mean-pairs (weights middle)) pairs) (setf low middle) (setf high middle)))
      (weights high))))

(defun make-pair-source (&key pairs (purity 1 purity-p) weights (herald-efficiency 1) (signal-efficiency 1)
                              (herald-detection :threshold))
  "A source of photon pairs, such as four-wave mixing in a resonator, whose
herald's detector of the type HERALD-DETECTION, :THRESHOLD (the default) or
:NUMBER-RESOLVING, sees each photon of its arm with probability
HERALD-EFFICIENCY, and whose signal passes each photon with probability
SIGNAL-EFFICIENCY.  The herald is a click, or a count of exactly one photon.

Give the light as PAIRS, the mean number of pairs a pulse, from 0 to 1000, and
PURITY, from 1/64 to 1 (the default), the spectral purity of a heralded
photon at weak pumping; the source then has the fewest Schmidt modes that give
that purity.  Or give it as WEIGHTS, a list of at most 64 Schmidt weights from
0 to 0.999, mode k making n pairs with probability (1 - l_k) l_k^n.

Dark counts are not modelled."
  (let ((herald-efficiency (check-share 'make-pair-source 'herald-efficiency herald-efficiency))
        (signal-efficiency (check-share 'make-pair-source 'signal-efficiency signal-efficiency)))
    (unless (member herald-detection (detection-types))
      (argument-fail 'make-pair-source 'herald-detection herald-detection
                     "one of :NUMBER-RESOLVING or :THRESHOLD"))
    (when (and weights (or pairs purity-p))
      (argument-fail 'make-pair-source 'weights weights "NIL when PAIRS or PURITY is given"))
    (make-instance
     'pair-source
     :herald-efficiency herald-efficiency :signal-efficiency signal-efficiency
     :herald-detection herald-detection
     :weights
     (cond (weights
            (unless (and (proper-list-p weights) (<= (length weights) 64)
                         (every (lambda (l) (and (realp l) (<= 0 l 999/1000))) weights))
              (argument-fail 'make-pair-source 'weights weights "a list of 1 to 64 reals from 0 to 0.999"))
            (sort (mapcar (lambda (l) (check-share 'make-pair-source 'weights l)) weights) #'>))
           (t
            (unless (and (realp pairs) (<= 0 pairs 1000))
              (argument-fail 'make-pair-source 'pairs pairs "a real from 0 to 1000"))
            (unless (and (realp purity) (<= 1/64 purity 1))
              (argument-fail 'make-pair-source 'purity purity "a real from 1/64 to 1"))
            (let ((shares (purity-shares (coerce purity 'double-float))))
              (if (< pairs 1/1000000000000000000000000000000)
                  (mapcar (constantly 0d0) shares)
                  (pumped-weights (coerce pairs 'double-float) shares))))))))

(defun pair-source-weights (source)
  "The Schmidt weights of the pair source SOURCE, as a fresh list in decreasing
order."
  (check-source 'pair-source-weights source)
  (copy-list (%weights source)))

(defun pair-source-pairs (source)
  "The mean number of pairs a pulse of the pair source SOURCE makes."
  (check-source 'pair-source-pairs source)
  (mean-pairs (%weights source)))

(defun pair-source-purity (source)
  "The spectral purity of a photon that the pair source SOURCE heralds at weak
pumping."
  (check-source 'pair-source-purity source)
  (weights-purity (%weights source)))

(defun pair-source-herald-efficiency (source)
  "The probability that the herald's detector of SOURCE sees a photon of its arm."
  (check-source 'pair-source-herald-efficiency source)
  (%herald-efficiency source))

(defun pair-source-signal-efficiency (source)
  "The probability that a photon of the signal of SOURCE arrives."
  (check-source 'pair-source-signal-efficiency source)
  (%signal-efficiency source))

(defun pair-source-herald-detection (source)
  "The type of the herald's detector of SOURCE: :THRESHOLD or :NUMBER-RESOLVING."
  (check-source 'pair-source-herald-detection source)
  (%herald-detection source))

;;; ------------------------------------------------------------------
;;; The herald

(defun dark-chance (source)
  "The probability that the herald's detector of SOURCE sees nothing."
  (let ((h (%herald-efficiency source)) (dark 1d0))
    (dolist (l (%weights source) dark)
      (setf dark (* dark (/ (- 1 l) (- 1 (* l (- 1 h)))))))))

(defun fired-chance (source)
  "The probability of the herald of SOURCE in one try."
  (let* ((h (%herald-efficiency source))
         (shares (mapcar (lambda (l) (/ (times l h) (- 1 (* l (- 1 h))))) (%weights source))))
    (if (eq (%herald-detection source) :threshold)
        (reduce (lambda (p x) (+ p (* x (- 1 p)))) shares :initial-value 0d0)
        (* (dark-chance source) (reduce #'+ shares)))))

(defun any-of (chance tries)
  "The probability that at least one of TRIES independent events of probability
CHANCE happens, by repeated doubling."
  (flet ((either (a b) (+ a (* b (- 1 a)))))
    (loop with total = 0d0
          for n = tries then (ash n -1)
          for p = chance then (either p p)
          while (plusp n)
          do (when (oddp n) (setf total (either total p)))
          finally (return total))))

(defun check-tries (operator tries)
  "Signal ARGUMENT-ERROR unless TRIES is a positive integer below 2^62."
  (unless (typep tries `(integer 1 (,(ash 1 62))))
    (argument-fail operator 'tries tries "a positive integer below 2^62")))

(defun herald-probability (source &key (tries 1))
  "The probability that at least one of TRIES pulses of the pair source SOURCE
is heralded; by default that one pulse is."
  (check-source 'herald-probability source)
  (check-tries 'herald-probability tries)
  (any-of (fired-chance source) tries))

(defun check-fires (operator source)
  "The probability of the herald of SOURCE, or ARGUMENT-ERROR from OPERATOR when
that is 0."
  (check-source operator source)
  (let ((chance (fired-chance source)))
    (unless (plusp chance)
      (argument-fail operator 'source source "a pair source whose herald can fire"))
    chance))

;;; ------------------------------------------------------------------
;;; What the signal holds

(defun mode-counts (l h s photons detection)
  "For one Schmidt mode of weight L, herald efficiency H and signal efficiency
S: the probabilities of 0 to PHOTONS photons in the signal together with a dark
herald, and together with one that fires, two lists.  See the header."
  (let* ((d (- 1 h)) (v (- 1 s))
         (a (/ (- 1 (* l v))))
         (b (/ (- 1 (* l d v))))
         (rho (times l s d b)))
    (loop for n from 0 to photons
          collect (times (- 1 l) b (power rho n)) into dark
          collect (if (eq detection :threshold)
                      (let ((ab (loop for i from 0 to n sum (* (expt a i) (expt b (- n i)))))
                            (seen (* h (loop for i from 0 below n sum (power d i)))))
                        (+ (times (- 1 l) (power (times l s) n) (times l v h) (* a b ab))
                           (times (- 1 l) (power (times l s) n) seen (expt b (1+ n)))))
                      (times (- 1 l) (times l h) (* b b)
                             (+ (times v (1+ n) (power rho n))
                                (if (zerop n) 0d0 (times s n (power rho (1- n)))))))
            into fired
          finally (return (values dark fired)))))

(defun convolved (a b)
  "The probabilities of the sum of two independent counts, from their lists A
and B of equal length, to that length."
  (loop for n from 0 below (length a)
        collect (loop for x in a
                      for j downfrom n to 0
                      sum (times x (nth j b)))))

(defun joint-counts (source weights photons)
  "MODE-COUNTS for the Schmidt modes WEIGHTS of SOURCE together."
  (let ((dark (cons 1d0 (make-list photons :initial-element 0d0)))
        (fired (make-list (1+ photons) :initial-element 0d0)))
    (dolist (l weights (values dark fired))
      (multiple-value-bind (dark-here fired-here)
          (mode-counts l (%herald-efficiency source) (%signal-efficiency source) photons (%herald-detection source))
        ;; Two photons in all aren't a herald that counts one, so a count in one
        ;; mode needs the other dark; a click doesn't.
        (setf fired (mapcar #'+
                            (convolved fired (if (eq (%herald-detection source) :threshold)
                                                 (mapcar #'+ dark-here fired-here)
                                                 dark-here))
                            (convolved dark fired-here))
              dark (convolved dark dark-here))))))

(defun heralded-distribution (source photons)
  "The probabilities that a heralded pulse of the pair source SOURCE holds 0, 1,
... PHOTONS photons in its signal, a list of PHOTONS + 1 double-floats.  What
they leave of 1 is the probability of more; PHOTONS is at most 200."
  (let ((chance (check-fires 'heralded-distribution source)))
    (unless (typep photons '(integer 0 200))
      (argument-fail 'heralded-distribution 'photons photons "an integer from 0 to 200"))
    (mapcar (lambda (p) (/ p chance)) (nth-value 1 (joint-counts source (%weights source) photons)))))

(defun heralded-moments (source)
  "The means of n and of n (n - 1) for the number n of photons in a heralded
pulse of SOURCE, whose herald can fire.  See the header."
  (let* ((h (%herald-efficiency source)) (s (%signal-efficiency source)) (d (- 1 h))
         (weights (%weights source))
         (dark (mapcar (lambda (l) (/ (* (times l s) d) (- 1 (* l d)))) weights))
         (r (reduce #'+ dark))
         (squares (+ (* r r) (sum-over (lambda (x) (* x x)) dark))))
    (if (eq (%herald-detection source) :threshold)
        (let* ((more (mapcar (lambda (l) (/ (times l s h) (* (- 1 l) (- 1 (* l d))))) weights))
               (rise (reduce #'+ more))
               (chance (fired-chance source)))
          (values (+ (/ rise chance) r)
                  (+ (/ (+ (* rise (+ rise r r))
                           (loop for m in more for x in dark sum (* m (+ m x x))))
                        chance)
                     squares)))
        ;; The herald's photon came from mode k with odds l h / (1 - l d).
        (let ((odds 0d0) (first 0d0) (second 0d0))
          (dolist (l weights)
            (let ((x (/ (- 1 (* l d)))))
              (incf odds (* l x))
              (incf first (* (times l s) x x))
              (incf second (* 2 (times l s) (times l s) d x x x))))
          (values (+ r (/ first odds))
                  (+ squares (* 2 r (/ first odds)) (/ second odds)))))))

(defun heralded-mean-photons (source)
  "The mean number of photons in a heralded pulse of the pair source SOURCE."
  (check-fires 'heralded-mean-photons source)
  (values (heralded-moments source)))

(defun heralded-g2 (source)
  "The second-order correlation g2(0) of the heralded pulses of the pair source
SOURCE, whose signal isn't all lost: the mean of n (n - 1) over the square of
the mean of n."
  (check-fires 'heralded-g2 source)
  (multiple-value-bind (mean pairs) (heralded-moments source)
    (unless (plusp mean)
      (argument-fail 'heralded-g2 'source source "a pair source with a signal efficiency above 0"))
    (/ (/ pairs mean) mean)))

(defun heralded-overlap (source)
  "The mean wave-packet overlap of single photons heralded by two sources like
SOURCE, whose signal isn't all lost: the sum of the squares of the
probabilities that such a photon is in each Schmidt mode.  At weak pumping it is
PAIR-SOURCE-PURITY."
  (check-fires 'heralded-overlap source)
  (let* ((weights (%weights source))
         (shares
           (loop for l in weights
                 for k from 0
                 for others = (append (subseq weights 0 k) (nthcdr (1+ k) weights))
                 collect (multiple-value-bind (dark fired)
                             (mode-counts l (%herald-efficiency source) (%signal-efficiency source) 1
                                          (%herald-detection source))
                           (multiple-value-bind (others-dark others-fired) (joint-counts source others 0)
                             (+ (times (second fired)
                                       (if (eq (%herald-detection source) :threshold)
                                           (+ (first others-dark) (first others-fired))
                                           (first others-dark)))
                                (times (second dark) (first others-fired)))))))
         (largest (reduce #'max shares)))
    (unless (plusp largest)
      (argument-fail 'heralded-overlap 'source source "a pair source with a signal efficiency above 0"))
    (weights-purity shares)))

;;; ------------------------------------------------------------------
;;; Heralded light for the layers that count

(defun heralded-source (modes inputs source &key tries (switches 0) (switch-transmission 1)
                                              (extra-photon :identical) (fewest-photons 0))
  "The photon source of the sources layer (MAKE-PHOTON-SOURCE) that feeds a
network of MODES modes with one heralded pulse of the pair source SOURCE in each
of the input modes INPUTS.  It has their mean photon number, g2 and overlap,
which gives pulses of at most two photons exactly the right probabilities of 0,
1 and 2; what it leaves out is a pulse's third photon and any after it.  Its
extra photon is :IDENTICAL to the main one unless EXTRA-PHOTON says
otherwise.

By default every pulse is taken to be heralded.  With TRIES, a positive integer,
each is the first heralded one of that many tries, and holds nothing when none
was, as in a machine that keeps time.  The kept pulse passes SWITCHES switches,
each transmitting the share SWITCH-TRANSMISSION.

FEWEST-PHOTONS is as for MAKE-PHOTON-SOURCE.  Signals ARGUMENT-ERROR when the
light is too bright for that layer, whose g2 is at most 1/2."
  (let ((chance (check-fires 'heralded-source source)))
    (when tries (check-tries 'heralded-source tries))
    (unless (typep switches '(integer 0 1000))
      (argument-fail 'heralded-source 'switches switches "an integer from 0 to 1000"))
    (let ((passed (power (check-share 'heralded-source 'switch-transmission switch-transmission) switches))
          (found (if tries (any-of chance tries) 1d0)))
      (multiple-value-bind (mean pairs) (heralded-moments source)
        (unless (plusp (times mean passed))
          (argument-fail 'heralded-source 'source source "a pair source some of whose signal arrives"))
        (let ((g2 (/ (/ pairs mean) mean found)))
          (when (> g2 1/2)
            (argument-fail 'heralded-source 'source source
                           (format nil "a pair source whose pulses have a g2 of at most 1/2, not ~,3F" g2)))
          (handler-case
              (make-photon-source modes inputs :mean-photons (* mean passed found) :g2 g2
                                               :overlap (min 1d0 (heralded-overlap source))
                                               :extra-photon extra-photon :fewest-photons fewest-photons)
            (argument-error (c)
              (argument-fail 'heralded-source (argument-error-name c) (argument-error-value c)
                             (argument-error-expected c)))))))))

(defun squeeze-pairs (state source signal-modes herald-modes)
  "The Gaussian state STATE after the pair source SOURCE has put its light,
heralds and all, into the modes SIGNAL-MODES and HERALD-MODES, two lists with one
mode for each Schmidt mode of SOURCE, in the order of PAIR-SOURCE-WEIGHTS: the two
modes of each are squeezed together, and then lose what the efficiencies
of SOURCE lose.  The modes should hold the vacuum before.  A herald is then a
pattern of counts, or clicks, in HERALD-MODES by perfect detectors, and
nothing is left out; the photons of one pulse that share a network need one
copy of it for each Schmidt mode."
  (check-source 'squeeze-pairs source)
  (unless (gaussian-state-p state)
    (argument-fail 'squeeze-pairs 'state state "a Gaussian state"))
  (let* ((size (gaussian-modes state))
         (weights (%weights source))
         (count (length weights)))
    (check-mode-list 'squeeze-pairs 'signal-modes signal-modes size count)
    (check-mode-list 'squeeze-pairs 'herald-modes herald-modes size count)
    (when (intersection signal-modes herald-modes)
      (argument-fail 'squeeze-pairs 'herald-modes herald-modes "modes that aren't in SIGNAL-MODES"))
    (let ((network (identity-matrix size))
          (half (sqrt 0.5d0))
          (s (sqrt (%signal-efficiency source)))
          (h (sqrt (%herald-efficiency source))))
      ;; Two modes squeezed alike but for the sign, on a balanced beam splitter,
      ;; hold pairs: a mode's weight l is tanh^2 of the squeezing.
      (loop for l in weights
            for i in signal-modes
            for j in herald-modes
            for root = (sqrt l)
            for squeezing = (/ (log (/ (+ 1 root) (- 1 root))) 2)
            do (setf state (squeeze (squeeze state i squeezing) j (- squeezing))
                     (aref network i i) (complex (* s half) 0d0)
                     (aref network i j) (complex (* s half) 0d0)
                     (aref network j i) (complex (* h half) 0d0)
                     (aref network j j) (complex (- (* h half)) 0d0)))
      (apply-network state network))))
