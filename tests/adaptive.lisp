;;;; tests/adaptive.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; Tests of the adaptive layer (ROADMAP.md, 0.7.0).  The reference takes the
;;; steps one after another, as the machine does: the state is a polynomial in
;;; the creation operators of every mode, internal states and lost light
;;; included; a network replaces each operator by a sum, and a detector keeps
;;; the terms that agree with what it reports.  It never forms the network of a
;;; whole path, which is what the layer rests on.  The law of the sampler is
;;; carried through its splitters and losses without drawing.
;;;
;;; The helpers come from tests/matrices.lisp, tests/photons.lisp,
;;; tests/sampling.lisp, tests/sources.lisp and tests/gaussian.lisp, as those
;;; files' headers say.

;;; ------------------------------------------------------------------
;;; The reference: one step after another
;;;
;;; A term is a sorted list of labels, one for each photon, under which a hash
;;; table holds its coefficient.  The label of mode M and internal state L of
;;; DEPTH is M DEPTH + L, and lost light has the labels after those.

(defun photons-moved (terms image)
  "TERMS with every label replaced by what IMAGE, a function, gives for it: a
list of (label . amplitude)."
  (let ((result (make-hash-table :test #'equal)))
    (maphash (lambda (labels coefficient)
               (labels ((walk (rest done product)
                          (if (null rest)
                              (add-term result (sort (copy-list done) #'<) product)
                              (loop for (label . amplitude) in (funcall image (first rest))
                                    do (walk (rest rest) (cons label done) (* product amplitude))))))
                 (walk labels '() coefficient)))
             terms)
    result))

(defun terms-norm (terms)
  "The squared norm of the state TERMS."
  (let ((sum 0d0))
    (maphash (lambda (labels coefficient)
               (incf sum (* (expt (abs coefficient) 2)
                            (loop for label in (remove-duplicates labels)
                                  for product = (factorial (count label labels))
                                    then (* product (factorial (count label labels)))
                                  finally (return (if labels product 1))))))
             terms)
    sum))

(defun first-terms (input states depth)
  "The normalised state of photons in the modes of INPUT with the internal
STATES, lists of DEPTH components."
  (let ((terms (make-hash-table :test #'equal)))
    (setf (gethash '() terms) #C(1d0 0d0))
    (loop for mode in (loop for n in input for m from 0 nconc (make-list n :initial-element m))
          for state in states
          do (let ((next (make-hash-table :test #'equal)))
               (maphash (lambda (labels coefficient)
                          (loop for z in state for l from 0
                                unless (zerop z)
                                  do (add-term next (sort (cons (+ (* mode depth) l) (copy-list labels)) #'<) (* z coefficient))))
                        terms)
               (setf terms next)))
    (let ((norm (sqrt (terms-norm terms))) (result (make-hash-table :test #'equal)))
      (maphash (lambda (labels coefficient) (setf (gethash labels result) (/ coefficient norm))) terms)
      result)))

(defun reported (labels modes depth detection)
  "What detectors of the type DETECTION report in MODES for the term LABELS."
  (loop for m in modes
        for n = (count-if (lambda (label) (= m (floor label depth))) labels)
        collect (if (eq detection :threshold) (min n 1) n)))

(defun step-by-step (program terms depth)
  "The probabilities of what the detectors of PROGRAM report for the state
TERMS, as a hash table by pattern, one step after another."
  (let* ((modes (adaptive-program-modes program))
         (detection (adaptive-program-detection program))
         (table (make-hash-table :test #'equal))
         (next-label (* modes depth)))
    (labels ((through (terms network to)
               ;; the modes TO through NETWORK, its lost light into new modes
               (let* ((size (length to)) (whole (if (unitaryp network) network (loss-dilation network)))
                      (base next-label))
                 (incf next-label (* size depth))
                 (photons-moved
                  terms
                  (lambda (label)
                    (multiple-value-bind (mode l) (floor label depth)
                      (let ((b (and (< mode modes) (position mode to))))
                        (if (null b)
                            (list (cons label 1d0))
                            (loop for a below (array-dimension whole 0)
                                  for z = (aref whole a b)
                                  when (> (abs z) 1d-14)
                                    collect (cons (if (< a size)
                                                      (+ (* (nth a to) depth) l)
                                                      (+ base (* (- a size) depth) l))
                                                  z)))))))))
             (parts (terms modes)
               ;; an alist from a report on MODES to the terms that give it
               (let ((parts '()))
                 (maphash (lambda (labels coefficient)
                            (let* ((report (reported labels modes depth detection))
                                   (part (or (assoc report parts :test #'equal)
                                             (first (push (cons report (make-hash-table :test #'equal)) parts)))))
                              (setf (gethash labels (cdr part)) coefficient)))
                          terms)
                 parts))
             (walk (terms steps record read)
               (if (null steps)
                   (loop with rest = (set-difference (loop for m below modes collect m) read)
                         for (report . part) in (parts terms rest)
                         do (incf (gethash (loop for m below modes
                                                 collect (if (member m read)
                                                             (nth (position m read) record)
                                                             (nth (position m rest) report)))
                                           table 0d0)
                                  (terms-norm part)))
                   (destructuring-bind (&key ((:read modes-read)) transmission to network) (first steps)
                     (loop for (report . part) in (parts terms modes-read)
                           do (let* ((record (append record report))
                                     (read (append read modes-read))
                                     (waiting (set-difference (loop for m below modes collect m) read))
                                     (chosen (and to (funcall network record)))
                                     (part (if (= transmission 1)
                                               part
                                               (through part (scaled (identity-matrix (length waiting)) (sqrt transmission))
                                                        waiting))))
                                (walk (if chosen (through part chosen to) part) (rest steps) record read)))))))
      (walk (through terms (adaptive-program-network program) (loop for m below modes collect m))
            (adaptive-program-steps program) '() '())
      table)))

;;; ------------------------------------------------------------------
;;; Random programs

(defun record-number (record)
  "A number for the list of counts RECORD, another for every other short one."
  (reduce (lambda (sum n) (+ (* 11 sum) n 1)) record :initial-value 0))

(defun random-program (prng modes steps lossy detection)
  "A program of MODES modes with at most STEPS random steps, whose networks are
random unitaries, or with LOSSY random contractions, that depend on the whole
record.  One in five gives NIL for some records, and one in five has no network."
  (let ((left (loop for m below modes collect m)) (seed (prng-below prng (expt 2 30))) (plists '()))
    (flet ((some-modes (n)
             (loop repeat n
                   collect (let ((m (nth (prng-below prng (length left)) left))) (setf left (remove m left)) m)))
           (network (seed size)
             (if lossy (random-contraction (make-prng seed) size) (haar seed size))))
      (loop for number below steps
            while (> (length left) 1)
            do (let* ((read (some-modes (1+ (prng-below prng (min 2 (1- (length left)))))))
                      (waiting left)
                      (to (if (zerop (prng-below prng 5)) '() (some-modes (1+ (prng-below prng (length left))))))
                      (base (+ seed (* 1000003 number)))
                      (quiet (zerop (prng-below prng 5))))
                 (setf left waiting)
                 (push (list :read read :to to
                             :transmission (if (and lossy (zerop (prng-below prng 2))) (prng-float prng) 1)
                             :network (and to
                                           (lambda (record)
                                             (if (and quiet (evenp (reduce #'+ record)))
                                                 nil
                                                 (network (+ base (record-number record)) (length to))))))
                       plists)))
      (make-adaptive-program (network (+ seed 7) modes) (reverse plists) :detection detection))))

(defun table-matches-p (distribution table tolerance)
  "True when DISTRIBUTION is the hash TABLE of probabilities within TOLERANCE,
patterns that either leaves out counting as 0."
  (let ((listed (table-of distribution)))
    (and (every (lambda (e) (<= (abs (- (cdr e) (gethash (car e) table 0d0))) tolerance)) distribution)
         (loop for pattern being the hash-keys of table using (hash-value p)
               always (<= (abs (- p (gethash pattern listed 0d0))) tolerance)))))

;;; ------------------------------------------------------------------
;;; Probabilities

(deftest one-path-is-one-network
    (:suite adaptive :trials 60 :evidence (:max-failure-rate 1/15)
     :claim "For 1 to 3 photons, identical or partly distinguishable, in random programs of 1 to 3 steps, with and without loss, counted or clicking, ADAPTIVE-DISTRIBUTION is the distribution that taking the steps one after another gives, within 1e-12, and sums to 1")
  (with-factors ((modes (integers 2 4)) (photons (integers 1 3)) (steps (integers 1 3)) (lossy (one-of '(nil t)))
                 (alike (one-of '(nil t))) (detection (one-of (detection-types))) (seed (seeds)))
    (let* ((prng (make-prng seed))
           (steps (if lossy (min steps 2) steps))
           (program (random-program prng modes steps lossy detection))
           (input (random-input prng modes photons))
           (depth (if alike 1 2))
           (states (if alike (make-list photons :initial-element '(1)) (random-states prng photons 2)))
           (gram (if alike nil (gram-matrix states)))
           (distribution (adaptive-distribution program input :gram gram))
           (reference (step-by-step program (first-terms input states depth) depth)))
      (expect (table-matches-p distribution reference 1d-12) (format nil "~S ~S" program input))
      (expect (< (abs (- 1 (total-probability distribution))) 1d-12) "the total")
      (expect (sorted-by-pattern-p distribution) "the order")
      (loop repeat 3
            do (let ((pattern (car (nth (prng-below prng (length distribution)) distribution))))
                 (expect (<= (abs (- (adaptive-probability program input pattern :gram gram) (gethash pattern reference 0d0)))
                             1d-12)
                         (format nil "one outcome, ~S ~S" program pattern)))))))

(deftest sources-in-programs
    (:suite adaptive :trials 25 :evidence (:max-failure-rate 1/6)
     :claim "For two pulses of a photon source with random figures, the distribution is the mixture over every set of photons they can hold, each taken step by step, within 1e-12; and with FEWEST-PHOTONS the part of it with that many over its sum, single outcomes included")
  (with-factors ((lossy (one-of '(nil t))) (detection (one-of (detection-types))) (fewest (integers 0 2)) (seed (seeds)))
    (let* ((prng (make-prng seed)) (modes 3)
           (program (random-program prng modes 1 lossy detection)))
      (multiple-value-bind (source inputs mean g2 overlap kind) (random-source prng modes 2)
        (let ((table (make-hash-table :test #'equal)))
          (map-reference-sets
           (lambda (weight counts states)
             (maphash (lambda (pattern p) (incf (gethash pattern table 0d0) (* weight p)))
                      (step-by-step program (first-terms (spread counts inputs modes) states 5) 5)))
           2 mean g2 overlap kind)
          (let* ((whole (sort (loop for pattern being the hash-keys of table using (hash-value p) collect (cons pattern p))
                              #'pattern-before-p :key #'car))
                 (enough (total-probability (remove-if (lambda (e) (< (reduce #'+ (car e)) fewest)) whole))))
            (expect (< (abs (- 1 (total-probability whole))) 1d-12) "the reference sums to 1")
            (when (> enough 1d-3)
              (let* ((reference (table-of (kept-only whole fewest)))
                     (source (if (zerop fewest)
                                 source
                                 (make-photon-source modes inputs :mean-photons mean :g2 g2 :overlap overlap
                                                                  :extra-photon kind :fewest-photons fewest)))
                     (distribution (adaptive-distribution program source))
                     (pattern (car (nth (prng-below prng (length distribution)) distribution))))
                (expect (table-matches-p distribution reference 1d-12) (format nil "~S ~S" program source))
                (expect (<= (abs (- (adaptive-probability program source pattern) (gethash pattern reference 0d0))) 1d-12)
                        (format nil "~S ~S ~S" program source pattern))))))))))

(defun pattern-before-p (a b)
  "True when the pattern A comes before B: fewer photons first, then the larger
count in the earliest mode where they differ."
  (let ((na (reduce #'+ a)) (nb (reduce #'+ b)) (at (mismatch a b)))
    (or (< na nb) (and (= na nb) at (> (nth at a) (nth at b))))))

(deftest gaussian-light-in-programs
    (:suite adaptive :trials 25 :evidence (:max-failure-rate 1/6)
     :claim "Squeezed and displaced light in programs without loss gives counts of up to 3 photons the probabilities of its Fock expansion taken step by step, within 1e-10; the clicks of a program, lossy or not, are the counts of the program that hears of clicks only, but for the photons left out")
  (with-factors ((lossy (one-of '(nil t))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (modes 3))
      (multiple-value-bind (squeezings phases displacements) (draw-preparation prng modes)
        (let* ((squeezings (mapcar (lambda (r) (/ r 2)) squeezings))
               (displacements (mapcar (lambda (b) (/ b 2)) displacements))
               (light (prepared-state squeezings phases displacements (identity-matrix modes)))
               (amplitudes (mapcar #'mode-amplitudes squeezings phases displacements))
               (program (random-program prng modes 2 nil :number-resolving)))
          (multiple-value-bind (distribution left) (adaptive-distribution program light :photons 3)
            (expect (< (abs (- 1 left (total-probability distribution))) 1d-12) "what is left out")
            (loop for n from 0 to 3
                  do (let ((terms (make-hash-table :test #'equal)))
                       (dolist (input (output-patterns modes n))
                         ;; a Fock state is its monomial over the root of its factorials
                         (setf (gethash (loop for k in input for m from 0 nconc (make-list k :initial-element m)) terms)
                               (/ (input-amplitude amplitudes input)
                                  (sqrt (coerce (reduce #'* (mapcar #'factorial input)) 'double-float)))))
                       (expect (table-matches-p (remove n distribution :test-not #'= :key (lambda (e) (reduce #'+ (car e))))
                                                (step-by-step program terms 1) 1d-10)
                               (format nil "~D photons of ~S" n program))))
            (let ((pattern (car (nth (prng-below prng (length distribution)) distribution))))
              (expect-equal (pattern-probability distribution pattern) (adaptive-probability program light pattern))))
          (let* ((clicking (random-program prng modes 2 lossy :threshold))
                 (counting (make-adaptive-program
                            (adaptive-program-network clicking)
                            (loop for step in (adaptive-program-steps clicking)
                                  collect (let ((network (getf step :network)))
                                            (list* :network (and network
                                                                 (lambda (record)
                                                                   (funcall network (mapcar (lambda (n) (min n 1)) record))))
                                                   (loop for (key value) on step by #'cddr
                                                         unless (eq key :network) append (list key value))))))))
            (multiple-value-bind (counts left) (adaptive-distribution counting light :photons 7)
              (multiple-value-bind (clicks error) (adaptive-distribution clicking light)
                (expect-equal 8 (length clicks))
                (expect (< error 1d-10))
                (expect (< (abs (- 1 (total-probability clicks))) 1d-11))
                (loop for (pattern . p) in (detect-distribution counts :threshold)
                      do (let ((q (pattern-probability clicks pattern)))
                           (expect (<= (- p 1d-11) q (+ p left 1d-11)) (format nil "~S: ~S and ~S, ~S left" pattern p q left))
                           (expect-equal q (adaptive-probability clicking light pattern))))))))))))

(deftest later-steps-change-no-earlier-reading
    (:suite adaptive :trials 40 :evidence (:max-failure-rate 1/10)
     :claim "What the first step reads has the same distribution whatever the steps do afterwards, within 1e-12: a choice made later never reaches back")
  (with-factors ((modes (integers 3 4)) (photons (integers 1 3)) (lossy (one-of '(nil t))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (input (random-input prng modes photons))
           (program (random-program prng modes 2 lossy :number-resolving))
           (read (getf (first (adaptive-program-steps program)) :read)))
      (expect (close-distributions-p
               (marginal-distribution (lossy-output-distribution (adaptive-program-network program) input) read)
               (let ((whole (adaptive-distribution program input)))
                 (marginal-distribution (append whole
                                                ;; a table without loss lists no smaller patterns
                                                (loop for p in (output-patterns modes photons :at-most t)
                                                      unless (assoc p whole :test #'equal) collect (cons p 0d0)))
                                        read))
               1d-12)
              (format nil "~S ~S" program input)))))

(deftest feed-forward-by-hand (:suite adaptive :claim "Known answers: a photon seen in the first of two modes is put back in place by a swap that waits for it, so mode 2 always clicks; a wait that keeps one photon in four leaves it with that probability; and ADAPTIVE-NETWORK is the product of the choices made")
  (flet ((swap (record) (if (equal record '(1)) (permutation-matrix '(1 0)) nil)))
    ;; one photon split between modes 0 and 1, another in mode 2: when mode 0
    ;; reads 1, modes 1 and 2 swap
    (let* ((u (embed-unitary (balanced) '(0 1) 3))
           (program (make-adaptive-program u (list (list :read '(0) :to '(1 2) :network #'swap)))))
      (expect (close-supports-p '(((1 1 0) . 0.5d0) ((0 1 1) . 0.5d0)) (adaptive-distribution program '(1 0 1)) 1d-15))
      (expect (close-p (matrix* (embed-unitary (permutation-matrix '(1 0)) '(1 2) 3) u) (adaptive-network program '(1 1 0))))
      (expect (same-entries-p u (adaptive-network program '(0 1 1))))
      (expect-equal '((1 1 0) (0 1 1)) (remove-duplicates (adaptive-samples program '(1 0 1) 40 :random-state (make-random-stream 1))
                                                          :test #'equal)
                    :test (lambda (a b) (null (set-exclusive-or a b :test #'equal)))))
    (let ((waiting (make-adaptive-program (identity-matrix 2) '((:read (0) :transmission 1/4)))))
      (expect (close-distributions-p '(((1 0) . 0.75d0) ((0 1) . 0d0) ((1 1) . 0.25d0))
                                     (support-and-zeros (adaptive-distribution waiting '(1 1)) '((1 0) (0 1) (1 1))) 1d-15))
      (expect-equal #C(0.5d0 0d0) (aref (adaptive-network waiting '(1 0)) 1 1))
      (expect-equal 0d0 (adaptive-probability waiting '(1 1) '(1 2)) :description "no photons from nowhere"))
    (expect-equal '(((1 0) . 1d0) ((0 0) . 0d0))
                  (support-and-zeros (adaptive-distribution
                                      (make-adaptive-program (identity-matrix 2) (list (list :read '(0) :transmission 1/10000000000000000000000000000000)))
                                      '(1 1))
                                     '((1 0) (0 0)))
                  :description "a wait that nothing outlives")
    (expect-equal 0d0 (adaptive-probability (make-adaptive-program (balanced) '() :detection :threshold) '(1 0) '(1 1))
                  :description "no clicks from nowhere")))

(defun support-and-zeros (distribution patterns)
  "The probabilities DISTRIBUTION gives PATTERNS, as a distribution."
  (mapcar (lambda (p) (cons p (pattern-probability distribution p))) patterns))

;;; ------------------------------------------------------------------
;;; Samples: the sampler's own law
;;;
;;; The layer's splitters draw with one uniform number each, the outcome rising
;;; with it, so the probability of each outcome is found by bisection.  Nothing
;;; is drawn: the whole law of a run's state goes through every gate.

(defun copied-group (group)
  "A copy of GROUP that a gate can change."
  (cl-photonic/adaptive::make-group
   :columns (cl-photonic/adaptive::group-columns group) :states (cl-photonic/adaptive::group-states group)
   :depth (cl-photonic/adaptive::group-depth group)
   :counts (let* ((old (cl-photonic/adaptive::group-counts group)) (new (make-array (array-dimensions old))))
             (dotimes (i (array-total-size old) new) (setf (row-major-aref new i) (row-major-aref old i))))
   :lost (copy-list (cl-photonic/adaptive::group-lost group))))

(defun gate-outcomes (group gate)
  "Every state GROUP can be in after GATE with its probability, a list of (group
. probability)."
  (labels ((after (numbers)
             ;; GROUP after GATE with the uniform NUMBERS, and how many it took
             (let ((copy (copied-group group)) (taken 0) (rest numbers))
               (cl-photonic/adaptive::pass-gate copy gate (lambda () (incf taken) (if rest (pop rest) 1/2)))
               (values copy taken)))
           (kind (copy) (list (cl-photonic/adaptive::group-counts copy)
                              (mapcar #'cdr (cl-photonic/adaptive::group-lost copy))))
           (walk (fixed chance)
             ;; the outcomes whose first numbers are FIXED
             (multiple-value-bind (copy taken) (after fixed)
               (if (= taken (length fixed))
                   (list (cons copy chance))
                   (flet ((next (u) (kind (after (append fixed (list u) (make-list 8 :initial-element 0d0))))))
                     (loop with low = 0d0
                           for here = (next low)
                           for end = (if (equalp here (next (- 1 1d-16)))
                                         1d0
                                         (let ((in low) (out 1d0))
                                           (loop repeat 60
                                                 do (let ((u (/ (+ in out) 2)))
                                                      (if (and (< u 1) (equalp here (next u))) (setf in u) (setf out u))))
                                           out))
                           nconc (walk (append fixed (list low)) (* chance (- end low)))
                           until (= end 1d0)
                           do (setf low end)))))))
    (walk '() 1d0)))

(defun merged-law (law)
  "LAW, a list of (group . probability), with the groups that are in the same
state put together."
  (let ((merged '()))
    (loop for (group . p) in law
          do (let ((same (find-if (lambda (e)
                                    (and (equalp (cl-photonic/adaptive::group-counts (car e)) (cl-photonic/adaptive::group-counts group))
                                         (null (set-exclusive-or (cl-photonic/adaptive::group-lost (car e))
                                                                 (cl-photonic/adaptive::group-lost group) :test #'equalp))
                                         (= (length (cl-photonic/adaptive::group-lost (car e)))
                                            (length (cl-photonic/adaptive::group-lost group)))))
                                  merged)))
               (if same (incf (cdr same) p) (push (cons group p) merged))))
    merged))

(defun first-law (unitary modes columns states)
  "The law of a group's state after UNITARY, whose modes from MODES on hold lost
light: one photon in each of the input modes COLUMNS with internal STATES,
vectors, or none."
  (let* ((n (length columns)) (depth (if states (length (svref states 0)) 1)) (size (array-dimension unitary 0)))
    (loop for pattern in (output-patterns (* size depth) n)
          for rows = (loop for k in pattern for r from 0 nconc (make-list k :initial-element r))
          for amplitude = (let ((matrix (make-complex-matrix n n)))
                            (loop for r in rows for i from 0
                                  do (multiple-value-bind (mode l) (floor r depth)
                                       (dotimes (k n)
                                         (setf (aref matrix i k)
                                               (* (aref unitary mode (svref columns k))
                                                  (if states (svref (svref states k) l) 1))))))
                            (permanent matrix))
          for p = (/ (expt (abs amplitude) 2) (reduce #'* (mapcar #'factorial pattern)))
          when (> p 1d-20)
            collect (cons (let ((counts (make-array (list modes depth) :initial-element 0)) (lost '()))
                            (dolist (r rows)
                              (multiple-value-bind (mode l) (floor r depth)
                                (if (< mode modes)
                                    (incf (aref counts mode l))
                                    (push (cons (cl-photonic/adaptive::matrix-row unitary mode modes) l) lost))))
                            (cl-photonic/adaptive::make-group :columns columns :states states :depth depth
                                                              :counts counts :lost lost))
                          p))))

(defun sampler-law (program unitary columns states)
  "The distribution of the patterns that ADAPTIVE-SAMPLES draws from, for photons
in COLUMNS with internal STATES whose first network is UNITARY."
  (let* ((modes (adaptive-program-modes program))
         (detection (adaptive-program-detection program))
         (gates (cl-photonic/adaptive::gate-finder
                 (coerce (loop for m below modes collect (cl-photonic/adaptive::matrix-row unitary m modes)) 'simple-vector)))
         (table (make-hash-table :test #'equal)))
    (labels ((walk (law steps before unread)
               (if (null steps)
                   (loop for (group . p) in law
                         do (incf (gethash (cl-photonic/adaptive::groups-report (list group) modes detection) table 0d0) p))
                   (let ((records '()) (unread (set-difference unread (cl-photonic/adaptive::step-read (first steps)))))
                     (dolist (entry law)
                       (let* ((report (cl-photonic/adaptive::groups-report (list (car entry)) modes detection))
                              (record (append before (mapcar (lambda (m) (nth m report))
                                                             (cl-photonic/adaptive::step-read (first steps)))))
                              (known (assoc record records :test #'equal)))
                         (if known (push entry (cdr known)) (push (list record entry) records))))
                     (loop for (record . part) in records
                           do (dolist (gate (funcall gates record before (first steps) (sort (copy-list unread) #'<)))
                                (setf part (merged-law
                                            (loop for (group . p) in part
                                                  nconc (loop for (after . q) in (gate-outcomes group gate)
                                                              when (> (* p q) 1d-18) collect (cons after (* p q)))))))
                              (walk part (rest steps) record unread))))))
      (walk (first-law unitary modes columns states) (cl-photonic/adaptive::%steps program) '()
            (loop for m below modes collect m)))
    table))

(deftest splitter-by-splitter-is-exact
    (:suite adaptive :trials 16 :evidence (:max-failure-rate 1/5)
     :claim "The law that ADAPTIVE-SAMPLES draws from, carried through every splitter, swap and loss of the later networks without drawing, is the exact distribution within 1e-11: 2 or 3 photons, identical or with internal states, with and without loss, counted or clicking")
  (with-factors ((lossy (one-of '(nil t))) (alike (one-of '(nil t))) (detection (one-of (detection-types))) (seed (seeds)))
    (let* ((prng (make-prng seed)) (modes 3) (photons (if (or lossy (not alike)) 2 3))
           (program (random-program prng modes 2 lossy detection))
           (input (distinct-input prng modes photons))
           (states (if alike nil (random-states prng photons 2)))
           (gram (and states (gram-matrix states)))
           (network (adaptive-program-network program))
           (table (sampler-law program (if lossy (loss-dilation network) network)
                               (coerce (occupied-modes input) 'simple-vector)
                               (and states (map 'simple-vector (lambda (s) (coerce s 'simple-vector)) states)))))
      (expect (table-matches-p (adaptive-distribution program input :gram gram) table 1d-11)
              (format nil "~S ~S" program input)))))

(deftest exact-with-swaps-and-dark-ways (:suite adaptive :claim "The law ADAPTIVE-SAMPLES draws from is exact within 1e-11 too when a later network only swaps modes, and when it is lossy and lets no light through on one or two of its three ways, or on any: 3 photons in 4 modes")
  (let* ((first (haar 11 4)) (u (haar 12 3)) (v (haar 13 3))
         (square (lambda (rows) (make-complex-matrix 3 3 :initial-contents rows))))
    (dolist (case (list '(:swap (0 1 0) (1 0 0) (0 0 1)) '(:cycle (0 1 0) (0 0 1) (1 0 0)) '(:reverse (0 0 1) (0 1 0) (1 0 0))
                        '(:ways 9/10 2/5 0) '(:ways 0 7/10 7/10) '(:ways 0 4/5 0) '(:ways 0 0 3/5) '(:ways 1 0 1/2) '(:ways 0 0 0)
                        '(:barred (1 0 0) (0 1/2 0) (0 0 0))))
      (let* ((network (if (eq (first case) :ways)
                          (matrix* u (matrix* (funcall square (loop for x in (rest case)
                                                                    for i from 0
                                                                    collect (loop for j below 3 collect (if (= i j) x 0))))
                                              v))
                          (funcall square (rest case))))
             (program (make-adaptive-program first (list (list :read '(1) :to '(3 0 2) :network (constantly network))))))
        (expect (table-matches-p (adaptive-distribution program '(1 1 0 1))
                                 (sampler-law program first (vector 0 1 3) nil) 1d-11)
                (format nil "~S" case))))))

(deftest adaptive-samples-fit
    (:suite adaptive :trials 1
     :claim "Samples of programs fit the exact distributions by Pearson's test: identical, partly distinguishable and bunched photons, clicks, loss before and between the steps, a photon source with and without a rule on its photons, and photons that need the whole table; 4000 samples a case, family-wise alpha 10^-6 (Bonferroni)")
  (with-factors ((seed (seeds)))
    (let* ((prng (make-prng seed)) (stream (make-random-stream seed)) (substitutions '())
           (source (make-photon-source 4 '(0 1 3) :mean-photons 0.8d0 :g2 0.2d0 :overlap 0.8d0))
           (loose (make-photon-source 4 '(0 2) :mean-photons 0.5d0 :g2 0.1d0 :overlap 0.6d0 :extra-photon :identical))
           (picky (make-photon-source 4 '(0 2) :mean-photons 0.5d0 :g2 0.1d0 :overlap 0.6d0 :extra-photon :identical
                                               :fewest-photons 2)))
      (flet ((sampled (label lossy detection light &optional gram)
               ;; the picky source draws every run again that reports fewer
               ;; than two photons, so a program that seldom reports as many,
               ;; or never, would take very long
               (let ((program (loop for program = (random-program prng 4 2 lossy detection)
                                    until (or (not (eq light picky))
                                              (< 1/50 (loop for (pattern . p) in (adaptive-distribution program loose)
                                                            when (>= (reduce #'+ pattern) 2) sum p)))
                                    finally (return program))))
                 (list label (adaptive-samples program light +chi-squared-samples+ :gram gram :random-state stream)
                       (adaptive-distribution program light :gram gram)))))
        (check-chi-squared
         (list (sampled :identical nil :number-resolving '(1 1 1 0))
               (sampled :bunched nil :number-resolving '(0 2 1 0))
               (sampled :clicks nil :threshold '(1 0 1 1))
               (sampled :lossy t :number-resolving '(1 1 0 1))
               (sampled :lossy-clicks t :threshold '(1 1 1 0))
               (sampled :distinguishable t :number-resolving '(1 1 0 1) (gram-matrix (random-states prng 3 2)))
               (sampled :source nil :number-resolving source)
               (sampled :lossy-source t :threshold source)
               (sampled :picky-source t :number-resolving picky)
               (capturing-substitutions (substitutions)
                 (sampled :table nil :number-resolving '(2 0 0 0) (uniform-gram-matrix 2 1/2)))))
        (expect-equal '((adaptive-samples :clifford-clifford :table)) substitutions)))))

(deftest policies-are-asked-once (:suite adaptive :claim "A step's function is called once for each record met in a call, with a fresh list, whatever the number of samples, and never for a record the light can't give")
  (let* ((asked '())
         (program (make-adaptive-program (haar 3 3)
                                         (list (list :read '(1) :to '(2 0)
                                                     :network (lambda (record)
                                                                (push (copy-list record) asked)
                                                                (setf (first record) :spoilt)
                                                                (haar (length asked) 2)))))))
    (adaptive-samples program '(1 1 0) 200 :random-state (make-random-stream 5))
    (expect-equal '((0) (1) (2)) (sort (copy-list asked) #'< :key #'first))
    (setf asked '())
    (adaptive-distribution program '(1 1 0))
    (expect-equal '((0) (1) (2)) (sort (copy-list asked) #'< :key #'first))
    (setf asked '())
    (adaptive-probability program '(1 1 0) '(1 0 1))
    (expect-equal '((0)) asked)))

;;; ------------------------------------------------------------------
;;; Limits, hostile arguments and exports

(deftest adaptive-limits (:suite adaptive :claim "The layer refuses what its docstrings say it refuses: steps that read a mode twice or act on one already read, networks of the wrong size or that amplify, light and patterns of other modes, Gaussian samples, and photons past the limits; and its readers give back what a program was made of")
  (let* ((u (haar 1 3))
         (step (list :read '(0) :transmission 1/2 :to '(2 1) :network (constantly (balanced))))
         (program (make-adaptive-program u (list step)))
         (clicks (make-adaptive-program u '() :detection :threshold)))
    (expect (adaptive-program-p program))
    (expect (not (adaptive-program-p u)))
    (expect-equal 3 (adaptive-program-modes program))
    (expect (same-entries-p u (adaptive-program-network program)))
    (expect-equal :threshold (adaptive-program-detection clicks))
    (expect-equal (list (list :read '(0) :transmission 0.5d0 :to '(2 1) :network (getf step :network)))
                  (adaptive-program-steps program))
    (expect-equal '((:read (2 0) :transmission 1d0 :to nil :network nil))
                  (adaptive-program-steps (make-adaptive-program u '((:read (2 0))))) :description "the order it was told")
    (expect (contains (with-plain-printing (princ-to-string program)) "3 modes, 1 step, number-resolving"))
    (expect-argument-error (network make-adaptive-program) (make-adaptive-program (make-complex-matrix 2 3) '()))
    (expect-argument-error (network make-adaptive-program) (make-adaptive-program (scaled u 2) '()))
    (expect-argument-error (detection make-adaptive-program) (make-adaptive-program u '() :detection nil))
    (dolist (steps (list '(0) '((:read)) '((:read ())) '((:read (3))) '((:read (0 0))) '((:read (0)) (:read (0)))
                         '((:read (0) :transmission 1.5)) '((:read (0) :transmission nil)) '((:read (0) :to (1)))
                         (list (list :read '(0) :network #'identity)) (list (list :read '(0) :to '(0) :network #'identity))
                         (list '(:read (1)) (list :read '(0) :to '(1) :network #'identity)) '((:read (0) :wait 1))
                         '((:read (0) . 1))))
      (expect-argument-error (steps make-adaptive-program) (make-adaptive-program u steps)))
    (flet ((choosing (network) (make-adaptive-program u (list (list :read '(0) :to '(1 2) :network (constantly network))))))
      (dolist (network (list 1 u (scaled (balanced) 2)))
        (expect-argument-error (network adaptive-distribution) (adaptive-distribution (choosing network) '(1 0 0)))
        (expect-argument-error (network adaptive-samples) (adaptive-samples (choosing network) '(1 0 0) 1))
        (expect-argument-error (network adaptive-network) (adaptive-network (choosing network) '(1 0 0)))))
    (expect-signals dimension-mismatch (adaptive-distribution program '(1 0)))
    (expect-signals dimension-mismatch (adaptive-probability program '(1 0 0) '(1 0)))
    (expect-signals dimension-mismatch (adaptive-samples program (make-photon-source 2 '(0)) 1))
    (expect-signals dimension-mismatch (adaptive-distribution program (vacuum-state 2) :photons 1))
    (expect-argument-error (pattern adaptive-probability) (adaptive-probability clicks '(1 1 0) '(2 0 0)))
    (expect-argument-error (photons adaptive-distribution) (adaptive-distribution program (vacuum-state 3)))
    (expect-argument-error (photons adaptive-distribution) (adaptive-distribution program '(1 0 0) :photons 1))
    (expect-argument-error (gram adaptive-distribution)
                           (adaptive-distribution program (make-photon-source 3 '(0)) :gram (identity-matrix 1)))
    (expect-argument-error (gram adaptive-samples)
                           (adaptive-samples program (make-photon-source 3 '(0)) 1 :gram (identity-matrix 1)))
    (expect-argument-error (light adaptive-samples) (adaptive-samples program (vacuum-state 3) 1))
    (expect-argument-error (light adaptive-distribution)
                           (adaptive-distribution (make-adaptive-program (make-complex-matrix 3 3) '())
                                                  (make-photon-source 3 '(0) :fewest-photons 1)))
    (expect-argument-error (light adaptive-samples)
                           (adaptive-samples (make-adaptive-program (make-complex-matrix 3 3) '())
                                             (make-photon-source 3 '(0) :fewest-photons 1) 1))
    (expect-argument-error (count adaptive-samples) (adaptive-samples program '(1 0 0) -1))
    (expect-equal '() (adaptive-samples program '(1 0 0) 0))
    (expect-equal '((0 0 0)) (adaptive-samples program '(0 0 0) 1))
    (expect-equal '(() ()) (adaptive-samples (make-adaptive-program (identity-matrix 0) '()) '() 2))
    (let ((*photon-limit* 2) (*distinguishability-limit* 2))
      (expect-signals photon-limit-exceeded (adaptive-distribution clicks '(1 1 1)))
      (expect-signals photon-limit-exceeded (adaptive-samples clicks '(1 1 1) 1))
      (expect-signals photon-limit-exceeded (adaptive-distribution clicks (make-photon-source 3 '(0 1 2)))))
    (let ((*distinguishability-limit* 2))
      (expect-signals photon-limit-exceeded (adaptive-distribution program '(1 1 1)))
      (expect-equal 1 (length (adaptive-samples program '(1 1 1) 1 :gram (uniform-gram-matrix 3 1/2)))))))

(defun adaptive-hostile-calls (x)
  "One call of each adaptive operator with X in a place that wants something
else."
  (let* ((u (haar 1 2)) (program (make-adaptive-program u (list (list :read '(0) :to '(1) :network (constantly nil))))))
    (list (lambda () (make-adaptive-program x '())) (lambda () (make-adaptive-program u x))
          (lambda () (make-adaptive-program u (list x))) (lambda () (make-adaptive-program u '() :detection x))
          (lambda () (make-adaptive-program u (list (list :read x))))
          (lambda () (make-adaptive-program u (list (list :read '(0) :transmission x))))
          (lambda () (make-adaptive-program u (list (list :read '(0) :to x :network #'identity))))
          (lambda () (make-adaptive-program u (list (list :read '(0) :to '(1) :network x))))
          (lambda () (adaptive-distribution (make-adaptive-program u (list (list :read '(0) :to '(1) :network (constantly x))))
                                            '(1 0)))
          (lambda () (adaptive-program-modes x)) (lambda () (adaptive-program-network x)) (lambda () (adaptive-program-steps x))
          (lambda () (adaptive-program-detection x))
          (lambda () (adaptive-network x '(1 0))) (lambda () (adaptive-network program x))
          (lambda () (adaptive-probability x '(1 0) '(1 0))) (lambda () (adaptive-probability program x '(1 0)))
          (lambda () (adaptive-probability program '(1 0) x)) (lambda () (adaptive-probability program '(1 0) '(1 0) :gram x))
          (lambda () (adaptive-distribution x '(1 0))) (lambda () (adaptive-distribution program x))
          (lambda () (adaptive-distribution program '(1 0) :gram x))
          (lambda () (adaptive-distribution program (vacuum-state 2) :photons x))
          (lambda () (adaptive-samples x '(1 0) 1)) (lambda () (adaptive-samples program x 1))
          (lambda () (adaptive-samples program '(1 0) x)) (lambda () (adaptive-samples program '(1 0) 1 :gram x))
          (lambda () (adaptive-samples program '(1 0) 1 :random-state x)))))

(deftest adaptive-hostile-arguments (:suite adaptive :claim "Every operator of the adaptive layer, given each hostile argument, returns or signals a PHOTONIC-ERROR, never another error")
  (dolist (x (hostile-values))
    (dolist (call (adaptive-hostile-calls x))
      (expect-equal :fine
                    (handler-case (progn (funcall call) :fine)
                      (photonic-error () :fine)
                      (error (c) (list :other-error (type-of c))))
                    :description (let ((*print-circle* t)) (format nil "with ~S" x))))))

(deftest every-adaptive-export-is-covered (:suite adaptive :claim "Every symbol the adaptive package exports is one this suite tests, and each function has a docstring")
  (let ((named '(adaptive-program adaptive-program-p make-adaptive-program adaptive-program-modes adaptive-program-network
                 adaptive-program-steps adaptive-program-detection adaptive-network adaptive-probability
                 adaptive-distribution adaptive-samples)))
    (expect-equal (sort (mapcar #'symbol-name (external-symbols (find-package '#:cl-photonic/adaptive))) #'string<)
                  (sort (mapcar #'symbol-name named) #'string<))
    (dolist (symbol (rest named))
      (expect (stringp (documentation symbol 'function)) (format nil "~S has a docstring" symbol)))
    (expect (stringp (documentation 'adaptive-program 'type)))))
