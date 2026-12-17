;;;; tests/statistics.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(in-package #:cl-photonic/tests)

;;; The one-sample Kolmogorov-Smirnov test, for the test of the Haar
;;; distribution (tests/matrices.lisp).  cl-falsify has Fisher's exact test,
;;; permutation tests and the bootstrap, but no goodness-of-fit test against
;;; a continuous distribution, so the test lives here.  A test of its own,
;;; KOLMOGOROV-TAIL-KNOWN, checks it against published critical values.

(defun kolmogorov-tail (x)
  "Q(X) = P(K > X) for the Kolmogorov distribution K, the
limiting distribution of sqrt(N) D_N: 2 sum_{k>=1} (-1)^(k-1)
exp(-2 k^2 X^2).  For X below 1 that series converges slowly, so
there it is computed from the equivalent theta-function form 1 -
(sqrt(2 pi)/X) sum_{k>=1} exp(-(2k-1)^2 pi^2 / (8 X^2))."
  (let ((x (coerce x 'double-float))
        (p (coerce pi 'double-float)))
    ;; EXP of a large negative number underflows to an error on some
    ;; implementations (CLISP, ABCL) instead of returning zero.
    (flet ((safe-exp (a) (if (< a -700d0) 0d0 (exp a))))
      (cond ((<= x 0.2d0) 1d0)        ; Q(0.2) = 1 - 2e-27
            ((< x 1d0)
             (- 1d0 (* (/ (sqrt (* 2 p)) x)
                       (loop for k from 1 to 10
                             sum (safe-exp (- (/ (* (expt (- (* 2 k) 1) 2) p p)
                                            (* 8 x x))))))))
            (t
             (* 2 (loop for k from 1 to 100
                        sum (* (if (oddp k) 1 -1) (safe-exp (* -2 k k x x))))))))))

(defun ks-test (samples cdf)
  "The one-sample Kolmogorov-Smirnov test of SAMPLES, a list of reals,
against the continuous distribution function CDF.  Returns the statistic
D = sup |F_N(x) - F(x)| and its p-value, Q((sqrt N + 0.12 + 0.11/sqrt N) D),
Stephens' approximation (J. Roy. Statist. Soc. B 32, 1970), good to a few
per cent of the p-value for N of 35 or more."
  (let* ((sorted (sort (map 'vector (lambda (x) (coerce x 'double-float)) samples) #'<))
         (n (length sorted))
         (d 0d0))
    (dotimes (i n)
      (let ((f (funcall cdf (aref sorted i))))
        (setf d (max d (- (/ (1+ i) n) f) (- f (/ i n))))))
    (let ((root (sqrt (coerce n 'double-float))))
      (values d (kolmogorov-tail (* (+ root 0.12d0 (/ 0.11d0 root)) d))))))

(defun beta-1-cdf (n)
  "The distribution function of Beta(1, N-1), 1 - (1 - x)^(N-1) on [0, 1],
the law of |U_ij|^2 for a Haar-random N x N unitary U (N >= 2)."
  (lambda (x) (- 1 (expt (- 1 (min 1d0 (max 0d0 x))) (1- n)))))

(defun uniform-phase-cdf (x)
  "The distribution function of a phase uniform on (-pi, pi]."
  (let ((p (coerce pi 'double-float)))
    (/ (+ (min p (max (- p) x)) p) (* 2 p))))

;;; Pearson's chi-squared goodness-of-fit test, for the samplers
;;; (tests/sampling.lisp): a sample of output patterns against an exact
;;; distribution.  Its tail is the regularised upper incomplete gamma
;;; function, by its power series below a + 1 and by its continued fraction
;;; above (Lentz's method), the standard pair of expansions (Abramowitz and
;;; Stegun, 6.5.29 and 6.5.31).  A test of its own, CHI-SQUARED-TAIL-KNOWN,
;;; checks it against published critical values.

(defun log-gamma-half (k)
  "ln Gamma(K/2) for a positive integer K, exactly as a sum of logarithms:
Gamma(1) = 1, Gamma(1/2) = sqrt(pi), Gamma(a + 1) = a Gamma(a)."
  (let ((a (if (evenp k) 1 1/2))
        (sum (if (evenp k) 0d0 (* 0.5d0 (log (coerce pi 'double-float))))))
    (loop while (< a (/ k 2))
          do (incf sum (log (coerce a 'double-float)))
             (incf a))
    sum))

(defun chi-squared-tail (x df)
  "P(X > X) for X chi-squared with the positive integer DF degrees of
freedom: Q(DF/2, X/2), the regularised upper incomplete gamma function."
  (let* ((a (/ df 2d0))
         (x (/ (coerce x 'double-float) 2)))
    (flet ((safe-exp (y) (if (< y -700d0) 0d0 (exp y))))
      (cond ((<= x 0d0) 1d0)
            ((< x (+ a 1))
             (let ((term (/ 1 a)) (sum (/ 1 a)) (ap a))
               (loop repeat 1000
                     do (incf ap)
                        (setf term (* term (/ x ap)))
                        (incf sum term)
                     until (< term (* sum 1d-16)))
               (- 1 (* sum (safe-exp (- (* a (log x)) x (log-gamma-half df)))))))
            (t
             (let* ((tiny 1d-300)
                    (b (+ x 1 (- a)))
                    (c (/ 1 tiny))
                    (d (/ 1 b))
                    (h d))
               (loop for i from 1 to 1000
                     do (let ((an (* (- i) (- i a))))
                          (incf b 2)
                          (setf d (+ (* an d) b))
                          (when (< (abs d) tiny) (setf d tiny))
                          (setf c (+ b (/ an c)))
                          (when (< (abs c) tiny) (setf c tiny))
                          (setf d (/ 1 d))
                          (let ((delta (* d c)))
                            (setf h (* h delta))
                            (when (< (abs (- delta 1)) 1d-16) (loop-finish)))))
               (* h (safe-exp (- (* a (log x)) x (log-gamma-half df))))))))))

(defun chi-squared-test (samples distribution)
  "Pearson's test of SAMPLES, a list of output patterns, against
DISTRIBUTION, an alist (pattern . probability).  Patterns whose expected
count is below 5 are pooled into one bin, which is merged with the
smallest other bin when its own expected count is below 5.  Returns the
p-value, the statistic and the degrees of freedom; the p-value is 0 when
a pattern of probability zero, or one DISTRIBUTION doesn't list, occurs."
  (let ((n (length samples))
        (observed (make-hash-table :test #'equal))
        (bins '())
        (pooled-e 0d0) (pooled-o 0))
    (dolist (s samples) (incf (gethash s observed 0)))
    (dolist (entry distribution)
      (let ((e (* n (cdr entry)))
            (o (gethash (car entry) observed 0)))
        (remhash (car entry) observed)
        (cond ((and (zerop (cdr entry)) (plusp o))
               (return-from chi-squared-test (values 0d0 :impossible 0)))
              ((>= e 5) (push (cons o e) bins))
              (t (incf pooled-e e) (incf pooled-o o)))))
    (when (plusp (hash-table-count observed))
      (return-from chi-squared-test (values 0d0 :unlisted 0)))
    (when (plusp pooled-e)
      (if (or (>= pooled-e 5) (null bins))
          (push (cons pooled-o pooled-e) bins)
          (let ((smallest (reduce (lambda (a b) (if (< (cdr a) (cdr b)) a b)) bins)))
            (incf (car smallest) pooled-o)
            (incf (cdr smallest) pooled-e))))
    (let ((statistic (loop for (o . e) in bins sum (/ (expt (- o e) 2) e)))
          (df (1- (length bins))))
      (if (< df 1)
          (values 1d0 statistic df)
          (values (chi-squared-tail statistic df) statistic df)))))
