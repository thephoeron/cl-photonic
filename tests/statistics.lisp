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
