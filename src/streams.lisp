;;;; src/streams.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Uniform random numbers for every layer that draws.
;;;;
;;;; A random stream is a key and a position: number n of the stream is a
;;;; function of the two, so any part of a computation can have a stream of
;;;; its own, made from an index, and draw from it in any order with any
;;;; other part.  Its numbers are the same on every Lisp, where the
;;;; sequences of CL:RANDOM differ.
;;;;
;;;; The function is Threefry-4x32 with 20 rounds, from the Random123 family
;;;; (J. K. Salmon, M. A. Moraes, R. O. Dror and D. E. Shaw, "Parallel random
;;;; numbers: as easy as 1, 2, 3", SC11, 2011).  It needs only 32-bit
;;;; addition, rotation and exclusive or.  The paper could not be read here;
;;;; the constants below and the test vectors come from Random123's own
;;;; source (https://github.com/DEShawResearch/random123, Copyright 2010-2012,
;;;; D. E. Shaw Research, under a three-clause BSD licence), and the code is
;;;; this library's.  It is not a cryptographic generator as used here.
;;;;
;;;; The key K is four 32-bit words, 128 bits.  A block is Threefry(K, x) of
;;;; four words x; the last says what the block is for:
;;;;
;;;;   (n0 n1 0 0)  the numbers 2n and 2n+1 of the stream, n = n0 + 2^32 n1,
;;;;                each of 53 bits from two words;
;;;;   (i0 i1 0 1)  the key of substream i (SUBSTREAM);
;;;;   (n0 n1 0 2)  the key of the fork made at position n (FORK).
;;;;
;;;; For one key Threefry is a bijection of x, so these uses never share a
;;;; block.  Two streams with different keys can still give one block the
;;;; same value, as any two generators can.

(in-package #:cl-photonic/streams)

(defun argument-fail (operator name value expected)
  "Signal ARGUMENT-ERROR from OPERATOR about the argument NAME."
  (error 'argument-error :operator operator :name name :value value :expected expected))

;;; ------------------------------------------------------------------
;;; Threefry-4x32-20

(deftype word32 ()
  "A 32-bit word."
  '(unsigned-byte 32))

(defconstant +key-parity+ #x1BD11BDA
  "Threefry's constant for 32-bit words, which the key's fifth word is made
with (Random123's SKEIN_KS_PARITY32).")

(declaim (inline add32 rotate32))
(defun add32 (a b)
  "A + B modulo 2^32."
  (declare (type word32 a b))
  (logand #xFFFFFFFF (+ a b)))

(defun rotate32 (x count)
  "The 32-bit word X with its bits rotated left by COUNT, from 1 to 31."
  (declare (type word32 x) (type (integer 1 31) count))
  (logior (logand #xFFFFFFFF (ash x count)) (ash x (- count 32))))

(defun threefry (k0 k1 k2 k3 x0 x1 x2 x3)
  "The four words of Threefry-4x32 with 20 rounds, for the key (K0 .. K3) and
the counter (X0 .. X3)."
  (declare (type word32 k0 k1 k2 k3 x0 x1 x2 x3) (optimize speed))
  (let ((k4 (logxor +key-parity+ k0 k1 k2 k3)))
    (declare (type word32 k4))
    (macrolet ((mix (a b count)
                 `(setf ,a (add32 ,a ,b)
                        ,b (logxor (rotate32 ,b ,count) ,a)))
               (four-rounds (&rest counts)
                 ;; the second and fourth round pair x0 with x3 and x2 with x1
                 (destructuring-bind (r0 r1 r2 r3 r4 r5 r6 r7) counts
                   `(progn (mix x0 x1 ,r0) (mix x2 x3 ,r1)
                           (mix x0 x3 ,r2) (mix x2 x1 ,r3)
                           (mix x0 x1 ,r4) (mix x2 x3 ,r5)
                           (mix x0 x3 ,r6) (mix x2 x1 ,r7))))
               (add-key (step a b c d)
                 `(setf x0 (add32 x0 ,a) x1 (add32 x1 ,b)
                        x2 (add32 x2 ,c) x3 (add32 (add32 x3 ,d) ,step))))
      (add-key 0 k0 k1 k2 k3)
      (four-rounds 10 26 11 21 13 27 23 5)
      (add-key 1 k1 k2 k3 k4)
      (four-rounds 6 20 17 11 25 10 18 20)
      (add-key 2 k2 k3 k4 k0)
      (four-rounds 10 26 11 21 13 27 23 5)
      (add-key 3 k3 k4 k0 k1)
      (four-rounds 6 20 17 11 25 10 18 20)
      (add-key 4 k4 k0 k1 k2)
      (four-rounds 10 26 11 21 13 27 23 5)
      (add-key 5 k0 k1 k2 k3))
    (values x0 x1 x2 x3)))

;;; ------------------------------------------------------------------
;;; Streams

(defstruct (random-stream (:constructor %make-random-stream (k0 k1 k2 k3))
                          (:conc-name %stream-)
                          (:predicate nil)
                          (:copier nil))
  "A stream of uniform random numbers with random access: a key and a
position.  Made by MAKE-RANDOM-STREAM or SUBSTREAM."
  (k0 0 :type word32 :read-only t)
  (k1 0 :type word32 :read-only t)
  (k2 0 :type word32 :read-only t)
  (k3 0 :type word32 :read-only t)
  ;; the next block, and the second number of the last one while it waits
  (block 0 :type (unsigned-byte 64))
  (waiting nil :type (or null double-float)))

(defun random-stream-p (object)
  "True when OBJECT is a random stream (MAKE-RANDOM-STREAM)."
  (typep object 'random-stream))

(defmethod print-object ((stream random-stream) output)
  "Print STREAM unreadably, with its key and the numbers it has given.  The key
goes out digit by digit: on Clasp 3.0.1, FORMAT's padding directive lost
characters when the object was printed to a string."
  (print-unreadable-object (stream output :type t)
    (write-string "key " output)
    (dolist (word (list (%stream-k3 stream) (%stream-k2 stream) (%stream-k1 stream) (%stream-k0 stream)))
      (loop for position from 28 downto 0 by 4
            do (write-char (char-downcase (digit-char (ldb (byte 4 position) word) 16)) output)))
    (format output ", ~D drawn"
            (- (* 2 (%stream-block stream)) (if (%stream-waiting stream) 1 0)))))

(defun make-random-stream (seed)
  "A random stream, at its start, with the key SEED, an integer from 0 below
2^128.  The same seed gives the same numbers on every Lisp, and different
seeds give unrelated streams, consecutive ones included."
  (unless (typep seed '(unsigned-byte 128))
    (argument-fail 'make-random-stream 'seed seed "an integer from 0 below 2^128"))
  (%make-random-stream (ldb (byte 32 0) seed) (ldb (byte 32 32) seed)
                       (ldb (byte 32 64) seed) (ldb (byte 32 96) seed)))

(defun derived-stream (stream number purpose)
  "A new stream whose key is the block of STREAM's key for NUMBER, an integer
below 2^64, and PURPOSE (see the header)."
  (multiple-value-call #'%make-random-stream
    (threefry (%stream-k0 stream) (%stream-k1 stream) (%stream-k2 stream) (%stream-k3 stream)
              (ldb (byte 32 0) number) (ldb (byte 32 32) number) 0 purpose)))

(defun substream (stream index)
  "Substream INDEX of the random stream STREAM, INDEX an integer from 0 below
2^64: a fresh stream at its start.  It depends on STREAM's key and on INDEX,
not on how much was drawn from STREAM, and doesn't change STREAM.  Give each
part of a computation the substream of its number, and the parts can run in
any order."
  (unless (random-stream-p stream)
    (argument-fail 'substream 'stream stream "a random stream"))
  (unless (typep index '(unsigned-byte 64))
    (argument-fail 'substream 'index index "an integer from 0 below 2^64"))
  (derived-stream stream index 1))

(defun next-block (stream)
  "The number of STREAM's next block, which it then passes over."
  (prog1 (%stream-block stream)
    (setf (%stream-block stream) (ldb (byte 64 0) (1+ (%stream-block stream)))
          (%stream-waiting stream) nil)))

(defun fork (stream)
  "A new stream from STREAM at its position, which moves on by one block, so
that the next fork is another one."
  (derived-stream stream (next-block stream) 2))

(declaim (inline word-pair-uniform))
(defun word-pair-uniform (high low)
  "The double-float in [0, 1) of the 27 high bits of HIGH and the 26 high bits
of LOW: a multiple of 2^-53."
  (declare (type word32 high low))
  (* (+ (* (coerce (ash high -5) 'double-float) 67108864d0)
        (coerce (ash low -6) 'double-float))
     #.(scale-float 1d0 -53)))

(defun draw (stream)
  "The next number of STREAM, a random stream."
  (or (shiftf (%stream-waiting stream) nil)
      (let ((number (next-block stream)))
        (multiple-value-bind (a b c d)
            (threefry (%stream-k0 stream) (%stream-k1 stream) (%stream-k2 stream) (%stream-k3 stream)
                      (ldb (byte 32 0) number) (ldb (byte 32 32) number) 0 0)
          (setf (%stream-waiting stream) (word-pair-uniform c d))
          (word-pair-uniform a b)))))

(defun stream-uniform (stream)
  "The next number of the random stream STREAM, which moves on by one: a
double-float in [0, 1), a multiple of 2^-53.  A stream isn't meant to be
drawn from by two threads at once; give each a SUBSTREAM."
  (unless (random-stream-p stream)
    (argument-fail 'stream-uniform 'stream stream "a random stream"))
  (draw stream))

;;; ------------------------------------------------------------------
;;; What the layers that draw take

(defun uniform-source (operator random-state uniform)
  "A function of no arguments returning double-floats uniform in [0, 1), for
OPERATOR, which took the arguments RANDOM-STATE and UNIFORM: UNIFORM, checked
on each call, when given; else one drawing from RANDOM-STATE, by CL:RANDOM
from a random state or by STREAM-UNIFORM from a random stream."
  (cond (uniform
         (unless (functionp uniform)
           (argument-fail operator 'uniform uniform
                          "a function of no arguments returning reals in [0, 1)"))
         (lambda ()
           (let ((u (funcall uniform)))
             (unless (and (realp u) (<= 0 u) (< u 1))
               (argument-fail operator 'uniform u "a real in [0, 1)"))
             (coerce u 'double-float))))
        ((random-stream-p random-state)
         (lambda () (draw random-state)))
        ((random-state-p random-state)
         (lambda () (random 1d0 random-state)))
        (t
         (argument-fail operator 'random-state random-state "a random state or a random stream"))))

(defun sample-sources (operator random-state uniform)
  "A function of a sample's number, from 0, that returns the UNIFORM-SOURCE to
draw that sample from.  With a random stream for RANDOM-STATE, and no
UNIFORM, each sample has the substream of its number of one FORK of the
stream, so the samples can be drawn in any order; otherwise they share one
source, in turn.  The second value is true when they can be drawn in any
order."
  (if (and (null uniform) (random-stream-p random-state))
      (let ((fork (fork random-state)))
        (values (lambda (i) (uniform-source operator (substream fork i) nil)) t))
      (values (constantly (uniform-source operator random-state uniform)) nil)))
