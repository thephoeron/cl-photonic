;;;; tests/tools/exports.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Checks that docs/ documents every exported symbol.  From the
;;;; repository root:
;;;;   sbcl --non-interactive --no-userinit --load tests/tools/exports.lisp
;;;; For each layer package cl-photonic/NAME, every external symbol must
;;;; be named, in backquotes, on docs/NAME.md: in a heading of its own,
;;;; or (readers, predicates, type names) in the section of the
;;;; constructor or class it belongs to.  Which of the two each symbol has
;;;; is counted.  The top-level
;;;; package cl-photonic must export exactly the layers' symbols, and the
;;;; table of the stable surface in README.md must name exactly the symbols
;;;; that the suite in tests/stable.lisp tests.  The package
;;;; cl-photonic/parallel, of a system of its own, must be documented the same
;;;; way and not be re-exported.  Prints each symbol that is
;;;; missing and exits 1 if any is.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))
(push (uiop:getcwd) asdf:*central-registry*)
(ql:quickload '("cl-photonic/tests" "cl-photonic/parallel") :silent t)

(defpackage #:cl-photonic/exports (:use #:cl))
(in-package #:cl-photonic/exports)

(defparameter *layers*
  '("conditions" "matrices" "meshes" "permanents" "hafnians" "photons" "gaussian" "sampling"
    "hardware" "devices" "reports" "streams" "sources" "heralding"
    "adaptive" "entanglement" "time-bins")
  "The layers whose symbols cl-photonic exports too.")

(defparameter *separate* '("parallel")
  "The packages with a page of their own that it doesn't re-export.")

(defun page-lines (file)
  "The lines of FILE, in lower case."
  (with-open-file (in file :element-type 'character :external-format :utf-8)
    (loop for line = (read-line in nil)
          while line
          collect (string-downcase line))))

(defun named-p (symbol lines &key headings-only)
  "True if LINES (only the headings, with HEADINGS-ONLY) name SYMBOL in
backquotes."
  (let ((name (format nil "`~(~A~)`" (symbol-name symbol))))
    (some (lambda (line)
            (and (or (not headings-only)
                     (and (plusp (length line)) (char= (char line 0) #\#)))
                 (search name line)))
          lines)))

(defun externals (package)
  (let ((symbols '()))
    (do-external-symbols (s package) (push s symbols))
    (sort symbols #'string< :key #'symbol-name)))

(defun stable-names ()
  "The names in the first column of README.md's table of the stable surface."
  (loop with inside = nil
        for line in (page-lines (merge-pathnames "README.md" (uiop:getcwd)))
        when (uiop:string-prefix-p "## " line)
          do (setf inside (search "stable surface" line))
        when (and inside (uiop:string-prefix-p "| `" line))
          collect (subseq line 3 (position #\` line :start 3))))

(defun tested-stable-names ()
  "The names of the symbols that tests/stable.lisp pins."
  (loop for (nil . symbols) in cl-photonic/tests::*stable-symbols*
        append (mapcar (lambda (s) (string-downcase (symbol-name s))) symbols)))

(let ((missing 0) (all '()))
  (dolist (layer (append *layers* *separate*))
    (let* ((package (find-package (format nil "CL-PHOTONIC/~:@(~A~)" layer)))
           (lines (page-lines (merge-pathnames (format nil "docs/~A.md" layer) (uiop:getcwd))))
           (symbols (externals package))
           (undocumented (remove-if (lambda (s) (named-p s lines)) symbols))
           (headed (count-if (lambda (s) (named-p s lines :headings-only t)) symbols)))
      (unless (member layer *separate* :test #'string=) (setf all (append symbols all)))
      (format t "~&~A: ~D exported, ~D with a heading, ~D in a section~@[; missing: ~{~(~A~)~^, ~}~].~%"
              layer (length symbols) headed (- (length symbols) (length undocumented) headed)
              undocumented)
      (incf missing (length undocumented))))
  (let* ((top (externals "CL-PHOTONIC"))
         (extra (set-difference top all))
         (absent (set-difference all top)))
    (format t "~&cl-photonic: ~D exported~@[; not from a layer: ~{~(~A~)~^, ~}~]~@[; not re-exported: ~{~(~A~)~^, ~}~].~%"
            (length top) extra absent)
    (incf missing (+ (length extra) (length absent))))
  (let ((difference (set-exclusive-or (stable-names) (tested-stable-names) :test #'string=)))
    (format t "~&stable surface: ~D in README.md~@[; named or tested, but not both: ~{~A~^, ~}~].~%"
            (length (stable-names)) difference)
    (incf missing (length difference)))
  (format t "~&~:[~D problem~:P~;Every exported symbol is documented~].~%" (zerop missing) missing)
  (uiop:quit (if (zerop missing) 0 1)))
