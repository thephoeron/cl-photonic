;;;; tests/tools/threads.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Runs the suite of the library and that of cl-photonic/parallel on a Lisp
;;;; that CI doesn't cover, LispWorks above all, with Quicklisp and cl-falsify
;;;; installed.  From the repository root:
;;;;   lw81.exe -build tests/tools/threads.lisp
;;;; or, in a Lisp that is running, load this file.
;;;;
;;;; LispWorks can't make a thread before multiprocessing has started.  Its IDE
;;;; starts it; a -build script and a console image's own prompt don't.  There
;;;; this file starts it, with MP:INITIALIZE-MULTIPROCESSING (LispWorks User
;;;; Guide 19.2.3).  That call returns only once multiprocessing has ended, so
;;;; the suites run in the process it starts, and that process then QUITS
;;;; LISPWORKS, with status 0 when they pass; after half an hour, should they
;;;; hang, another process does, with status 2.  Where multiprocessing already
;;;; runs, and in every other Lisp, this file only runs the suites and never
;;;; quits.
;;;;
;;;; The report begins with the versions of lparallel, bordeaux-threads and
;;;; cl-falsify and the folders they came from.  It goes to standard output, with characters beyond ASCII written
;;;; as U+ and their code, and whole to threads.log in the repository root.
;;;; Its last lines name every test that didn't pass and say
;;;; THREADS-TOOL: PASSED or THREADS-TOOL: FAILED.

(load (merge-pathnames "quicklisp/setup.lisp" (user-homedir-pathname)))

(defpackage #:cl-photonic/threads-tool (:use #:cl))
(in-package #:cl-photonic/threads-tool)

(defparameter *root*
  (uiop:pathname-parent-directory-pathname
   (uiop:pathname-parent-directory-pathname (uiop:pathname-directory-pathname *load-truename*)))
  "The root of the repository this file is in.")

(push *root* asdf:*central-registry*)
(ql:quickload "cl-photonic/parallel-tests")

(defun ascii (text)
  "TEXT with each character beyond ASCII written as U+ and its code."
  (format nil "~{~A~}" (map 'list (lambda (c) (if (< (char-code c) 128) c (format nil "U+~4,'0X" (char-code c)))) text)))

(defun say (log control &rest arguments)
  "Print CONTROL with ARGUMENTS to the stream LOG and, in ASCII, to standard
output."
  (let ((text (apply #'format nil control arguments)))
    (write-string text log)
    (finish-output log)
    (write-string (ascii text))
    (finish-output)))

(defun printed-condition (condition)
  "The type and report of CONDITION, or its type alone when the report fails."
  (or (ignore-errors (format nil "~S: ~A" (type-of condition) condition))
      (format nil "~S" (type-of condition))))

(defun test (suite)
  "Run SUITE, named by a string as the system files name theirs.  Returns
what cl-falsify prints about the run, a line for each test that didn't pass,
and true when all did.  The run comes first and its report is printed
after, so a report that can't be printed still leaves every test named."
  (handler-case
      (multiple-value-bind (report violations) (falsify:test-system suite :stream nil :errorp nil)
        (let ((problems (loop for result in (falsify:report-results report)
                              for status = (falsify:result-status result)
                              unless (eq status :passed)
                                collect (format nil "~A ~(~A~)" (falsify:result-name result) status))))
          (values (handler-case (with-output-to-string (out nil :element-type 'character)
                                  (falsify:print-report report out))
                    (serious-condition (condition)
                      (format nil "The report can't be printed: ~A~%" (printed-condition condition))))
                  problems
                  (not (or problems violations)))))
    (serious-condition (condition)
      (values "" (list (format nil "The run stopped: ~A" (printed-condition condition))) nil))))

(defun version-line (system)
  "The version of SYSTEM that is loaded and the folder it came from.  The
version alone doesn't tell lparallel's sources apart: 2.8.4 is both the release
in Quicklisp, of 2016, and its repository since."
  (let ((found (asdf:find-system system nil)))
    (if found
        (format nil "~A ~A from ~A" system (or (asdf:component-version found) "of no version")
                (asdf:system-source-directory found))
        (format nil "~A: not found" system))))

(defun run ()
  "Run both suites and report on them.  True when both pass."
  (with-open-file (log (merge-pathnames "threads.log" *root*)
                       :direction :output :if-exists :supersede
                       :element-type 'character :external-format :utf-8)
    (say log "~&~A ~A, ~A, ~:[no threads~;threads by lparallel~]~%"
         (lisp-implementation-type) (lisp-implementation-version) (machine-version)
         (symbol-value (uiop:find-symbol* '#:*make-runner* '#:cl-photonic/parallel)))
    (say log "~{~A~%~}" (mapcar #'version-line '("lparallel" "bordeaux-threads" "cl-falsify")))
    (let ((passed t) (lines '()))
      (dolist (suite '("CL-PHOTONIC/TESTS:ALL" "CL-PHOTONIC/PARALLEL-TESTS:ALL"))
        (say log "~&~%Running ~A~%" suite)
        (multiple-value-bind (text problems passed-p) (test suite)
          (say log "~A" text)
          (unless passed-p (setf passed nil))
          (setf lines (append lines problems))))
      (say log "~&~%~{Not passed: ~A~%~}THREADS-TOOL: ~:[FAILED~;PASSED~]~%" lines passed)
      passed)))

#+lispworks
(defun run-and-quit ()
  "Run the suites in this process and quit LispWorks, with status 0 when
they pass and 1 when not, or with status 2 when half an hour goes by."
  (mp:process-run-function "threads-tool clock" '()
                           (lambda ()
                             (sleep 1800)
                             (lispworks:quit :status 2 :ignore-errors-p t)))
  (lispworks:quit :status (if (handler-case (run)
                                (serious-condition (condition)
                                  (format t "~&~A~%THREADS-TOOL: FAILED~%" (ascii (printed-condition condition)))
                                  nil))
                              0
                              1)
                  :ignore-errors-p t))

#+lispworks
(if (mp:get-current-process)
    (run)
    (mp:initialize-multiprocessing "threads-tool" '() 'run-and-quit))

#-lispworks
(run)
