;;;; tests/tools/strings.lisp

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

;;;; Checks that no source file makes a string or a character stream without
;;;; saying that it holds any character.  Most Lisps take that for granted;
;;;; LispWorks makes strings of BASE-CHARs, codes below 256, by default (its
;;;; User Guide, 26.3.5.1 and 26.6), where an accented letter fits and a Greek
;;;; one is a TYPE-ERROR.  Run it from the repository root in any
;;;; Lisp; it needs no library:
;;;;   sbcl --script tests/tools/strings.lisp
;;;; It prints each place it finds, and last STRINGS-CHECKED or STRINGS-FOUND.

(defpackage #:cl-photonic/strings-tool (:use #:cl))
(in-package #:cl-photonic/strings-tool)

(defparameter *here* (or *load-truename* *default-pathname-defaults*)
  "This file, from which the repository's root is found.")

(defparameter *folders*
  '(("src") ("conformance") ("parallel") ("parallel-tests") ("tests") ("tests" "tools") (".github" "ci"))
  "The folders whose Lisp files are checked, from the repository's root.")

;;; ------------------------------------------------------------------
;;; Reading source as a tree of tokens, without its packages

(defstruct node
  "A list in the source: the LINE it starts on and its ITEMS, tokens and nodes."
  (line 0 :type integer)
  (items '() :type list))

(defun delimiter-p (char)
  "True when CHAR ends a token."
  (or (member char '(#\( #\) #\" #\' #\; #\` #\,)) (member char '(#\Space #\Tab #\Newline #\Return #\Page))))

(defun bare (token)
  "TOKEN in lower case, without a package prefix unless it is a keyword."
  (let ((colon (position #\: token :from-end t)))
    (string-downcase (if (and colon (plusp colon) (char/= (char token 0) #\#)) (subseq token (1+ colon)) token))))

(defun source-tree (text)
  "The forms of TEXT, Lisp source, as a node.  A string is the token \"\\\"\",
a character the token \"#\\\", 'X and #'X the nodes (quote X) and
(function X); comments and backquote's marks are left out."
  (let ((at 0) (line 1) (end (length text)))
    (labels ((peek (&optional (ahead 0)) (and (< (+ at ahead) end) (char text (+ at ahead))))
             (advance () (when (eql (peek) #\Newline) (incf line)) (incf at))
             (looking-at (mark)
               (let ((stop (+ at (length mark)))) (and (<= stop end) (string= mark text :start2 at :end2 stop))))
             (skip-block-comment ()
               (loop with depth = 0
                     while (peek)
                     do (cond ((looking-at "#|") (incf depth) (advance) (advance))
                              ((looking-at "|#") (decf depth) (advance) (advance)
                               (when (zerop depth) (return)))
                              (t (advance)))))
             (skip-string ()
               (advance)
               (loop while (and (peek) (char/= (peek) #\"))
                     do (when (char= (peek) #\\) (advance))
                        (advance))
               (advance))
             (token ()
               (let ((start at))
                 (loop while (and (peek) (not (delimiter-p (peek)))) do (advance))
                 (when (= at start) (advance))
                 (bare (subseq text start at))))
             (prefixed (name length)
               (let ((here line))
                 (loop repeat length do (advance))
                 (make-node :line here :items (list name (next)))))
             (next ()
               "The next item, or :CLOSE at a closing parenthesis, or :END."
               (loop
                 (let ((char (peek)))
                   (cond ((null char) (return :end))
                         ((member char '(#\Space #\Tab #\Newline #\Return #\Page #\` #\, #\@)) (advance))
                         ((char= char #\;) (loop while (and (peek) (char/= (peek) #\Newline)) do (advance)))
                         ((looking-at "#|") (skip-block-comment))
                         ((looking-at "#\\")
                          (loop repeat 3 do (advance))
                          (loop while (and (peek) (not (delimiter-p (peek)))) do (advance))
                          (return "#\\"))
                         ((looking-at "#'") (return (prefixed "function" 2)))
                         ((char= char #\') (return (prefixed "quote" 1)))
                         ((char= char #\") (skip-string) (return "\""))
                         ((char= char #\)) (advance) (return :close))
                         ((char= char #\()
                          (let ((here line))
                            (advance)
                            (return (make-node :line here :items (items)))))
                         (t (return (token)))))))
             (items ()
               (loop for item = (next)
                     until (member item '(:close :end))
                     collect item)))
      (make-node :line 1 :items (items)))))

;;; ------------------------------------------------------------------
;;; The checks

(defun marked-p (item mark name)
  "True when ITEM is the node (MARK NAME), as 'NAME or #'NAME reads."
  (and (node-p item) (equal (node-items item) (list mark name))))

(defun names-p (item names)
  "True when ITEM is one of NAMES, plain, quoted or after #'."
  (find-if (lambda (name) (or (equal item name) (marked-p item "function" name) (marked-p item "quote" name))) names))

(defun vague-type-p (item)
  "True when ITEM is a quoted string type that doesn't say which characters it
holds, or says too few."
  (let ((type (and (node-p item) (equal (first (node-items item)) "quote") (second (node-items item)))))
    (member (if (node-p type) (first (node-items type)) type)
            '("string" "simple-string" "base-string" "simple-base-string")
            :test #'equal)))

(defun any-character-p (items)
  "True when ITEMS hold :ELEMENT-TYPE and a type other than BASE-CHAR."
  (let ((type (second (member ":element-type" items :test #'equal))))
    (and type (not (marked-p type "quote" "base-char")))))

(defun complaint (items)
  "What is wrong with the form of ITEMS itself, as a string, or NIL."
  (let ((builder (find-if (lambda (item) (names-p item '("coerce" "concatenate" "map" "merge" "make-sequence"))) items))
        (maker (names-p (first items) '("make-string" "make-string-output-stream" "open")))
        (binder (names-p (first items) '("with-output-to-string" "with-open-file"))))
    (cond ((and builder (some #'vague-type-p items))
           "a result type of STRING: say (SIMPLE-ARRAY CHARACTER (*))")
          ((and maker (not (equal (first items) "quote")) (not (any-character-p items)))
           (format nil "~:@(~A~) without :ELEMENT-TYPE" maker))
          ((and binder (node-p (second items)) (not (any-character-p (node-items (second items)))))
           (format nil "~:@(~A~) without :ELEMENT-TYPE" binder))
          ((and (equal (first items) "function")
                (names-p (second items) '("make-string" "make-string-output-stream" "open")))
           (format nil "#'~:@(~A~), which can't be seen to get :ELEMENT-TYPE" (second items))))))

(defun findings (tree)
  "A list of (LINE . WHAT) for each form in TREE, a node, that is wrong."
  (let ((found '()))
    (labels ((walk (node)
               (let ((what (complaint (node-items node))))
                 (when what (push (cons (node-line node) what) found)))
               (dolist (item (node-items node)) (when (node-p item) (walk item)))))
      (walk tree))
    (nreverse found)))

;;; ------------------------------------------------------------------
;;; The check of the check

(defparameter *examples*
  '((1 "(coerce (list a b) 'string)")
    (1 "(coerce x 'simple-string)")
    (1 "(concatenate 'string a b)")
    (1 "(apply #'concatenate 'string parts)")
    (1 "(cl:map 'string #'char-upcase x)")
    (1 "(concatenate '(string 3) a b)")
    (1 "`(concatenate 'string ,a b)")
    (1 "(make-string 3)")
    (1 "(make-string 3 :element-type 'base-char)")
    (1 "(let ((s (make-string-output-stream))) s)")
    (1 "(with-output-to-string (s) (princ x s))")
    (1 "(with-open-file (s \"file\") (read s))")
    (1 "(mapcar #'make-string sizes)")
    (2 "(list (make-string 1) #\\( (make-string 2)) ; (make-string 3)")
    (0 "(coerce x '(simple-array character (*)))")
    (0 "(coerce x 'double-float)")
    (0 "(typep x 'string)")
    (0 "(concatenate 'vector a b)")
    (0 "(make-string 3 :element-type 'character)")
    (0 "(with-output-to-string (s nil :element-type 'character) (princ x s))")
    (0 "(open file :element-type '(unsigned-byte 8))")
    (0 "\"(make-string 3)\" ; (make-string 3)")
    (0 "#| (make-string 3) #| nested |# (make-string 3) |# x"))
  "Pairs of how many places the check should find in a text, and the text.")

(defun wrong-examples ()
  "The texts of *EXAMPLES* where the check finds more or fewer places."
  (loop for (count text) in *examples*
        unless (= count (length (findings (source-tree text)))) collect text))

;;; ------------------------------------------------------------------

(defun file-text (file)
  "The characters of FILE, one line after another, a carriage return at a
line's end left out."
  (with-open-file (in file :external-format #-clisp :utf-8 #+clisp charset:utf-8 :element-type 'character)
    (with-output-to-string (out nil :element-type 'character)
      (loop for line = (read-line in nil)
            while line do (write-line (string-right-trim '(#\Return) line) out)))))

(defun source-files ()
  "The Lisp files of *FOLDERS*."
  (let ((root (butlast (pathname-directory *here*) 2)))
    (loop for folder in *folders*
          for files = (directory (make-pathname :name :wild :type "lisp" :version nil
                                                :directory (append root folder) :defaults *here*))
          do (unless files (error "No Lisp files in ~{~A~^/~}." folder))
          append files)))

(let ((files (source-files)) (wrong (wrong-examples)) (count 0))
  (dolist (text wrong) (format t "~&The check gets its own example wrong: ~A~%" text))
  (dolist (file files)
    (loop for (line . what) in (findings (source-tree (file-text file)))
          do (incf count)
             (format t "~&~A:~D: ~A~%" (file-namestring file) line what)))
  (format t "~&~D file~:P, ~D place~:P~%~:[STRINGS-FOUND~;STRINGS-CHECKED~]~%"
          (length files) count (and (zerop count) (null wrong))))
