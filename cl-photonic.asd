;;;; cl-photonic.asd

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(asdf:defsystem "cl-photonic"
  :description "Photonic quantum computing for Common Lisp: simulation of programmable linear-optical processors, hardware models and a vendor device protocol."
  :version "0.8.0"
  :author "Claude (Anthropic)"
  :maintainer "\"the Phoeron\" Colin J.E. Lupton <thephoeron@protonmail.com>"
  :license "MIT"
  :homepage "https://github.com/thephoeron/cl-photonic"
  :source-control (:git "https://github.com/thephoeron/cl-photonic.git")
  :bug-tracker "https://github.com/thephoeron/cl-photonic/issues"
  :depends-on ()
  :components ((:module "src"
                :serial t
                :components ((:file "package")
                             (:file "conditions")
                             (:file "tasks")
                             (:file "streams")
                             (:file "matrices")
                             (:file "meshes")
                             (:file "permanents")
                             (:file "hafnians")
                             (:file "photons")
                             (:file "gaussian")
                             (:file "sampling")
                             (:file "sources")
                             (:file "heralding")
                             (:file "adaptive")
                             (:file "entanglement")
                             (:file "hardware")
                             (:file "time-bins")
                             (:file "devices")
                             (:file "reports")
                             (:file "cl-photonic"))))
  :in-order-to ((asdf:test-op (asdf:test-op "cl-photonic/tests"))))

;;; cl-falsify is not in Quicklisp: clone https://github.com/thephoeron/cl-falsify
;;; into ~/quicklisp/local-projects/ (or anywhere ASDF looks), so that these
;;; systems load it from source.
(asdf:defsystem "cl-photonic/tests"
  :description "The cl-falsify test suite for cl-photonic."
  :version "0.8.0"
  :author "Claude (Anthropic)"
  :maintainer "\"the Phoeron\" Colin J.E. Lupton <thephoeron@protonmail.com>"
  :license "MIT"
  :depends-on ("cl-photonic" "cl-photonic/conformance" "cl-falsify")
  :pathname "tests/"
  :serial t
  :components ((:file "package")
               (:file "reference")
               (:file "suite")
               (:file "tasks")
               (:file "conditions")
               (:file "packages")
               (:file "statistics")
               (:file "matrices")
               (:file "meshes")
               (:file "permanents")
               (:file "hafnians")
               (:file "photons")
               (:file "sampling")
               (:file "sources")
               (:file "gaussian")
               (:file "heralding")
               (:file "adaptive")
               (:file "entanglement")
               (:file "hardware")
               (:file "time-bins")
               (:file "devices")
               (:file "quandela")
               (:file "comparisons")
               (:file "streams")
               (:file "reports")
               (:file "conformance")
               (:file "stable"))
  :perform (asdf:test-op (op c)
             (uiop:symbol-call '#:cl-falsify '#:test-system "CL-PHOTONIC/TESTS:ALL")))

;;; The conformance suite of the device protocol: tests any device can be
;;; run through.  A system of its own, so that the library depends on nothing.
(asdf:defsystem "cl-photonic/conformance"
  :description "The conformance suite of cl-photonic's device protocol, for cl-falsify."
  :version "0.8.0"
  :author "Claude (Anthropic)"
  :maintainer "\"the Phoeron\" Colin J.E. Lupton <thephoeron@protonmail.com>"
  :license "MIT"
  :depends-on ("cl-photonic" "cl-falsify")
  :pathname "conformance/"
  :serial t
  :components ((:file "package")
               (:file "conformance")))

;;; Threads, optional: a system of its own, since it depends on lparallel, from
;;; Quicklisp.  Where bordeaux-threads doesn't load (CMUCL, and a CLISP, ECL or
;;; SBCL built without threads), the system loads without it and runs on one
;;; thread.
(asdf:defsystem "cl-photonic/parallel"
  :description "cl-photonic's long loops on several threads, by lparallel, with the same results bit for bit."
  :version "0.8.0"
  :author "Claude (Anthropic)"
  :maintainer "\"the Phoeron\" Colin J.E. Lupton <thephoeron@protonmail.com>"
  :license "MIT"
  :depends-on ("cl-photonic"
               (:feature (:not (:or :cmucl (:and :clisp (:not :mt)) (:and :ecl (:not :threads))
                                (:and :sbcl (:not :sb-thread))))
                "lparallel")
               (:feature (:not (:or :cmucl (:and :clisp (:not :mt)) (:and :ecl (:not :threads))
                                (:and :sbcl (:not :sb-thread))))
                "bordeaux-threads"))
  :pathname "parallel/"
  :serial t
  :components ((:file "package")
               (:file "workers")
               (:file "lparallel" :if-feature (:not (:or :cmucl (:and :clisp (:not :mt)) (:and :ecl (:not :threads))
                                                     (:and :sbcl (:not :sb-thread))))))
  :in-order-to ((asdf:test-op (asdf:test-op "cl-photonic/parallel-tests"))))

(asdf:defsystem "cl-photonic/parallel-tests"
  :description "The cl-falsify test suite for cl-photonic/parallel."
  :version "0.8.0"
  :author "Claude (Anthropic)"
  :maintainer "\"the Phoeron\" Colin J.E. Lupton <thephoeron@protonmail.com>"
  :license "MIT"
  :depends-on ("cl-photonic/parallel" "cl-photonic/tests")
  :pathname "parallel-tests/"
  :serial t
  :components ((:file "package")
               (:file "workers")
               (:file "threads" :if-feature (:not (:or :cmucl (:and :clisp (:not :mt)) (:and :ecl (:not :threads))
                                                   (:and :sbcl (:not :sb-thread))))))
  :perform (asdf:test-op (op c)
             (uiop:symbol-call '#:cl-falsify '#:test-system "CL-PHOTONIC/PARALLEL-TESTS:ALL")))
