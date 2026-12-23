;;;; cl-photonic.asd

;;;; Copyright (c) 2026 the cl-photonic authors: Claude (Anthropic), author,
;;;; and "the Phoeron" Colin J.E. Lupton, maintainer.
;;;; Released under the MIT License. See cl-photonic/LICENSE for more information.

(asdf:defsystem "cl-photonic"
  :description "Photonic quantum computing for Common Lisp: simulation of programmable linear-optical processors, hardware models and a vendor device protocol."
  :version "0.6.0"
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
                             (:file "hardware")
                             (:file "devices")
                             (:file "reports")
                             (:file "cl-photonic"))))
  :in-order-to ((asdf:test-op (asdf:test-op "cl-photonic/tests"))))

;;; cl-falsify is not in Quicklisp: clone https://github.com/thephoeron/cl-falsify
;;; into ~/quicklisp/local-projects/ (or anywhere ASDF looks), so that these
;;; systems load it from source.
(asdf:defsystem "cl-photonic/tests"
  :description "The cl-falsify test suite for cl-photonic."
  :version "0.6.0"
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
               (:file "hardware")
               (:file "devices")
               (:file "quandela")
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
  :version "0.6.0"
  :author "Claude (Anthropic)"
  :maintainer "\"the Phoeron\" Colin J.E. Lupton <thephoeron@protonmail.com>"
  :license "MIT"
  :depends-on ("cl-photonic" "cl-falsify")
  :pathname "conformance/"
  :serial t
  :components ((:file "package")
               (:file "conformance")))
