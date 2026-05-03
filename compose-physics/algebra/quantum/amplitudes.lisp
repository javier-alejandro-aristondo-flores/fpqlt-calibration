;;; Complex amplitude groups.
;;;
;;; A complex amplitude vector psi in C^N is laid out in a real
;;; double-precision state buffer as N interleaved real/imag pairs:
;;;
;;;   slot[base + 2k    ] = Re(psi_k)
;;;   slot[base + 2k + 1] = Im(psi_k)
;;;
;;; The amplitude-group object records the group's authoring name,
;;; element count, and base slot index. Once a group has been declared
;;; (typically by the with-quantum-state binding macro), authors retrieve
;;; the underlying real or imag IR term for each element via
;;; amplitude-real and amplitude-imag. The IR terms produced are
;;; standard compose-physics term nodes with unit coefficient and the
;;; appropriate slot index; nothing in the rest of the pipeline knows
;;; the slot pair came from a complex amplitude.

(in-package #:compose-physics/quantum)


(defstruct (amplitude-group
            (:constructor %make-amplitude-group))
  (name        ""  :type string :read-only t)
  (count       0   :type fixnum :read-only t)
  (base-index  0   :type fixnum :read-only t))


(defun make-amplitude-group (&key name count base-index)
  "Construct an amplitude-group claiming 2*COUNT consecutive real slots
   beginning at BASE-INDEX, laid out interleaved (real, imag, real, imag, ...).

   NAME      : non-empty string, used to derive slot names
               '<name>_re_<k>' and '<name>_im_<k>'.
   COUNT     : non-negative fixnum giving the number of complex amplitudes.
   BASE-INDEX: non-negative fixnum giving the slot index of Re(psi_0).

   Authors typically obtain amplitude-groups from the with-quantum-state
   binding macro and never call this directly; programmatic construction
   is supported for callers that want to assemble a quantum-problem
   without the macro layer."
  (check-type name string)
  (unless (plusp (length name))
    (error "amplitude-group name must be a non-empty string"))
  (check-type count (integer 0))
  (check-type base-index (integer 0))
  (%make-amplitude-group :name name
                         :count count
                         :base-index base-index))


(defun amplitude-group-real-slot-name (group element-index)
  "Return the canonical slot-name string for the real part of the
   ELEMENT-INDEX-th amplitude in GROUP."
  (check-type group amplitude-group)
  (check-type element-index (integer 0))
  (unless (< element-index (amplitude-group-count group))
    (error "amplitude index ~D out of range [0, ~D) in group ~S"
           element-index (amplitude-group-count group)
           (amplitude-group-name group)))
  (format nil "~A_re_~D" (amplitude-group-name group) element-index))


(defun amplitude-group-imag-slot-name (group element-index)
  "Return the canonical slot-name string for the imag part of the
   ELEMENT-INDEX-th amplitude in GROUP."
  (check-type group amplitude-group)
  (check-type element-index (integer 0))
  (unless (< element-index (amplitude-group-count group))
    (error "amplitude index ~D out of range [0, ~D) in group ~S"
           element-index (amplitude-group-count group)
           (amplitude-group-name group)))
  (format nil "~A_im_~D" (amplitude-group-name group) element-index))


(defun amplitude-group-slot-names (group)
  "Return the list of slot-name strings claimed by GROUP, in
   slot-index order: (re_0 im_0 re_1 im_1 ... re_{N-1} im_{N-1})."
  (check-type group amplitude-group)
  (loop for element-index below (amplitude-group-count group)
        collect (amplitude-group-real-slot-name group element-index)
        collect (amplitude-group-imag-slot-name group element-index)))


(defun amplitude-group-real-slot-index (group element-index)
  "Return the integer slot index of the real part of the ELEMENT-INDEX-th
   amplitude in GROUP."
  (check-type group amplitude-group)
  (check-type element-index (integer 0))
  (unless (< element-index (amplitude-group-count group))
    (error "amplitude index ~D out of range [0, ~D) in group ~S"
           element-index (amplitude-group-count group)
           (amplitude-group-name group)))
  (+ (amplitude-group-base-index group) (* 2 element-index)))


(defun amplitude-group-imag-slot-index (group element-index)
  "Return the integer slot index of the imag part of the ELEMENT-INDEX-th
   amplitude in GROUP."
  (1+ (amplitude-group-real-slot-index group element-index)))


(defun amplitude-real (group element-index)
  "Return a unit-coefficient term IR node for Re(psi_{ELEMENT-INDEX})
   of GROUP. The returned term carries the canonical slot-name string
   so problem validation can cross-check it."
  (term 1.0d0
        (amplitude-group-real-slot-index group element-index)
        :name (amplitude-group-real-slot-name group element-index)))


(defun amplitude-imag (group element-index)
  "Return a unit-coefficient term IR node for Im(psi_{ELEMENT-INDEX})
   of GROUP. The returned term carries the canonical slot-name string
   so problem validation can cross-check it."
  (term 1.0d0
        (amplitude-group-imag-slot-index group element-index)
        :name (amplitude-group-imag-slot-name group element-index)))


(eval-when (:load-toplevel :execute)
  (let* ((group (make-amplitude-group :name "psi" :count 3 :base-index 5)))
    (assert (= (amplitude-group-count group) 3))
    (assert (= (amplitude-group-base-index group) 5))
    (assert (string= (amplitude-group-name group) "psi"))
    (assert (= (amplitude-group-real-slot-index group 0) 5))
    (assert (= (amplitude-group-imag-slot-index group 0) 6))
    (assert (= (amplitude-group-real-slot-index group 1) 7))
    (assert (= (amplitude-group-imag-slot-index group 2) 10))
    (assert (string= (amplitude-group-real-slot-name group 0) "psi_re_0"))
    (assert (string= (amplitude-group-imag-slot-name group 2) "psi_im_2"))
    (assert (equal (amplitude-group-slot-names group)
                   '("psi_re_0" "psi_im_0" "psi_re_1" "psi_im_1" "psi_re_2" "psi_im_2")))
    (let ((real-term (amplitude-real group 1))
          (imag-term (amplitude-imag group 1)))
      (assert (= (compose-physics:term-index real-term) 7))
      (assert (= (compose-physics:term-index imag-term) 8))
      (assert (= (compose-physics:term-coefficient real-term) 1.0d0))
      (assert (string= (compose-physics:term-name real-term) "psi_re_1"))
      (assert (string= (compose-physics:term-name imag-term) "psi_im_1")))))
