;;; Residual constructors.
;;;
;;; A residual row is a (name . expression) pair fed to make-problem as
;;; one of the :residual-specs entries. It encodes a closed-form
;;; constitutive check on the state: out_r[k] = 0 means the state
;;; satisfies the residual.
;;;
;;; The eigenvalue residual is the canonical Hamiltonian-on-amplitude
;;; check: r_i = (H u)_i - E_ref * u_i, split into real and imag rows.
;;; Setting E_ref = 0 from the consumer recovers (H u) directly, useful
;;; for energy-expectation computations and for sanity-checking the
;;; dynamics.

(in-package #:compose-physics/quantum)


(defun eigenvalue-residual (&key hamiltonian reference-energy)
  "Return a list of (residual-name . expression) pairs giving
   r_i^re = Re((H u)_i - E_ref u_i) and r_i^im = Im(...) for each
   amplitude site of HAMILTONIAN. Residual names follow the convention
   'Hu_re_<i>' and 'Hu_im_<i>'."
  (check-type hamiltonian      tight-binding-hamiltonian)
  (check-type reference-energy expression)
  (let* ((amplitudes (tight-binding-hamiltonian-amplitudes hamiltonian))
         (count      (amplitude-group-count amplitudes))
         (specs      '()))
    (loop for site-index below count do
      (let* ((p-self    (amplitude-real amplitudes site-index))
             (q-self    (amplitude-imag amplitudes site-index))
             (re-action (hamiltonian-action-real hamiltonian site-index))
             (im-action (hamiltonian-action-imag hamiltonian site-index))
             (re-row    (compose-physics:sum
                         re-action
                         (compose-physics:scale -1.0d0
                                                (compose-physics:product reference-energy p-self))))
             (im-row    (compose-physics:sum
                         im-action
                         (compose-physics:scale -1.0d0
                                                (compose-physics:product reference-energy q-self))))
             (re-name   (format nil "Hu_re_~D" site-index))
             (im-name   (format nil "Hu_im_~D" site-index)))
        (push (cons re-name re-row) specs)
        (push (cons im-name im-row) specs)))
    (nreverse specs)))
