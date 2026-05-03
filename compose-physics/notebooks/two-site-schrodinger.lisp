;;; Two-site Schrödinger — validation problem for the quantum authoring layer.
;;;
;;; A minimal complex-amplitude Hermitian tight-binding problem on two
;;; sites with one undirected edge. Parametrised by per-site onsite
;;; potentials (h_0, h_1), edge hopping (t_mag, t_phase), reference
;;; energy (e_ref), step size (dt), and time (time).
;;;
;;; State (11 slots, in declared order):
;;;   psi_re_0, psi_im_0   — Re/Im of amplitude at site 0
;;;   psi_re_1, psi_im_1   — Re/Im of amplitude at site 1
;;;   h_0, h_1             — onsite potentials
;;;   t_mag, t_phase       — magnitude and phase of t_{01}
;;;   e_ref                — reference energy for the eigenvalue residual
;;;   dt                   — Euler step size
;;;   time                 — accumulated simulation time
;;;
;;; Residuals (4 rows): Hu_re_0, Hu_im_0, Hu_re_1, Hu_im_1, each equal
;;; to the corresponding component of (H psi - e_ref psi).
;;;
;;; Update: forward-Euler Schrödinger step plus time accumulation.

(defpackage :two-site-schrodinger
  (:use :common-lisp :compose-physics :compose-physics/quantum)
  (:shadowing-import-from :compose-physics #:apply))

(in-package :two-site-schrodinger)


(defparameter cl-user::*problem*
  (with-quantum-state ((amplitudes psi 2)
                       (real-array h 2)
                       (real t_mag t_phase e_ref dt time))
    (let ((hamiltonian
            (graph-tight-binding-hamiltonian
             :amplitudes psi
             :onsite (list (aref h 0) (aref h 1))
             :edges (list (list :endpoints '(0 1)
                                :hopping (complex-hopping
                                          :magnitude t_mag
                                          :phase     t_phase))))))
      (make-quantum-problem
       :name "two-site-schrodinger"
       :slot-names *slot-names*
       :residuals (eigenvalue-residual :hamiltonian hamiltonian
                                       :reference-energy e_ref)
       :update-specs (append
                      (schrodinger-step :hamiltonian hamiltonian :dt dt)
                      (list (cons "time" (sum time dt))))))))
