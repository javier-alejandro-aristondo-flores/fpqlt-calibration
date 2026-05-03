;;; Haldane six-site validation problem.
;;;
;;; Exercises the entire Stage A v2 surface end-to-end:
;;;
;;;   - amplitude groups (six complex amplitudes interleaved as
;;;     psi_re_0, psi_im_0, ..., psi_re_5, psi_im_5)
;;;   - the topology struct + graph-tight-binding-hamiltonian's
;;;     :topology / :hopping-rule path
;;;   - both NN and NNN edges with different magnitudes, and a
;;;     coordinate-derived chirality phase on the NNN edges
;;;   - the standard channel registry (creation channel + quench
;;;     channel)
;;;   - declare-ramp-able dynamics on a global parameter
;;;   - schrodinger-step + eigenvalue-residual
;;;   - assembly via make-quantum-problem with :channels
;;;
;;; The lattice is the order-1 Haldane ring from
;;; embed-topology/topologies/haldane.k:
;;;
;;;       1
;;;     /   \
;;;    0     2
;;;    |  *  |       NN edges form the outer hexagon
;;;    5     3       NNN edges form the two sublattice triangles
;;;     \   /        (0-2-4) and (1-3-5).
;;;       4
;;;
;;; Vertices at unit-radius hexagon angles k*pi/3 for k = 0..5.

(defpackage :haldane-six-site
  (:use :common-lisp :compose-physics :compose-physics/quantum)
  (:shadowing-import-from :compose-physics #:apply))
(in-package :haldane-six-site)


(defparameter *sqrt-three-half* 0.86602540378443864676d0)


(defparameter *topology*
  (make-topology
   :vertex-count 6
   :edges (list
           ;; NN edges (the outer hexagonal ring).
           (cons 0 1) (cons 1 2) (cons 2 3) (cons 3 4) (cons 4 5) (cons 0 5)
           ;; NNN edges within each sublattice (A: 0,2,4; B: 1,3,5).
           (cons 0 2) (cons 2 4) (cons 0 4)
           (cons 1 3) (cons 3 5) (cons 1 5))
   :coordinates (list (vector 1.0d0  0.0d0)
                      (vector 0.5d0  *sqrt-three-half*)
                      (vector -0.5d0 *sqrt-three-half*)
                      (vector -1.0d0 0.0d0)
                      (vector -0.5d0 (- *sqrt-three-half*))
                      (vector 0.5d0  (- *sqrt-three-half*)))))


(defun edge-vector-length-squared (low high topology)
  "Return |coord[high] - coord[low]|^2 from TOPOLOGY's coordinates."
  (let* ((coords (topology-coordinates topology))
         (low-coord  (aref coords low))
         (high-coord (aref coords high))
         (dx (- (aref high-coord 0) (aref low-coord 0)))
         (dy (- (aref high-coord 1) (aref low-coord 1))))
    (+ (* dx dx) (* dy dy))))


(defparameter cl-user::*problem*
  (with-quantum-state ((amplitudes psi 6)
                       (real t_nn t_nnn phi_haldane e_ref dt time)
                       (real j0_rate)
                       (real create_target create_amp_re create_amp_im)
                       (real quench_target quench_value))
    (let* ((onsite (loop repeat 6 collect (literal 0.0d0)))
           (hopping-rule
            (lambda (low high topology)
              ;; NN edges have length-squared 1; NNN edges have length-squared 3.
              (let ((length-squared (edge-vector-length-squared low high topology)))
                (cond
                  ((< length-squared 1.5d0)
                   (complex-hopping :magnitude t_nn
                                    :phase     (literal 0.0d0)))
                  (t
                   (complex-hopping :magnitude t_nnn
                                    :phase     phi_haldane))))))
           (hamiltonian
            (graph-tight-binding-hamiltonian
             :amplitudes psi
             :topology *topology*
             :onsite onsite
             :hopping-rule hopping-rule))
           (creation
            (creation-channel
             :amplitudes psi
             :target-input  create_target
             :amp-real-input create_amp_re
             :amp-imag-input create_amp_im))
           (quench
            (quench-channel
             :parameter-slots (list t_nn t_nnn phi_haldane)
             :target-input quench_target
             :value-input  quench_value))
           (j0-ramp
            (declare-ramp-able :parameter t_nn :rate j0_rate :dt dt)))
      (make-quantum-problem
       :name "haldane-six-site"
       :slot-names *slot-names*
       :residuals (eigenvalue-residual :hamiltonian hamiltonian
                                       :reference-energy e_ref)
       :update-specs (append
                      (schrodinger-step :hamiltonian hamiltonian :dt dt)
                      (list j0-ramp
                            (cons "time" (sum time dt))))
       :channels (list creation quench)))))
