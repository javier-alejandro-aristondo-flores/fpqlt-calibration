;;; Time-evolution helpers.
;;;
;;; A Schrödinger / imaginary-time step for a tight-binding Hamiltonian
;;; lowers to a list of (slot-name . expression) update-spec pairs, one
;;; per amplitude slot. Slots not in the returned list are not touched
;;; by the step; assembly.lisp threads the returned list into make-problem
;;; as the :update-specs argument.
;;;
;;; Forward Euler is the default. Higher-order integrators (RK4,
;;; symplectic leapfrog) and renormalisation passes are deferred — they
;;; are also closed-form expressions on the same buffer and slot in
;;; without changing the public surface here.

(in-package #:compose-physics/quantum)


(defun schrodinger-step (&key hamiltonian dt (integrator :forward-euler))
  "Return a list of (slot-name . expression) pairs encoding one
   forward-Euler step of the Schrödinger equation i*d_t u = H u under
   HAMILTONIAN. The step is

     p_i  <-  p_i  +  dt * Im(H u)_i
     q_i  <-  q_i  -  dt * Re(H u)_i

   with p_i = Re(u_i), q_i = Im(u_i), and dt the IR expression DT.

   INTEGRATOR currently must be :forward-euler. Other integrators are
   reserved for future expansions of the layer."
  (check-type hamiltonian tight-binding-hamiltonian)
  (check-type dt          expression)
  (unless (eq integrator :forward-euler)
    (error "schrodinger-step: integrator ~S is not yet implemented (only :forward-euler is supported in this build)"
           integrator))
  (let* ((amplitudes (tight-binding-hamiltonian-amplitudes hamiltonian))
         (count      (amplitude-group-count amplitudes))
         (specs      '()))
    (loop for site-index below count do
      (let* ((p-self    (amplitude-real amplitudes site-index))
             (q-self    (amplitude-imag amplitudes site-index))
             (re-action (hamiltonian-action-real hamiltonian site-index))
             (im-action (hamiltonian-action-imag hamiltonian site-index))
             (re-slot   (amplitude-group-real-slot-name amplitudes site-index))
             (im-slot   (amplitude-group-imag-slot-name amplitudes site-index))
             (p-next    (compose-physics:sum
                         p-self
                         (compose-physics:product dt im-action)))
             (q-next    (compose-physics:sum
                         q-self
                         (compose-physics:scale -1.0d0
                                                (compose-physics:product dt re-action)))))
        (push (cons re-slot p-next) specs)
        (push (cons im-slot q-next) specs)))
    (nreverse specs)))


(defun imaginary-time-step (&key hamiltonian dt)
  "Return a list of (slot-name . expression) pairs encoding one
   Wick-rotated step (t -> -i tau) of the form

     p_i  <-  p_i  -  dt * Re(H u)_i
     q_i  <-  q_i  -  dt * Im(H u)_i

   which damps high-energy components and converges (after periodic
   renormalisation by the consumer) toward the lowest-energy eigenstate
   that overlaps the initial state. DT is the imaginary-time step IR
   expression."
  (check-type hamiltonian tight-binding-hamiltonian)
  (check-type dt          expression)
  (let* ((amplitudes (tight-binding-hamiltonian-amplitudes hamiltonian))
         (count      (amplitude-group-count amplitudes))
         (specs      '()))
    (loop for site-index below count do
      (let* ((p-self    (amplitude-real amplitudes site-index))
             (q-self    (amplitude-imag amplitudes site-index))
             (re-action (hamiltonian-action-real hamiltonian site-index))
             (im-action (hamiltonian-action-imag hamiltonian site-index))
             (re-slot   (amplitude-group-real-slot-name amplitudes site-index))
             (im-slot   (amplitude-group-imag-slot-name amplitudes site-index))
             (p-next    (compose-physics:sum
                         p-self
                         (compose-physics:scale -1.0d0
                                                (compose-physics:product dt re-action))))
             (q-next    (compose-physics:sum
                         q-self
                         (compose-physics:scale -1.0d0
                                                (compose-physics:product dt im-action)))))
        (push (cons re-slot p-next) specs)
        (push (cons im-slot q-next) specs)))
    (nreverse specs)))
