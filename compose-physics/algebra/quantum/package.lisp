;;; The :compose-physics/quantum authoring package.
;;;
;;; A sibling to :compose-physics that provides physics-shaped authoring
;;; primitives for closed-form quantum-mechanics problems on a flat
;;; double-precision state buffer. Every form exported here expands to
;;; standard 7-primitive IR (term, literal, sum, product, scale, apply,
;;; select) consumed by the existing compose-physics emission pipeline.
;;; The IR stays closed; only the authoring surface is enriched.
;;;
;;; The package complements rather than replaces :compose-physics. A
;;; problem authored against :compose-physics/quantum is a standard
;;; compose-physics::problem under the hood — the channel mechanism
;;; expands to additive contributions on existing update slots plus
;;; auto-zero specs implemented as (literal 0.0d0) updates on each
;;; channel input slot. compose-physics still emits exactly two C
;;; entry points (compute_residual, compute_update); state preparation
;;; flows through compute_update via consumer pokes on channel input
;;; slots.

(defpackage #:compose-physics/quantum
  (:use #:cl)
  (:shadowing-import-from #:compose-physics #:apply)
  (:import-from #:compose-physics
                ;; IR construction
                #:term #:literal #:sum #:product #:scale #:select
                #:make-apply-node
                #:expression #:expression-children
                #:term-coefficient #:term-index #:term-name #:term-p
                #:literal-value #:literal-p
                #:select-key #:select-branches #:select-p
                #:walk-expression
                ;; Problem construction
                #:problem #:problem-p
                #:problem-name #:problem-slot-names
                #:problem-residual-rows #:problem-update-rows
                #:problem-slot-count #:problem-residual-count
                #:residual-row #:residual-row-name #:residual-row-expression
                #:update-row #:update-row-slot-name #:update-row-slot-index
                #:update-row-expression #:update-row-explicit-p
                #:make-problem)
  (:export
   ;; Amplitude groups: complex slots backed by interleaved real pairs.
   #:amplitude-group
   #:amplitude-group-p
   #:amplitude-group-name
   #:amplitude-group-count
   #:amplitude-group-real-slot-name
   #:amplitude-group-imag-slot-name
   #:amplitude-real
   #:amplitude-imag

   ;; Hermitian tight-binding Hamiltonian.
   #:complex-hopping
   #:complex-hopping-p
   #:complex-hopping-magnitude
   #:complex-hopping-phase
   #:tight-binding-hamiltonian
   #:tight-binding-hamiltonian-p
   #:hamiltonian-action-real
   #:hamiltonian-action-imag
   #:graph-tight-binding-hamiltonian
   #:topology
   #:topology-p
   #:topology-vertex-count
   #:topology-edges
   #:topology-coordinates
   #:make-topology

   ;; Channel mechanism — typed perturbation pokes auto-zeroed each Step.
   #:channel
   #:channel-p
   #:channel-name
   #:channel-input-slots
   #:channel-contributions
   #:make-channel
   #:creation-channel
   #:quench-channel
   #:phase-kick-channel

   ;; Ramp-able parameter dynamics.
   #:declare-ramp-able

   ;; Dynamical updates.
   #:schrodinger-step
   #:imaginary-time-step

   ;; Residuals.
   #:eigenvalue-residual

   ;; Assembly.
   #:make-quantum-problem
   #:with-quantum-state
   #:*slot-names*))
