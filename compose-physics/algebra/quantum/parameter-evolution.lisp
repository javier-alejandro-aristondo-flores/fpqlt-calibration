;;; Ramp-able parameter dynamics.
;;;
;;; A ramp-able parameter is an ordinary slot that gains a companion
;;; rate slot. The dynamical update rule advances the parameter under
;;; its rate every Step:
;;;
;;;   X_next = X + dt * X_rate
;;;
;;; When the rate slot is zero (the default after the consumer's
;;; previous set-rate channel poke has expired), the parameter is
;;; constant. When the rate is nonzero, the parameter ramps. To start
;;; a ramp the consumer pokes a set-rate channel that loads the
;;; relevant rate slot; to stop it, they poke again with rate=0.
;;;
;;; declare-ramp-able is a thin helper that produces the (slot-name .
;;; expression) update-spec pair for the parameter. The consumer
;;; collects these and threads them into make-quantum-problem's
;;; :update-specs alongside the Schrödinger-step's amplitude updates.
;;;
;;; The companion rate slot itself is allocated by the consumer in
;;; with-quantum-state (one named real slot per ramp-able parameter)
;;; so the slot index is fixed at problem-definition time. The rate
;;; slot has no explicit update; identity-default keeps it at whatever
;;; the consumer last set it to until the next set-rate poke.

(in-package #:compose-physics/quantum)


(defun declare-ramp-able (&key parameter rate dt)
  "Return the update-spec pair (slot-name . expression) advancing
   PARAMETER under its companion RATE for one timestep DT.

   PARAMETER : unit-coefficient term referencing the parameter slot.
   RATE      : unit-coefficient term referencing the parameter's
               companion rate slot.
   DT        : an IR expression for the timestep (typically the
               unit-coefficient term referencing the dt slot).

   Result is a single (slot-name . expression) pair suitable for
   appending into make-quantum-problem's :update-specs list. The
   slot-name is taken from PARAMETER's term-name; the expression is
   (sum PARAMETER (product DT RATE))."
  (unless (term-p parameter)
    (error "declare-ramp-able: parameter must be a plain term, got ~S" parameter))
  (unless (term-p rate)
    (error "declare-ramp-able: rate must be a plain term, got ~S" rate))
  (check-type dt expression)
  (let ((parameter-name (term-name parameter)))
    (when (zerop (length parameter-name))
      (error "declare-ramp-able: parameter term has no slot name"))
    (cons parameter-name
          (sum parameter (product dt rate)))))


(eval-when (:load-toplevel :execute)

  ;; Slot layout for the test: 0=J0, 1=J0_rate, 2=dt.
  (let* ((j0      (term 1.0d0 0 :name "j0"))
         (j0-rate (term 1.0d0 1 :name "j0_rate"))
         (dt      (term 1.0d0 2 :name "dt"))
         (spec    (declare-ramp-able :parameter j0 :rate j0-rate :dt dt)))
    (assert (consp spec))
    (assert (string= (car spec) "j0"))
    ;; Numerical: with state[0]=1.0 (J0), state[1]=0.5 (J0_rate),
    ;; state[2]=0.1 (dt), the update evaluates to 1.0 + 0.1*0.5 = 1.05.
    (let ((state (make-array 3 :element-type 'double-float
                               :initial-contents '(1.0d0 0.5d0 0.1d0))))
      (assert (= 1.05d0 (funcall (cdr spec) state)) ()
              "expected J0_next = 1.0 + 0.1*0.5 = 1.05, got ~A"
              (funcall (cdr spec) state)))
    ;; Zero rate keeps the parameter constant.
    (let ((state (make-array 3 :element-type 'double-float
                               :initial-contents '(2.5d0 0.0d0 0.001d0))))
      (assert (= 2.5d0 (funcall (cdr spec) state)) ()
              "with zero rate the parameter must not advance, got ~A"
              (funcall (cdr spec) state))))

  ;; Non-term DT works (a scaled term, for example).
  (let* ((j0       (term 1.0d0 0 :name "j0"))
         (j0-rate  (term 1.0d0 1 :name "j0_rate"))
         (half-dt  (scale 0.5d0 (term 1.0d0 2 :name "dt")))
         (spec     (declare-ramp-able :parameter j0 :rate j0-rate :dt half-dt))
         (state    (make-array 3 :element-type 'double-float
                                 :initial-contents '(1.0d0 4.0d0 0.1d0))))
    ;; J0_next = 1.0 + (0.5*0.1) * 4.0 = 1.0 + 0.2 = 1.2.
    (assert (= 1.2d0 (funcall (cdr spec) state))))

  ;; Errors when parameter or rate are not plain terms.
  (let ((j0      (term 1.0d0 0 :name "j0"))
        (j0-rate (term 1.0d0 1 :name "j0_rate"))
        (dt      (term 1.0d0 2 :name "dt")))
    (handler-case
        (progn
          (declare-ramp-able :parameter (sum j0 j0) :rate j0-rate :dt dt)
          (assert nil () "expected error from non-term parameter"))
      (error () nil))
    (handler-case
        (progn
          (declare-ramp-able :parameter j0 :rate (literal 0.0d0) :dt dt)
          (assert nil () "expected error from non-term rate"))
      (error () nil))))
