;;; Channel mechanism — typed perturbation pokes.
;;;
;;; Externally, a channel is a uniform interface: write a typed request
;;; to a designated set of slot inputs, then call Step. Internally,
;;; compute_update's body knows what each kind of request means and
;;; applies the correct additive contribution to the relevant target
;;; slots, then zeroes the input slots so the next Step starts clean.
;;;
;;; The channel struct is the bundle:
;;;
;;;   :name           — diagnostic string ("creation:psi", "quench:hamiltonian")
;;;   :input-slots    — list of slot-name strings the channel reads
;;;   :contributions  — list of (target-slot-name . additive-expression) pairs
;;;
;;; The make-quantum-problem aggregator threads channels into the final
;;; update-spec list:
;;;   - input slots get explicit auto-zero specs (literal 0.0d0)
;;;   - contributions are summed onto each target slot's update rule
;;;
;;; Standard channels exposed:
;;;
;;;   creation-channel    — additive amplitude poke (b_k^dagger alpha)
;;;   quench-channel      — instantaneous parameter set (X <- target_value)
;;;   phase-kick-channel  — rotate one amplitude (psi_k -> e^{i theta} psi_k)
;;;
;;; Both are constructed by passing in the term references the consumer
;;; allocated in with-quantum-state. The channel reads the term-name of
;;; each input to record the slot name; the term-index already lives on
;;; the term and is consumed during expression evaluation.

(in-package #:compose-physics/quantum)


(defstruct (channel
            (:constructor %make-channel))
  (name           ""  :type string :read-only t)
  (input-slots    nil :type list   :read-only t)
  (contributions  nil :type list   :read-only t))


(defun make-channel (&key name input-slots contributions)
  "Construct a channel with the given inputs and contributions.

   NAME           : diagnostic string.
   INPUT-SLOTS    : list of slot-name strings the consumer pokes
                    before firing this channel. Each name must
                    match a slot in the problem's slot list.
   CONTRIBUTIONS  : list of (target-slot-name . expression) pairs.
                    The expression is added to the target slot's
                    update rule; multiple channels poking the
                    same target slot compose additively.

   Channels are the building block of typed perturbation
   dispatch. The compose-physics codegen never knows the channel
   exists — it sees only the merged update specs that
   make-quantum-problem produces."
  (check-type name string)
  (check-type input-slots list)
  (check-type contributions list)
  (loop for slot-name in input-slots do
    (check-type slot-name string)
    (when (zerop (length slot-name))
      (error "channel ~S has an empty input-slot name" name)))
  (loop for entry in contributions do
    (unless (and (consp entry)
                 (stringp (car entry))
                 (typep (cdr entry) 'expression))
      (error "channel ~S contribution must be (slot-name . expression), got ~S"
             name entry))
    (when (zerop (length (car entry)))
      (error "channel ~S contribution has an empty target-slot name" name)))
  (%make-channel :name name
                 :input-slots input-slots
                 :contributions contributions))


(defun %require-plain-term (object label channel-name)
  "Validate that OBJECT is a unit-coefficient term referencing a single
   slot, and return its slot-name string."
  (unless (term-p object)
    (error "channel ~S input ~A must be a plain term reference, got ~S"
           channel-name label object))
  (let ((coefficient (term-coefficient object)))
    (unless (= 1.0d0 coefficient)
      (error "channel ~S input ~A must be a unit-coefficient term, got coefficient ~A"
             channel-name label coefficient)))
  (let ((slot-name (term-name object)))
    (when (zerop (length slot-name))
      (error "channel ~S input ~A is a term without a slot name; use with-quantum-state to allocate it"
             channel-name label))
    slot-name))


(defun %indicator-vector (vertex-count active-index active-expression)
  "Build a length-VERTEX-COUNT simple-vector whose ACTIVE-INDEX-th
   entry is ACTIVE-EXPRESSION and whose other entries are (literal 0.0d0).
   Used as the branch vector of a select that fires only when its
   integer-target key matches ACTIVE-INDEX."
  (let ((branches (make-array vertex-count
                              :initial-element (literal 0.0d0))))
    (setf (aref branches active-index) active-expression)
    branches))


(defun creation-channel (&key amplitudes target-input amp-real-input amp-imag-input)
  "Construct a creation channel for the AMPLITUDES amplitude-group.

   The channel implements b_k^dagger * alpha as an additive amplitude
   poke. When the consumer pokes (target-input = k, amp-real-input =
   Re(alpha), amp-imag-input = Im(alpha)) and calls Step:

     psi_re_k += amp-real-input
     psi_im_k += amp-imag-input

   for every site k in the amplitude group's range. The dispatch is
   geometry-agnostic — the contribution at site k is simply the
   additive delta select(target, [0, ..., 0, alpha_k, 0, ..., 0])
   with alpha_k at position k.

   Inputs:

     :amplitudes        — amplitude-group whose vertex count fixes the
                          dispatch range.
     :target-input      — unit-coefficient term referencing the
                          consumer's create_target_index slot.
     :amp-real-input    — unit-coefficient term referencing the
                          consumer's create_amp_re slot.
     :amp-imag-input    — unit-coefficient term referencing the
                          consumer's create_amp_im slot.

   The three input slots auto-zero after firing so a single poke is a
   single Step's contribution; subsequent Steps with no poke leave the
   amplitudes untouched by this channel."
  (check-type amplitudes amplitude-group)
  (let* ((channel-name (format nil "creation:~A" (amplitude-group-name amplitudes)))
         (target-name    (%require-plain-term target-input    "target-input"    channel-name))
         (amp-real-name  (%require-plain-term amp-real-input  "amp-real-input"  channel-name))
         (amp-imag-name  (%require-plain-term amp-imag-input  "amp-imag-input"  channel-name))
         (vertex-count   (amplitude-group-count amplitudes))
         (contributions  '()))
    (loop for site-index below vertex-count do
      (let ((re-target-slot (amplitude-group-real-slot-name amplitudes site-index))
            (im-target-slot (amplitude-group-imag-slot-name amplitudes site-index)))
        (push (cons re-target-slot
                    (select target-input
                            (%indicator-vector vertex-count site-index amp-real-input)))
              contributions)
        (push (cons im-target-slot
                    (select target-input
                            (%indicator-vector vertex-count site-index amp-imag-input)))
              contributions)))
    (make-channel
     :name           channel-name
     :input-slots    (list target-name amp-real-name amp-imag-name)
     :contributions  (nreverse contributions))))


(defun %quench-branches-1-indexed (parameter-count active-index delta-when-active)
  "Build the (parameter-count + 1)-length branch vector for the
   1-indexed quench dispatch. Index 0 holds (literal 0.0d0) — the
   inert branch that fires after the auto-zero of quench_target. Index
   p+1 holds DELTA-WHEN-ACTIVE for parameter p; all other p+1 positions
   hold (literal 0.0d0).

   The 1-indexed convention exists because target slots auto-zero to
   0.0, and 0 also names a valid parameter under the 0-indexed scheme;
   the additive contribution at the auto-zeroed state would otherwise
   spuriously quench parameter 0 to (value - X_0) = -X_0 every step.
   With 1-indexing, target=0 lands on the literal-zero branch and the
   contribution to every parameter is exactly 0."
  (let ((branches (make-array (1+ parameter-count)
                              :initial-element (literal 0.0d0))))
    (setf (aref branches (1+ active-index)) delta-when-active)
    branches))


(defun quench-channel (&key parameter-slots target-input value-input)
  "Construct a quench channel for a list of PARAMETER-SLOTS.

   PARAMETER-SLOTS is a sequence of unit-coefficient terms — one per
   ramp-able parameter — in the canonical order the consumer chose.
   The channel implements an instantaneous parameter set (a quench in
   the physics sense): when the consumer pokes (target-input = p+1,
   value-input = X*), the slot at parameter index p is replaced by X*.

   The dispatch is 1-indexed: target=0 is the inert state (every
   contribution evaluates to 0), and target=p+1 quenches parameter p.
   This convention exists because the channel input slots auto-zero
   to 0.0 after firing; under a 0-indexed dispatch, target=0 would
   spuriously fire on parameter 0 every step. The Python controller
   that fires this channel adds 1 to its parameter index when poking
   target.

   The contribution to parameter slot X_p is the additive delta:
     X_p += branch[target] where branch[p+1] = (value - X_p), else 0.
   On firing, X_p_next = X_p + (X* - X_p) = X*. On the auto-zeroed
   target=0 state, every branch[0] = 0 so X_p_next = X_p.

   Inputs:

     :parameter-slots — sequence of unit-coefficient terms (terms with
                        coefficient 1.0 referencing single slots) for
                        each ramp-able parameter, in canonical order.
                        The dispatch range is 1..(length parameter-slots).
     :target-input    — unit-coefficient term referencing the
                        consumer's quench_target_param_index slot.
                        Pokes are 1-indexed.
     :value-input     — unit-coefficient term referencing the
                        consumer's quench_target_value slot.

   The two input slots auto-zero after firing."
  (let* ((channel-name "quench")
         (target-name (%require-plain-term target-input "target-input" channel-name))
         (value-name  (%require-plain-term value-input  "value-input"  channel-name))
         (parameter-vector (coerce parameter-slots 'simple-vector))
         (parameter-count  (length parameter-vector)))
    (when (zerop parameter-count)
      (error "quench-channel requires at least one parameter slot"))
    (loop for parameter across parameter-vector
          for parameter-index from 0
          do (let ((label (format nil "parameter-slot[~D]" parameter-index)))
               (%require-plain-term parameter parameter-index label)))
    (let ((contributions '()))
      (loop for parameter across parameter-vector
            for parameter-index from 0
            do (let* ((parameter-name (term-name parameter))
                      (delta-when-active
                        (sum value-input
                             (scale -1.0d0 parameter)))
                      (active-branches
                        (%quench-branches-1-indexed parameter-count
                                                    parameter-index
                                                    delta-when-active)))
                 (push (cons parameter-name
                             (select target-input active-branches))
                       contributions)))
      (make-channel
       :name           channel-name
       :input-slots    (list target-name value-name)
       :contributions  (nreverse contributions)))))


(defun phase-kick-channel (&key amplitudes target-input angle-input)
  "Construct a phase-kick channel for the AMPLITUDES amplitude-group.

   The channel implements a single-site phase rotation
   psi_k -> exp(i * theta) * psi_k. When the consumer pokes
   (target-input = k+1, angle-input = theta) and calls Step:

     psi_re_k_next = cos(theta) * psi_re_k - sin(theta) * psi_im_k
     psi_im_k_next = sin(theta) * psi_re_k + cos(theta) * psi_im_k

   for the targeted site k; every other site is identity. The dispatch
   is 1-indexed (same convention as quench-channel): target-input=0 is
   the inert state (every contribution evaluates to 0); target-input=k+1
   rotates site k. The 1-indexing exists because target-input auto-zeros
   to 0.0 after firing; under a 0-indexed dispatch, target=0 would
   spuriously rotate site 0 every step.

   The contributions are additive deltas on the auto-default identity:
     psi_re_k += branch[target] where branch[k+1] = (cos-1)*psi_re_k - sin*psi_im_k.
     psi_im_k += branch[target] where branch[k+1] = sin*psi_re_k + (cos-1)*psi_im_k.
   On firing, psi_re_k_next = psi_re_k + (cos-1)*psi_re_k - sin*psi_im_k
                            = cos*psi_re_k - sin*psi_im_k. Likewise psi_im.
   On the auto-zeroed target=0 state, every branch[0] = 0 so the
   amplitude is unchanged.

   Inputs:

     :amplitudes      — amplitude-group whose vertex count fixes the
                        dispatch range.
     :target-input    — unit-coefficient term referencing the consumer's
                        phase_kick_target_index slot. Pokes are 1-indexed.
     :angle-input     — unit-coefficient term referencing the consumer's
                        phase_kick_angle slot.

   The two input slots auto-zero after firing."
  (check-type amplitudes amplitude-group)
  (let* ((channel-name (format nil "phase-kick:~A" (amplitude-group-name amplitudes)))
         (target-name  (%require-plain-term target-input "target-input" channel-name))
         (angle-name   (%require-plain-term angle-input  "angle-input"  channel-name))
         (vertex-count (amplitude-group-count amplitudes))
         (cosine       (apply :cos angle-input))
         (sine         (apply :sin angle-input))
         (cos-minus-one (sum cosine (literal -1.0d0)))
         (contributions '()))
    (loop for site-index below vertex-count do
      (let* ((re-target-slot (amplitude-group-real-slot-name amplitudes site-index))
             (im-target-slot (amplitude-group-imag-slot-name amplitudes site-index))
             (psi-re         (amplitude-real amplitudes site-index))
             (psi-im         (amplitude-imag amplitudes site-index))
             (re-delta       (sum (product cos-minus-one psi-re)
                                  (scale -1.0d0 (product sine psi-im))))
             (im-delta       (sum (product sine psi-re)
                                  (product cos-minus-one psi-im)))
             (re-branches    (%quench-branches-1-indexed vertex-count site-index re-delta))
             (im-branches    (%quench-branches-1-indexed vertex-count site-index im-delta)))
        (push (cons re-target-slot
                    (select target-input re-branches))
              contributions)
        (push (cons im-target-slot
                    (select target-input im-branches))
              contributions)))
    (make-channel
     :name           channel-name
     :input-slots    (list target-name angle-name)
     :contributions  (nreverse contributions))))


(eval-when (:load-toplevel :execute)
  ;; A two-site amplitude group at slots 0..3 (psi_re_0, psi_im_0,
  ;; psi_re_1, psi_im_1) plus three creation-channel input slots at
  ;; 4..6 (target, amp_re, amp_im).
  (let* ((amplitudes (make-amplitude-group :name "psi" :count 2 :base-index 0))
         (target-input   (term 1.0d0 4 :name "create_target_index"))
         (amp-real-input (term 1.0d0 5 :name "create_amp_re"))
         (amp-imag-input (term 1.0d0 6 :name "create_amp_im"))
         (channel (creation-channel
                   :amplitudes amplitudes
                   :target-input target-input
                   :amp-real-input amp-real-input
                   :amp-imag-input amp-imag-input)))
    (assert (channel-p channel))
    (assert (equal (channel-input-slots channel)
                   '("create_target_index" "create_amp_re" "create_amp_im")))
    ;; Two sites x two real/imag = four contribution entries.
    (assert (= 4 (length (channel-contributions channel))))
    ;; Each contribution targets one of the four amplitude slots.
    (let ((targets (mapcar #'car (channel-contributions channel))))
      (assert (member "psi_re_0" targets :test #'string=))
      (assert (member "psi_im_0" targets :test #'string=))
      (assert (member "psi_re_1" targets :test #'string=))
      (assert (member "psi_im_1" targets :test #'string=)))
    ;; Each contribution is a select over the input target.
    (loop for entry in (channel-contributions channel) do
      (assert (select-p (cdr entry)) ()
              "creation-channel contribution to ~A must be a select, got ~S"
              (car entry) (cdr entry)))
    ;; Numerical check: with target=0, amp_re=2, amp_im=3 in the state
    ;; buffer, contribution to psi_re_0 should evaluate to 2 (branch 0
    ;; fires, returning amp_re_input). Contribution to psi_re_1 should
    ;; be 0 (branch 1 holds (literal 0)).
    (let ((state (make-array 7 :element-type 'double-float
                               :initial-contents '(0.0d0 0.0d0 0.0d0 0.0d0
                                                   0.0d0 ; create_target_index = 0
                                                   2.0d0 ; create_amp_re = 2
                                                   3.0d0 ; create_amp_im = 3
                                                   ))))
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (= 2.0d0 (cdr (assoc "psi_re_0" contribution-by-name :test #'string=))))
        (assert (= 3.0d0 (cdr (assoc "psi_im_0" contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "psi_re_1" contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "psi_im_1" contribution-by-name :test #'string=)))))
      ;; With target=1, amp_re=5, contribution to psi_re_0 = 0, psi_re_1 = 5.
      (setf (aref state 4) 1.0d0)
      (setf (aref state 5) 5.0d0)
      (setf (aref state 6) 7.0d0)
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (= 0.0d0 (cdr (assoc "psi_re_0" contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "psi_im_0" contribution-by-name :test #'string=))))
        (assert (= 5.0d0 (cdr (assoc "psi_re_1" contribution-by-name :test #'string=))))
        (assert (= 7.0d0 (cdr (assoc "psi_im_1" contribution-by-name :test #'string=)))))))

  ;; Quench channel over two parameter slots at indices 7 and 8, with
  ;; target-input at 9 and value-input at 10.
  (let* ((j0       (term 1.0d0 7 :name "j0"))
         (phi-g    (term 1.0d0 8 :name "phig"))
         (target-input (term 1.0d0  9 :name "quench_target_param_index"))
         (value-input  (term 1.0d0 10 :name "quench_target_value"))
         (channel (quench-channel
                   :parameter-slots (list j0 phi-g)
                   :target-input target-input
                   :value-input  value-input)))
    (assert (channel-p channel))
    (assert (equal (channel-input-slots channel)
                   '("quench_target_param_index" "quench_target_value")))
    (assert (= 2 (length (channel-contributions channel))))
    ;; 1-indexed dispatch: target=0 is inert (every contribution = 0
    ;; regardless of value); target=1 quenches parameter 0 (j0);
    ;; target=2 quenches parameter 1 (phig).
    (let ((state (make-array 11 :element-type 'double-float
                                :initial-contents '(0.0d0 0.0d0 0.0d0 0.0d0
                                                    0.0d0 0.0d0 0.0d0
                                                    1.0d0  ; j0 = 1
                                                    2.0d0  ; phig = 2
                                                    0.0d0  ; quench_target_param_index = 0 (inert)
                                                    5.0d0  ; quench_target_value = 5 (ignored when target=0)
                                                    ))))
      ;; With target=0 (auto-zeroed state), every contribution is 0.
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (= 0.0d0 (cdr (assoc "j0"   contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "phig" contribution-by-name :test #'string=)))))
      ;; With target=1, value=5: j0 contribution = 5 - 1 = 4 (so j0 -> 5).
      (setf (aref state  9) 1.0d0)
      (setf (aref state 10) 5.0d0)
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (= 4.0d0 (cdr (assoc "j0"   contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "phig" contribution-by-name :test #'string=)))))
      ;; With target=2, value=10: phig contribution = 10 - 2 = 8.
      (setf (aref state  9) 2.0d0)
      (setf (aref state 10) 10.0d0)
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (= 0.0d0 (cdr (assoc "j0"   contribution-by-name :test #'string=))))
        (assert (= 8.0d0 (cdr (assoc "phig" contribution-by-name :test #'string=)))))))

  ;; Phase-kick channel over a two-site amplitude group at slots 0..3,
  ;; with target-input at 4 and angle-input at 5.
  (let* ((amplitudes (make-amplitude-group :name "psi" :count 2 :base-index 0))
         (target-input (term 1.0d0 4 :name "phase_kick_target_index"))
         (angle-input  (term 1.0d0 5 :name "phase_kick_angle"))
         (channel (phase-kick-channel
                   :amplitudes amplitudes
                   :target-input target-input
                   :angle-input  angle-input)))
    (assert (channel-p channel))
    (assert (equal (channel-input-slots channel)
                   '("phase_kick_target_index" "phase_kick_angle")))
    (assert (= 4 (length (channel-contributions channel))))
    ;; With target=0 (auto-zeroed state), every contribution is 0.
    (let ((state (make-array 6 :element-type 'double-float
                                :initial-contents '(1.0d0 0.0d0 ; psi_0 = 1 + 0i
                                                    0.5d0 0.3d0 ; psi_1 = 0.5 + 0.3i
                                                    0.0d0  ; phase_kick_target_index = 0
                                                    1.5d0  ; phase_kick_angle = 1.5 (ignored)
                                                    ))))
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (= 0.0d0 (cdr (assoc "psi_re_0" contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "psi_im_0" contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "psi_re_1" contribution-by-name :test #'string=))))
        (assert (= 0.0d0 (cdr (assoc "psi_im_1" contribution-by-name :test #'string=)))))
      ;; With target=1 (rotate site 0), angle=pi/2: cos=0, sin=1.
      ;;   psi_re_0_delta = (0-1)*1.0 - 1.0*0.0 = -1.0  (so psi_re_0_next = 0)
      ;;   psi_im_0_delta = 1.0*1.0 + (0-1)*0.0 = 1.0   (so psi_im_0_next = 1)
      ;;   psi_re_1_delta = 0, psi_im_1_delta = 0
      (setf (aref state 4) 1.0d0)
      (setf (aref state 5) (* 0.5d0 pi))
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (< (abs (- -1.0d0 (cdr (assoc "psi_re_0" contribution-by-name :test #'string=))))
                   1.0d-12))
        (assert (< (abs (-  1.0d0 (cdr (assoc "psi_im_0" contribution-by-name :test #'string=))))
                   1.0d-12))
        (assert (< (abs (cdr (assoc "psi_re_1" contribution-by-name :test #'string=))) 1.0d-12))
        (assert (< (abs (cdr (assoc "psi_im_1" contribution-by-name :test #'string=))) 1.0d-12)))
      ;; With target=2 (rotate site 1), angle=pi: cos=-1, sin=0.
      ;;   psi_re_1_delta = (-1-1)*0.5 - 0.0*0.3 = -1.0  (psi_re_1_next = -0.5)
      ;;   psi_im_1_delta = 0.0*0.5 + (-1-1)*0.3 = -0.6  (psi_im_1_next = -0.3)
      (setf (aref state 4) 2.0d0)
      (setf (aref state 5) pi)
      (let ((contribution-by-name
             (loop for entry in (channel-contributions channel)
                   collect (cons (car entry)
                                 (funcall (cdr entry) state)))))
        (assert (< (abs (cdr (assoc "psi_re_0" contribution-by-name :test #'string=))) 1.0d-12))
        (assert (< (abs (cdr (assoc "psi_im_0" contribution-by-name :test #'string=))) 1.0d-12))
        (assert (< (abs (- -1.0d0 (cdr (assoc "psi_re_1" contribution-by-name :test #'string=))))
                   1.0d-12))
        (assert (< (abs (- -0.6d0 (cdr (assoc "psi_im_1" contribution-by-name :test #'string=))))
                   1.0d-12))))))
