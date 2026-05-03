;;; with-quantum-state binding macro and make-quantum-problem aggregator.
;;;
;;; with-quantum-state allocates contiguous slot ranges for each binding
;;; group declared in its bindings and lexically binds Lisp symbols to
;;; the corresponding IR objects (amplitude-group, vector of terms, or
;;; bare term). The slot-name vector returned by (slot-names <ctx>) is
;;; the canonical (index -> name) map the consumer threads into
;;; make-quantum-problem.
;;;
;;; Binding forms:
;;;
;;;   (amplitudes  <name> <count>)   complex amplitude group: 2*count slots
;;;   (real-array  <name> <count>)   indexed real slot vector: count slots
;;;   (real        <name> ...)       one real slot per name
;;;
;;; The slot-name strings are derived as
;;;
;;;   <name>_re_<k>, <name>_im_<k>   for amplitude groups (k in [0, count))
;;;   <name>_<k>                     for real-array bindings
;;;   <name>                          for real bindings
;;;
;;; The downcased symbol name is used (matching compose-physics:with-state).
;;;
;;; make-quantum-problem composes the slot-name vector from the binding
;;; groups, validates that residual-specs and update-specs reference
;;; only declared slots, and forwards to compose-physics:make-problem.

(in-package #:compose-physics/quantum)


(defstruct (quantum-state-context
            (:constructor %make-quantum-state-context))
  (slot-names      nil :type list)
  (binding-records nil :type list))


(defstruct (%binding-record
            (:constructor %make-binding-record))
  (kind           nil :type symbol)
  (symbol         nil)
  (slot-base      0   :type fixnum)
  (slot-count     0   :type fixnum)
  (amplitude-group nil :type (or amplitude-group null)))


(defun %expand-binding (binding next-index)
  "Inspect BINDING (the user's source form) and return three values:
   (binding-record, list-of-slot-name-strings, next-index-after).
   No IR construction happens here — the macro emits the IR forms that
   reify those bindings at expansion time."
  (unless (and (consp binding) (symbolp (first binding)))
    (error "with-quantum-state: malformed binding ~S (expected (kind ...))" binding))
  (let* ((kind-symbol (first binding))
         (kind        (intern (symbol-name kind-symbol) :keyword))
         (rest        (rest  binding)))
    (case kind
      (:amplitudes
       (unless (and (= (length rest) 2)
                    (symbolp (first rest))
                    (integerp (second rest))
                    (not (minusp (second rest))))
         (error "with-quantum-state: bad amplitudes binding ~S (expected (amplitudes <symbol> <count>))"
                binding))
       (let* ((symbol      (first rest))
              (count       (second rest))
              (group       (make-amplitude-group
                            :name       (string-downcase (symbol-name symbol))
                            :count      count
                            :base-index next-index))
              (slot-names  (amplitude-group-slot-names group))
              (slot-count  (* 2 count)))
         (values
          (%make-binding-record :kind            'amplitudes
                                :symbol          symbol
                                :slot-base       next-index
                                :slot-count      slot-count
                                :amplitude-group group)
          slot-names
          (+ next-index slot-count))))
      (:real-array
       (unless (and (= (length rest) 2)
                    (symbolp (first rest))
                    (integerp (second rest))
                    (not (minusp (second rest))))
         (error "with-quantum-state: bad real-array binding ~S (expected (real-array <symbol> <count>))"
                binding))
       (let* ((symbol     (first rest))
              (count      (second rest))
              (lower-name (string-downcase (symbol-name symbol)))
              (slot-names (loop for index below count
                                collect (format nil "~A_~D" lower-name index))))
         (values
          (%make-binding-record :kind       'real-array
                                :symbol     symbol
                                :slot-base  next-index
                                :slot-count count)
          slot-names
          (+ next-index count))))
      (:real
       (unless (and rest (every #'symbolp rest))
         (error "with-quantum-state: bad real binding ~S (expected (real <symbol> ...))" binding))
       (let* ((symbols    rest)
              (slot-count (length symbols))
              (slot-names (mapcar (lambda (symbol)
                                    (string-downcase (symbol-name symbol)))
                                  symbols)))
         (values
          (%make-binding-record :kind       'real
                                :symbol     symbols
                                :slot-base  next-index
                                :slot-count slot-count)
          slot-names
          (+ next-index slot-count))))
      (otherwise
       (error "with-quantum-state: unknown binding kind ~S in ~S (expected one of: amplitudes, real-array, real)"
              kind-symbol binding)))))


(defun %binding-let-clauses (binding-records)
  "Return a list of (symbol form) pairs threading each binding record
   into a Lisp-level binding inside the with-quantum-state expansion.

   * amplitudes  -> binds <symbol> to the amplitude-group instance (a
                    runtime constructor call so the expansion never
                    embeds an opaque CLOS object literal).
   * real-array  -> binds <symbol> to a simple-vector of unit-coefficient
                    term IR nodes, ready for (aref <symbol> <k>) access.
   * real        -> binds each named symbol to its unit-coefficient term."
  (let ((clauses '()))
    (dolist (record binding-records)
      (ecase (%binding-record-kind record)
        (amplitudes
         (push (list (%binding-record-symbol record)
                     `(make-amplitude-group
                       :name       ',(string-downcase
                                      (symbol-name
                                       (%binding-record-symbol record)))
                       :count      ,(/ (%binding-record-slot-count record) 2)
                       :base-index ,(%binding-record-slot-base record)))
               clauses))
        (real-array
         (let* ((symbol     (%binding-record-symbol record))
                (count      (%binding-record-slot-count record))
                (slot-base  (%binding-record-slot-base record))
                (lower-name (string-downcase (symbol-name symbol)))
                (term-forms (loop for index below count
                                  collect `(term 1.0d0
                                                 ,(+ slot-base index)
                                                 :name ,(format nil "~A_~D"
                                                                lower-name index)))))
           (push (list symbol `(vector ,@term-forms)) clauses)))
        (real
         (let ((symbols   (%binding-record-symbol record))
               (slot-base (%binding-record-slot-base record)))
           (loop for symbol in symbols
                 for offset from 0
                 do (push (list symbol
                                `(term 1.0d0
                                       ,(+ slot-base offset)
                                       :name ,(string-downcase
                                               (symbol-name symbol))))
                          clauses))))))
    (nreverse clauses)))


(defmacro with-quantum-state (bindings &body body)
  "Bind a sequence of slot groups to lexical Lisp symbols and evaluate
   BODY in their scope. See the file-header for the supported binding
   forms. The bindings appear in slot-allocation order; the slot-name
   list is materialised at macro-expansion time and bound to the
   variable *slot-names* inside BODY for the consumer's use (typically
   passed to make-quantum-problem)."
  (let ((records '())
        (all-slot-names '())
        (next-index 0))
    (dolist (binding bindings)
      (multiple-value-bind (record slot-names new-next)
          (%expand-binding binding next-index)
        (push record records)
        (setf all-slot-names (append all-slot-names slot-names))
        (setf next-index new-next)))
    (let ((records (nreverse records)))
      `(let ,(%binding-let-clauses records)
         (declare (ignorable ,@(loop for record in records
                                     when (%binding-record-symbol record)
                                     append (let ((symbol (%binding-record-symbol record)))
                                              (if (listp symbol) symbol (list symbol))))))
         (let ((*slot-names* ',all-slot-names))
           (declare (ignorable *slot-names*))
           ,@body)))))


(defvar *slot-names* nil
  "Special variable bound by with-quantum-state to the list of slot
   names allocated for the surrounding quantum-state context. The
   list is in slot-index order. Consumers that need to assemble a
   make-quantum-problem call read this variable to get the canonical
   slot-name vector.")


(defun %make-slot-index-table (slot-names)
  "Build a hash table mapping slot-name strings to their positional
   indices. SLOT-NAMES is any sequence of unique non-empty strings."
  (let ((table (make-hash-table :test 'equal))
        (slot-vector (coerce slot-names 'simple-vector)))
    (loop for slot-name across slot-vector
          for index from 0
          do (setf (gethash slot-name table) index))
    table))


(defun %slot-index-or-error (slot-name index-table problem-name role)
  (or (gethash slot-name index-table)
      (error "make-quantum-problem ~S: ~A references slot ~S which is not in the slot list"
             problem-name role slot-name)))


(defun %merge-channels-into-update-specs (update-specs channels slot-names problem-name)
  "Fold CHANNELS' contributions into UPDATE-SPECS, producing the
   merged update-spec list passed to compose-physics:make-problem.

   Algorithm:
     1. Seed an ordered map of slot-name -> expression with UPDATE-SPECS.
     2. For each channel and each contribution (target . expr):
        - if target already has a spec, replace it with (sum existing
          expr); contributions compose additively on shared targets.
        - otherwise, synthesize an identity term for target using its
          slot index, and store (sum identity-term expr); slots not
          previously targeted now get an explicit update of (slot +
          contribution) instead of identity-default.
     3. For each channel input slot, replace any existing spec with
        (literal 0.0d0); auto-zero takes priority since channel input
        slots are owned by the channel and never carry dynamics.

   Slot ordering in the returned alist follows insertion: existing
   UPDATE-SPECS first (in their declared order), then any newly
   introduced target slots, then any channel input slots. This is
   purely cosmetic — make-problem reorders by slot-index internally."
  (let ((index-table (%make-slot-index-table slot-names))
        (ordered-keys '())
        (specs        (make-hash-table :test 'equal)))
    (labels ((touch (slot-name expression)
               (unless (gethash slot-name specs)
                 (push slot-name ordered-keys))
               (setf (gethash slot-name specs) expression)))
      ;; Seed with the consumer-supplied update specs.
      (loop for entry in update-specs do
        (touch (car entry) (cdr entry)))
      ;; Fold each channel's contributions, then its auto-zeroes.
      (loop for channel in channels do
        (loop for contribution in (channel-contributions channel) do
          (let* ((target-name (car contribution))
                 (contribution-expression (cdr contribution))
                 (existing (gethash target-name specs)))
            (cond
              (existing
               (touch target-name
                      (sum existing contribution-expression)))
              (t
               (let* ((index (%slot-index-or-error
                              target-name index-table problem-name
                              (format nil "channel ~S contribution"
                                      (channel-name channel))))
                      (identity-term
                       (term 1.0d0 index :name target-name)))
                 (touch target-name
                        (sum identity-term contribution-expression)))))))
        (loop for input-slot in (channel-input-slots channel) do
          (%slot-index-or-error
           input-slot index-table problem-name
           (format nil "channel ~S input"
                   (channel-name channel)))
          (touch input-slot (literal 0.0d0)))))
    (loop for key in (nreverse ordered-keys)
          collect (cons key (gethash key specs)))))


(defun make-quantum-problem (&key name slot-names residuals update-specs channels)
  "Construct a compose-physics::problem authored against the quantum
   layer.

   NAME          : non-empty problem identifier string.
   SLOT-NAMES    : sequence of distinct slot-name strings; typically
                   the special variable *slot-names* bound by
                   with-quantum-state.
   RESIDUALS     : list of (residual-name . expression) pairs, e.g.
                   the result of eigenvalue-residual.
   UPDATE-SPECS  : list of (slot-name . expression) pairs, e.g. the
                   concatenation of schrodinger-step's amplitude
                   updates and declare-ramp-able's parameter
                   dynamics.
   CHANNELS      : optional list of channel structs (creation,
                   quench, ...). Their contributions are folded
                   additively into UPDATE-SPECS by target slot;
                   their input slots receive (literal 0.0d0)
                   auto-zero specs.

   Forwards to compose-physics:make-problem with the merged update
   specs. The .so contract is unchanged: exactly compute_residual
   and compute_update."
  (check-type name string)
  (let ((merged-update-specs
         (if channels
             (%merge-channels-into-update-specs
              update-specs channels slot-names name)
             update-specs)))
    (compose-physics:make-problem :name           name
                                  :slot-names     slot-names
                                  :residual-specs residuals
                                  :update-specs   merged-update-specs)))


(eval-when (:load-toplevel :execute)

  ;; A small two-amplitude problem with a creation channel.
  ;; Slot layout: psi_re_0, psi_im_0, psi_re_1, psi_im_1,
  ;;              create_target, create_amp_re, create_amp_im, dt, time
  (let* ((amplitudes (make-amplitude-group :name "psi" :count 2 :base-index 0))
         (slot-names (append (amplitude-group-slot-names amplitudes)
                             '("create_target" "create_amp_re" "create_amp_im"
                               "dt" "time")))
         (target-input   (term 1.0d0 4 :name "create_target"))
         (amp-real-input (term 1.0d0 5 :name "create_amp_re"))
         (amp-imag-input (term 1.0d0 6 :name "create_amp_im"))
         (dt             (term 1.0d0 7 :name "dt"))
         (time-term      (term 1.0d0 8 :name "time"))
         (creation       (creation-channel
                          :amplitudes amplitudes
                          :target-input target-input
                          :amp-real-input amp-real-input
                          :amp-imag-input amp-imag-input))
         (problem-instance
          (make-quantum-problem
           :name "channel-merge-test"
           :slot-names slot-names
           :residuals (list (cons "norm-balance"
                                  (sum (amplitude-real amplitudes 0)
                                       (amplitude-real amplitudes 1))))
           :update-specs (list (cons "time" (sum time-term dt)))
           :channels (list creation))))
    ;; The merged problem must list all 9 slots including the
    ;; auto-zeroed channel inputs.
    (assert (= 9 (problem-slot-count problem-instance)))
    ;; psi_re_0, psi_im_0, psi_re_1, psi_im_1 should each have an
    ;; explicit update (the creation channel's contribution).
    ;; create_target, create_amp_re, create_amp_im should auto-zero.
    ;; time should advance by dt. dt should be identity.
    (let* ((rows (problem-update-rows problem-instance))
           (state (make-array 9 :element-type 'double-float
                                :initial-contents
                                #(0.5d0 0.0d0 0.0d0 0.0d0
                                  1.0d0 ; create_target = 1
                                  0.7d0 ; create_amp_re = 0.7
                                  0.3d0 ; create_amp_im = 0.3
                                  0.01d0 ; dt
                                  0.5d0))) ; time
           (slot-index (lambda (name)
                         (position name (problem-slot-names problem-instance)
                                   :test #'string=))))
      ;; psi_re_0_next = psi_re_0 + select(target=1, [amp_re, 0]) = 0.5 + 0 = 0.5.
      (assert (= 0.5d0 (funcall (update-row-expression
                                 (aref rows (funcall slot-index "psi_re_0")))
                                state)))
      ;; psi_re_1_next = psi_re_1 + select(target=1, [0, amp_re]) = 0 + 0.7 = 0.7.
      (assert (= 0.7d0 (funcall (update-row-expression
                                 (aref rows (funcall slot-index "psi_re_1")))
                                state)))
      ;; psi_im_1_next = psi_im_1 + 0.3 = 0.3.
      (assert (= 0.3d0 (funcall (update-row-expression
                                 (aref rows (funcall slot-index "psi_im_1")))
                                state)))
      ;; create_target auto-zero -> 0 regardless of state.
      (assert (= 0.0d0 (funcall (update-row-expression
                                 (aref rows (funcall slot-index "create_target")))
                                state)))
      (assert (= 0.0d0 (funcall (update-row-expression
                                 (aref rows (funcall slot-index "create_amp_re")))
                                state)))
      ;; time advances by dt.
      (assert (= 0.51d0 (funcall (update-row-expression
                                  (aref rows (funcall slot-index "time")))
                                 state)))
      ;; dt should be identity (default since no explicit spec).
      (let ((dt-row (aref rows (funcall slot-index "dt"))))
        (assert (not (update-row-explicit-p dt-row))))
      ;; create_target's row must be marked explicit (auto-zero is explicit).
      (let ((target-row (aref rows (funcall slot-index "create_target"))))
        (assert (update-row-explicit-p target-row)))))

  ;; Channels stacking: two channels both contributing to the same
  ;; slot must sum.
  (let* ((amplitudes (make-amplitude-group :name "psi" :count 1 :base-index 0))
         (slot-names (append (amplitude-group-slot-names amplitudes)
                             '("create_target_a" "create_amp_re_a" "create_amp_im_a"
                               "create_target_b" "create_amp_re_b" "create_amp_im_b")))
         (channel-a (creation-channel
                     :amplitudes amplitudes
                     :target-input    (term 1.0d0 2 :name "create_target_a")
                     :amp-real-input  (term 1.0d0 3 :name "create_amp_re_a")
                     :amp-imag-input  (term 1.0d0 4 :name "create_amp_im_a")))
         (channel-b (creation-channel
                     :amplitudes amplitudes
                     :target-input    (term 1.0d0 5 :name "create_target_b")
                     :amp-real-input  (term 1.0d0 6 :name "create_amp_re_b")
                     :amp-imag-input  (term 1.0d0 7 :name "create_amp_im_b")))
         (problem-instance
          (make-quantum-problem
           :name "channel-stack-test"
           :slot-names slot-names
           :residuals (list (cons "r" (amplitude-real amplitudes 0)))
           :update-specs nil
           :channels (list channel-a channel-b))))
    (let* ((rows (problem-update-rows problem-instance))
           (state (make-array 8 :element-type 'double-float
                                :initial-contents
                                #(0.0d0 0.0d0
                                  0.0d0 0.5d0 0.0d0     ; channel-a: target=0, amp_re=0.5
                                  0.0d0 0.2d0 0.0d0)))) ; channel-b: target=0, amp_re=0.2
      ;; psi_re_0_next = psi_re_0 + 0.5 + 0.2 = 0.7.
      (let ((row (aref rows
                       (position "psi_re_0" (problem-slot-names problem-instance)
                                 :test #'string=))))
        (assert (= 0.7d0 (funcall (update-row-expression row) state)) ()
                "two channels' contributions on the same slot must sum")))))
