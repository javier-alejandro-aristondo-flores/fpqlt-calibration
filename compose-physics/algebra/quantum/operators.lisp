;;; Hermitian tight-binding Hamiltonian.
;;;
;;; A tight-binding Hamiltonian on a graph G = (V, E) acts on a complex
;;; amplitude vector u in C^V as
;;;
;;;   (H u)_i = h_i u_i + sum_{j: (i,j) in E} t_{ij} u_j
;;;
;;; with onsite potentials h_i in R and Hermitian complex hopping
;;; t_{ji} = conjugate(t_{ij}). Each undirected edge is parametrised by
;;; its magnitude (a non-negative real expression) and phase (a real
;;; expression giving arg(t)). The author specifies the canonical
;;; orientation i < j once; the conjugate-direction contribution is
;;; generated automatically.
;;;
;;; In the real-double IR, with u = p + i q and t = A + i B (A = m cos
;;; phase, B = m sin phase, both real expressions), the contributions
;;; landing at site i from a neighbour j are:
;;;
;;;   For i < j:                      For j > i:
;;;     A p_j - B q_j  -> Re(Hu)_i      A p_i + B q_i  -> Re(Hu)_j
;;;     A q_j + B p_j  -> Im(Hu)_i      A q_i - B p_i  -> Im(Hu)_j
;;;
;;; The cosine / sine evaluations are factored once per edge and reused
;;; across both endpoints; the C compiler's CSE pass strengthens the
;;; sharing further. Hermiticity is structural — there is exactly one
;;; edge entry per undirected pair.

(in-package #:compose-physics/quantum)


(defstruct (complex-hopping
            (:constructor %make-complex-hopping))
  (magnitude nil :type compose-physics:expression :read-only t)
  (phase     nil :type compose-physics:expression :read-only t))


(defun complex-hopping (&key magnitude phase)
  "Build a complex-hopping object for t_{ij} = magnitude * exp(i * phase).

   MAGNITUDE: an IR expression evaluating to a non-negative real.
   PHASE    : an IR expression evaluating to a real angle (radians).

   The conjugate direction t_{ji} = magnitude * exp(-i * phase) is
   handled by the consumer (graph-tight-binding-hamiltonian) at sign
   resolution time — authors specify each undirected edge once."
  (check-type magnitude compose-physics:expression)
  (check-type phase     compose-physics:expression)
  (%make-complex-hopping :magnitude magnitude :phase phase))


(defstruct (topology
            (:constructor %make-topology))
  (vertex-count 0   :type fixnum         :read-only t)
  (edges        #() :type simple-vector  :read-only t)   ; vector of (cons low high), low < high
  (coordinates  #() :type simple-vector  :read-only t))  ; vector of (vector double-float)


(defun make-topology (&key vertex-count edges coordinates)
  "Construct a topology from caller-supplied data.

   VERTEX-COUNT : positive fixnum N, the number of vertices.
   EDGES        : sequence of (low . high) cons pairs with low < high,
                  one per undirected edge. Coerced to a simple-vector.
   COORDINATES  : sequence of N planar coordinate pairs (each a
                  2-element vector or list of doubles). Coerced to a
                  simple-vector of double-float vectors. May be empty
                  when the consumer has no geometry to attach.

   The resulting struct is a frozen graph-data record that the
   tight-binding constructor walks to enumerate edges and pass per-edge
   geometry to a caller-supplied hopping-rule lambda."
  (check-type vertex-count (integer 1))
  (let* ((edge-vector (coerce edges 'simple-vector))
         (coord-vector
          (if coordinates
              (let ((vector (make-array (length coordinates))))
                (loop for raw across (coerce coordinates 'simple-vector)
                      for index from 0
                      do (setf (aref vector index)
                               (let ((double-pair (make-array 2 :element-type 'double-float)))
                                 (setf (aref double-pair 0)
                                       (coerce (elt raw 0) 'double-float))
                                 (setf (aref double-pair 1)
                                       (coerce (elt raw 1) 'double-float))
                                 double-pair)))
                vector)
              #())))
    (loop for entry across edge-vector
          for index from 0
          do (unless (and (consp entry)
                          (integerp (car entry))
                          (integerp (cdr entry))
                          (< (car entry) (cdr entry))
                          (>= (car entry) 0)
                          (< (cdr entry) vertex-count))
               (error "make-topology: edge ~D ~S must be (low . high) with 0 <= low < high < ~D"
                      index entry vertex-count)))
    (when (and coordinates (/= (length coord-vector) vertex-count))
      (error "make-topology: ~D coordinates supplied for ~D vertices"
             (length coord-vector) vertex-count))
    (%make-topology :vertex-count vertex-count
                    :edges        edge-vector
                    :coordinates  coord-vector)))


(defstruct (tight-binding-hamiltonian
            (:constructor %make-tight-binding-hamiltonian))
  (amplitudes      nil :type amplitude-group :read-only t)
  (onsite-vector   nil :type simple-vector   :read-only t)
  (edge-vector     nil :type simple-vector   :read-only t)
  (a-cache         nil :type simple-vector   :read-only t)
  (b-cache         nil :type simple-vector   :read-only t)
  (incidence-cache nil :type simple-vector   :read-only t))


(defstruct (%edge-record
            (:constructor %make-edge-record))
  (low-index    0   :type fixnum             :read-only t)
  (high-index   0   :type fixnum             :read-only t)
  (hopping      nil :type complex-hopping    :read-only t))


(defun %coerce-onsite-vector (onsite-list expected-count)
  "Validate ONSITE-LIST as a sequence of EXPECTED-COUNT IR expressions
   and return it as a simple-vector of expressions."
  (let ((onsite-vector (coerce onsite-list 'simple-vector)))
    (unless (= (length onsite-vector) expected-count)
      (error "tight-binding hamiltonian: onsite list has length ~D but amplitude group has ~D sites"
             (length onsite-vector) expected-count))
    (loop for index below (length onsite-vector) do
      (check-type (aref onsite-vector index) compose-physics:expression))
    onsite-vector))


(defun %coerce-edge-vector (edge-specs amplitudes)
  "Validate EDGE-SPECS, a list of plists with :endpoints (i j) and
   :hopping complex-hopping, and return a simple-vector of edge-records.
   Endpoints are reordered to (low-index, high-index) with low-index <
   high-index. Duplicate undirected edges are rejected."
  (let* ((amplitude-count (amplitude-group-count amplitudes))
         (seen-edges      (make-hash-table :test 'equal))
         (edge-vector     (make-array (length edge-specs))))
    (loop for spec in edge-specs
          for emission-index from 0
          do (let* ((endpoints (getf spec :endpoints))
                    (hopping   (getf spec :hopping)))
               (unless (and (consp endpoints) (= (length endpoints) 2))
                 (error "tight-binding hamiltonian: edge ~D has malformed :endpoints ~S (expected (i j))"
                        emission-index endpoints))
               (unless (typep hopping 'complex-hopping)
                 (error "tight-binding hamiltonian: edge ~D has :hopping ~S that is not a complex-hopping object"
                        emission-index hopping))
               (let* ((first-endpoint  (first endpoints))
                      (second-endpoint (second endpoints))
                      (low-index       (min first-endpoint second-endpoint))
                      (high-index      (max first-endpoint second-endpoint)))
                 (check-type first-endpoint  (integer 0))
                 (check-type second-endpoint (integer 0))
                 (when (= low-index high-index)
                   (error "tight-binding hamiltonian: edge ~D is a self-loop at site ~D"
                          emission-index low-index))
                 (unless (< high-index amplitude-count)
                   (error "tight-binding hamiltonian: edge ~D references site ~D outside [0, ~D)"
                          emission-index high-index amplitude-count))
                 (let ((edge-key (cons low-index high-index)))
                   (when (gethash edge-key seen-edges)
                     (error "tight-binding hamiltonian: duplicate undirected edge {~D, ~D}"
                            low-index high-index))
                   (setf (gethash edge-key seen-edges) t))
                 (setf (aref edge-vector emission-index)
                       (%make-edge-record :low-index   low-index
                                          :high-index  high-index
                                          :hopping     hopping)))))
    edge-vector))


(defun %edge-incidence-vector (edge-vector amplitude-count)
  "Return a simple-vector of length AMPLITUDE-COUNT in which entry I
   is a list of (edge-index neighbour-index endpoint-role) triples,
   one per edge incident to site I. ENDPOINT-ROLE is :low when site I
   is the low-index endpoint of the edge and :high when it is the
   high-index endpoint."
  (let ((incidence (make-array amplitude-count :initial-element '())))
    (loop for edge across edge-vector
          for edge-index from 0
          do (let ((low-index  (%edge-record-low-index edge))
                   (high-index (%edge-record-high-index edge)))
               (push (list edge-index high-index :low)
                     (aref incidence low-index))
               (push (list edge-index low-index :high)
                     (aref incidence high-index))))
    (loop for index below amplitude-count
          do (setf (aref incidence index) (nreverse (aref incidence index))))
    incidence))


(defun %edge-a-expression (edge)
  "Return the IR expression for A_e = magnitude * cos(phase) of EDGE."
  (let* ((hopping  (%edge-record-hopping edge))
         (magnitude (complex-hopping-magnitude hopping))
         (phase     (complex-hopping-phase     hopping))
         (cosine    (apply :cos phase)))
    (compose-physics:product magnitude cosine)))


(defun %edge-b-expression (edge)
  "Return the IR expression for B_e = magnitude * sin(phase) of EDGE."
  (let* ((hopping  (%edge-record-hopping edge))
         (magnitude (complex-hopping-magnitude hopping))
         (phase     (complex-hopping-phase     hopping))
         (sine      (apply :sin phase)))
    (compose-physics:product magnitude sine)))


(defun %edges-from-topology (topology hopping-rule)
  "Walk TOPOLOGY's canonical edge list and call HOPPING-RULE on each
   pair, returning the plist-style edge specs the existing
   tight-binding plumbing consumes."
  (loop for edge-pair across (topology-edges topology)
        for low  = (car edge-pair)
        for high = (cdr edge-pair)
        collect (list :endpoints (list low high)
                      :hopping (funcall hopping-rule low high topology))))


(defun graph-tight-binding-hamiltonian
    (&key amplitudes onsite edges topology hopping-rule)
  "Construct a tight-binding-hamiltonian on graph G = (V, E).

   Two equivalent interfaces are supported:

   1) Direct edge specs:
        :amplitudes psi  :onsite (...)  :edges (...)
      where :edges is a list of plists (:endpoints (i j) :hopping #<complex-hopping>).

   2) Topology + hopping rule:
        :amplitudes psi  :onsite (...)  :topology #<topology>  :hopping-rule fn
      where the rule is called as (funcall fn low high topology) for
      each canonical edge and must return a complex-hopping. Topology
      coordinates are available to the rule via topology-coordinates,
      so any geometry-derived chirality phase can be computed inside.

   Either path arrives at the same internal edge-record list; the
   topology path is the natural one for compose-physics-side scripts
   that received their edges from an upstream embed-topology K
   subprocess and want to attach physics to them via a closed-form
   rule."
  (check-type amplitudes amplitude-group)
  (when (and topology edges)
    (error "graph-tight-binding-hamiltonian: pass :topology or :edges, not both"))
  (when (and topology (null hopping-rule))
    (error "graph-tight-binding-hamiltonian: :topology requires :hopping-rule"))
  (when (and topology
             (/= (topology-vertex-count topology)
                 (amplitude-group-count amplitudes)))
    (error "graph-tight-binding-hamiltonian: topology vertex-count ~D does not match amplitude-group count ~D"
           (topology-vertex-count topology)
           (amplitude-group-count amplitudes)))
  (let* ((amplitude-count (amplitude-group-count amplitudes))
         (effective-edges (if topology
                              (%edges-from-topology topology hopping-rule)
                              edges))
         (onsite-vector   (%coerce-onsite-vector onsite amplitude-count))
         (edge-vector     (%coerce-edge-vector effective-edges amplitudes))
         (edge-count      (length edge-vector))
         (a-cache         (make-array edge-count))
         (b-cache         (make-array edge-count)))
    (loop for edge across edge-vector
          for edge-index from 0
          do (setf (aref a-cache edge-index) (%edge-a-expression edge))
             (setf (aref b-cache edge-index) (%edge-b-expression edge)))
    (%make-tight-binding-hamiltonian
     :amplitudes      amplitudes
     :onsite-vector   onsite-vector
     :edge-vector     edge-vector
     :a-cache         a-cache
     :b-cache         b-cache
     :incidence-cache (%edge-incidence-vector edge-vector amplitude-count))))


(defun %edge-contribution-real (edge-index neighbour-index endpoint-role hamiltonian)
  "IR expression for the contribution to Re(Hu)_self from the edge
   EDGE-INDEX, where NEIGHBOUR-INDEX is the other endpoint and
   ENDPOINT-ROLE is :low or :high indicating self's role on this edge."
  (let* ((amplitudes (tight-binding-hamiltonian-amplitudes hamiltonian))
         (a-expr     (aref (tight-binding-hamiltonian-a-cache hamiltonian) edge-index))
         (b-expr     (aref (tight-binding-hamiltonian-b-cache hamiltonian) edge-index))
         (p-neighbour (amplitude-real amplitudes neighbour-index))
         (q-neighbour (amplitude-imag amplitudes neighbour-index)))
    (ecase endpoint-role
      (:low  (compose-physics:sum
              (compose-physics:product a-expr p-neighbour)
              (compose-physics:scale -1.0d0
                                     (compose-physics:product b-expr q-neighbour))))
      (:high (compose-physics:sum
              (compose-physics:product a-expr p-neighbour)
              (compose-physics:product b-expr q-neighbour))))))


(defun %edge-contribution-imag (edge-index neighbour-index endpoint-role hamiltonian)
  "IR expression for the contribution to Im(Hu)_self from the edge
   EDGE-INDEX, where NEIGHBOUR-INDEX is the other endpoint and
   ENDPOINT-ROLE is :low or :high indicating self's role on this edge."
  (let* ((amplitudes (tight-binding-hamiltonian-amplitudes hamiltonian))
         (a-expr     (aref (tight-binding-hamiltonian-a-cache hamiltonian) edge-index))
         (b-expr     (aref (tight-binding-hamiltonian-b-cache hamiltonian) edge-index))
         (p-neighbour (amplitude-real amplitudes neighbour-index))
         (q-neighbour (amplitude-imag amplitudes neighbour-index)))
    (ecase endpoint-role
      (:low  (compose-physics:sum
              (compose-physics:product a-expr q-neighbour)
              (compose-physics:product b-expr p-neighbour)))
      (:high (compose-physics:sum
              (compose-physics:product a-expr q-neighbour)
              (compose-physics:scale -1.0d0
                                     (compose-physics:product b-expr p-neighbour)))))))


(defun hamiltonian-action-real (hamiltonian site-index)
  "Return the IR expression for Re((H u)_{SITE-INDEX}) at the chosen site."
  (check-type hamiltonian tight-binding-hamiltonian)
  (let* ((amplitudes (tight-binding-hamiltonian-amplitudes hamiltonian))
         (onsite     (aref (tight-binding-hamiltonian-onsite-vector hamiltonian) site-index))
         (p-self     (amplitude-real amplitudes site-index))
         (incidence  (aref (tight-binding-hamiltonian-incidence-cache hamiltonian) site-index))
         (terms      (list (compose-physics:product onsite p-self))))
    (loop for entry in incidence do
      (destructuring-bind (edge-index neighbour-index endpoint-role) entry
        (push (%edge-contribution-real edge-index neighbour-index endpoint-role hamiltonian)
              terms)))
    (cl:apply #'compose-physics:sum (nreverse terms))))


(defun hamiltonian-action-imag (hamiltonian site-index)
  "Return the IR expression for Im((H u)_{SITE-INDEX}) at the chosen site."
  (check-type hamiltonian tight-binding-hamiltonian)
  (let* ((amplitudes (tight-binding-hamiltonian-amplitudes hamiltonian))
         (onsite     (aref (tight-binding-hamiltonian-onsite-vector hamiltonian) site-index))
         (q-self     (amplitude-imag amplitudes site-index))
         (incidence  (aref (tight-binding-hamiltonian-incidence-cache hamiltonian) site-index))
         (terms      (list (compose-physics:product onsite q-self))))
    (loop for entry in incidence do
      (destructuring-bind (edge-index neighbour-index endpoint-role) entry
        (push (%edge-contribution-imag edge-index neighbour-index endpoint-role hamiltonian)
              terms)))
    (cl:apply #'compose-physics:sum (nreverse terms))))


(eval-when (:load-toplevel :execute)
  (let* ((amplitudes (make-amplitude-group :name "psi" :count 2 :base-index 0))
         (onsite-h0  (compose-physics:term 1.0d0 4 :name "h_0"))
         (onsite-h1  (compose-physics:term 1.0d0 5 :name "h_1"))
         (magnitude  (compose-physics:term 1.0d0 6 :name "t_mag"))
         (phase      (compose-physics:term 1.0d0 7 :name "t_phase"))
         (hopping    (complex-hopping :magnitude magnitude :phase phase))
         (hamiltonian (graph-tight-binding-hamiltonian
                       :amplitudes amplitudes
                       :onsite (list onsite-h0 onsite-h1)
                       :edges (list (list :endpoints '(0 1) :hopping hopping)))))
    (assert (typep hamiltonian 'tight-binding-hamiltonian))
    (let ((real-action-0 (hamiltonian-action-real hamiltonian 0))
          (imag-action-0 (hamiltonian-action-imag hamiltonian 0))
          (real-action-1 (hamiltonian-action-real hamiltonian 1))
          (imag-action-1 (hamiltonian-action-imag hamiltonian 1)))
      (assert (typep real-action-0 'compose-physics:expression))
      (assert (typep imag-action-0 'compose-physics:expression))
      (assert (typep real-action-1 'compose-physics:expression))
      (assert (typep imag-action-1 'compose-physics:expression))
      ;; Funcallable evaluation against a populated state buffer.
      ;; Layout: psi_re_0=1.0 psi_im_0=0.5 psi_re_1=2.0 psi_im_1=-0.5
      ;;         h_0=0.1 h_1=0.2 t_mag=3.0 t_phase=0.0  (so cos=1, sin=0)
      ;; Then A=3.0 B=0.0.
      ;;   Re(Hu)_0 = h_0 p_0 + (A p_1 - B q_1) = 0.1*1.0 + (3.0*2.0 - 0) = 6.1
      ;;   Im(Hu)_0 = h_0 q_0 + (A q_1 + B p_1) = 0.1*0.5 + (3.0*-0.5 + 0) = -1.45
      ;;   Re(Hu)_1 = h_1 p_1 + (A p_0 + B q_0) = 0.2*2.0 + (3.0*1.0 + 0) = 3.4
      ;;   Im(Hu)_1 = h_1 q_1 + (A q_0 - B p_0) = 0.2*-0.5 + (3.0*0.5 - 0) = 1.4
      (let ((state (make-array 8 :element-type 'double-float
                                :initial-contents
                                #(1.0d0 0.5d0 2.0d0 -0.5d0 0.1d0 0.2d0 3.0d0 0.0d0))))
        (assert (< (abs (- (funcall real-action-0 state) 6.1d0))  1.0d-12))
        (assert (< (abs (- (funcall imag-action-0 state) -1.45d0)) 1.0d-12))
        (assert (< (abs (- (funcall real-action-1 state) 3.4d0))  1.0d-12))
        (assert (< (abs (- (funcall imag-action-1 state) 1.4d0))  1.0d-12))))))
