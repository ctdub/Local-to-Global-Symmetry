(ns my-utils.site-dynamics
  (:require
   [my-utils.collections :as mc :refer [!= !!=]]
   [my-utils.group-data :as gd]
   [my-utils.reg-rep :as rr]
   [my-utils.global-rep :as gr]
   [my-utils.group-theory :as grp]
   [my-utils.spherical-harmonics :as sph]
   [my-utils.symmetry-decomposition :as sd]
   [my-utils.local-irrep-state :as selection]
   [my-utils.python-plot :as plot]
   [my-utils.trans-stab :as ts]
   [wolframite.api.v1 :as wl]
   [wolframite.wolfram       :as w :refer :all
                             :exclude [* + - -> / < <= = == > >= fn
	                                 Byte Character Integer Number Short String Thread]]))

(defn build-system-data
  "Construct site-system data from framed site data and a nonnegative lmax.
   The stored character table supplies the irrep ordering used by the
   stored global symmetry decomposition. No Hamiltonian is constructed."
  [site-data lmax]
  (when-not (and (seq site-data) (integer? lmax) (not (neg? lmax)))
    (throw (ex-info "Supply nonempty site data and a nonnegative integer lmax."
                    {:lmax lmax :site-count (count site-data)})))
  (let [site-data (vec site-data)
        group-rep (ts/build-global-group site-data)
        point-group (ts/global-point-group group-rep)
        group-symbol (gd/identify-point-group point-group)
        character-table (rr/build-character-table point-group)
        decomposition
        (sd/symmetry-decomposition
         (mapv (fn [irrep-key]
                 [irrep-key
                  (gr/global-irrep-projector site-data lmax irrep-key)])
               (:irrep-keys character-table)))]
    {:lmax lmax
     :V-data site-data
     :basis (sph/site-nlm-basis
             (count site-data) lmax sph/minimal-radial-ns)
     :global-group-rep group-rep
     :global-point-group point-group
     :global-group-symbol group-symbol
     :global-character-table character-table
     :global-symmetry-decomposition decomposition}))

(defn make-H-builder
  [diag-fn off-diag-fn]
  (fn [basis V-data & params]
    (let [H-upper
          (mc/grid-apply
           (fn [a b]
             (cond
               (= a b)
               (apply diag-fn (basis a) V-data params)

               (< a b)
               (apply off-diag-fn (basis a) (basis b) V-data params)

               :else
               0))
           2
           (range (count basis)))]
      (!= H-upper
          + (ConjugateTranspose H-upper)
          - (DiagonalMatrix (Diagonal H-upper))))))

(defn get-lmax [basis]
  (->> (map :l basis) distinct (apply max)))

(defn build-H-sym
  "Reynolds-average `Hamiltonian` using the global representation determined
  by `basis` and the model-independent site geometry and symmetry data."
  [Hamiltonian basis site-data]
   (let [lmax (get-lmax basis)
        rho-mats (gr/build-rho-full-sparse site-data lmax)]
    (gr/reynolds-average rho-mats Hamiltonian)))

(defn plot-H-magnitude
  "Plot |H_ab| after chopping numerical values below `tolerance`."
  ([H]
   (plot-H-magnitude H 1.0e-10))
  ([H tolerance]
   (wl/!
    (MatrixPlot
     (Abs (Chop (w/N H) tolerance))
     (Rule ColorRules [(Rule 0 White)])
     (Rule PlotLegends Automatic)
     (Rule PlotLabel "|H_ab|")
     (Rule ImageSize Large)))))

(defn plot-H-components
  "Plot |H|, Re(H), and Im(H) after chopping numerical noise."
  ([H]
   (plot-H-components H 1.0e-10))
  ([H tolerance]
   (let [H-clean (Chop (w/N H) tolerance)]
     (wl/!
      (GraphicsRow
       [(MatrixPlot
         (Abs H-clean)
         (Rule ColorRules [(Rule 0 White)])
         (Rule PlotLegends Automatic)
         (Rule PlotLabel "|H_ab|"))
        (MatrixPlot
         (Re H-clean)
         (Rule ColorRules [(Rule 0 White)])
         (Rule PlotRange All)
         (Rule PlotLegends Automatic)
         (Rule PlotLabel "Re(H_ab)"))
        (MatrixPlot
         (Im H-clean)
         (Rule ColorRules [(Rule 0 White)])
         (Rule PlotRange All)
         (Rule PlotLegends Automatic)
         (Rule PlotLabel "Im(H_ab)"))]
       (Rule ImageSize Large))))))

(defn local-channel-H
  "Return C = L-final-dagger H L-initial and its local column bases.
   One input map contains :V-data, :basis, :Hamiltonian,
   :initial {:site-index i :irrep label}, :final with the same keys,
   and optional :tolerance (default 1e-10). Truncation is derived from :basis.
   Rows of C index final local basis states; columns index initial states."
  [{:keys [V-data basis Hamiltonian initial final tolerance]
    :or {tolerance 1.0e-10}}]
  (when-not (and (seq V-data) (seq basis) Hamiltonian)
    (throw (ex-info "Supply :V-data, :basis and :Hamiltonian" {})))
  (let [lmax (get-lmax basis)
        expected (sph/site-nlm-basis (count V-data) lmax sph/minimal-radial-ns)
        _ (when-not (= basis expected)
            (throw (ex-info "Local projectors require minimal-radial basis ordering"
                            {:expected expected :actual basis})))
        local-columns
        (fn [{:keys [site-index irrep] :as channel}]
          (when-not (and (integer? site-index)
                         (<= 0 site-index) (< site-index (count V-data)) irrep)
            (throw (ex-info "Supply a valid :site-index and :irrep" channel)))
          (let [P (gr/embed-local-irrep-proj V-data site-index irrep lmax)
                columns (sd/projector-basis-columns P tolerance)]
            (when (empty? columns)
              (throw (ex-info "Local irrep has no states in this truncation" channel)))
            (wl/! (Transpose columns))))
        L-i (local-columns initial)
        L-f (local-columns final)]
    {:matrix (wl/! (Dot (ConjugateTranspose L-f) Hamiltonian L-i))
     :initial-basis L-i :final-basis L-f
     :initial initial :final final}))

(defn plot-local-channel-H
  "Plot magnitude, real and imaginary parts of the reduced local channel matrix.
   Accepts the same single input map as local-channel-H."
  [data]
  (plot-H-components (:matrix (local-channel-H data))
                     (get data :tolerance 1.0e-10)))

(defn local-channel-overview
  "Assemble all selected local-irrep channels into one rectangular matrix.
   Input: :V-data, :basis, :Hamiltonian, :initial/:final maps containing
   :site-index and optional ordered :irreps vectors. Omit :irreps to include
   every supported local irrep. Optional :tolerance defaults to 1e-10.
   Returns :matrix, :block-norms, and :initial/:final decomposition metadata
   containing :basis, :sectors, :labels and :site-index. Basis columns give
   expansions in the original site-nlm basis. Sector ranges are zero-based."
  [{:keys [V-data basis Hamiltonian initial final tolerance]
    :or {tolerance 1.0e-10}}]
  (when-not (and (seq V-data) (seq basis) Hamiltonian)
    (throw (ex-info "Supply :V-data, :basis and :Hamiltonian" {})))
  (let [lmax (get-lmax basis)
        expected (sph/site-nlm-basis (count V-data) lmax sph/minimal-radial-ns)
        _ (when-not (= basis expected)
            (throw (ex-info "Local projectors require minimal-radial basis ordering" {})))
        assemble
        (fn [{:keys [site-index irreps] :as endpoint}]
          (when-not (and (integer? site-index) (<= 0 site-index)
                         (< site-index (count V-data)))
            (throw (ex-info "Invalid endpoint site" endpoint)))
          (let [supported (mapv :irrep (gr/supported-local-irreps V-data site-index lmax))
                labels (if (nil? irreps) supported (vec irreps))]
            (when-not (and (seq labels) (= (count labels) (count (distinct labels)))
                           (every? (set supported) labels))
              (throw (ex-info "Choose distinct supported irrep labels"
                              {:endpoint endpoint :supported supported})))
            (let [decomposition
                  (sd/symmetry-decomposition
                   (mapv (fn [label]
                           [label (gr/embed-local-irrep-proj V-data site-index label lmax)])
                         labels)
                   tolerance)]
              (assoc decomposition :site-index site-index
                     :labels (vec (mapcat
                                   (fn [{:keys [label dimension]}]
                                     (mapv #(str label ":" (inc %)) (range dimension)))
                                   (:sectors decomposition)))))))
        i (assemble initial)
        f (assemble final)
        C (wl/! (Dot (ConjugateTranspose (:basis f)) Hamiltonian (:basis i)))
        norms
        (mapv (fn [row-sector]
                (mapv (fn [column-sector]
                        (wl/! (Norm
                               (Part C
                                     (Span (inc (:start row-sector)) (:end row-sector))
                                     (Span (inc (:start column-sector)) (:end column-sector)))
                               "Frobenius")))
                      (:sectors i)))
              (:sectors f))]
    {:matrix C :block-norms norms :initial i :final f}))

(defn- labeled-channel-matrix-plot
  [matrix row-labels column-labels title row-axis column-axis tolerance]
  (let [ticks (fn [labels] (mapv (fn [index label] [(inc index) label])
                                 (range) labels))]
    (MatrixPlot
     (Chop (w/N matrix) tolerance)
     (Rule FrameTicks [[(ticks row-labels) None] [(ticks column-labels) None]])
     (Rule FrameLabel [[row-axis None] [column-axis None]])
     (Rule ColorRules [(Rule 0 White)])
     (Rule PlotLegends Automatic)
     (Rule PlotLabel title)
     (Rule ImageSize 700))))

(defn plot-local-channel-overview
  "Plot detailed |C| and the irrep-channel Frobenius norms side by side.
   Accepts the input map documented by local-channel-overview."
  [data]
  (let [{:keys [matrix block-norms initial final]} (local-channel-overview data)
        tolerance (get data :tolerance 1.0e-10)
        row-axis (str "Final site " (:site-index final))
        column-axis (str "Initial site " (:site-index initial))]
    (wl/!
     (GraphicsRow
      [(labeled-channel-matrix-plot
        (Abs matrix) (:labels final) (:labels initial)
        "Local basis couplings |C|" row-axis column-axis tolerance)
       (labeled-channel-matrix-plot
        block-norms (mapv :label (:sectors final)) (mapv :label (:sectors initial))
        "Irrep channel norms (Frobenius)" row-axis column-axis tolerance)]
      (Rule ImageSize 1500)))))

(defn export-H-components-python!
  "Export |H|, Re(H), Im(H) as three Python heat maps. H may be rectangular.
   options requires :filename and may supply :row-labels/:column-labels,
   :row-breaks/:column-breaks; remaining options go to matrix-heatmap!."
  [H options]
  (let [panel-options (select-keys options [:row-labels :column-labels
                                           :row-breaks :column-breaks])]
    (plot/matrix-heatmap!
     {:panels
      (mapv (fn [matrix title signed?]
              (merge panel-options
                     {:matrix (wl/! (w/N matrix)) :title title
                      :cmap (if signed? "RdBu_r" "YlOrBr")
                      :symmetric? signed?}))
            [(Abs H) (Re H) (Im H)]
            ["Magnitude |H|" "Real part" "Imaginary part"]
            [false true true])}
     (merge {:zero-tolerance 1.0e-10 :figsize [19 6]}
            (dissoc options :row-labels :column-labels :row-breaks :column-breaks)))))

(defn decomposition-plot-labels
  "Return tick labels at each sector's last zero-based coordinate and boundaries.
   Other coordinates have blank labels. This includes the final matrix index.
   Sector :label values may be internal symbolic keys; do not use them as ticks."
  [decomposition]
  (let [sectors (filterv #(pos? (:dimension %)) (:sectors decomposition))
        last-indexes (set (map #(dec (:end %)) sectors))]
    {:labels (mapv (fn [index] (if (contains? last-indexes index) (str index) ""))
                   (range (reduce + 0 (map :dimension sectors))))
     :breaks (mapv :end (butlast sectors))}))

(defn mulliken-mathtext
  "Format a C4h display label as Matplotlib mathtext, e.g. Eu(+i) as E_u^(+i).
   Return unrecognized labels unchanged."
  [label]
  (if-let [[_ letter parity branch]
           (re-matches #"^([A-Z]+)([gu])(?:\(([+-]i)\))?$" label)]
    (str "$" letter "_{" parity "}"
         (when branch (str "^{(" branch ")}")) "$")
    label))

(defn isotypic-plot-labels
  "Return sparse Mulliken tick labels and global isotypic block boundaries.
   Consume a build-system-data map. For even-sized blocks, label the left
   of the two central coordinates. Other coordinate labels are blank."
  [system-data]
  (let [sectors (sd/mulliken-labeled-sectors system-data)
        n       (reduce max 0 (map :end sectors))
        labels  (reduce
                 (fn [labels {:keys [start end display-label]}]
                   (assoc labels
                          (quot (+ start end -1) 2)
                          (mulliken-mathtext display-label)))
                 (vec (repeat n ""))
                 sectors)]
    {:labels labels
     :breaks (mapv :end (butlast sectors))}))

(defn export-local-channel-overview-python!
  "Export the detailed local coupling magnitudes and irrep block norms.
   overview is the result of local-channel-overview; options requires :filename."
  [{:keys [matrix block-norms initial final]} options]
  (plot/matrix-heatmap!
   {:panels
    [{:matrix (wl/! (w/N (Abs matrix)))
      :row-labels (:labels final) :column-labels (:labels initial)
      :row-breaks (vec (range 1 (count matrix)))
      :column-breaks (vec (range 1 (count (first matrix))))
      :colorbar-label "$|\\langle \\lambda_2,i | H | \\lambda_1,j \\rangle |$ / au"
      :xlabel "$\\lambda_1$ : basis index" :ylabel "$\\lambda_2$ : basis index"}
     {:matrix block-norms
      :row-labels (mapv :label (:sectors final))
      :column-labels (mapv :label (:sectors initial))
      :colorbar-label "$\\| H_{\\lambda_1,\\lambda_2} \\|_F$ / au"
      :xlabel "$\\lambda_1$" :ylabel "$\\lambda_2$"
      :row-breaks (vec (range 1 (count block-norms)))
      :column-breaks (vec (range 1 (count (first block-norms))))}]}
   (merge {:zero-tolerance 1.0e-10 :figsize [14 6]
           :xlabel (str "Initial site " (:site-index initial))
           :ylabel (str "Final site " (:site-index final))}
          options)))

(defn Y-ml [coords l m]
  (let [[r theta phi] (mc/cartesian->spherical coords)]
    (wl/! (SphericalHarmonicY l m theta phi))))

(defn onsite-H
  [{:keys [n l]} _V-data & _]
  (!!= (- 1 / (2 * n ** 2))
       + (l * (l + 1))))

(defn intersite-H
  [{i :site n :n l :l m :m}
   {j :site np :n lp :l mp :m}
   V-data {J0 :J0 alpha :alpha}]
  (if (= i j)
    0
    (let [R-list (mapv (comp last :frame) V-data)
          Rij    (!= (R-list j) - (R-list i))
          Ylm    (Y-ml Rij l m)
          Ylpmp  (Y-ml Rij lp mp)]
      (!!= J0
           * (Conjugate Ylm)
           * Ylpmp
           * (Exp (- alpha * (Norm Rij)))
           / (1 + (Abs (n - np))
                + (Abs (l - lp)))))))

(def build-coulomb-H
  (make-H-builder onsite-H intersite-H))

(import '[java.util SplittableRandom])

(defn sample-real-away-from-zero
  [^SplittableRandom rng min-abs max-abs]
  (let [magnitude (.nextDouble rng min-abs max-abs)
        sign      (if (.nextBoolean rng) 1.0 -1.0)]
    (* sign magnitude)))

(defn sample-complex-annulus
  [^SplittableRandom rng min-abs max-abs]
  (let [u      (.nextDouble rng)

        radius (Math/sqrt
                (+ (* min-abs min-abs)
                   (* u (- (* max-abs max-abs)
                           (* min-abs min-abs)))))
        phase  (.nextDouble rng 0.0 (* 2.0 Math/PI))
        re     (* radius (Math/cos phase))
        im     (* radius (Math/sin phase))]
    (!= re + I * im)))
(defn generic-diagonal-H
  [_basis-state _V-data ^SplittableRandom rng
   {:keys [diag-min diag-max]}]
  (sample-real-away-from-zero rng diag-min diag-max))

(defn generic-coupling-H
  [_state-a _state-b _V-data ^SplittableRandom rng
   {:keys [coupling-min coupling-max]}]
  (sample-complex-annulus rng coupling-min coupling-max))

(def ^:private generic-H-builder
  (make-H-builder generic-diagonal-H generic-coupling-H))

(defn build-generic-H
  "Construct a fully coupled random Hermitian Hamiltonian.

  Arguments:
  - basis: ordered vector of basis-state maps.
  - rng: stateful java.util.SplittableRandom instance.
  - options:
      :diag-min      minimum absolute diagonal value
      :diag-max      exclusive maximum absolute diagonal value
      :coupling-min  minimum off-diagonal magnitude
      :coupling-max  exclusive maximum off-diagonal magnitude

  The generic model is independent of site geometry. It samples the upper
  triangle and completes the lower triangle by complex conjugation. Basis
  order and the initial RNG seed determine the reproducible entry sequence.
  Returns a Wolfram matrix expression."
  [basis rng options]
  (generic-H-builder basis nil rng options))

(defn evolve-states [H c0 times]
  (let [[vals vecs] (wl/! (Eigensystem (w/N H)))
        coeffs      (!= vecs . (w/N c0))]
    (!=
      (Map
       (Function
        't
        ((ConjugateTranspose vecs)
         . ((Exp (- I * vals * 't)) * coeffs)))
       (w/N times)))))

(defn Edot [g1 g2] (grp/gdot grp/E-group g1 g2))

(defn E-power [g power]
      (if (zero? power)
          (grp/gid grp/E-group)
        (if (= power 1)
          g
          (reduce Edot (repeat power g)))))

(defn E->angles-det-form
      [[R a]] [(gd/o3->angles-&-det R) a])

(defn generate-local-data
      [generator site-num-list sK-list label-list]
      (let [nth-power        (count site-num-list)
            mod-get-sK       (mc/cycle-list sK-list)
            mod-get-label    (mc/cycle-list label-list)
            mod-get-site-num (mc/cycle-list site-num-list)]
        (mapv (fn [n]
                  {:site-indx (mod-get-site-num n)
                   :frame     (E->angles-det-form (E-power generator n))
                   :sym-group (mod-get-sK n)
                   :label     (mod-get-label n)})
              (range nth-power))))

(defn initial-state-vector
  "Validate full orbital-basis coefficients; accept real numbers or [re im]."
  [basis initial-state]
  (when-not (and (sequential? initial-state)
                 (= (count basis) (count initial-state)))
    (throw (ex-info "Supply :initial-state with one coefficient per orbital"
                    {:expected (count basis)
                     :actual (when (sequential? initial-state)
                               (count initial-state))})))
  (let [pairs (mapv selection/complex-pair initial-state)]
    (when (every? (fn [[re im]] (and (zero? re) (zero? im))) pairs)
      (throw (ex-info "Initial state must be nonzero" {})))
    (mapv (fn [[re im]] (w/Complex re im)) pairs)))

(defn monitored-site-proj
  "Evolve one initial state and monitor all local irrep populations at a site.

   Arguments:
   H: Hermitian Hamiltonian in the ordered ambient :basis; supply the
      Reynolds-averaged Hamiltonian when global symmetry is required.
   monitored-site-indx: zero-based index into :V-data.
   system-data: map containing :initial-state (ambient coefficients),
      :basis (ordered site-nlm states), :V-data (site geometry/symmetry),
      :t0, :tf and :steps (number of equal time intervals).
   *Note* system-data: may take in the same argument keyvalue map as
   animate-dynamics.

   Returns {:times times :populations {irrep-label populations ...}}.
   Subdivide produces steps+1 samples including both endpoints. Each population
   vector has that same order and length; absent local sectors give zeros.
   Values are ||P_irrep c(t)||^2, the population in that local sector.
   For a normalized state and orthogonal projectors these are probabilities.
   Chop removes
   numerical noise using Wolfram's default tolerance.

   lmax is derived from :basis. Local projectors currently require the
   representation's one-radial-state-per-l basis and matching ordering."
  [H monitored-site-indx
   {:keys [initial-state t0 tf steps V-data basis]}]

  (let [lmax (get-lmax basis)
        monitored-sK (:sym-group (nth V-data monitored-site-indx))
        irrep-labels (mapv mc/wl-subscript->simple-str
                          (gd/get-grp-data monitored-sK :mulliken))


        c0 (initial-state-vector basis initial-state)
        times (wl/! (Subdivide t0 tf steps))
        trajectory (wl/! (evolve-states H c0 times))]
    {:times (wl/! (w/N times))
     :populations
     (into {}
           (map
            (fn [irrep]

              (let [P (gr/embed-local-irrep-proj
                       V-data monitored-site-indx irrep lmax)
                    columns (sd/projector-basis-columns P)]

                [irrep
                 (if (empty? columns)

                   (vec (repeat (count times) 0.0))



                   (let [S-dag (Conjugate columns)]
                     (wl/!
                      (Chop
                       (mapv #(Power (Norm (Dot S-dag %)) 2)
                             trajectory)))))]))
            irrep-labels))}))

