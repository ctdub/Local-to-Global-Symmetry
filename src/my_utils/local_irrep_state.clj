(ns my-utils.local-irrep-state
  (:require [my-utils.global-rep :as gr]
            [my-utils.spherical-harmonics :as sph]
            [wolframite.api.v1 :as wl]
            [wolframite.wolfram :as w]))

(defn complex-pair [z]
  (let [pair (cond (number? z) [(double z) 0.0]
                   (and (sequential? z) (= 2 (count z))
                        (every? number? z)) (mapv double z)
                   :else (throw (ex-info "Use a real number or [real imaginary]" {:value z})))]
    (when-not (every? #(Double/isFinite %) pair)
      (throw (ex-info "Coefficients must be finite" {:value z})))
    pair))

(defn c+ [[a b] [c d]] [(+ a c) (+ b d)])
(defn c* [[a b] [c d]] [(- (* a c) (* b d)) (+ (* a d) (* b c))])
(defn inner [u v]
  (reduce c+ [0.0 0.0]
          (map (fn [[a b] z] (c* [a (- b)] z)) u v)))
(defn vscale [z v] (mapv #(c* z %) v))
(defn vsubtract [u v] (mapv (fn [[a b] [c d]] [(- a c) (- b d)]) u v))
(defn vnorm [v] (Math/sqrt (max 0.0 (first (inner v v)))))

(defn projected-orbital-basis
  "Ordered, two-pass Gram-Schmidt of projector columns. Labels record seeds."
  [projector orbital-basis tolerance]
  (when-not (and (number? tolerance) (Double/isFinite (double tolerance))
                 (pos? tolerance))
    (throw (ex-info "Tolerance must be positive and finite" {:tolerance tolerance})))
  (let [n (count orbital-basis)]
    (when-not (and (= n (count projector)) (every? #(= n (count %)) projector))
      (throw (ex-info "Projector dimensions must match orbital basis" {:dimension n})))
    (reduce
     (fn [accepted j]
       (let [column (mapv #(complex-pair (nth % j)) projector)
             residual (reduce
                       (fn [v _]
                         (reduce (fn [v {:keys [expansion]}]
                                   (vsubtract v (vscale (inner expansion v) expansion)))
                                 v accepted))
                       column (range 2))
             norm (vnorm residual)]
         (if (<= norm tolerance)
           accepted
           (conj accepted {:label {:index (count accepted)
                                   :seed-orbital (nth orbital-basis j)}
                           :expansion (vscale [(/ 1.0 norm) 0.0] residual)}))))
     [] (range n))))

(defn local-irrep-basis
  "system-data contains :V-data, :basis and optionally :lmax.
   site-index and irrep are explicit; tolerance defaults to 1e-10."
  ([system-data site-index irrep]
   (local-irrep-basis system-data site-index irrep 1.0e-10))
  ([{:keys [V-data basis lmax] :as system-data} site-index irrep tolerance]
   (when-not (and (vector? V-data) (seq V-data) (seq basis)
                  (integer? site-index) (<= 0 site-index) (< site-index (count V-data)))
     (throw (ex-info "Supply nonempty site data/basis and a valid site index" {})))
   (let [lmax (or lmax (apply max (map :l basis)))
         expected (sph/site-nlm-basis (count V-data) lmax sph/minimal-radial-ns)]
     (when-not (= basis expected)
       (throw (ex-info "Basis must match the projector's minimal-radial ordering"
                       {:expected expected :actual basis})))
     (let [P (gr/embed-local-irrep-proj V-data site-index irrep lmax)
           re (wl/! (w/N (w/Re P)))
           im (wl/! (w/N (w/Im P)))
           projector (mapv (fn [r i] (mapv vector r i)) re im)
           entries (projected-orbital-basis projector basis tolerance)]
       (when (empty? entries)
         (throw (ex-info "Irrep has no supported states on this site"
                         {:site-index site-index :irrep irrep})))
       {:system-data system-data :site-index site-index :irrep irrep
        :projector projector :entries entries :rank (count entries)
        :labels (mapv :label entries)}))))

(defn selected-state
  "Return a normalized orbital-coordinate state from range-basis coefficients."
  [{:keys [entries] :as range-data} coefficients]
  (when-not (= (count coefficients) (count entries))
    (throw (ex-info "Give one coefficient per range-basis label"
                    {:expected (count entries) :actual (count coefficients)})))
  (let [alpha (mapv complex-pair coefficients)

        scale (reduce max 0.0 (mapcat #(map (fn [x] (Math/abs x)) %) alpha))]
    (when (zero? scale)
      (throw (ex-info "The all-zero choice does not define a normalized state" {})))
    (let [scaled (mapv (fn [z] (mapv #(/ % scale) z)) alpha)
          weights (vscale [(/ 1.0 (vnorm scaled)) 0.0] scaled)
          n (count (:expansion (first entries)))
          state (reduce (fn [v [a entry]]
                          (mapv c+ v (vscale a (:expansion entry))))
                        (vec (repeat n [0.0 0.0])) (map vector weights entries))]
      {:range-data range-data :coefficients weights :state state
       :coeff-real (double-array (map first state))
       :coeff-imag (double-array (map second state))})))

