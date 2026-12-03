(ns my-utils.trans-stab
  (:require
   [my-utils.collections :as mc :refer [!=]]
   [my-utils.group-data :as gd]
   [wolframite.api.v1 :as wl]
   [wolframite.wolfram       :as w :refer :all
                             :exclude [* + - -> / < <= = == > >= fn
	                                 Byte Character Integer Number Short String Thread]]))

(defn clean-matrix [M]
  (wl/! (Round (Chop M) (** 10 -12))))

(defn clean-group [G]
  (set (map clean-matrix G)))

(defn get-points [V-data]
      (mapv #((:frame %) 1) V-data))

(defn get-centroid [V-data]
  (let [V (get-points V-data)
          n (count V)]
    (mapv #(/ % n)
          (apply mapv + V))))

(defn build-SymV [label-blocks]
  (let [permutations (wl/! (Tuples (mapv Permutations label-blocks)))]
    (mapv #(zipmap
                (flatten label-blocks)
                (flatten %))
              permutations)))

(defn permute-W [sigma-map W]
      (mapv W
            (map sigma-map
                 (sort (keys sigma-map)))))

(defn build-R [W W-sigma]
  (let [A (Transpose W)
        B (Transpose W-sigma)
        R (!= B . (PseudoInverse A)
              + (IdentityMatrix 3)
              - A . (PseudoInverse A))]
    (clean-matrix R)))

(defn build-swap-group [V-data]
  (let [labels (mapv :label V-data)
        blocks (!= (Values (PositionIndex labels)) - 1)
        SymV   (build-SymV blocks)
        V      (get-points V-data)
        x0     (get-centroid V-data)
        W      (mapv #(mapv - % x0) V)]
    (mapv
     (fn [sigma]
       (let [W-sigma (permute-W sigma W)
             R       (build-R W W-sigma)]
         {:sigma sigma
          :R R}))
     SymV)))

(defn get-frame-angles [site]
  (-> site :frame first first))

(defn get-frame-point [site]
  ((:frame site) 1))

(defn frame-R [site]
  (let [angles (get-frame-angles site)]
    (wl/! (EulerMatrix angles))))

(defn build-alpha [R-sigma Ai Aj]

  (!= (Transpose Aj) . R-sigma . Ai))

(defn build-cocycles [V-data]
  (let [S-reps (build-swap-group V-data)
        frames (mapv frame-R V-data)]
    (mapv
     (fn [{:keys [sigma R]}]
       {:sigma sigma
        :R R
        :alpha
        (into {}
              (for [i (sort (keys sigma))
                    :let [j  (sigma i)
                          Ai (frames i)
                          Aj (frames j)
                          a (build-alpha R Ai Aj)]]
                [[i j] (clean-matrix a)]))})
     S-reps)))

(defn local-point-groups [V-data]
      (let [sK-list (mapv #(:sym-group %) V-data)]
        (mapv #(gd/get-grp-data % :reps) sK-list)))

(defn embedded-local-group
      [site Pi]
      (let [Ai (frame-R site)
               bi ((:frame site) 1)]
        (mapv
         (fn [p]
             (let [R (clean-matrix (!= Ai . p . (Transpose Ai)))
                     t (clean-matrix (!= bi - R . bi))]
               {:R R :t t}))
         Pi)))

(defn clean-euclidean [{:keys [R t]}]
  {:R (clean-matrix R)
   :t (clean-matrix t)})

(defn euclidean-set [elts]
  (set (map clean-euclidean elts)))

(defn intersect-groups
  [groups]
  (apply clojure.set/intersection
         (map euclidean-set groups)))

(defn T-id [V-data]
  (let [point-groups (local-point-groups V-data)
        embedded     (mapv embedded-local-group V-data point-groups)]
    (vec (intersect-groups embedded))))

(defn affine-from-R-about-centroid [R x0]
  {:R R
   :t (clean-matrix (!= x0 - R . x0))})

(defn compose-euclidean [g h]

  (let [Rg (:R g)
        tg (:t g)
        Rh (:R h)
        th (:t h)]
    {:R (clean-matrix (!= Rg . Rh))
     :t (clean-matrix (!= Rg . th + tg))}))

(defn act-point [{:keys [R t]} v]
  (clean-matrix (!= R . v + t)))

(defn point-index [points v]
  (first
   (keep-indexed
    (fn [i p]
      (when (= (clean-matrix p)
               (clean-matrix v))
        i))
    points)))

(defn induced-permutation [g points]
  (into {}
        (for [i (range (count points))
              :let [j (point-index points (act-point g (points i)))]]
          [i j])))

(defn inverse-permutation [sigma]
  (into {}
        (map (fn [[i j]] [j i]) sigma)))

(defn global-alpha [g frames i j]

  (let [Ai (frames i)
        Aj (frames j)
        Rg (:R g)]
    (clean-matrix (!= (Transpose Aj) . Rg . Ai))))

(defn in-group? [x G]
  (contains? (clean-group G)
             (clean-matrix x)))

(defn globally-allowed? [g V-data point-groups]
  (let [points (get-points V-data)
        frames (mapv frame-R V-data)
        sigma  (induced-permutation g points)]
    (and
     (every? some? (vals sigma))
     (every?
      (fn [i]
        (let [j     (sigma i)
              alpha (global-alpha g frames i j)
              Pj    (point-groups j)]
          (in-group? alpha Pj)))
      (range (count points))))))

(defn T-element-data
      [g V-data]
      (let [points    (get-points V-data)
            frames    (mapv frame-R V-data)
            sigma     (induced-permutation g points)
            sigma-inv (inverse-permutation sigma)]
        {:R (:R g)
            :t (:t g)
            :sigma sigma
            :alpha
            (into {}
                  (for [i (range (count points))
                          :let [j (sigma i)]]
                       [[i j]
                        (global-alpha g frames i j)]))
            :blocks
            (into {}
                  (for [target (range (count points))
                               :let [source (sigma-inv target)
                                            a      (global-alpha g frames source target)]]
                       [target
                        {:source source
                                 :target target
                                 :alpha a}]))}))

(defn build-global-group [V-data]
  (let [x0           (get-centroid V-data)
        reps         (build-cocycles V-data)
        T0           (T-id V-data)
        point-groups (local-point-groups V-data)]
    (->> (for [rep reps
               :let [r (affine-from-R-about-centroid (:R rep) x0)]
               t0 T0
               :let [g (compose-euclidean r t0)]
               :when (globally-allowed? g V-data point-groups)]
           (T-element-data g V-data))
         distinct
         vec)))

(defn global-point-group
"Extract the global point group from the transport group.

Verifies that the map g ↦ R is injective on T. Throws if two distinct
transport-group elements share the same rotation."
[T-data]
(let [R-group (->> T-data
                   (mapv :R)
                   distinct
                   vec)]
  (if (= (count T-data)
         (count R-group))
    R-group
    (throw
     (ex-info
      "The map g ↦ R is not injective on the transport group."
      {:transport-group-size (count T-data)
       :point-group-size     (count R-group)
       :duplicate-rotations
       (->> T-data
            (group-by :R)
            (filter #(> (count (val %)) 1))
            (into {}))})))))
