(ns my-utils.symmetry-decomposition
  (:require [my-utils.collections :as mc]
            [my-utils.group-data :as gd]
            [wolframite.api.v1 :as wl]
            [wolframite.wolfram :as w]))

(defn projector-basis-columns
  "Return a vector of orthonormal ket vectors spanning the image of P.
   P must be an orthogonal projector. The returned collection lists columns;
   transpose it to obtain the N-by-r basis matrix. An absent sector returns []."
  ([P] (projector-basis-columns P 1.0e-10))
  ([P tolerance]
   {:pre [(pos? tolerance)]}
   (let [{:keys [values vectors]} (mc/eigen-system P)
         columns (wl/! (w/Transpose vectors))
         selected
         (vec (keep (fn [[value column]]
                      (when (< (Math/abs (- (double value) 1.0))
                               tolerance)
                        column))
                    (map vector values columns)))]
     (if (seq selected)
       (vec (wl/! (w/Orthogonalize selected)))
       []))))

(defn symmetry-decomposition
  "Accept ordered [label orthogonal-projector] pairs.
   Return {:basis S :sectors [{:label :start :end :dimension} ...]}.
   S has adapted basis vectors as columns. Sector offsets are zero-based,
   with exclusive :end. Zero-dimensional sectors remain in the metadata.
   Complete orthogonal input gives a unitary S; partial input gives an isometry."
  ([projectors] (symmetry-decomposition projectors 1.0e-10))
  ([projectors tolerance]
   (let [{:keys [columns sectors]}
         (reduce
          (fn [{:keys [columns sectors]} [label P]]
            (let [selected (projector-basis-columns P tolerance)
                  start (count columns)
                  dimension (count selected)]
              {:columns (into columns selected)
               :sectors (conj sectors
                              {:label label :start start
                               :end (+ start dimension)
                               :dimension dimension})}))
          {:columns [] :sectors []}
          projectors)]
     (when (empty? columns)
       (throw (ex-info "No nonempty projector images were supplied."
                       {:sectors sectors})))
     {:basis (wl/! (w/Transpose columns))
      :sectors sectors})))

(defn symmetry-adapted-transformation
  "Return only the column basis S from symmetry-decomposition."
  ([projectors] (:basis (symmetry-decomposition projectors)))
  ([projectors tolerance]
   (:basis (symmetry-decomposition projectors tolerance))))

(defn operator-in-adapted-basis
  "Return S-dagger H S. For rectangular S this is a compression."
  [H S]
  (wl/! (w/Dot (w/ConjugateTranspose S) H S)))

(defn mulliken-labeled-sectors
  "Return nonempty global sectors with Mulliken display labels.
   Accept a build-system-data map; preserve sector keys and block offsets.
   Supported point groups follow gd/assign-mulliken-labels."
  [{:keys [global-character-table global-group-symbol
           global-symmetry-decomposition]}]
  (when-not (and global-character-table global-group-symbol
                 (contains? global-symmetry-decomposition :sectors))
    (throw (ex-info "Missing character table, group symbol, or sector data."
                    {:required [:global-character-table :global-group-symbol
                                :global-symmetry-decomposition]})))
  (let [labels (:mulliken-labels
                (gd/assign-mulliken-labels
                 global-character-table
                 {:schoenflies global-group-symbol}))]
    (mapv (fn [{:keys [label] :as sector}]
            (assoc sector :display-label
                   (or (get labels label)
                       (throw (ex-info "Missing Mulliken label for sector."
                                       {:irrep-key label})))))
          (filterv #(pos? (:dimension %))
                   (:sectors global-symmetry-decomposition)))))
