(ns my-utils.global-rep
  (:require
   [my-utils.collections :as mc :refer [!= !!=]]
   [my-utils.group-data :as gd]
   [my-utils.reg-rep :as rr]
   [my-utils.group-theory :as grp]
   [my-utils.trans-stab :as ts]
   [my-utils.WignerD :as wd]
   [wolframite.api.v1 :as wl]
   [wolframite.wolfram       :as w :refer :all
    :exclude [* + - -> / < <= = == > >= fn
	      Byte Character Integer Number Short String Thread]]))

(defn direct-sum
      [& mats]
      (let [binary-ds (fn [A B]
                          (wl/!
                           (ArrayFlatten [[A 0]
                                          [0 B]])))]
        (reduce binary-ds mats)))

(defn local-wigd
      [l alpha]
      (let [[angles det] (gd/o3->angles-&-det alpha)]
        (wd/angles-&-det->WigD l angles det)))

(defn rho-l-blocks
  [T-element l]
  (into {}
        (for [[target {:keys [source alpha]}] (:blocks T-element)]
          [[target source]
           (local-wigd l alpha)])))

(defn rho-sparse
  [T-element lmax]
  {:R (:R T-element)
   :t (:t T-element)
   :sigma (:sigma T-element)
   :blocks
   (into {}
         (for [l (range (inc lmax))]
           [l (rho-l-blocks T-element l)]))})

(defn build-rho-sparse
  [V-data lmax]
  (mapv #(rho-sparse % lmax)
        (ts/build-global-group V-data)))

(defn rho-l-full
  [rho-element n-sites l]
  (let [blocks    (get-in rho-element [:blocks l])
        block-dim (inc (* 2 l))
        zero      (ConstantArray 0 [block-dim block-dim])]
    (wl/!
     (ArrayFlatten
      (mapv
       (fn [target]
         (mapv
          (fn [source]
            (get blocks [target source] zero))
          (range n-sites)))
       (range n-sites))))))

(defn rho-full
  [rho-element n-sites lmax]
  (apply direct-sum
         (mapv
          #(rho-l-full rho-element n-sites %)
          (range (inc lmax)))))

(defn build-rho-full
  [V-data lmax]
  (let [n-sites (count V-data)]
    (mapv
     #(rho-full % n-sites lmax)
     (build-rho-sparse V-data lmax))))

(defn build-rho-full-sparse
  [V-data lmax]
  (mapv
   #(wl/! (SparseArray %))
   (build-rho-full V-data lmax)))

(defn reynolds-average
      [rho-mats H]
      (let [order (count rho-mats)]
        (wl/!
         (Divide (Total
                  (mapv
                   (fn [rho]
                       (!!= rho . H . (ConjugateTranspose rho)))
                   rho-mats)) order))))

(defn zero-mat [n m]
  (vec (repeat n (vec (repeat m 0)))))

(defn block-matrix [n-sites block-dim block-map]

  (wl/!
   (ArrayFlatten
    (mapv
     (fn [target]
       (mapv
        (fn [source]
          (get block-map
               [target source]
               (ConstantArray 0 [block-dim block-dim])))
        (range n-sites)))
     (range n-sites)))))

(defn rho-full-matrix [rho-sparse-elt n-sites lmax]
      (let [sector-mats
            (mapv
             (fn [l]
                 (let [block-dim (inc (* 2 l))
                       block-map (get-in rho-sparse-elt [:blocks l])]
                   (block-matrix n-sites block-dim block-map)))
             (range (inc lmax)))]
        (wl/! (ArrayFlatten
               (mapv
                (fn [i]
                    (mapv
                     (fn [j]
                         (if (= i j)
                             (sector-mats i)
                           (ConstantArray 0
                                          [(Length (sector-mats i))
                                           (Length (sector-mats j))])))
                     (range (count sector-mats))))
                (range (count sector-mats)))))))

(defn index-by-R [T-data]
  (into {}
        (map-indexed
         (fn [idx elt]
           [(:R elt) idx])
         T-data)))

(defn reorder-rho-mats-to-char-order
  [T-data rho-mats char-data]
  (let [rho-index (index-by-R T-data)]
    (mapv
     (fn [sym]
       (let [R ((:G-keymap char-data) sym)
             idx (rho-index R)]
         (rho-mats idx)))
     (:G-order char-data))))

(defn global-irrep-projector [V-data lmax irrep-key]
  (let [T-data    (ts/build-global-group V-data)
        T         (ts/global-point-group T-data)
        n-sites   (count V-data)

        rho-data  (mapv #(rho-sparse % lmax) T-data)
        rho-mats  (mapv #(rho-full-matrix % n-sites lmax) rho-data)

        char-data (rr/build-character-table T)
        rho-mats* (reorder-rho-mats-to-char-order T-data rho-mats char-data)

        chars     (get-in char-data [:character-table irrep-key])
        dim       (get-in char-data [:irrep-dim irrep-key])]
    (grp/build-irrep-proj rho-mats* chars dim)))

(defn wig-isotypic-projector [sK mK l]
  (let [D-rep       (wd/Wig-rep l sK)
        class-chars (gd/get-grp-data sK :chars mK)
        classes     (wl/! (FiniteGroupData sK "ConjugacyClasses"))
        chars       (reduce
                     (fn [element-chars [class chi]]
                       (reduce (fn [xs element-index]
                                 (assoc xs (dec element-index) chi))
                               element-chars
                               class))
                     (vec (repeat (count D-rep) nil))
                     (map vector classes class-chars))
        dim         (gd/get-grp-data sK :dim mK)]
    (grp/build-irrep-proj D-rep chars dim)))

(defn twisted-wig-isotypic-projector
      [Ri sK mK l]
      (let [P-local (wig-isotypic-projector sK mK l)
            U       (apply
                     (partial wd/angles-&-det->WigD l) Ri)]
        (wl/!
         (!= U . P-local . (ConjugateTranspose U)))))

(defn local-irrep-proj-l
  [V-data site-idx mK l]
  (let [site (V-data site-idx)
        Ri ((:frame (V-data site-idx)) 0)   
        sK   (:sym-group site)]
    (twisted-wig-isotypic-projector Ri sK mK l)))

(defn zero-square [n]
  (wl/! (ConstantArray 0 [n n])))

(defn embed-local-irrep-proj-l
  [V-data site-idx mK l]
  (let [n-sites (count V-data)
        d        (inc (* 2 l))
        P-local  (local-irrep-proj-l V-data site-idx mK l)]
    (apply direct-sum
           (for [site (range n-sites)]
             (if (= site site-idx)
               P-local
               (zero-square d))))))

(defn embed-local-irrep-proj
  [V-data site-idx mK lmax]
  (apply direct-sum
         (for [l (range (inc lmax))]
           (embed-local-irrep-proj-l
            V-data site-idx mK l))))

(defn supported-local-irreps
  "Return the local irreps present at `site-idx` through `lmax`.

  Each result contains the Mulliken label under `:irrep` and the dimension
  of its projected subspace under `:rank`. The rank is obtained by rounding
  the trace to remove numerical noise from the Wigner matrices."
  [V-data site-idx lmax]
  (let [site         (nth V-data site-idx)
        site-group   (:sym-group site)
        irrep-labels (mapv gd/mulliken->str
                           (gd/get-grp-data site-group :mulliken))]
    (->> irrep-labels
         (keep
          (fn [mK]
            (let [P    (embed-local-irrep-proj
                        V-data site-idx mK lmax)
                  rank (wl/! (Round (Re (Tr P))))]
              (when (pos? rank)
                {:irrep mK
                 :rank  rank}))))
         vec)))

(defn proj-repr [P]
    (let [[vals vecs] (wl/! (Eigensystem P))
          filtered-vecs (map second
                             (filter (fn [[v _]]
                                       (< (Math/abs (- (double v) 1.0)) 1e-10))
                                     (map vector vals vecs)))]
      (wl/! (Normalize (apply mapv + filtered-vecs)))))
