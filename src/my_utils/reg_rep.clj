(ns my-utils.reg-rep
  (:require
   [my-utils.collections :as mc]
   [my-utils.group-theory :as grp]
   [my-utils.group-data :as gd]
   [wolframite.api.v1 :as wl]
   [wolframite.wolfram       :as w :refer :all
                             :exclude [* + - -> / < <= = == > >= fn
	                                 Byte Character Integer Number Short String Thread]]))

(defn- simplify-exact [expr]
  (wl/! (FullSimplify expr)))

(defn build-product-table
  "Construct a multiplication table for a finite matrix group representation `G`.

  Returns a map

      {:elements  G*
       :elem->idx {g i, ...}
       :mul       [[k ...] ...]}

  where:

      G*          is the simplified vector of group matrices;
      elem->idx   maps each G* group element to its index in `G*`;
      mul[i][j]   is the index `k` such that G*[i] G*[j] = G*[k].

  Matrix products are simplified using `simplify-exact` before lookup. If a
  product is not found among the simplified group elements, an exception is
  thrown. This usually means that `G` is not closed under multiplication, or
  that the simplification/equality procedure is not canonical enough.

  Assumes:
  - `G` is finite;
  - `G` is closed under matrix multiplication;
  - `simplify-exact` puts equivalent exact matrices into the same Clojure
    equality form."
  [G]
  (let [G*        (mapv simplify-exact G)
        elem->idx (into {}
                        (map-indexed (fn [i g]
                                       [g i])
                                     G*))
        n         (count G*)
        index-of-product
        (fn [i j]
          (let [gi   (nth G* i)
                gj   (nth G* j)
                prod (simplify-exact (<*> gi gj))]
            (or (get elem->idx prod)
                (throw
                 (ex-info "Product not found in group."
                          {:i i
                           :j j
                           :left gi
                           :right gj
                           :product prod})))))]
    {:elem->idx elem->idx
     :mul (mapv (fn [i]
                  (mapv (fn [j]
                          (index-of-product i j))
                        (range n)))
                (range n))}))

(defn permutation-matrix
  "Construct the permutation matrix associated with a permutation.

  Parameters
  ----------
  perm
      A vector representing a permutation of `{0, ..., n-1}` such that

          perm[j] = k

      means that basis vector `e_j` is mapped to `e_k`.

  Returns
  -------
  The corresponding `n × n` permutation matrix `P`, whose entries are

      P[i,j] = 1  if i = perm[j]
             = 0  otherwise.

  The matrix acts on column vectors according to

      P e_j = e_{perm[j]}.
  This construction is commonly used to convert a permutation action on a
  finite set into its permutation representation as a matrix group."
  [perm]
  (let [n (count perm)]
    (mapv (fn [row]
            (mapv (fn [col]
                    (if (= row (nth perm col))
                      1
                      0))
                  (range n)))
          (range n))))

(defn regular-rep
  "Construct the left regular representation of a finite matrix group `G`.

  Returns a map

      {g {:idx i
          :rep R_g}
       ...}

  where `g` is a group element of `G`, `i` is its index in the multiplication
  table ordering, and `R_g` is the permutation matrix for left multiplication
  by `g`.

  If

      mul[i][j] = k

  means

      G[i] G[j] = G[k],

  then the row `mul[i]` encodes the permutation `j ↦ k`, so

      R_g e_j = e_{g G[j]}.

  Assumes `permutation-matrix` uses the convention `perm[j] = k`."
  [G]
  (let [{:keys [mul elem->idx]} (build-product-table G)]
    (into {}
          (map (fn [row [g idx]]
                 [g {:idx idx
                     :rep (permutation-matrix row)}])
               mul
               elem->idx))))

(defn class-sum-matrix
  "Construct the class-sum matrix for a conjugacy class in the left regular
  representation.

  Given a collection of group-element indices `class-idxs`, return

      K_C = Σ_{g ∈ C} λ(g)

  where `λ(g)` is the left regular representation matrix of `g`.

  Parameters
  ----------
  class-idxs
      Collection of indices specifying the elements in a conjugacy class.

  lookup
      A multiplication lookup table containing `:mul`, as produced by
      `build-product-table`.

  Returns
  -------
  An `n × n` integer matrix representing the sum of the permutation matrices
  for the class elements.

  If

      mul[i][j] = k

  means

      G[i] G[j] = G[k],

  then `(permutation-matrix (nth mul i))` is the matrix for left multiplication
  by the `i`th group element."
  [class-idxs {:keys [mul]}]
  (let [n           (count mul)
        zero-matrix (vec (repeat n (vec (repeat n 0))))
        add-matrix  (fn [A B]
                      (mapv (fn [row-a row-b]
                              (mapv + row-a row-b))
                            A B))]
    (reduce
     (fn [acc i]
       (add-matrix acc
                   (permutation-matrix (nth mul i))))
     zero-matrix
     class-idxs)))


(defn class-sum-matrices
  "Construct the class-sum matrices for all conjugacy classes of a finite
  matrix group representation `G`.

  Parameters
  ----------
  classes
      A collection of conjugacy classes, where each class is a collection of
      group elements.

  G
      A finite matrix group representation.

  Returns
  -------
  A map containing:

      :lookup
          The multiplication lookup table for `G`.

      :class-indices
          The conjugacy classes converted from group elements to element
          indices in the lookup-table ordering.

      :K
          A vector of class-sum matrices, one for each conjugacy class.

  Each class-sum matrix is

      K_C = Σ_{g ∈ C} λ(g)

  where `λ(g)` is the left regular representation matrix of `g`."
  [classes G]
  (let [lookup       (build-product-table G)
        class-idxs   (grp/classes->indices classes lookup)
        K-matrices   (mapv #(class-sum-matrix % lookup) class-idxs)]
    {:lookup lookup
     :class-indices class-idxs
     :K K-matrices}))

(defn G->class-sum
  "Generate a weighted sum of class-sum matrices for a finite matrix group
  representation `G`.

  Constructs

      Σ_i c_i K_i

  where `K_i` is the class-sum matrix for the `i`th conjugacy class and `c_i`
  is produced by `series-fn`.

  By default,

      c_i = 2^i.

  A custom coefficient series can be supplied as a function of the class index."
  ([G]
   (G->class-sum G #(wl/! (Power 2 %))))

  ([G series-fn]
   (let [conj-cl  (grp/conjugacy-classes G)
         {:keys [K]} (class-sum-matrices conj-cl G)
         c-list   (->> K count range (map series-fn) vec)]
     (wl/! (Total (Times c-list K))))))

(defn- solve-ES [A]
  (let [[vals vecs] (wl/! (Eigensystem A))
        vecs        (wl/! (mapv Normalize vecs))]
    (->> (map vector vals vecs)
         (group-by first)
         (mapv (fn [[λ pairs]]
                 [λ (mapv second pairs)])))))

(defn- first-nonzero-index [v]
       (first (keep-indexed (fn [i x] (when (not= x 0) i)) v)))

(defn- eigenvalue-on-vector
  "Given matrix K and eigenvector v with K v = a v, return a."
  [K v]
  (let [Kv (wl/! (Dot K v))
        j  (first-nonzero-index v)]
    (when (nil? j)
      (throw (ex-info "Zero vector passed as eigenvector." {})))
    (wl/! (FullSimplify (Divide (nth Kv j) (nth v j))))))

(defn- character-table-from-data
  [K-data eig-system irrep-dim class-sizes]
  (let [Ks (:K K-data)]
    (into {}
          (map (fn [[λ vs]]
                 [λ
                  (let [v (first vs)]
                    (mapv (fn [class-size K]
                            (wl/! (FullSimplify
                                   (Times (Divide (irrep-dim λ) class-size)
                                          (eigenvalue-on-vector K v)))))
                          class-sizes
                          Ks))])
               eig-system))))

(defn- collect-keys-by-value-sets [m f]
    (let [value-sets (f (vals m))]
      (mapv
       (fn [vs]
         (filterv #(contains? vs (m %))
                  (keys m)))
       value-sets)))

(defn- character-table-rect
    [class-labels chars-by-eigenvalue]
    (into
     [(into [:λ] class-labels)]
     (map (fn [[λ χ]]
            (into [λ] χ)))
     chars-by-eigenvalue))

(defn character-table-in-G-order
  [ct ct-labels G-order]
  (let [class-order (mapv first (rest (first ct-labels)))]
    (into {}
          (for [[irrep-key chars] ct
                :let [char-map (zipmap class-order chars)]]
            [irrep-key
             (mapv char-map G-order)]))))

(defn build-character-table [G]
  (let [G-sym       (gd/op-symbols G)
        G-keymap    (zipmap G-sym G)
        G-cl        (grp/conjugacy-classes G)
        G-cl-keymap (collect-keys-by-value-sets G-keymap grp/conjugacy-classes)
        K-data      (class-sum-matrices G-cl G)
        eig-system  (solve-ES (G->class-sum G))
        proj-pairs  (mapv grp/U->Projector eig-system)
        projectors  (into {} proj-pairs)
        irrep-dim   (into {} (map (fn [[λ P]]
                                     [λ (mc/eval-> P Tr (Power 2))])
                                   proj-pairs))
        class-sizes (mapv count (K-data :class-indices))
        ct-class    (character-table-from-data K-data eig-system irrep-dim class-sizes)
        ct-labels   (character-table-rect G-cl-keymap ct-class)
        ct-G-order  (character-table-in-G-order ct-class ct-labels G-sym)]
    {:G-keymap G-keymap
     :G-order G-sym
     :G-elements G
     :irrep-keys (mapv first eig-system)
     :irrep-dim irrep-dim
     :class-sizes class-sizes


     :character-table ct-G-order


     :character-table-class-order ct-class
     :character-table-labels ct-labels}))
