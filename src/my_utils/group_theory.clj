(ns my-utils.group-theory
    (:require
     [my-utils.collections :as mc :refer [!=]]
     [my-utils.group-theory.group-constructor :as gc]
     [my-utils.group-theory.semidirect :as sd]
     [wolframite.api.v1 :as wl]
     [wolframite.wolfram       :as w :refer :all
      :exclude [* + - -> / < <= = == > >= fn
	        Byte Character Integer Number Short String Thread]]))

(def ->Semidirect sd/->Semidirect)
(def sd-mul sd/sd-mul)
(def E-group sd/E-group)
(def E-gen sd/E-gen)
(def SO3->Aut-R3 sd/SO3->Aut-R3)
(def angles-&-det-&-point->E sd/angles-&-det-&-point->E)
(def pi1 sd/pi1)
(def pi2 sd/pi2)

(def GroupLike gc/GroupLike)
(def ->FnGroup gc/->FnGroup)
(def gid gc/gid)
(def gdot gc/gdot)
(def ginv gc/ginv)
(def ElemGen gc/ElemGen)
(def ->GeneratedGroup gc/->GeneratedGroup)
(def gen-elem gc/gen-elem)
(def ParamGroupLike gc/ParamGroupLike)
(def pdot gc/pdot)
(def pinv gc/pinv)


(def SO3-dot gc/SO3-dot)
(def SO3-inv gc/SO3-inv)
(def SO3-id  gc/SO3-id)
(def SO3     gc/SO3)

(def angles-&-det->O3 gc/angles-&-det->O3)
(def O3-gen gc/O3-gen)

(def R3-add gc/R3-add)
(def R3-inv gc/R3-inv)
(def R3     gc/R3)

(defn- conjugacy-class-fn
  "Return a function that computes conjugacy classes inside the finite matrix
  group `G`.

  The returned function takes a group element `g` and returns the set

      {h g h⁻¹ | h ∈ G}

  For orthogonal matrix groups, `h⁻¹ = Transpose[h]`, so this implementation
  uses `(Transpose h)` instead of an explicit inverse.

  Each conjugate is simplified with Wolfram `FullSimplify`, then the result is
  collected into a Clojure set to remove duplicates."
  [G]
  (fn [g]
    (->> G
         (map (fn [h]
                (wl/! (FullSimplify (<*> h g (Transpose h))))))
         set)))


(defn conjugacy-classes
      "Partition a finite exact orthogonal matrix group `G` into conjugacy classes.

  Returns a vector of sets, where each set is one conjugacy class.

  Assumes:
  - `G` is a finite group represented by exact matrices;
  - every `h ∈ G` is orthogonal, so `h⁻¹ = Transpose[h]`;
  - matrix equality works after Wolfram simplification.

  The algorithm repeatedly:
  1. chooses an unclassified element `g`,
  2. computes its conjugacy class `{h g h⁻¹ | h ∈ G}`,
  3. removes that class from the remaining elements,
  4. accumulates the class."
      [G]
      (let [Cl (conjugacy-class-fn G)]
        (loop [remaining (set G)
                         classes   []]
              (if (empty? remaining)
                  classes
                (let [g      (first remaining)
                             classg (Cl g)]
                  (recur (clojure.set/difference remaining classg)
                         (conj classes classg)))))))


(defn classes->indices
      "Convert conjugacy classes of group elements into conjugacy classes of
  integer indices.

  Parameters
  ----------
  classes
      A collection of conjugacy classes, where each class is a collection of
      group elements.

  lookup
      A multiplication lookup table containing an `:elem->idx` map as produced
      by `multiplication-lookup`.

  Returns
  -------
  A vector of conjugacy classes with each group element replaced by its index
  in the canonical ordering of the group.

  Example:
      (classes->indices classes lookup)





  This representation is useful for character tables, class functions, and
  algorithms that operate on group elements through their integer labels."
      [classes {:keys [elem->idx]}]
      (mapv (fn [class]
                (mapv elem->idx class))
            classes))

(defn char-scalar-product
      "⟨χ1, χ2⟩ = (1/|P|) ∑_g χ1(g) Conj[χ2(g)]
     χ1, χ2 are vectors of the same length containing rep. characters."
      [χ1 χ2]
      (if (= (count χ1) (count χ2))
          (let [n (count χ1)]
            (!= χ1 . (ConjugateTranspose χ2) / n))
        (throw (ex-info "Character vectors must have same length"
                        {:len1 (count χ1) :len2 (count χ2)}))))

(defn U->Projector
"Given a pair `[λ U]`, return `[λ Pλ]`, where `Pλ = U† U`.

Here `λ` is a label, typically an irrep/isotypic-component label, and `U`
is a matrix whose rows encode an orthonormal basis, change-of-basis block,
or projection data for that component.

The returned projector is computed as

    Pλ = ConjugateTranspose(U) . U

so the result acts on the original ambient space."
[[λ U]]
[λ (wl/! (Dot (ConjugateTranspose U) U))])

(defn build-irrep-proj
  "Construct the character projector onto an irrep/isotypic component of a finite group.

  Given:
  - `G-reps`: the matrices representing each group element,
  - `chars`: the character values χλ(g) for the same ordered group elements,
  - `irrep-dim`: the dimension dλ of the irrep,

  returns the Wolfram-evaluated projector

      Pλ = (dλ / |G|) Σ_g conjugate(χλ(g)) ρ(g)

  where `ρ(g)` are the matrices in `G-reps`.

  The order of `chars` must match the order of `G-reps`."
  
  [G-reps chars irrep-dim]
  (wl/! (!= irrep-dim * (Conjugate chars) . G-reps / (count chars))))
