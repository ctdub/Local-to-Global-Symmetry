(ns my-utils.group-data
  (:require
    [my-utils.collections :as mc]
    [wolframite.api.v1 :as wl]
    [wolframite.wolfram       :as w :refer :all
      :exclude [* + - -> / < <= = == > >= fn
  		Byte Character Integer Number Short String Thread]]))

(defn angles-&-det->o3
  "Reconstruct one O(3) matrix from [Euler-angles determinant].
   Uses the same Wolfram Euler convention as o3->angles-&-det.
   The determinant must be 1 or -1; output may contain exact Wolfram forms."
  [[angles determinant :as frame]]
  (when-not (and (sequential? angles) (= 3 (count angles))
                 (#{1 -1} determinant))
    (throw (ex-info "Expected [three Euler angles, determinant +/-1]"
                    {:frame frame})))
  (wl/! (Times determinant (EulerMatrix angles))))

(defn ^:private matrix3? [x] (= '(3 3) (mc/shape x)))

(defn ^:private matrix3-coll?
      [x]
      (and (vector? x)
           (every? matrix3? x)))

(defn ^{:private true
        :version 2
        :changed "2026-04-14"
        :note "Original dispatch used sequential? which misclassified symbolic entries. Dispatch corrected to depend on vector container structure."
        }
      o3->angles-&-det-v2
      "Convert either a single O(3) matrix or a collection of O(3) matrices
   to [Euler-angles det] pairs.

  Args:
    A — either
         1. a single 3×3 matrix, or
         2. a vector/seq of 3×3 matrices

  Returns:
    If A is a single matrix:
      [eul-angles det]

    If A is a collection of matrices:
      a vector of [eul-angles det] pairs."
      [A]
      (let [many?      (matrix3-coll? A)
            single?    (matrix3? A)
            mats       (cond
                         many?   A
                         single? [A]
                         :else   (throw (ex-info "Expected a 3x3 matrix or vector of 3x3 matrices."
                                                 {:input A})))
            det-A      (mapv #(mc/eval-> % Det Simplify) mats)
            Q          (mapv #(wl/! (Times %1 %2)) mats det-A)
            eul-angles (mapv #(mc/eval-> % EulerAngles) Q)
            out        (mapv vector eul-angles det-A)]
        (if many? out (first out))))

(def o3->angles-&-det o3->angles-&-det-v2)

(defn- theta-O3 [A]
  (let [detA (wl/! (Det A))]
    (if (= detA 1)
      (wl/! (ArcCos (Divide (Subtract (Tr A) 1) 2)))
      (wl/! (ArcCos (Divide (Plus (Tr A) 1) 2))))))

(defn- wz? [expr]
  (= 1 (wl/! (If (TrueQ (Equal (Chop expr) 0)) 1 0))))

(defn- angle=? [a b]
  (wz? (wl/! (Subtract a b))))

(defn op-symbol [A]
  (let [detA (wl/! (Det A))
        θ    (theta-O3 A)
        det+ (wz? (wl/! (Subtract detA 1)))
        det- (wz? (wl/! (Subtract detA -1)))]
    (cond
      (and det+ (angle=? θ 0)) 'E

      det+
      (let [n (wl/! (Round (Divide (Times 2 Pi) θ)))]
        (symbol (str "C" n)))

      (and det- (angle=? θ Pi)) 'i
      (and det- (angle=? θ 0))  'σ

      det-
      (let [n (wl/! (Round (Divide (Times 2 Pi) θ)))]
        (symbol (str "S" n)))

      :else
      (throw (ex-info "Could not classify O(3) operation."
                      {:det detA
                       :theta θ})))))

(defn index-duplicates [xs]
  (let [freqs (frequencies xs)]
    (second
     (reduce
      (fn [[counts acc] x]
        (let [k (get counts x 0)
              counts' (update counts x (fnil inc 0))
              x' (if (> (freqs x) 1)
                   (keyword (str (name x) "-" (inc k)))
                   (keyword (name x)))]
          [counts' (conj acc x')]))
      [{} []]
      xs))))

(defn op-symbols [As]
  (->> As
       (mapv op-symbol)
       index-duplicates))

(defn group-data
  "Given the Schoenflies symbol 'C2v, D2h, ect.', returns character table as a vector."
  [Schoenflies-symbol]
  (zipmap [:mulliken :chars :reps :dim]
          (wl/! (FiniteGroupData Schoenflies-symbol ["RepresentationNames" "CharacterTable" "SpaceRepresentation" "RepresentationDimensions"]))))

(def mulliken-split-re #"^([A-Z]+)(.*)$")

(defn split-mulliken
  "e.g. \"Ag\" -> [\"A\" \"g\"], \"D3g\" -> [\"D\" \"3g\"], \"B1u\" -> [\"B\" \"1u\"]"
  [label]
  (let [[_ sym1 sym2] (re-matches mulliken-split-re label)]
    (when-not sym1
      (throw (ex-info "Bad Mulliken label" {:label label})))
    [sym1 sym2]))

(defn mulliken->str
      "Wrapper for my-utils.collections/wl-subscript->simple-str:
       Converts (Subscript \"A\" \"u\") to \"Au\""
      [expr]
      (mc/wl-subscript->simple-str expr))

(defn get-mulliken-index
      ([schoen label]
       (let [[sym1 sym2] (split-mulliken label)]
         (get-mulliken-index schoen sym1 sym2)))
      ([schoen sym1 sym2]
       (let [mulliken (-> (group-data schoen) :mulliken)]
         (first
          (wl/!
           (FirstPosition
            mulliken
            (Subscript sym1 sym2)))))))

(defn get-grp-data
  "Access group-theoretic data for a point group specified by its
   Schoenflies symbol.

   Parameters:
  - sK : string
      Schoenflies symbol identifying the point group (e.g. \"C2v\", \"D3h\").

  - k : key
     Data block within the group data (e.g. :mulliken, :chars, :reps).
     
  - mK : string (optional)
     Mulliken symbol identifying the irreducible representation.
     
  - i : integer (optional)
     If provided, selects the `i`th element of the vector associated
     with `mK`.

   Behavior:
   A - (get-grp-data sK k)
     Returns the full vector of data specified with k.
   
   B - (get-grp-data sK k mK)
     Returns the full vector of data specified with k for Mulliken key `mK`.

   C - (get-grp-data sK k mK i)
     Returns the `i`th element of that vector.

  Notes:
  - `group-data` is evaluated once per call.
  - Arity dispatch is preserved via `apply`."

  ([sK k]                       ; <= A
   (get (group-data sK) k))

  ([sK k mK]                    ; <= B
   (let [hash (group-data sK)
         idx  (- (get-mulliken-index sK mK) 1)] ; Subtract 1 from index (Mathematica starts at 1; Clojure starts at 0)
     (nth (get hash k) idx)))

([sK k mK i]                  ; <= C
   (let [hash (group-data sK)
         idx  (- (get-mulliken-index sK mK) 1)]
     (nth (nth (get hash k) idx) i))))

(def ^:private crystallographic-point-group-signatures
  {"C1"  {:order 1,  :elements {[1 3] 1}}
   "Ci"  {:order 2,  :elements {[-1 -3] 1, [1 3] 1}}
   "C2"  {:order 2,  :elements {[1 -1] 1, [1 3] 1}}
   "Cs"  {:order 2,  :elements {[-1 1] 1, [1 3] 1}}
   "C2h" {:order 4,  :elements {[-1 -3] 1, [-1 1] 1, [1 -1] 1, [1 3] 1}}
   "D2"  {:order 4,  :elements {[1 -1] 3, [1 3] 1}}
   "C2v" {:order 4,  :elements {[-1 1] 2, [1 -1] 1, [1 3] 1}}
   "D2h" {:order 8,  :elements {[-1 -3] 1, [-1 1] 3, [1 -1] 3, [1 3] 1}}
   "C4"  {:order 4,  :elements {[1 -1] 1, [1 1] 2, [1 3] 1}}
   "S4"  {:order 4,  :elements {[-1 -1] 2, [1 -1] 1, [1 3] 1}}
   "C4h" {:order 8,  :elements {[-1 -3] 1, [-1 -1] 2, [-1 1] 1,
                                  [1 -1] 1, [1 1] 2, [1 3] 1}}
   "D4"  {:order 8,  :elements {[1 -1] 5, [1 1] 2, [1 3] 1}}
   "C4v" {:order 8,  :elements {[-1 1] 4, [1 -1] 1, [1 1] 2, [1 3] 1}}
   "D2d" {:order 8,  :elements {[-1 -1] 2, [-1 1] 2, [1 -1] 3, [1 3] 1}}
   "D4h" {:order 16, :elements {[-1 -3] 1, [-1 -1] 2, [-1 1] 5,
                                  [1 -1] 5, [1 1] 2, [1 3] 1}}
   "C3"  {:order 3,  :elements {[1 0] 2, [1 3] 1}}
   "S6"  {:order 6,  :elements {[-1 -3] 1, [-1 0] 2, [1 0] 2, [1 3] 1}}
   "D3"  {:order 6,  :elements {[1 -1] 3, [1 0] 2, [1 3] 1}}
   "C3v" {:order 6,  :elements {[-1 1] 3, [1 0] 2, [1 3] 1}}
   "D3d" {:order 12, :elements {[-1 -3] 1, [-1 0] 2, [-1 1] 3,
                                  [1 -1] 3, [1 0] 2, [1 3] 1}}
   "C6"  {:order 6,  :elements {[1 -1] 1, [1 0] 2, [1 2] 2, [1 3] 1}}
   "C3h" {:order 6,  :elements {[-1 -2] 2, [-1 1] 1, [1 0] 2, [1 3] 1}}
   "C6h" {:order 12, :elements {[-1 -3] 1, [-1 -2] 2, [-1 0] 2,
                                  [-1 1] 1, [1 -1] 1, [1 0] 2,
                                  [1 2] 2, [1 3] 1}}
   "D6"  {:order 12, :elements {[1 -1] 7, [1 0] 2, [1 2] 2, [1 3] 1}}
   "C6v" {:order 12, :elements {[-1 1] 6, [1 -1] 1, [1 0] 2,
                                  [1 2] 2, [1 3] 1}}
   "D3h" {:order 12, :elements {[-1 -2] 2, [-1 1] 4, [1 -1] 3,
                                  [1 0] 2, [1 3] 1}}
   "D6h" {:order 24, :elements {[-1 -3] 1, [-1 -2] 2, [-1 0] 2,
                                  [-1 1] 7, [1 -1] 7, [1 0] 2,
                                  [1 2] 2, [1 3] 1}}
   "T"   {:order 12, :elements {[1 -1] 3, [1 0] 8, [1 3] 1}}
   "Th"  {:order 24, :elements {[-1 -3] 1, [-1 0] 8, [-1 1] 3,
                                  [1 -1] 3, [1 0] 8, [1 3] 1}}
   "O"   {:order 24, :elements {[1 -1] 9, [1 0] 8, [1 1] 6, [1 3] 1}}
   "Td"  {:order 24, :elements {[-1 -1] 6, [-1 1] 6, [1 -1] 3,
                                  [1 0] 8, [1 3] 1}}
   "Oh"  {:order 48, :elements {[-1 -3] 1, [-1 -1] 6, [-1 0] 8,
                                  [-1 1] 9, [1 -1] 9, [1 0] 8,
                                  [1 1] 6, [1 3] 1}}})

(defn point-group-signature
  "Return an orientation-independent signature for a finite subgroup of O(3).

  The signature records the group order and the frequency of each
  [determinant trace] pair in the defining three-dimensional representation."
  [G]
  (let [matrices (vec G)]
    (when-not (seq matrices)
      (throw (ex-info "A point group must contain at least one matrix" {})))
    (when-not (every? matrix3? matrices)
      (throw (ex-info "Expected a collection of 3x3 matrices"
                      {:input G})))
    {:order (count matrices)
     :elements
     (frequencies
      (wl/!
       (Map
        (Function 'A
                  [(Round (Chop (Det 'A)))
                   (Round (Chop (Tr 'A)))])
        matrices)))}))

(defn identify-point-group
  "Identify a finite 3D crystallographic point group from its O(3) matrices.

  The input may have any overall spatial orientation. Returns its Schoenflies
  symbol as a string. Throws when the group order is not crystallographic,
  when no catalog entry matches, or when the invariant signature is
  ambiguous."
  [G]
  (let [signature (point-group-signature G)
        matches   (->> crystallographic-point-group-signatures
                       (keep (fn [[schoenflies reference-signature]]
                               (when (= signature reference-signature)
                                 schoenflies)))
                       vec)]
    (case (count matches)
      0 (throw (ex-info "No crystallographic point group matched"
                        {:signature signature}))
      1 (first matches)
      (throw (ex-info
              "Point-group signature is not unique"
              {:signature signature
               :candidates matches})))))

(defn- character-value=
  [x y]
  (wz? (Subtract x y)))

(defn- c4h-character-label
  [chi-e chi-r chi-i]
  (when-not (character-value= chi-e 1)
    (throw (ex-info "C4h complex irreps must be one-dimensional."
                    {:identity-character chi-e})))
  (let [parity (cond
                 (character-value= chi-i 1) "g"
                 (character-value= chi-i -1) "u"
                 :else
                 (throw (ex-info "Invalid C4h inversion character."
                                 {:inversion-character chi-i})))
        [letter branch]
        (cond
          (character-value= chi-r 1) ["A" nil]
          (character-value= chi-r -1) ["B" nil]
          (character-value= chi-r (Complex 0 1)) ["E" "+i"]
          (character-value= chi-r (Complex 0 -1)) ["E" "-i"]
          :else
          (throw (ex-info "Invalid C4h principal-rotation character."
                          {:rotation-character chi-r})))
        family (str letter parity)]
    {:label (str family (when branch (str "(" branch ")")))
     :family family}))

(defn assign-mulliken-labels
  "Add Mulliken display metadata to an rr/build-character-table result.

   Currently supports C4h only. Options:
     :schoenflies         supplied symbol, or identified from :G-elements
     :principal-rotation  operation key in :G-order (default :C4-1)

   Returns the original table with:
     :mulliken-labels    {irrep-key display-label}
     :mulliken-families  {irrep-key conventional-family}
     :mulliken-order    display labels in :irrep-keys order
     :mulliken-convention  group and generator metadata.

   Eg(+/-i) and Eu(+/-i) label separate complex one-dimensional irreps.
   Existing irrep keys and character/projector data are preserved."
  ([ct] (assign-mulliken-labels ct {}))
  ([ct {:keys [schoenflies principal-rotation]
        :or {principal-rotation :C4-1}}]
   (let [group (or schoenflies (identify-point-group (:G-elements ct)))
         order (:G-order ct)
         irrep-keys (:irrep-keys ct)
         characters (:character-table ct)]
     (when-not (= group "C4h")
       (throw (ex-info "Mulliken labeling is currently implemented for C4h only."
                       {:schoenflies group})))
     (when-not (and (= 8 (count order)) (= 8 (count irrep-keys))
                    (= 8 (count (set irrep-keys))))
       (throw (ex-info "Expected the eight distinct complex irreps of C4h."
                       {:operation-order order :irrep-keys irrep-keys})))
     (let [indices (zipmap order (range))
           required [:E principal-rotation :i]]
       (when-not (every? #(contains? indices %) required)
         (throw (ex-info "Required operations are absent from the character table."
                         {:required required :operation-order order})))
       (let [entries
             (mapv
              (fn [key]
                (let [row (get characters key)]
                  (when-not (= (count order) (count row))
                    (throw (ex-info "Character row is missing or has the wrong length."
                                    {:irrep-key key :row row})))
                  [key (apply c4h-character-label
                              (map #(nth row (get indices %)) required))]))
              irrep-keys)
             labels (into {} (map (fn [[key data]] [key (:label data)]) entries))]
         (when-not (= 8 (count (set (vals labels))))
           (throw (ex-info "Character signatures do not give eight distinct C4h labels."
                           {:labels labels})))
         (assoc ct
                :mulliken-labels labels
                :mulliken-families
                (into {} (map (fn [[key data]] [key (:family data)]) entries))
                :mulliken-order (mapv labels irrep-keys)
                :mulliken-convention
                {:schoenflies group
                 :principal-rotation principal-rotation
                 :complex-branches "Sign of the imaginary character on the chosen generator"}))))))
