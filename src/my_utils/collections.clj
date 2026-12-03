(ns my-utils.collections
  (:require
   [clojure.string :as str]
   [wolframite.api.v1        :as wl]
   [clojure.java.shell :as shell]
   [wolframite.wolfram       :as w :refer :all
    :exclude [* + - -> / < <= = == > >= fn
		Byte Character Integer Number Short String Thread]]
   [my-utils.wolfram-infix :as wi]))

(defmacro defdeprecated
  "Attatches a depreciation warning to function and passes arguments to replacement"
  [name replacement args & body]
  `(defn ~name ~args
     (binding [*out* *err*]
       (println (str "WARNING: " '~name " is deprecated. Use " '~replacement " instead.")))
     ~@body))

(defmacro ->apply
  "Applies f to x (treated as argument sequence), then threads the result through forms using -> (inserts as first argument)."
  [x f & forms]
  `(-> (apply ~f ~x) ~@forms))

(defmacro ->>apply
"Applies f to x (treated as argument sequence), then threads the result through forms using ->> (inserts as last argument)."
  [x f & forms]
`(->> (apply ~f ~x) ~@forms))

(defn shape
  "Returns the dimensions of vector v,
  if v is not a vector return optional argument else"
  [v & else]
  (if (vector? v)
  (cons (count v) (shape (first v)))
  else))

(defn same-shape?
  "checks if vectors a and b have the same shape"
  [a b]
  (= (shape a) (shape b)))

(defn getv
  "Lookup a value in a map whose values are vectors.

   Parameters:
- hash : map
   Map whose values are vectors.
- k : key
   Key used to index into `hash`.
- i : integer (optional)
   Index into the vector at `hash[K]`.

   Arity:
   A - (getv hash k)
   Returns the full vector associated with key `k`.

   B - (getv hash k i)
   Returns the element at index `i` of the vector associated with key `k`."

  ([hash k]                     ; <= A
   (get hash k))
  ([hash k i]                   ; <= B
   (nth (get hash k) i)))

(defn nested-vector? [x]
  (and (vector? x)
       (vector? (first x))))

(defn grid-apply
  "Evaluates `f` over the Cartesian power of `args`.

`grid-apply` constructs an `n`-dimensional tensor by applying `f`
   to every tuple in `args^n`, where `n` is the arity supplied.

   Arguments:
   f      - Function of arity `arity`.
   arity  - Number of argument positions of `f`.
   args   - Collection whose elements are supplied independently to
   each argument position.

   Returns:
   A nested vector of depth `arity`, with each axis indexed by `args`.
   The shape of the result is

      [(count args) ... (count args)]

   with `arity` dimensions.

   This is useful for constructing tensors whose entries are defined by
   a multivariate function evaluated over the Cartesian product of a
   single index set."
      [f arity args]
  (letfn [(step [k acc]
            (if (zero? k)
              (apply f acc)
              (mapv (fn [x]
                      (step (dec k) (conj acc x)))
                    args)))]
    (step arity [])))

(defn unmap-record
  [rec-sym]
  (let [rec-sym       (if (symbol? rec-sym) rec-sym (symbol rec-sym))
        ->rec-sym      (symbol (str "->" rec-sym))
        map->rec-sym  (symbol (str "map->" rec-sym))]
  (ns-unmap *ns* rec-sym)
  (ns-unmap *ns* ->rec-sym)
  (ns-unmap *ns* map->rec-sym)))

(defn reduce-two-kv
    [step init coll1 coll2]
    (reduce-kv
     (fn [acc k1 v1]                       ;; outer walker
       (reduce-kv
        (fn [acc' k2 v2]                 ;; inner walker
          (step acc' k1 v1 k2 v2))
        acc
        coll2))
     init
     coll1))

(defmacro export-var
  [target-ns sym]
  `(intern '~target-ns '~sym (var ~sym)))

(defn index-key
  "For a collection xs index all instances of a key k."
  [k xs]      
  (let [cnt (atom 0)]
    (map (fn [x]
            (if (= x k)
              (keyword (str (name k) (swap! cnt inc)))
              x))
          xs)))

(defn swap [[a b]]
  [b a])

(defn deep-values [k m]
  (->> (tree-seq coll? seq m)
       (filter map?)
       (keep #(get % k))))

(defn filter-split
  "Split a collection into two accumulators based on a predicate.

   Arity 2:
  (filter-split pred coll)
  => [ts fs]
   Collects elements of coll into two vectors:
   ts for elements where (pred x) is true,
   fs for elements where (pred x) is false.

   Arity 4:
  (filter-split pred coll f1 f2)
  => [ts fs]
   As above, but applies f1 to true-branch elements and f2 to
   false-branch elements before collecting into vectors.

   Arity 6:
  (filter-split pred coll f1 f2 t-init f-init)
  => [ts fs]
   As above, but collects into user-provided initial accumulators
   t-init and f-init using conj.

   Arity 8:
  (filter-split pred coll f1 f2 t-init f-init t-step f-step)
  => [ts fs]
   Fully general form. True-branch values (f1 x) are accumulated into
   t-init via t-step. False-branch values (f2 x) are accumulated into
   f-init via f-step.

   Args:
   pred   — predicate function of one argument
   coll   — input collection
   f1     — transform applied to elements satisfying pred
   f2     — transform applied to elements failing pred
   t-init — initial accumulator for true branch
   f-init — initial accumulator for false branch
   t-step — accumulator step for true branch: (t-step acc value)
   f-step — accumulator step for false branch: (f-step acc value)

   Returns:
   A vector [ts fs] of the final true- and false-branch accumulators."
  ([pred coll]
   (filter-split pred identity identity [] [] conj conj coll))
  ([pred f1 f2 coll]
   (filter-split pred f1 f2 [] [] conj conj coll))
  ([pred f1 f2 t-init f-init coll]
   (filter-split pred f1 f2 [] [] conj conj coll))
  ([pred f1 f2 t-init f-init t-step f-step coll]
   (reduce (fn [[ts fs] x]
             (if (pred x)
               [(t-step ts (f1 x)) fs]
               [ts (f-step fs (f2 x))]))
           [t-init f-init]
           coll)))

(defn cycle-list
  "Return a periodic indexing function for a finite collection.

  Given a collection `xs`, returns a function that maps an integer `n` to

      xs[n mod (count xs)].

  Thus the collection is treated as repeating indefinitely, with indices
  wrapping around cyclically.

  Parameters
  ----------
  xs
      A finite indexed collection.

  Returns
  -------
  A function of one integer argument.

  Examples:
      (def f (cycle-list [:a :b :c]))

      (f 0)  ;; => :a
      (f 1)  ;; => :b
      (f 2)  ;; => :c
      (f 3)  ;; => :a
      (f 7)  ;; => :b

  The function uses `mod`, so negative indices also wrap according to
  Clojure's modular arithmetic."
  [xs]
  (fn [n]
    (nth xs (mod n (count xs)))))

(defonce ^:private wolfram-started? (atom false))

(defn ensure-wolfram!
  []
  (when-not @wolfram-started?
    (wl/start!)
    (reset! wolfram-started? true)))

(defmacro eval->
  "Extends the threading macro to automatically pass the result to wolframite eval."
  [& xs]
  `(-> ~@xs wl/!))

(defmacro eval->>
  "Extends the thread-last macro to automatically pass the result to wolframite eval."
  [& xs]
  `(->> ~@xs wl/!))

(defmacro eval-first->>
  "Evaluate the first form with wl/!, then thread-last through the rest."
  [x & forms]
  `(->> (wl/! ~x) ~@forms))

(defn texify [x]
  (if-not (string? x)
    (wl/! (ToString (TeXForm x))) x))  ;; WL: TeXForm[...] -> string

(defn OTex->
  "*Legacy, use Tex-> or Texln-> instead*
   Print a single equation with many parts (strings + WL exprs) each seperated by a newlie"
  [& xs]
  (let [body (str/join " " (map texify xs))]
    (println (str "\\begin{equation*}\n" body "\n\\end{equation*}"))))

(defn Texln->
      "Print a single equation with many parts (strings + WL exprs) each seperated by a newlie"
      [& xs]
      (let [body (str/join " " (map texify xs))]
        (println (str "\\begin{equation*}\n" body "\n\\end{equation*}"))))

(defdeprecated OTex-> Texln-> [& xs])

(def winfix wi/winfix)

(defmacro != [& expr]
  `(wl/! ~(winfix expr)))

(defmacro !!= [& expr]
  (winfix expr))

(defmacro MaTeX [& args]
  `(Apply (ToExpression "MaTeX") [~@args]))

(defn wl-subscript->simple-str
    "converts (Subscript \"A\" \"u\") to \"Au\""
    [expr]
    (if (and (seq? expr) (= 'Subscript (first expr)))
        (apply str (rest expr))
      expr))

(defn- cart->sphere-converter
  [[x y z]]
      (let [rho (!!= x ** 2 + y ** 2)
            r   (Sqrt (!!= rho + z ** 2))]
        (If (w/== r 0)
            [0 0 0]
            [r
             (ArcCos (!!= z / r))
             (If (w/== rho 0)
                 0
                 (ArcTan x y))])))

(defn cartesian->spherical
      "# Cartesian → spherical coordinates

Convert Cartesian coordinates to spherical coordinates.

## Arguments

- `coords` — Cartesian point

    [x y z]

- `evaluate?` — if `true`, evaluate the Wolfram expression; if `false`,
  return the symbolic Wolfram expression without evaluation.

## Returns

Returns

    [r θ ϕ]

where

- `r = √(x² + y² + z²)`
- `θ = arccos(z/r)`
- `ϕ = atan2(y, x)`

## Conventions

Uses the physics convention

- `θ ∈ [0, π]`
- `ϕ ∈ (-π, π]`

making the result suitable for `SphericalHarmonicY`.

## Singularities

The implementation handles coordinate singularities as follows.

- If `r = 0`, the origin is mapped to `[0 0 0]`.
- If `x = y = 0`, the azimuthal angle is taken to be `ϕ = 0`, since it is
  undefined on the z-axi.s"
      ([coords]
       cartesian->spherical coords true) 
      ([coords evaluate?]
       (if evaluate?
           (wl/! (cart->sphere-converter coords))
         (cart->sphere-converter coords))))

(defn spherical->cartesian
  "# Spherical → Cartesian coordinates

Convert spherical coordinates to Cartesian coordinates using Mathematica's
`FromSphericalCoordinates`.

This function is a thin wrapper around `FromSphericalCoordinates`; refer to the
Mathematica documentation for the precise coordinate conventions and behavior.

## Arguments

- `coords` — A vector of spherical coordinates

      [r θ ϕ]

- `evaluate?` — If `true`, evaluate the Wolfram expression using the Wolfram
  Engine. If `false`, return the unevaluated symbolic
  `FromSphericalCoordinates` expression.

## Returns

Returns a Cartesian point

    [x y z]

corresponding to the supplied spherical coordinates.

## Notes

Unlike the inverse transformation (`cartesian->spherical`), this mapping has no
coordinate singularities: every spherical coordinate uniquely determines a
Cartesian point."
  [coords evaluate?]
  (if evaluate?
   (wl/! (FromSphericalCoordinates coords))
    (FromSphericalCoordinates coords)))

(defn open-file [file]
  (let [os (clojure.string/lower-case
            (System/getProperty "os.name"))]
    (cond
      (.contains os "mac")
      (shell/sh "open" file)

      (.contains os "linux")
      (shell/sh "xdg-open" file)

      (.contains os "windows")
      (shell/sh "cmd" "/c" "start" "" file)

      :else
      (println "Don't know how to open file on this OS:" os))))

(defn export-image
  ([filename expr]
   (export-image "figures" filename expr true))
  ([dir filename expr open?]
   (let [file (str dir "/" filename)]
     (.mkdirs (java.io.File. dir))
     (wl/! (Export file expr))
     (println (str "[[file:" file "]]"))
     (when open?
       (open-file file))
     file)))

(defn eigensystem
  "*Legacy, use eigen-system instead*
   Return eigenvalues and eigenvectors in a map with string keys."
  ([matrix]
   (eigensystem matrix true))
  ([matrix evaluate?]
   (let [expr (w/AssociationThread
               ["values" "vectors"]
               (w/Eigensystem matrix))]
     (if evaluate?
       (do
         (ensure-wolfram!)
         (wl/! expr))
       expr))))

(defn eigen-system
  "# Eigen-system solver

Compute eigenvalues and corresponding right eigenvectors using Wolfram's
`Eigensystem`, through Wolframite. Package the result as a Wolfram
`Association` using `AssociationThread`, which Wolframite converts to a
Clojure map when evaluated. `eigen-system` then converts its keys to
keywords using `update-keys` (requires Clojure 1.11 or later). Eigenvectors
are explicitly normalized with `Normalize`, then transposed from Wolfram's
rows into columns using ordinary `Transpose`.

## Arguments

- `matrix` — A square matrix as nested Clojure vectors, or a symbolic Wolfram
  expression representing a matrix. Supply `[A B]` for the generalized
  problem `A v = λ B v`.
- `evaluate?` — Defaults to `true`. If `true`, evaluate using the Wolfram
  Engine; if `false`, return the unevaluated
  Wolfram expression computing `Eigensystem` and constructing an association
  with normalized eigenvectors as columns. Evaluating this
  expression later with `wl/!` produces string keys; use
  `(update-keys (wl/! expr) keyword)` to obtain the same keyword-keyed map.

## Returns

When evaluated successfully, returns

    {:values [λ₀ λ₁ ...]
     :vectors [[v₀₀ v₁₀ ...] [v₀₁ v₁₁ ...] ...]}

Access entries with `(:values result)` and `(:vectors result)`, or use
`{:keys [values vectors]}` destructuring.

Column `i` of the vector matrix corresponds to entry `i` of the values vector.
For an ordinary problem, it satisfies `matrix vᵢ = λᵢ vᵢ`; for a generalized
problem, it satisfies `A vᵢ = λᵢ B vᵢ`.

Writing `U = (:vectors result)`, the ordinary problem satisfies
`A U = U DiagonalMatrix[values]`. For Hermitian `A` and orthonormal
columns, this gives the physics convention `U† A U = DiagonalMatrix[values]`.
The wrapper uses Euclidean normalization (including complex conjugation in
the norm), then transposes without conjugating. Normalization does not
orthogonalize a degenerate eigenspace, so unitarity still requires mutually
orthogonal columns. Generalized eigenvectors are not normalized in the B metric.

## Notes

- The original string-keyed `eigensystem` implementation is retained in
  the source as legacy. The later `defdeprecated` declaration replaces its
  Var with a wrapper forwarding to `eigen-system` and printing a warning
  to standard error. Calls therefore return keyword keys and column eigenvectors.

- Exact and symbolic inputs retain Wolfram's exact or symbolic behavior.
  Use approximate entries or `(w/N matrix)` for numerical computation.
- The wrapper preserves Wolfram's ordering; it does not sort eigenvalues
  into ascending order.
- Every nonzero eigenvector is explicitly normalized to unit Euclidean
  norm, for exact and approximate inputs. `Normalize` leaves zero vectors
  unchanged. A defective matrix may return these for missing independent
  eigenvectors, so the result need not form a basis.
- Evaluation starts the Wolfram kernel through `ensure-wolfram!`.
  Unevaluated expression construction does not start the kernel.

See [Wolfram Eigensystem documentation](https://reference.wolfram.com/language/ref/Eigensystem.html)
and [AssociationThread documentation](https://reference.wolfram.com/language/ref/AssociationThread.html),
plus [Normalize documentation](https://reference.wolfram.com/language/ref/Normalize.html)."
  ([matrix]
   (eigen-system matrix true))
  ([matrix evaluate?]
   (let [expr (w/Apply
               (w/Function
                ['values 'vectors]
                (w/AssociationThread
                 ["values" "vectors"]
                 ['values (w/Transpose (w/Map w/Normalize 'vectors))]))
               (w/Eigensystem matrix))]
     (if evaluate?
       (do
         (ensure-wolfram!)
         (update-keys (wl/! expr) keyword))
       expr))))

(defdeprecated eigensystem eigen-system [& args]
  (apply eigen-system args))
