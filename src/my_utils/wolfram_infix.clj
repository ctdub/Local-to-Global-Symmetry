(ns my-utils.wolfram-infix)

(def ^:private wl-op?
  '#{+ - * / . ** ==})

(def ^:private wl-prec
  '{== 0
    +  1
    -  1
    *  2
    /  2
    .  3
    ** 4})

(def ^:private wl-head
  '{+  Plus
    -  Subtract
    *  Times
    /  Divide
    .  Dot
    ** Power
    == Equal})

(defn- infix-form? [x]
  (and (seq? x)
       (some wl-op? x)))

(declare parse-infix)

(defn- transform-calls [x]
  (cond
    (infix-form? x) (parse-infix x)
    (seq? x)        (apply list (map transform-calls x))
    (vector? x)     (mapv transform-calls x)
    :else           x))

(defn- parse-infix [expr]
  (letfn [(primary [tokens]
            (let [x (first tokens)]
              (cond
                (= x '-)
                (let [[rhs more] (primary (rest tokens))]
                  [(list 'Times -1 rhs) more])

                (infix-form? x)
                [(parse-infix x) (rest tokens)]

                (seq? x)
                [(transform-calls x) (rest tokens)]

                :else
                [x (rest tokens)])))

          (parse* [tokens min-prec]
            (loop [[lhs tokens] (primary tokens)]
              (let [op (first tokens)]
                (if (and (wl-op? op)
                         (>= (wl-prec op) min-prec))
                  (let [prec (wl-prec op)
                        next-min (if (= op '**)
                                   prec        ; right associative
                                   (inc prec))
                        [rhs more] (parse* (rest tokens) next-min)
                        head (wl-head op)]
                    (recur [(list head lhs rhs) more]))
                  [lhs tokens]))))]
    (let [[ast more] (parse* expr 0)]
      (when (seq more)
        (throw (ex-info "Could not parse full infix expression"
                        {:expr expr :remaining more})))
      ast)))
  
(defn winfix [expr]
      (parse-infix expr))
