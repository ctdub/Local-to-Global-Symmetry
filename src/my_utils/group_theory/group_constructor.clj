(ns my-utils.group-theory.group-constructor
  (:require
   [my-utils.collections :as mc]
   [wolframite.api.v1 :as wl]
   [wolframite.wolfram       :as w :refer :all
    :exclude [* + - -> / < <= = == > >= fn
	      Byte Character Integer Number Short String Thread]]))

(defprotocol GroupLike
  (gid [G])
  (gdot [G a b])
  (ginv [G a]))

(defprotocol ElemGen
  (gen-elem [G params] "params -> element representation"))

(defprotocol ParamGroupLike
  (pdot [G p2 p1] "params × params -> params/element (choose)")
  (pinv [G p]     "params -> params/element"))

(deftype FnGroup [id mul2 inv]
  GroupLike
  (gid  [_] id)
  (gdot [_ a b] (mul2 a b))
  (ginv [_ a]   (inv a)))

(deftype GeneratedGroup
  [^FnGroup G
   ^clojure.lang.IFn genf]        ; params -> element
  ElemGen
  (gen-elem [_ params] (genf params))

  GroupLike
  (gid  [_] (gid G))
  (gdot [_ a b] (gdot G a b))
  (ginv [_ a]   (ginv G a))

  ParamGroupLike
  (pdot [this p2 p1]
    (gdot G (gen-elem this p2) (gen-elem this p1)))
  (pinv [this p]
    (ginv G (gen-elem this p))))

(mc/ensure-wolfram!)

(defn SO3-dot [R2 R1]
      (wl/! (Dot R2 R1)))

(defn SO3-inv [R]
  (wl/! (PseudoInverse R)))

(def SO3-id (wl/! (EulerMatrix [0 0 0])))

(def SO3 (->FnGroup SO3-id SO3-dot SO3-inv))

(defn angles-&-det->O3
  "3×3 (vector) representation of O(3).

   Call with:
   angles                     => det defaults to +1
  [angles det]               => det = ±1"
  [x]

  (if (mc/nested-vector? x)

    (let [[angles det] x]
      (assert (or (= det 1) (= det -1)) "det must be +1 or -1")
      (wl/! (Chop (Times (EulerMatrix angles) det))))

    (let [angles x]
      (wl/! (Chop (EulerMatrix angles))))))

(def O3-gen
  (->GeneratedGroup
   SO3
   angles-&-det->O3))

(defn R3-add [& args]
   (wl/! (apply Plus args)))

(defn R3-inv [r]
   (wl/! (Minus r)))

(def R3 (->FnGroup [0 0 0] R3-add R3-inv))
