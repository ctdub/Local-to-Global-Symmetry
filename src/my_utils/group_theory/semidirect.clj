(ns my-utils.group-theory.semidirect
  (:require
   [my-utils.group-theory.group-constructor :as gc]
   [wolframite.api.v1 :as wl]
   [wolframite.wolfram       :as w :refer :all
    :exclude [* + - -> / < <= = == > >= fn
	      Byte Character Integer Number Short String Thread]])
  (:import [my_utils.group_theory.group_constructor GroupLike]))

(defprotocol SemidirectLike
  (pi1 [G x])
  (pi2 [G x])
  (base-group [G])
  (normal-group [G])
  (action-map [G]))

(deftype Semidirect [^GroupLike H ^GroupLike N act]
  gc/GroupLike
  (gid [_] [(gc/gid H) (gc/gid N)])

  (gdot [_ [h2 n2] [h1 n1]]
    [(gc/gdot H h2 h1)
     (gc/gdot N (act h2 n1) n2)])

  (ginv [_ [h n]]
    (let [h- (gc/ginv H h)
          n- (gc/ginv N n)]
      [h- (act h- n-)]))

  SemidirectLike
  (pi1 [_ [h n]] h)
  (pi2 [_ [h n]] n)
  (base-group [_] H)
  (normal-group [_] N)
  (action-map [_] act))

(defn sd-mul
  "Variadic multiply with >= 2 args."
  [SD g1 g2 & more]
  (reduce #(gc/gdot SD %1 %2) (gc/gdot SD g1 g2) more))

(defn SO3->Aut-R3 [R r] (wl/! (Dot R r)))

(def E-group (->Semidirect gc/SO3 gc/R3 SO3->Aut-R3))

(pi1 E-group ['a 'b])

(defn angles-&-det-&-point->E
  [[[angles det] r]]
  [(gc/angles-&-det->O3 [angles det]) r])

(def E-gen
     (gc/->GeneratedGroup
      E-group
      angles-&-det-&-point->E))
