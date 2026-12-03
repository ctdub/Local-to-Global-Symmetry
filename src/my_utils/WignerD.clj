(ns my-utils.WignerD
  (:require
    [my-utils.group-data :as gd]
    [wolframite.api.v1 :as wl]
    [wolframite.wolfram       :as w :refer :all
      :exclude [* + - -> / < <= = == > >= fn
  		Byte Character Integer Number Short String Thread]]))

(defn wigner-d-matrices
  "Return a function, acting on Euler angles, that constructs the corresponding Wigner D-matrix for the provided angular momentum j.

   Args:
   j - integer or half-integer angular momentum label.

   Returns:
   A nested vector/list representing a (2j+1)×(2j+1) matrix with rows corresponding to m1 from −j..j, and columns to m2 from −j..j."
  [j]
  (fn [[a b c]]
    (wl/! (Table 
           (WignerD [j, 'm1, 'm2], a, b, c)
           ['m1, (- j), j]
           ['m2, (- j), j]))))

(defn angles-&-det->WigD
  "Generate the Wigner D-matrix Pin(3) representation for the given Euler angles and determinant value.

  Args:
   j  — total angular momentum (integer or half-integer).
   angles — Euler angles
   det — matrix representation determinant, either +1 or -1"
  [j angles det]
  (wl/! (Chop (Times
               ((wigner-d-matrices j) angles) (Power det j)))))

(defn Wig-rep
  "Generate the Wigner D-matrix representation of a finite point group.
   
   Args:
   j  — total angular momentum (integer or half-integer).
   sK — Schoenflies symbol.

   Returns:
   A vector of (2j+1)×(2j+1) Wigner D-matrices for each group element"
  [j sK]
  (let [A-list (gd/o3->angles-&-det (gd/get-grp-data sK :reps))]
    (mapv
     #(apply (partial angles-&-det->WigD j) %) A-list)))
