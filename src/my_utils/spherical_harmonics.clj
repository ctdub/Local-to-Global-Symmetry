(ns my-utils.spherical-harmonics
(:require
 [my-utils.collections :as mc :refer [!!=]]
 [my-utils.group-theory :as grp]
 [wolframite.api.v1 :as wl]
 [wolframite.wolfram       :as w :refer :all
                           :exclude [* + - -> / < <= = == > >= fn
	                               Byte Character Integer Number Short String Thread]]))

(mc/ensure-wolfram!)

(defn R [n l r]
  {:pre [(pos-int? n)
         (integer? l)
         (not (neg? l))]}
      (let [rho (!!= (2 * r) / n)]
        (!!=
         (Sqrt ((2 / n) ** 3
                * (Factorial (n - l - 1))
                / (2 * n * (Factorial (n + l)))))
         * (E ** (- rho / 2))
         * (rho ** l)
         * (LaguerreL (n - l - 1) (2 * l + 1) rho))))

(defn psi
  [n l m r theta phi]
  (wl/!
   (FullSimplify
    (!!= (R n l r) * (SphericalHarmonicY l m theta phi))
    [(GreaterEqual r 0)
     (Element theta Reals)
     (Element phi Reals)])))

(defn compile-wave-function [expr]
  (let [rho   (!!= 'x ** 2 + 'y ** 2)
        r-pos (Sqrt (!!= rho + 'z ** 2))
        r-axis (Abs 'z)

        expr-pos
        (wl/! (ReplaceAll expr
               {'r     r-pos
                'theta (ArcCos (!!= 'z / r-pos))
                'phi   (ArcTan 'x 'y)}))

        expr-axis
        (wl/! (ReplaceAll expr
               {'r     r-axis
                'theta (!!= Pi / 2 * (Sign 'z))
                'phi   0}))]

     (wl/! (Compile [['x (Blank Real)] ['y (Blank Real)] ['z (Blank Real)]]
               (If (Greater rho 0)
                   expr-pos
                   expr-axis)
               (Rule CompilationTarget "C")))))

(defn site-nlm-basis
  [n-sites lmax radial-ns]


  (vec
   (for [l (range (inc lmax))
         site (range n-sites)
         n (radial-ns l)
         m (range (- l) (inc l))]
     {:site site
      :n n
      :l l
      :m m})))

(defn minimal-radial-ns [l]
  [(inc l)])

(defn site-coords [{:keys [frame]}]
  (let [h-id  (grp/pi1 grp/E-group (grp/gid grp/E-group))
        g-inv (grp/pinv grp/E-gen frame)
        g-act (grp/gdot grp/E-group g-inv [h-id ['x 'y 'z]])]
    (grp/pi2 grp/E-group g-act)))

(defn site-psi
  [site-data {:keys [site n l m]}]
  (let [[xp yp zp] (site-coords (site-data site))
        rho        (!!= xp ** 2 + yp ** 2)
        r-pos      (Sqrt (!!= rho + zp ** 2))
        r-axis     (Abs zp)

        expr       (psi n l m 'r 'theta 'phi)

        expr-pos
        (wl/! (ReplaceAll expr
                          {'r     r-pos
                           'theta (ArcCos (!!= zp / r-pos))
                           'phi   (ArcTan xp yp)}))

        expr-axis
        (wl/! (ReplaceAll expr
                          {'r     r-axis
                           'theta (!!= Pi / 2 * (Sign zp))
                           'phi   0}))]
    (If (Greater rho 0)
        expr-pos
        expr-axis)))

(defn constuct-linear-combo
  [site-data coeffs basis]
  (apply Plus
         (map (fn [c b]
                (!!= c * (site-psi site-data b)))
              coeffs
              basis)))

(defn compile-cartesian-wavefunction [expr]
  (wl/!
   (Compile [['x (Blank Real)]
             ['y (Blank Real)]
             ['z (Blank Real)]]
     expr
     (Rule CompilationTarget "C"))))

