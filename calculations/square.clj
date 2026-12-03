(ns square
  (:require [clojure.java.io :as io]
            [clojure.string :as str]
            [my-utils.site-dynamics :as dynamics]
            [my-utils.local-irrep-state :as selection]
            [my-utils.symmetry-decomposition :as decomposition]
            [my-utils.python-plot :as plot]
            [wolframite.api.v1 :as wl]
            [wolframite.wolfram :as w])
  (:import [java.util SplittableRandom]))

(def parameters
  {:lmax 2
   :seed 1728
   :site-displacement 30
   :local-group "C2v"
   :hamiltonian {:diag-min 0.5 :diag-max 2.0
                 :coupling-min 0.5 :coupling-max 1.0}
   :initial-site 0 :final-site 1
   :initial-irrep "Bg"
   :initial-coefficients [[-1.5 0] [1 0]]
   :local-labels ["Ag" "Au" "Bg" "Bu"]
   :t0 0 :tf 12 :steps 200})

(defn calculate
  "Run the square example from the site-basis Hamiltonian Org node.
   Site indices are zero-based. Time evolution uses hbar=1."
  ([] (calculate parameters))
  ([p]
   (let [generator [(wl/! (w/RotationMatrix (w/Divide w/Pi 2) [0 1 0]))
                    [0 0 (:site-displacement p)]]
         system (dynamics/build-system-data
                 (dynamics/generate-local-data generator [0 1 2 3]
                                               [(:local-group p)] [:a])
                 (:lmax p))
         seed-H (wl/! (dynamics/build-generic-H
                       (:basis system) (SplittableRandom. (:seed p))
                       (:hamiltonian p)))
         H (dynamics/build-H-sym seed-H (:basis system) (:V-data system))
         initial (selection/selected-state
                  (selection/local-irrep-basis system (:initial-site p)
                                              (:initial-irrep p))
                  (:initial-coefficients p))
         channels (dynamics/local-channel-overview
                   (assoc system :Hamiltonian H
                          :initial {:site-index (:initial-site p)
                                    :irreps (:local-labels p)}
                          :final {:site-index (:final-site p)
                                  :irreps (:local-labels p)}))
         populations (dynamics/monitored-site-proj
                      H (:final-site p)
                      (merge system (select-keys p [:t0 :tf :steps])
                             {:initial-state (:state initial)}))
         n (count (:basis system))
         mean-energy (wl/! (w/Divide (w/Tr H) n))
         energy-scale (wl/! (w/Chop (w/Sqrt
                                     (w/Divide
                                      (w/Tr (w/MatrixPower
                                             (w/Subtract H (w/Times mean-energy
                                                                      (w/IdentityMatrix n)))
                                             2)) n))))]
     {:parameters p :system system :seed-hamiltonian seed-H :hamiltonian H
      :initial-state initial :channels channels :populations populations
      :energy-scale energy-scale})))

(defn- csv-cell [value]
  (let [s (str value)]
    (if (re-find #"[,\"\r\n]" s)
      (str "\"" (str/replace s "\"" "\"\"") "\"") s)))

(defn- write-csv! [file rows]
  (io/make-parents file)
  (with-open [writer (io/writer file)]
    (doseq [row rows]
      (.write writer (str (str/join "," (map csv-cell row)) "\n")))))

(defn export-data!
  "Write results using the full site-nlm basis ordering and explicit labels."
  [{:keys [parameters system seed-hamiltonian hamiltonian initial-state
           channels populations energy-scale]} directory]
  (let [file #(io/file directory %)
        labels (:local-labels parameters)]
    (io/make-parents (file "parameters.edn"))
    (spit (file "parameters.edn") (str (pr-str (assoc parameters :energy-scale energy-scale)) "\n"))
    (spit (file "basis.edn") (str (pr-str (:basis system)) "\n"))
    (spit (file "sites.edn") (str (pr-str (:V-data system)) "\n"))
    (spit (file "global-sectors.edn")
          (str (pr-str (decomposition/mulliken-labeled-sectors system)) "\n"))
    (doseq [[prefix matrix] [["hamiltonian" hamiltonian]
                              ["seed-hamiltonian" seed-hamiltonian]]
            [suffix part] [["real" w/Re] ["imag" w/Im]]]
      (write-csv! (file (str prefix "-" suffix ".csv"))
                  (wl/! (w/N (part matrix)))))
    (write-csv! (file "initial-state.csv")
                (cons ["basis-index" "real" "imag"]
                      (map-indexed (fn [i [re im]] [i re im]) (:state initial-state))))
    (write-csv! (file "local-channel-norms.csv")
                (cons (into ["final-sector/initial-sector"] labels)
                      (map (fn [label row] (into [label] row))
                           labels (wl/! (w/N (:block-norms channels))))))
    (write-csv! (file "populations.csv")
                (cons (into ["time" "scaled-time"] labels)
                      (map-indexed
                       (fn [i t]
                         (into [t (* (double energy-scale) t)]
                               (map #(nth (get-in populations [:populations %]) i) labels)))
                       (:times populations))))))

(defn export-plots!
  [{:keys [system hamiltonian channels populations energy-scale parameters]} directory]
  (let [file #(str (io/file directory %))
        common {:open? false}]
    (io/make-parents (file "square-hamiltonian.png"))
    (dynamics/export-H-components-python!
     hamiltonian (assoc common :filename (file "square-hamiltonian.png")))
    (dynamics/export-local-channel-overview-python!
     channels (assoc common :filename (file "square-local-channels.png")))
    (plot/line-plot!
     {:series (mapv (fn [label style]
                       {:label label :linestyle style
                        :x (mapv #(* (double energy-scale) %) (:times populations))
                        :y (get-in populations [:populations label])})
                     (:local-labels parameters) ["solid" "solid" "dashed" "dashed"])}
     (merge common {:filename (file "square-populations.png")
                    :xlabel "$E_* t/\\hbar$" :ylabel "Local sector population"
                    :figsize [11 6.5]}))))

(defn -main [& args]
  (when (some #(not= "--plots" %) args)
    (throw (ex-info "Usage: clojure -M:square [--plots]" {:arguments args})))
  (try
    (let [results (calculate)]
      (export-data! results "data/square")
      (when (some #{"--plots"} args)
        (export-plots! results "figures"))
      (println "Square calculation exported to data/square."))
    (finally
      (wl/stop!)
      (shutdown-agents))))
