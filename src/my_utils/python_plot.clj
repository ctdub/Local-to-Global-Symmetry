(ns my-utils.python-plot)
(ns my-utils.python-plot
  (:require [clojure.data.json :as json]
            [clojure.java.io :as io]
            [clojure.java.shell :as shell]))

(defn- open-plot!
  [filename]
  (let [os (System/getProperty "os.name")]
    (if (.startsWith os "Windows")
      (.open (java.awt.Desktop/getDesktop) (io/file filename))
      (let [{:keys [exit err]}
            (shell/sh (if (.startsWith os "Mac") "open" "xdg-open") filename)]
        (when-not (zero? exit)
          (throw (ex-info "Plot was exported but could not be opened"
                          {:filename filename :exit exit :stderr err})))))))

(defn line-plot!
  "Export {:series [{:x [...] :y [...] :label ...} ...]} using Matplotlib.
   options requires :filename; see the Python plotting Org node for styling.
   Returns the absolute path, prints an Org image link, and opens the image
   by default. Set :open? false to export only. Throws on failure."
  [data {:keys [filename python script open?] :or {open? true} :as options}]
  (when-not (and (string? filename) (seq filename))
    (throw (ex-info "Supply :filename in the plot options" {})))
  (when-not (seq (:series data))
    (throw (ex-info "Supply a nonempty :series vector" {})))
  (doseq [{:keys [x y] :as series} (:series data)]
    (when-not (and (sequential? x) (sequential? y) (seq x)
                   (= (count x) (count y))
                   (every? #(and (number? %) (Double/isFinite (double %)))
                           (concat x y)))
      (throw (ex-info "Series require equally long nonempty finite real x/y data"
                      {:series series}))))
  (let [home (System/getProperty "user.home")
        executable (or python (System/getenv "ORG_PLOT_PYTHON")
                       "python3")
        renderer (or script "scripts/line_plot.py")
        output (.getCanonicalPath (io/file filename))
        payload {:series (:series data)
                 :options (assoc (dissoc options :python :script :open?) :filename output)}
        {:keys [exit err out]}
        (shell/sh executable renderer :in (json/write-str payload))]
    (when-not (zero? exit)
      (throw (ex-info "Python line plot failed"
                      {:exit exit :stderr err :stdout out :filename output})))
    (println (str "[[file:" output "]]"))
    (when open? (open-plot! output))
    output))

(ns my-utils.python-plot)
(defn matrix-heatmap!
  "Export a real rectangular {:matrix ... :row-labels ... :column-labels ...}
   or {:panels [panel ...]} as labeled heat maps. See the Org node for options.
   Returns an absolute path, prints an Org link, and opens by default."
  [data {:keys [filename python script open?] :or {open? true} :as options}]
  (when-not (and (string? filename) (seq filename))
    (throw (ex-info "Supply :filename in the plot options" {})))
  (let [panels (if (contains? data :panels) (:panels data) [data])
        home (System/getProperty "user.home")
        executable (or python (System/getenv "ORG_PLOT_PYTHON")
                       "python3")
        renderer (or script "scripts/matrix_heatmap.py")
        output (.getCanonicalPath (io/file filename))]
    (when-not (seq panels)
      (throw (ex-info "Supply at least one matrix panel" {})))
    (doseq [{:keys [matrix row-labels column-labels]} panels]
      (when-not (and (sequential? matrix) (seq matrix)
                     (every? sequential? matrix) (seq (first matrix))
                     (apply = (map count matrix))
                     (every? #(and (number? %) (Double/isFinite (double %)))
                             (mapcat identity matrix)))
        (throw (ex-info "Matrix must be nonempty, rectangular and finite real" {})))
      (when-not (and (or (nil? row-labels) (= (count row-labels) (count matrix)))
                     (or (nil? column-labels)
                         (= (count column-labels) (count (first matrix)))))
        (throw (ex-info "Row/column label counts must match matrix dimensions" {}))))
    (let [{:keys [exit err out]}
          (shell/sh executable renderer
                    :in (json/write-str
                         {:panels panels
                          :options (assoc (dissoc options :python :script :open?)
                                          :filename output)}))]
      (when-not (zero? exit)
        (throw (ex-info "Python matrix heat map failed"
                        {:exit exit :stderr err :stdout out :filename output}))))
    (println (str "[[file:" output "]]"))
    (when open? (open-plot! output))
    output))
