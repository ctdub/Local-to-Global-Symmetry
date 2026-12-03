import json
import math
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    payload = json.load(sys.stdin)
    opts, panels = payload["options"], payload["panels"]
    output = Path(opts["filename"]).expanduser().resolve()
    if output.suffix.lower() not in {".png", ".pdf", ".svg"}:
        raise ValueError("Output must be PNG, PDF, or SVG")
    if not panels:
        raise ValueError("At least one panel is required")
    ncols = opts.get("ncols", len(panels))
    if not isinstance(ncols, int) or ncols < 1:
        raise ValueError("ncols must be a positive integer")
    nrows = math.ceil(len(panels) / ncols)
    plt.rcdefaults()
    plt.rcParams.update({"font.size": opts.get("font-size", 14),
                         "text.color": "black", "axes.labelcolor": "black",
                         "axes.edgecolor": "black", "xtick.color": "black",
                         "ytick.color": "black", "figure.facecolor": "white",
                         "axes.facecolor": "white", "text.usetex": False})
    fig, axes = plt.subplots(nrows, ncols, squeeze=False,
                             figsize=opts.get("figsize", [7*ncols, 6*nrows]),
                             layout="constrained")
    try:
        for ax, panel in zip(axes.flat, panels):
            config = {**opts, **panel}
            a = np.asarray(panel["matrix"], dtype=float)
            if a.ndim != 2 or not a.size or not np.isfinite(a).all():
                raise ValueError("Matrix must be nonempty, rectangular and finite")
            nr, nc = a.shape
            rows = panel.get("row-labels", list(map(str, range(nr))))
            cols = panel.get("column-labels", list(map(str, range(nc))))
            if len(rows) != nr or len(cols) != nc:
                raise ValueError("Label counts must match matrix dimensions")
            tolerance = config.get("zero-tolerance", 0)
            if not math.isfinite(tolerance) or tolerance < 0:
                raise ValueError("zero-tolerance must be finite and nonnegative")
            masked = np.ma.masked_where(np.abs(a) <= tolerance, a)
            active = masked.compressed()
            low = float(active.min()) if active.size else 0.0
            high = float(active.max()) if active.size else 1.0
            if config.get("symmetric?", False):
                bound = max(abs(low), abs(high)) or 1.0
                low, high = -bound, bound
            elif low == high:
                delta = abs(low)*0.01 or 1.0
                low, high = low-delta, high+delta
            cmap = plt.get_cmap(config.get("cmap", "YlOrBr")).copy()
            cmap.set_bad(config.get("zero-color", "white"))
            image = ax.imshow(masked, origin="upper", interpolation="nearest",
                              aspect=config.get("aspect", "equal"), cmap=cmap,
                              vmin=config.get("vmin", low), vmax=config.get("vmax", high))
            ax.set_yticks(range(nr), labels=rows)
            rotation = config.get("column-label-rotation", 45)
            ax.set_xticks(
                range(nc),
                labels=cols,
                rotation=rotation,
                ha="center" if rotation == 0 else "right",)
            ax.tick_params(length=0, labelsize=config.get("tick-label-size", 18))
            ax.set_xlabel(config.get("xlabel", ""), fontsize=config.get("label-size", 24))
            ax.set_ylabel(config.get("ylabel", ""), fontsize=config.get("label-size", 24))
            ax.set_title(panel.get("title", ""), fontsize=config.get("title-size", 18))
            for spine in ax.spines.values():
                spine.set_visible(config.get("framed", True))
            for key, limit, draw in [("row-breaks", nr, ax.axhline),
                                     ("column-breaks", nc, ax.axvline)]:
                for boundary in panel.get(key, []):
                    if not isinstance(boundary, int) or not 0 < boundary < limit:
                        raise ValueError("Breaks must be internal integer offsets")
                    draw(boundary-0.5, color=config.get("separator-color", "0.65"), lw=1)
            if config.get("colorbar", True):
                cb = fig.colorbar(image, ax=ax, shrink=0.85)
                cb.set_label(config.get("colorbar-label", ""), size=config.get("colorbar-fontsize", 24))
                cb.ax.tick_params(labelsize=config.get("colorbar-tick-fontsize", 18))
        for ax in list(axes.flat)[len(panels):]:
            ax.set_visible(False)
        if opts.get("title"):
            fig.suptitle(opts["title"], fontsize=opts.get("title-size", 18), color="black")
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=opts.get("dpi", 180), facecolor="white", transparent=False)
    finally:
        plt.close(fig)


if __name__ == "__main__":
    main()
