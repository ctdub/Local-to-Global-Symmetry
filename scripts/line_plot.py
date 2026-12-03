import json
import math
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    payload = json.load(sys.stdin)
    opts = payload["options"]
    output = Path(opts["filename"]).expanduser().resolve()
    if output.suffix.lower() not in {".png", ".pdf", ".svg"}:
        raise ValueError("Output must be PNG, PDF, or SVG")
    series = payload["series"]
    if not series:
        raise ValueError("At least one series is required")
    plt.rcdefaults()
    plt.rcParams.update({
        "font.size": opts.get("font-size", 14),
        "text.color": "black", "axes.labelcolor": "black",
        "axes.edgecolor": "black", "xtick.color": "black",
        "ytick.color": "black", "figure.facecolor": "white",
        "axes.facecolor": "white", "savefig.facecolor": "white",
        "legend.facecolor": "white", "legend.labelcolor": "black",
        "text.usetex": False,
    })
    fig, ax = plt.subplots(figsize=opts.get("figsize", [9, 5.5]),
                           layout="constrained")
    try:
        for item in series:
            x, y = item["x"], item["y"]
            if not x or len(x) != len(y):
                raise ValueError("Each series needs equally long nonempty x and y")
            if not all(isinstance(v, (int, float)) and math.isfinite(v)
                       for v in x + y):
                raise ValueError("Series values must be finite real numbers")
            style = {k: item[k] for k in ("label", "color", "linestyle", "marker")
                     if k in item and item[k] is not None}
            ax.plot(x, y, linewidth=opts.get("linewidth", 2), **style)
        ax.set_xlabel(opts.get("xlabel", ""), fontsize=opts.get("label-size", 18))
        ax.set_ylabel(opts.get("ylabel", ""), fontsize=opts.get("label-size", 18))
        ax.set_title(opts.get("title", ""), fontsize=opts.get("title-size", 18))
        if "xlim" in opts:
            ax.set_xlim(*opts["xlim"])
        if "ylim" in opts:
            ax.set_ylim(*opts["ylim"])
        ax.grid(opts.get("grid", False))
        handles, labels = ax.get_legend_handles_labels()
        if opts.get("legend", True) and handles:
            ax.legend(handles, labels, loc=opts.get("legend-location", "best"),
                      bbox_to_anchor=opts.get("legend-anchor", None),
                      facecolor="white", framealpha=1, labelcolor="black")
        ax.spines[['right', 'top']].set_visible(opts.get("framed", False))
        ax.spines[['left', 'bottom']].set_linewidth(opts.get("spinewidth", 2))
        ax.tick_params(axis="both",
                       which="major",
                       length=opts.get("tick-length", 10),
                       width=opts.get("tick-width", 2))
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=opts.get("dpi", 180), facecolor="white",
                    transparent=False)
    finally:
        plt.close(fig)


if __name__ == "__main__":
    main()
