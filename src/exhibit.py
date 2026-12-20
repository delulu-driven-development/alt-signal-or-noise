"""Shared plotting and portable exports for the five analysis notebooks."""

from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from IPython.display import Markdown, display
from IPython.display import Image as InlineImage

ink, teal, rust, muted = "#173249", "#00796F", "#BE4E20", "#627788"
OUT = Path(__file__).resolve().parents[1] / "results" / "exhibits"


def chart(title, context):
    style = {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#CAD5DC",
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "legend.frameon": False,
        "svg.hashsalt": "alt",
        "figure.facecolor": "white",
    }
    with mpl.rc_context(style):
        fig, ax = plt.subplots(figsize=(10, 5.2), layout="constrained")
        fig.suptitle(title, x=0.02, ha="left", fontsize=17, weight="bold", color=ink)
        ax.set_title(context, loc="left", color=muted, fontsize=10, pad=14)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#E4EBEF", linewidth=0.75)
        ax.margins(y=0.10)
    return ax


def bars(ax, labels, values, unit, digits=0):
    b = ax.barh(labels, values, color=[teal] + [ink] * (len(labels) - 1), height=0.64)
    ax.bar_label(b, labels=[f"{x:,.{digits}f}" for x in values], padding=6, color=ink)
    ax.set(xlim=(0, max(values) * 1.18), xlabel=unit)
    ax.invert_yaxis()


def pair(ax, labels, x, lo, hi):
    ax.hlines(labels, lo, hi, color=muted, lw=2)
    ax.scatter(x, labels, color=teal, s=45, zorder=3)
    ax.invert_yaxis()


def finish(ax, name, message):
    from io import BytesIO

    OUT.mkdir(exist_ok=True, parents=True)
    fig = ax.figure
    with mpl.rc_context({"svg.hashsalt": "alt"}):
        fig.savefig(OUT / f"{name}.svg", metadata={"Date": None})
        fig.savefig(OUT / f"{name}.png", dpi=300)
        buf = BytesIO()
        fig.savefig(buf, format="png", dpi=125)
    plt.close(fig)
    display(InlineImage(data=buf.getvalue(), width=930))
    display(Markdown(message))
