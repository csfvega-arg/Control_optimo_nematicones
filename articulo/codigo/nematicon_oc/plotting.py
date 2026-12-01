"""Matplotlib style for the article figures (vector PDF, serif/CM, colour-blind palette + line styles)."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Okabe-Ito palette (colour-blind safe)
COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442"]
LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (1, 1)), "-"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]

TEXTWIDTH_IN = 12.0 / 2.54  # 12 cm


def set_style() -> None:
    """Apply the article style (font >= 8 pt at final size for a 12 cm wide figure)."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["cmr10", "DejaVu Serif", "Times New Roman"],
        "mathtext.fontset": "cm",
        "axes.formatter.use_mathtext": True,
        "axes.unicode_minus": False,
        "font.size": 9,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.linewidth": 0.6,
        "lines.linewidth": 1.3,
        "lines.markersize": 4.0,
        "legend.frameon": False,
        "figure.dpi": 100,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
        "pdf.fonttype": 42,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.4,
    })


def style(i: int, marker: bool = False, markevery=None) -> dict:
    """Colour + line style (+ marker) for the ``i``-th curve: legible in grayscale."""
    d = dict(color=COLORS[i % len(COLORS)], linestyle=LINESTYLES[i % len(LINESTYLES)])
    if marker:
        d.update(marker=MARKERS[i % len(MARKERS)], markevery=markevery, markerfacecolor="none")
    return d


def new_fig(width: float = TEXTWIDTH_IN, aspect: float = 0.62, **kw):
    set_style()
    return plt.subplots(figsize=(width, width * aspect), **kw)


def save_fig(fig, name: str, directory: Path) -> Path:
    """Save ``fig`` as ``<directory>/<name>.pdf`` and close it."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    p = directory / f"{name}.pdf"
    fig.savefig(p)
    plt.close(fig)
    return p
