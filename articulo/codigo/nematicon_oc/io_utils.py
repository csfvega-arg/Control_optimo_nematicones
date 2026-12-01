"""Output helpers: ``params.json``, logs, npz/csv, LaTeX tables."""
from __future__ import annotations

import csv
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy

REPO = Path(__file__).resolve().parents[3]  # repository root (articulo/codigo/nematicon_oc/io_utils.py)
RESULTS = REPO / "articulo" / "resultados"
FIGURES = REPO / "articulo" / "figuras"
TABLES = RESULTS / "tablas"


def set_quick(flag: bool) -> None:
    """Redirect all outputs to ``resultados/_quick`` and ``figuras/_quick`` (so that low-resolution
    review runs never overwrite the full-resolution results)."""
    global RESULTS, FIGURES, TABLES
    base_r = REPO / "articulo" / "resultados"
    base_f = REPO / "articulo" / "figuras"
    RESULTS = base_r / "_quick" if flag else base_r
    FIGURES = base_f / "_quick" if flag else base_f
    TABLES = RESULTS / "tablas"


def _jsonable(o):
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    if hasattr(o, "to_dict"):
        return o.to_dict()
    raise TypeError(f"not JSON serialisable: {type(o)}")


def environment_info() -> dict:
    return dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                platform=platform.platform(), cpu_count=__import__("os").cpu_count())


def outdir(name: str) -> Path:
    TABLES.mkdir(parents=True, exist_ok=True)
    d = RESULTS / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def save_params(directory: Path, params: dict, filename: str = "params.json") -> Path:
    """Write ``params`` plus the software environment to ``params.json`` (no personal data)."""
    out = dict(params)
    out["environment"] = environment_info()
    p = Path(directory) / filename
    p.write_text(json.dumps(out, indent=2, default=_jsonable, sort_keys=False) + "\n", encoding="utf-8")
    return p


def save_json(path: Path, obj) -> None:
    Path(path).write_text(json.dumps(obj, indent=2, default=_jsonable) + "\n", encoding="utf-8")


def save_csv(path: Path, header: list[str], rows) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            w.writerow(r)


class Logger:
    """Tee to stdout and ``log.txt``; also provides a wall-clock timer."""

    def __init__(self, directory: Path, filename: str = "log.txt", echo: bool = True):
        self.path = Path(directory) / filename
        self.f = open(self.path, "w", encoding="utf-8")
        self.echo = echo
        self.t0 = time.perf_counter()

    def __call__(self, *args) -> None:
        msg = " ".join(str(a) for a in args)
        self.f.write(msg + "\n")
        self.f.flush()
        if self.echo:
            print(msg, flush=True)

    def elapsed(self) -> float:
        return time.perf_counter() - self.t0

    def close(self) -> None:
        self.f.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


# ----------------------------------------------------------------------- LaTeX tables
def sci(x: float, digits: int = 2) -> str:
    """LaTeX scientific notation, e.g. ``$1.2\\cdot10^{-6}$`` (``0`` and non-finite handled)."""
    if x is None or not np.isfinite(x):
        return "--"
    if x == 0:
        return "$0$"
    e = int(np.floor(np.log10(abs(x))))
    mant = x / 10**e
    if round(abs(mant), digits) >= 10:
        mant /= 10
        e += 1
    return f"${mant:.{digits}f}\\cdot 10^{{{e}}}$" if e != 0 else f"${mant:.{digits}f}$"


def sci_plain(x: float, digits: int = 1) -> str:
    """Like ``sci`` but without the surrounding ``$`` (to embed several numbers in one math expression)."""
    r = sci(x, digits)
    return r.strip("$") if r not in ("--",) else r


def fixed(x: float, digits: int = 4, signed: bool = False) -> str:
    if x is None or not np.isfinite(x):
        return "--"
    return f"${x:+.{digits}f}$" if signed else f"${x:.{digits}f}$"


def write_latex_table(path: Path, header: list[str], rows: list[list[str]], align: str | None = None,
                      comment: str = "") -> Path:
    """Write a ``tabular`` (booktabs rules) to ``path``. Cells must already be LaTeX strings.

    The caption/label are written in the article, which ``\\input``s this file; it needs the
    ``booktabs`` package.
    """
    ncol = len(header)
    align = align or ("l" + "r" * (ncol - 1))
    lines = []
    if comment:
        lines += [f"% {c}" for c in comment.splitlines()]
    lines += [f"\\begin{{tabular}}{{{align}}}", "\\toprule", " & ".join(header) + " \\\\", "\\midrule"]
    for r in rows:
        if r == "MIDRULE":
            lines.append("\\midrule")
        else:
            lines.append(" & ".join(r) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", ""]
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("\n".join(lines), encoding="utf-8")
    return p
