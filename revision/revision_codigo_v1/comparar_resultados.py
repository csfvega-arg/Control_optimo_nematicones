"""Compara resultados reproducidos (carpeta de un repo copia) con los guardados por el G1 en articulo/resultados/.
Uso: python comparar_resultados.py <raiz_repo_copia> <subcarpeta> [patron]
Para cada solve_*.json/npz y *.csv/*.json de la subcarpeta, compara numeros (max dif. absoluta/relativa) y controles."""
import json, sys, glob, os
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
rep, sub = Path(sys.argv[1]), sys.argv[2]
pat = sys.argv[3] if len(sys.argv) > 3 else "*"
A = ROOT / "articulo/resultados" / sub
B = rep / "articulo/resultados" / sub
def flat(d, pre=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items(): out.update(flat(v, f"{pre}{k}."))
    elif isinstance(d, list):
        for i, v in enumerate(d): out.update(flat(v, f"{pre}{i}."))
    else:
        out[pre[:-1]] = d
    return out
for fb in sorted(B.glob(pat)):
    fa = A / fb.name
    if not fa.exists(): print(f"[sin original] {fb.name}"); continue
    if fb.suffix == ".json":
        a, b = flat(json.load(open(fa))), flat(json.load(open(fb)))
        worst = (0.0, None); ign = ("time", "wall", "numpy", "scipy", "python", "platform", "version")
        for k in a:
            if any(s in k for s in ign): continue
            if k not in b: print(f"  clave ausente {k}"); continue
            if isinstance(a[k], (int, float)) and isinstance(b[k], (int, float)) and not isinstance(a[k], bool):
                r = abs(a[k]-b[k])/max(abs(a[k]), 1e-300) if a[k] != 0 else abs(b[k])
                if r > worst[0]: worst = (r, k)
            elif a[k] != b[k]:
                print(f"  distinto {k}: {str(a[k])[:60]} vs {str(b[k])[:60]}")
        print(f"[json] {fb.name}: max dif. relativa numerica = {worst[0]:.2e} ({worst[1]})")
    elif fb.suffix == ".npz":
        za, zb = np.load(fa), np.load(fb); worst = 0.0; wk = None
        for k in za.files:
            if k not in zb.files: print(f"  clave ausente {k}"); continue
            if za[k].shape != zb[k].shape: print(f"  forma distinta {k}: {za[k].shape} vs {zb[k].shape}"); continue
            if "time" in k: continue
            d = float(np.max(np.abs(za[k].astype(float)-zb[k].astype(float)))) if za[k].size else 0.0
            if d > worst: worst, wk = d, k
        print(f"[npz] {fb.name}: max dif. absoluta de arrays = {worst:.2e} ({wk})")
    elif fb.suffix in (".csv", ".tex"):
        print(f"[{fb.suffix[1:]}] {fb.name}: " + ("IDENTICO" if fa.read_bytes() == fb.read_bytes() else "DIFIERE"))
