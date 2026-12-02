"""Compara byte a byte / numericamente las salidas REPRODUCIDAS (copia en scratch, ver informe) con las GUARDADAS en articulo/resultados.
Uso: python comparar_reproduccion_v2.py <dir_resultados_reproducidos> <dir_resultados_guardados>"""
import sys, json, filecmp
from pathlib import Path
import numpy as np
M, G = Path(sys.argv[1]), Path(sys.argv[2])
def strip(o):
    """quita los campos de tiempo de pared (no reproducibles)"""
    if isinstance(o, dict): return {k: strip(v) for k, v in o.items() if "time" not in k and k not in ("wall_s", "t")}
    if isinstance(o, list): return [strip(v) for v in o]
    return o
def cmpjson(rel):
    a, b = strip(json.loads((G / rel).read_text())), strip(json.loads((M / rel).read_text())); print(f"  {rel}: {'IDENTICO (sin tiempos de pared)' if a == b else 'DIFIERE'}")
def cmpnpz(rel):
    za, zb = np.load(G / rel), np.load(M / rel); d = max(float(np.max(np.abs(za[k] - zb[k]))) for k in za.files if za[k].dtype.kind == 'f' and 'time' not in k); print(f"  {rel}: max|diff| = {d:g}")
for d in ("exp_09_regularidad", "exp_10_continuacion", "exp_07_barrido"):
    print(d)
    for p in sorted((G / d).glob("*.json")):
        if p.name in ("params.json",): continue
        if (M / d / p.name).exists(): cmpjson(f"{d}/{p.name}")
    for p in sorted((G / d).glob("*.npz")):
        if (M / d / p.name).exists(): cmpnpz(f"{d}/{p.name}")
for rel in ("exp_01_gemelo/gn_spectrum.json", "exp_02_kappa/T0.json", "exp_05_convergencia/part_vi.json", "exp_00_verificacion/J_vs_nz.json"):
    cmpjson(rel)
print("tablas e*.tex")
for p in sorted((G / "tablas").glob("e*.tex")):
    if (M / "tablas" / p.name).exists(): print(f"  {p.name}: {'IDENTICA' if filecmp.cmp(p, M / 'tablas' / p.name, shallow=False) else 'DIFIERE'}")
