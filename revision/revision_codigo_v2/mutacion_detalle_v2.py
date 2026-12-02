"""Para las mutaciones que sobrevivian en v1 (M7: paso de Phi 1/(2k)->1/k ; M8: esquinas de rigidez 1/D->2/D en grid.py) y sus variantes,
lista TODOS los tests que fallan (sin -x), separando los de la suite v1 (archivos previos) y los nuevos (test_stiffness_phi.py y
test_gradient_rough_control). Uso: python mutacion_detalle_v2.py <scratch> <python> <codigo_v2_copia>"""
import shutil, subprocess, sys
from pathlib import Path
scr, py, SRC = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
MUT = [
 ("M7  Phi: q - s/(2k) -> q - s/k", "nematicon_oc/obstacle.py", "return project_H1(q - s / (2.0 * kappa), Delta, m, M, bc=bc, **kw)", "return project_H1(q - s / (1.0 * kappa), Delta, m, M, bc=bc, **kw)"),
 ("M8  grid.py stiffness_banded: esquinas 1/D -> 2/D", "nematicon_oc/grid.py", "ab[1, 0] = ab[1, -1] = 1.0 / D", "ab[1, 0] = ab[1, -1] = 2.0 / D"),
 ("M8b obstacle.py _banded_K: esquinas 1/D -> 2/D", "nematicon_oc/obstacle.py", "ab[1, 0] = ab[1, -1] = 1.0 / Delta", "ab[1, 0] = ab[1, -1] = 2.0 / Delta"),
]
for name, rel, old, new in MUT:
    d = scr / "mutd"; shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(SRC, d, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    f = d / rel; s = f.read_text(); assert old in s, name
    f.write_text(s.replace(old, new, 1))
    r = subprocess.run([py, "-m", "pytest", "tests", "-q", "-p", "no:cacheprovider", "--no-header", "-rf"], cwd=d, capture_output=True, text=True)
    fails = [l.split(" - ")[0] for l in r.stdout.splitlines() if l.startswith("FAILED")]
    new_t = [x for x in fails if "test_stiffness_phi" in x or "rough" in x]
    old_t = [x for x in fails if x not in new_t]
    print(f"== {name}: {len(fails)} tests fallan ({len(old_t)} de la suite previa, {len(new_t)} nuevos)")
    for x in old_t: print("   previo:", x)
    for x in new_t: print("   NUEVO :", x)
    print("   ultima linea:", r.stdout.strip().splitlines()[-1], flush=True)
