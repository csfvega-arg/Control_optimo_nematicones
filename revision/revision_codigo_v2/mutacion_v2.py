"""Prueba de mutaciones sobre el codigo del G1: se introduce UN error plausible por vez en una COPIA (scratch) de
articulo/codigo y se corre la suite del G1. Si la suite sigue pasando, el test no detecta ese error ('humo').
Uso: python mutacion_v2.py <dir_scratch> <python_venv> <dir_codigo_v2_copia>   (no modifica articulo/)"""
import shutil, subprocess, sys, json, time
from pathlib import Path
scr = Path(sys.argv[1]); py = sys.argv[2]
SRC = Path(sys.argv[3])  # copia del codigo v2
MUT = [
 ("M1 signo del acoplamiento -2uy -> +2uy (adjunto)", "nematicon_oc/adjoint.py", "return 2j * th * p - 2.0 * u * y", "return 2j * th * p + 2.0 * u * y"),
 ("M2 conjugado: Im(conj(u) p) -> Im(u p) (error del cuaderno)", "nematicon_oc/adjoint.py", "return 2.0 * (u.real * p.imag - u.imag * p.real)  # 2 Im(conj(u) p)", "return 2.0 * (u.real * p.imag + u.imag * p.real)"),
 ("M3 factor 2 de la regularizacion: 2*kappa*K q -> kappa*K q", "nematicon_oc/gradient.py", "grad = -2.0 * b + 2.0 * self.cfg.kappa * self.mesh.stiffness_matvec(qn)", "grad = -2.0 * b + 1.0 * self.cfg.kappa * self.mesh.stiffness_matvec(qn)"),
 ("M4 Simpson: pesos 4/2 intercambiados", "nematicon_oc/gradient.py", "    w[1:-1:2] = 4.0\n    w[2:-1:2] = 2.0\n    w *= H / 3.0\n    t = np.arange(m + 1) / m", "    w[1:-1:2] = 2.0\n    w[2:-1:2] = 4.0\n    w *= H / 3.0\n    t = np.arange(m + 1) / m"),
 ("M5 indice del control en el adjunto: q_fine[n] -> q_fine[max(n-1,0)]", "nematicon_oc/adjoint.py", "rh /= nu * sig_r + q_fine[n]", "rh /= nu * sig_r + q_fine[max(n - 1, 0)]"),
 ("M6 propagador hacia atras: exp(+i s h/2) -> exp(+i s h/4)", "nematicon_oc/adjoint.py", "Eb = np.exp(0.5j * grid.sigma * h)", "Eb = np.exp(0.25j * grid.sigma * h)"),
 ("M7 paso del barrido: q - s/(2k) -> q - s/k", "nematicon_oc/obstacle.py", "return project_H1(q - s / (2.0 * kappa), Delta, m, M, bc=bc, **kw)", "return project_H1(q - s / (1.0 * kappa), Delta, m, M, bc=bc, **kw)"),
 ("M8 rigidez: esquinas 1/D -> 2/D (condicion natural en extremo libre)", "nematicon_oc/grid.py", "ab[1, 0] = ab[1, -1] = 1.0 / D", "ab[1, 0] = ab[1, -1] = 2.0 / D"),
 ("M9 estado: control del punto medio q_half[2n+1] -> q_half[2n] en k2", "nematicon_oc/state.py", "k2 = nonlin(a, q_half[2 * n + 1])", "k2 = nonlin(a, q_half[2 * n])"),
 ("M10 Armijo: criterio J<=Jk+sigma*eta*slope -> sin pendiente (acepta todo)", "nematicon_oc/optim.py", "if Jt <= J + sigma * eta * slope:\n                break\n            eta *= 0.5", "if True:\n                break\n            eta *= 0.5"),
 ("M11 PDAS: signo del multiplicador (cota inferior) lam + c(p-m) < 0 -> > 0", "nematicon_oc/obstacle.py", "lo_new = (lam + c * (p - m) < 0) & ~up_new", "lo_new = (lam + c * (p - m) > 0) & ~up_new"),
 ("M12 conservacion de masa: factor 2j -> 2.0j*1.0001 en no linealidad", "nematicon_oc/state.py", "u *= 2j\n        return fft2(u, workers=workers)", "u *= 2.0001j\n        return fft2(u, workers=workers)"),
 ("M7b paso del barrido: q - s/(2k) -> q - s/(4k)", "nematicon_oc/obstacle.py", "return project_H1(q - s / (2.0 * kappa), Delta, m, M, bc=bc, **kw)", "return project_H1(q - s / (4.0 * kappa), Delta, m, M, bc=bc, **kw)"),
 ("M8b rigidez (copia de obstacle.py): esquinas 1/D -> 2/D", "nematicon_oc/obstacle.py", "ab[1, 0] = ab[1, -1] = 1.0 / Delta", "ab[1, 0] = ab[1, -1] = 2.0 / Delta"),
 ("M8c rigidez (grid.py): solo la esquina final 1/D -> 0.5/D", "nematicon_oc/grid.py", "ab[1, 0] = ab[1, -1] = 1.0 / D", "ab[1, 0] = 1.0 / D; ab[1, -1] = 0.5 / D"),
 ("M13 obstacle.stiffness_matvec: ultimo elemento x1.1", "nematicon_oc/obstacle.py", "    out[1:] += d\n    return out\n\n\ndef _banded_K", "    out[1:] += d\n    out[-1] += 0.1 * d[-1]\n    return out\n\n\ndef _banded_K"),
 ("M14 grid.stiffness_matvec: ultimo elemento x1.1", "nematicon_oc/grid.py", "        out[1:] += d\n        return out\n\n    def seminorm2", "        out[1:] += d\n        out[-1] += 0.1 * d[-1]\n        return out\n\n    def seminorm2"),
]
res = []
for name, rel, old, new in MUT:
    d = scr / "mut"; shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(SRC, d, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    f = d / rel; s = f.read_text()
    if old not in s:
        res.append((name, "NO_APLICA", "")); print(name, "-> el texto a mutar no existe", flush=True); continue
    f.write_text(s.replace(old, new, 1))
    t = time.time()
    r = subprocess.run([py, "-m", "pytest", "tests", "-q", "-x", "-p", "no:cacheprovider", "--no-header", "-q"], cwd=d, capture_output=True, text=True)
    last = [l for l in r.stdout.strip().splitlines() if l.strip()][-3:]
    fail = [l for l in r.stdout.splitlines() if l.startswith("FAILED")]
    status = "DETECTADO" if r.returncode != 0 else "SOBREVIVE (no detectado)"
    res.append((name, status, fail[0] if fail else ""))
    print(f"{name}: {status} ({time.time()-t:.0f}s) {fail[0] if fail else ''}", flush=True)
json.dump(res, open(Path(__file__).with_name("mutacion_v2_resultados.json"), "w"), indent=1)
