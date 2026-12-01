"""
contrastar.py -- Evalua J(q) con la implementacion independiente para contrastar un q(z) externo
(por ejemplo el que reporte el codigo del Grupo 1).

Uso:
  python3 contrastar.py q.csv --N 64 --L 14 --nu 0.8 --zeta 2 --kappa 1e-3 \
        --u0 u0_ref --u1 u1.npy [--interp linear|cubic] [--esquema rk4|strang|ambos] [--refinar]

  q.csv / q.npy : columnas (z, q) (el csv puede tener cabecera; separadores coma, ; o espacios;
                  con --cols i,j se eligen otras columnas; un .npy puede ser (n,2) o (2,n)).
                  Se exige z creciente con z[0]=0 y z[-1]=zeta.
  --u0/--u1     : .npy 2D complejo (ny, nx) o preset gaussiano: 'u0_ref', 'u1_ref', 'gauss',
                  o 'gauss:A=1.5,w=1,x0=0.2,y0=0,kx=0,ky=0,chirp=0' (ver nematicon_ref.PRESETS).
  --interp      : como se interpola q(z) entre los datos: 'linear' (afin a trozos; la penalizacion es
                  entonces EXACTA: sum dq^2/dz) o 'cubic' (spline cubico; q' por Simpson fino).
                  Se informan SIEMPRE ambas penalizaciones, para ver si importa la convencion.
  --nz/--sub    : malla de pasos (nz intervalos de control; por defecto 'auto' = multiplo de n-1
                  datos con >=100 pasos, para que los nodos de q coincidan con la malla).
Salida: J, termino terminal ||u(zeta)-u1||^2, penalizacion kappa int q'^2, y int|u(zeta)|^2 vs int|u0|^2,
        rango de q, cotas (--m/--M opcionales). --refinar repite con nz doble y N doble;
        --json guarda el resultado.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from dataclasses import replace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nematicon_ref as nr  # noqa: E402


def cargar_q(path: str, cols=(0, 1)):
    """Lee (z, q) de .npy o texto. Devuelve dos arrays 1D ordenados por z."""
    if path.endswith('.npy'):
        a = np.load(path)
        if a.ndim != 2:
            raise ValueError("q.npy debe ser 2D")
        if a.shape[0] == 2 and a.shape[1] != 2:
            a = a.T
    else:
        with open(path) as f:
            lines = [l for l in f.read().splitlines() if l.strip() and not l.lstrip().startswith('#')]
        rows = []
        for l in lines:
            tok = l.replace(',', ' ').replace(';', ' ').split()
            try:
                rows.append([float(t) for t in tok])
            except ValueError:
                continue                       # cabecera
        a = np.array(rows)
    z, q = a[:, cols[0]], a[:, cols[1]]
    o = np.argsort(z)
    z, q = z[o], q[o]
    if np.any(np.diff(z) <= 0):
        raise ValueError("z debe ser estrictamente creciente (nodos repetidos)")
    return z, q


def evaluar(cfg, z, q, u0, u1, interp):
    r = nr.evaluate(cfg, (z, q), u0, u1, interp=interp)
    g = nr.grids(cfg)
    kap = cfg.kappa
    pen_lin = kap * float(np.sum(np.diff(q) ** 2 / np.diff(z)))                # exacta si q afin a trozos
    # penalizacion con spline cubico (Simpson fino)
    c = nr.make_control(replace(cfg, kappa=kap), (z, q), 'cubic')
    pen_cub = nr.penalty(cfg, c)
    return dict(J=r['J'], terminal=r['term'], penalizacion=r['pen'], pen_lineal=pen_lin, pen_spline=pen_cub,
                J_con_pen_lineal=r['term'] + pen_lin, J_con_pen_spline=r['term'] + pen_cub,
                masa_uz=float(np.sum(np.abs(r['uz']) ** 2) * g.dA), masa_u0=float(np.sum(np.abs(u0) ** 2) * g.dA),
                deriva_masa_max=float(np.max(np.abs(r['mass'] / r['mass'][0] - 1))))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('q')
    p.add_argument('--cols', default='0,1')
    p.add_argument('--N', type=int, default=64); p.add_argument('--L', type=float, default=14.0)
    p.add_argument('--nu', type=float, default=0.8); p.add_argument('--zeta', type=float, default=2.0)
    p.add_argument('--kappa', type=float, default=0.0)
    p.add_argument('--u0', default='u0_ref'); p.add_argument('--u1', default='u1_ref')
    p.add_argument('--interp', default='linear', choices=['linear', 'cubic'])
    p.add_argument('--esquema', default='rk4', choices=['rk4', 'strang', 'ambos'])
    p.add_argument('--nz', default='auto'); p.add_argument('--sub', type=int, default=2)
    p.add_argument('--m', type=float, default=None); p.add_argument('--M', type=float, default=None)
    p.add_argument('--refinar', action='store_true')
    p.add_argument('--json', default=None)
    a = p.parse_args()

    cols = tuple(int(c) for c in a.cols.split(','))
    z, q = cargar_q(a.q, cols)
    if abs(z[0]) > 1e-9 or abs(z[-1] - a.zeta) > 1e-9 * max(1, a.zeta):
        sys.exit(f"ERROR: z debe cubrir [0, zeta={a.zeta}]; el archivo cubre [{z[0]}, {z[-1]}]")
    n1 = z.size - 1
    if a.nz == 'auto':
        nz = n1 if n1 >= 100 else n1 * math.ceil(100 / n1)
        nz = min(nz, 4000) if n1 <= 4000 else n1
    else:
        nz = int(a.nz)
    cfg = nr.Cfg(N=a.N, L=a.L, nu=a.nu, zeta=a.zeta, nz=nz, sub=a.sub, kappa=a.kappa)
    u0 = nr.parse_field(a.u0, cfg); u1 = nr.parse_field(a.u1, cfg)
    unif = np.allclose(np.diff(z), z[1] - z[0], rtol=1e-6)
    print(f"q: {z.size} nodos ({'uniformes' if unif else 'NO uniformes'}), q(0)={q[0]:.8g}, q(zeta)={q[-1]:.8g}, "
          f"min={q.min():.8g}, max={q.max():.8g}")
    if a.m is not None and q.min() < a.m - 1e-12:
        print(f"  AVISO: q viola la cota inferior m={a.m} (min={q.min()})")
    if a.M is not None and q.max() > a.M + 1e-12:
        print(f"  AVISO: q viola la cota superior M={a.M} (max={q.max()})")
    if q.min() <= 0:
        sys.exit("ERROR: q debe ser > 0")
    if a.interp == 'linear' and nz % n1 != 0 and n1 % nz != 0:
        print(f"  AVISO: los nodos de q ({n1} intervalos) no se alinean con nz={nz}; los quiebres de q caen dentro de "
              f"los pasos (error ~O(h^2)). Use --nz multiplo de {n1}.")
    print(f"discretizacion: N={a.N} L={a.L} nu={a.nu} zeta={a.zeta} kappa={a.kappa} nz={nz} sub={a.sub} interp={a.interp}")
    esquemas = ['rk4', 'strang'] if a.esquema == 'ambos' else [a.esquema]
    res = {}
    for es in esquemas:
        sub = a.sub if es == 'rk4' else max(a.sub, 8)
        c = replace(cfg, scheme=es, sub=sub)
        r = evaluar(c, z, q, u0, u1, a.interp)
        res[es] = r
        print(f"\n[{es}] (sub={sub})")
        print(f"  J                         = {r['J']:.10e}")
        print(f"  termino terminal ||u-u1||^2 = {r['terminal']:.10e}   (||u-u1|| = {math.sqrt(r['terminal']):.6e})")
        print(f"  penalizacion kappa*int q'^2 = {r['penalizacion']:.10e}  [regla --interp={a.interp}]")
        print(f"     alternativas: lineal-exacta {r['pen_lineal']:.10e} | spline-Simpson {r['pen_spline']:.10e}")
        print(f"  int|u(zeta)|^2 = {r['masa_uz']:.10f}  vs int|u0|^2 = {r['masa_u0']:.10f}  "
              f"(dif.rel {abs(r['masa_uz'] / r['masa_u0'] - 1):.2e}; deriva maxima a lo largo de z {r['deriva_masa_max']:.1e})")
    if len(esquemas) == 2:
        print(f"\ncoincidencia rk4 vs strang: |J_rk4 - J_strang| = {abs(res['rk4']['J'] - res['strang']['J']):.3e}")
    if a.refinar:
        es = esquemas[0]
        print(f"\n[refinar, esquema {es}] sensibilidad a la discretizacion del propio J:")
        base = res[es]['terminal']
        for lab, c in (('nz x2', replace(cfg, scheme=es, nz=2 * nz)), ('N  x2 (L fijo)', replace(cfg, scheme=es, N=2 * a.N))):
            if lab.startswith('N'):
                u0r, u1r = nr.parse_field(a.u0, c), nr.parse_field(a.u1, c)
                if a.u0.endswith('.npy') or a.u1.endswith('.npy'):
                    print(f"  {lab}: omitido (u0/u1 dados como .npy en la malla base)")
                    continue
            else:
                u0r, u1r = u0, u1
            r = evaluar(c, z, q, u0r, u1r, a.interp)
            print(f"  {lab:15s}: terminal = {r['terminal']:.10e}  (dif. con base {abs(r['terminal'] - base):.2e})")
    if a.json:
        with open(a.json, 'w') as f:
            json.dump(dict(args=vars(a), nz=nz, resultados=res), f, indent=1)


if __name__ == '__main__':
    main()
