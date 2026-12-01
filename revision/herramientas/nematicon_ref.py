"""
nematicon_ref.py  --  Implementacion de REFERENCIA (independiente) del estado, del adjunto
y del funcional reducido J(q) para el sistema Schrodinger--eliptico de nematicones.

Modelo (x en R^2 periodico, z en [0, zeta]; <f,g> = Re int conj(f) g):
    i u_z + 1/2 lap u + 2 u theta = 0,      (-nu lap + q(z)) theta = |u|^2,   u(0) = u0
    J(q) = || u(zeta) - u1 ||^2_{L2} + kappa * int_0^zeta q'(z)^2 dz
Adjunto (retrogrado), p(zeta) = u(zeta) - u1:
    p_z = (i/2) lap p + 2 i theta p - 2 u y ,     (-nu lap + q) y = 2 Im( conj(u) p )
Derivada del termino terminal:   D[ ||u(zeta)-u1||^2 ](dq) = -2 int_0^zeta <y,theta> dq dz.
Gradiente L2 total (q fijo en los bordes):  J'(q) = -2 <y,theta> - 2 kappa q''.

DISCRETIZACION
 * Espacial: pseudoespectral periodica (FFT) en N x N puntos, dominio [-L/2, L/2)^2.
   Integrales espaciales = suma * dx*dy (exacta para campos de banda limitada).
 * Longitudinal: Runge-Kutta 4 con FACTOR INTEGRANTE (orden 4 en el paso), mismo esquema para
   estado y adjunto (el adjunto es el mismo operador lineal con paso negativo).
     - La malla de control tiene nz intervalos de paso h = zeta/nz (nodos z_j = j h).
     - sub (= s, par) fija la resolucion interna:  el ADJUNTO avanza con paso h/s
       y el ESTADO con paso h/(2 s) (se guarda en todos los pasos, asi el adjunto dispone del
       estado en los puntos medios que necesita RK4; no hace falta interpolar).
     - q se necesita en los puntos z = k h/(4 s) (etapas de RK4 del estado).
   Orden esperado: O(h^4) en tiempo (se verifica en test_taylor.py), espectral en espacio.
 * Segundo integrador (scheme='strang'): Strang split-step de 2o orden
       u_{n+1} = L(h/2) N(h) L(h/2) u_n,  L(t)=exp(-(i/2) sigma t) en Fourier, N = flujo no lineal
   EXACTO (|u| se conserva bajo el flujo no lineal con q congelado en el punto medio:
   u -> u exp(2 i theta h), theta = ell(|u|^2, q(z_{n+1/2}))). Paso del estado = paso del adjunto =
   h/s (nodos de la malla del adjunto). El adjunto de Strang usa el flujo no lineal adjunto
   tambien EXACTO: con r = e^{-2 i theta s} p  resulta  y = ell(2 Im conj(v) r) constante y
   r(s) = r(0) - 2 s v y  (v = campo antes del paso no lineal). Misma estructura de mallas y de
   gradiente que 'rk4' (G en la malla h/s). Los controles negativos solo estan en 'rk4'.
 * Control: puede darse (a) como funcion q(z) (se evalua exactamente en la malla fina),
   (b) como array nodal de nz+1 valores con interpolacion 'linear' (afin a trozos; es la que
   usa el optimizador; las etapas de RK4 no cruzan nodos, no se pierde orden) o 'cubic'
   (spline cubico not-a-knot), o (c) como par (z_datos, q_datos) con malla arbitraria.
 * Funcional discreto:
     termino terminal = sum |u(zeta)-u1|^2 dx dy  (exacto en espacio),
     penalizacion  kappa int q'^2 dz:
         'linear'  -> kappa * sum_j (q_{j+1}-q_j)^2 / h           (EXACTA para q afin a trozos)
         'cubic' / funcion -> regla de Simpson compuesta sobre la malla fina h/(4s) con q'(z)
 * Gradiente discreto (grad_J_nodal): derivada del J discreto respecto de los valores nodales
   q_j.  Termino terminal: -2 Phi_a^T (w_a * G), con G(z)=<y,theta> en la malla del adjunto
   (paso h/s), w_a pesos de Simpson compuesto y Phi_a la matriz de interpolacion (cadena
   exacta para la interpolacion elegida).  Penalizacion: derivada exacta del J discreto.
   Es el gradiente del J discreto SALVO el error de truncamiento O((h/s)^4) del adjunto continuo
   (adjunto = discretizacion del adjunto CONTINUO, no adjunto discreto exacto de RK4).
   grad_J_L2 = gradiente nodal / pesos trapezoidales: es el analogo de -2G - 2 kappa q''
   en nodos interiores.

Todo son funciones puras salvo cache de mallas/matrices (lru_cache).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, replace
from functools import lru_cache
from types import SimpleNamespace

import numpy as np
import scipy.fft as sf
import scipy.sparse as sp
from scipy.interpolate import CubicSpline

# ----------------------------------------------------------------------------------------
# Configuracion y mallas
# ----------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Cfg:
    """Parametros del problema discretizado."""
    N: int = 48            # puntos por direccion x (y usa Ny=N si no se da)
    L: float = 14.0        # longitud del dominio periodico en x: [-L/2, L/2)
    nu: float = 0.8        # coeficiente nu del operador eliptico
    zeta: float = 2.0      # longitud de propagacion
    nz: int = 200          # intervalos de la malla de control (nodos q_0..q_nz)
    sub: int = 2           # s: pasos del adjunto por intervalo (el estado usa 2*s); debe ser par
    kappa: float = 0.0     # peso de la penalizacion int q'^2
    scheme: str = 'rk4'    # 'rk4' (RK4 con factor integrante, orden 4) | 'strang' (split-step, orden 2)
    Ny: int | None = None
    Ly: float | None = None

    @property
    def nx(self): return self.N
    @property
    def ny(self): return self.N if self.Ny is None else self.Ny
    @property
    def lx(self): return self.L
    @property
    def ly(self): return self.L if self.Ly is None else self.Ly
    @property
    def h(self): return self.zeta / self.nz


@lru_cache(maxsize=32)
def grids(cfg: Cfg) -> SimpleNamespace:
    """Mallas espaciales, simbolos de Fourier y elemento de area (cacheado)."""
    nx, ny, lx, ly = cfg.nx, cfg.ny, cfg.lx, cfg.ly
    dx, dy = lx / nx, ly / ny
    x = (np.arange(nx) - nx // 2) * dx
    y = (np.arange(ny) - ny // 2) * dy
    X, Y = np.meshgrid(x, y)                       # arrays [iy, ix]
    kx = 2 * np.pi * sf.fftfreq(nx, d=dx)
    ky = 2 * np.pi * sf.fftfreq(ny, d=dy)
    kxr = 2 * np.pi * sf.rfftfreq(nx, d=dx)
    sig = ky[:, None] ** 2 + kx[None, :] ** 2      # simbolo de -lap (layout fft2)
    sig_r = ky[:, None] ** 2 + kxr[None, :] ** 2   # simbolo de -lap (layout rfft2)
    return SimpleNamespace(x=x, y=y, X=X, Y=Y, sig=sig, sig_r=sig_r, dA=dx * dy,
                           shape=(ny, nx), nu=cfg.nu)


def ell(g, rho, q):
    """Resuelve (-nu lap + q) theta = rho (rho real, q>0 escalar) por FFT real."""
    return sf.irfft2(sf.rfft2(rho) / (g.nu * g.sig_r + q), s=g.shape)


def ip_space(g, a, b):
    """<a,b> = Re int conj(a) b  (producto interno real de L2(R^2), regla de suma)."""
    return float(np.real(np.sum(np.conj(a) * b)) * g.dA)


def simpson_weights(n_pts: int, step: float) -> np.ndarray:
    """Pesos de Simpson compuesto (n_pts impar)."""
    if n_pts % 2 == 0:
        raise ValueError("Simpson requiere un numero impar de puntos (intervalos pares)")
    w = np.ones(n_pts)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    return w * step / 3.0


# ----------------------------------------------------------------------------------------
# Campos iniciales (presets gaussianos)
# ----------------------------------------------------------------------------------------

def gauss_field(cfg: Cfg, A=1.0, w=1.0, x0=0.0, y0=0.0, kx=0.0, ky=0.0, chirp=0.0):
    """u = A exp(-r^2/(2 w^2)) exp(i (kx x + ky y)) exp(i chirp r^2/2),  r^2=(x-x0)^2+(y-y0)^2."""
    g = grids(cfg)
    r2 = (g.X - x0) ** 2 + (g.Y - y0) ** 2
    return (A * np.exp(-r2 / (2 * w ** 2)) * np.exp(1j * (kx * g.X + ky * g.Y))
            * np.exp(0.5j * chirp * r2)).astype(complex)


# Presets con nombre (u0/u1 genericos, NO simetricos, con fase): usados en los tests
PRESETS = {
    'gauss': dict(A=1.0, w=1.0),
    'u0_ref': dict(A=1.5, w=1.0, x0=0.4, y0=-0.3, kx=0.3, ky=-0.2),
    'u1_ref': dict(A=0.9, w=1.1, x0=-0.3, y0=0.2, kx=0.5, ky=0.0),
}


def parse_field(spec: str, cfg: Cfg) -> np.ndarray:
    """spec = ruta a .npy 2D complejo (N x N) | 'preset' | 'preset:clave=valor,...' |
    'gauss:A=1.5,w=1,x0=0.2,...'. Devuelve array complejo (ny, nx)."""
    if spec.endswith('.npy'):
        u = np.load(spec).astype(complex)
        if u.shape != (cfg.ny, cfg.nx):
            raise ValueError(f"{spec}: forma {u.shape} != ({cfg.ny},{cfg.nx})")
        return u
    name, _, rest = spec.partition(':')
    if name not in PRESETS:
        raise ValueError(f"preset desconocido '{name}' (disponibles: {list(PRESETS)})")
    par = dict(PRESETS[name])
    for kv in filter(None, re.split(r'[,;]', rest)):
        k, v = kv.split('=')
        par[k.strip()] = float(v)
    return gauss_field(cfg, **par)


# ----------------------------------------------------------------------------------------
# Control: interpolacion nodal -> malla fina, penalizacion
# ----------------------------------------------------------------------------------------

def n_fine(cfg: Cfg) -> int:
    """Numero de puntos de la malla fina de q: pasos de q = h/(4 s)."""
    return 4 * cfg.sub * cfg.nz + 1


def z_fine(cfg: Cfg) -> np.ndarray:
    return np.linspace(0.0, cfg.zeta, n_fine(cfg))


def z_adj(cfg: Cfg) -> np.ndarray:
    """Malla del adjunto (paso h/s) en la que se devuelve G(z)=<y,theta>."""
    return np.linspace(0.0, cfg.zeta, cfg.sub * cfg.nz + 1)


@lru_cache(maxsize=16)
def interp_matrices(nz: int, sub: int, zeta: float, kind: str):
    """Matriz Phi (n_fine x (nz+1)) tal que q_fina = Phi @ q_nodal, y (cubic) Phid con q'_fina."""
    zn = np.linspace(0.0, zeta, nz + 1)
    zf = np.linspace(0.0, zeta, 4 * sub * nz + 1)
    if kind == 'linear':
        h = zeta / nz
        j = np.minimum((zf / h).astype(int), nz - 1)
        t = zf / h - j
        rows = np.repeat(np.arange(zf.size), 2)
        cols = np.stack([j, j + 1], 1).ravel()
        vals = np.stack([1 - t, t], 1).ravel()
        return sp.csr_matrix((vals, (rows, cols)), shape=(zf.size, nz + 1)), None
    if kind == 'cubic':
        cs = CubicSpline(zn, np.eye(nz + 1), bc_type='not-a-knot', axis=0)
        return cs(zf), cs(zf, 1)
    raise ValueError(f"interpolacion desconocida: {kind}")


@dataclass
class Control:
    """Control evaluado en la malla fina. kind in {'linear','cubic','func'}."""
    qf: np.ndarray                 # q en z_k = k h/(4 s)
    qdf: np.ndarray | None         # q' en la malla fina (None si no se dispone, p.ej. lineal)
    kind: str
    qnodal: np.ndarray | None = None
    pen_nodal: float | None = None  # penalizacion exacta lineal (solo kind='linear')


def make_control(cfg: Cfg, q, interp: str = 'linear', qdot=None) -> Control:
    """q: callable q(z) (array->array) | array nodal (nz+1,) | tupla (z_datos, q_datos).
    qdot: derivada de q (callable) opcional; si q es callable y no se da, se usa dif. central."""
    zf = z_fine(cfg)
    if callable(q):
        qf = np.asarray(q(zf), float)
        if qdot is None:
            e = 1e-6
            qdf = (np.asarray(q(zf + e)) - np.asarray(q(zf - e))) / (2 * e)
        else:
            qdf = np.asarray(qdot(zf), float)
        return Control(qf, qdf, 'func')
    if isinstance(q, tuple):          # datos (z, q) arbitrarios -> interpolante -> malla fina
        zd, qd = (np.asarray(a, float) for a in q)
        o = np.argsort(zd)
        zd, qd = zd[o], qd[o]
        if interp == 'linear':
            qf = np.interp(zf, zd, qd)
            h = np.diff(zd)
            pen = float(np.sum(np.diff(qd) ** 2 / h))   # exacta (afin a trozos en los nodos dados)
            return Control(qf, None, 'linear', pen_nodal=pen)
        cs = CubicSpline(zd, qd, bc_type='not-a-knot')
        return Control(cs(zf), cs(zf, 1), 'cubic')
    qn = np.asarray(q, float)
    if qn.shape != (cfg.nz + 1,):
        raise ValueError(f"q nodal debe tener nz+1={cfg.nz + 1} valores, tiene {qn.shape}")
    Phi, Phid = interp_matrices(cfg.nz, cfg.sub, cfg.zeta, interp)
    qf = Phi @ qn
    qdf = None if Phid is None else Phid @ qn
    return Control(qf, qdf, interp, qnodal=qn)


def penalty(cfg: Cfg, ctrl: Control) -> float:
    """kappa * int q'^2 dz segun la regla del J discreto (ver cabecera)."""
    if cfg.kappa == 0.0:
        return 0.0
    if ctrl.kind == 'linear':
        if ctrl.pen_nodal is not None:
            return cfg.kappa * ctrl.pen_nodal
        return cfg.kappa * float(np.sum(np.diff(ctrl.qnodal) ** 2) / cfg.h)
    if ctrl.qdf is None:
        raise ValueError("falta q' para evaluar la penalizacion")
    w = simpson_weights(ctrl.qf.size, cfg.zeta / (ctrl.qf.size - 1))
    return cfg.kappa * float(np.sum(w * ctrl.qdf ** 2))


# ----------------------------------------------------------------------------------------
# Paso RK4 con factor integrante (sirve para estado y adjunto; h puede ser negativo)
# ----------------------------------------------------------------------------------------

def _if_rk4(a, k1, h, E, E2, N_mid, N_end):
    """Un paso de RK4 con factor integrante para  a_z = Lop a + N(a), Lop = -(i/2)sigma.
    E = exp(Lop h/2), E2 = E^2. k1 = N(a) (ya evaluado). N_mid(ah)/N_end(ah) evaluan N en los
    puntos medio / final del paso (con su q y su estado). Devuelve a(z+h)."""
    k2 = N_mid(E * (a + 0.5 * h * k1))
    k3 = N_mid(E * a + 0.5 * h * k2)
    k4 = N_end(E2 * a + h * E * k3)
    return E2 * a + h / 6.0 * (E2 * k1 + 2.0 * E * (k2 + k3) + k4)


# ----------------------------------------------------------------------------------------
# Estado
# ----------------------------------------------------------------------------------------

def solve_state(cfg: Cfg, ctrl: Control, u0, store: bool = True):
    """Integra el estado (segun cfg.scheme). Devuelve dict con
         uz  : u(zeta);   mass : int|u|^2 en cada paso del estado (paso h/(2s))
         U, TH : (si store) arrays (2 s nz + 1, ny, nx) con u y theta en todos los pasos."""
    if cfg.scheme == 'strang':
        return _solve_state_strang(cfg, ctrl, u0, store)
    if cfg.scheme != 'rk4':
        raise ValueError(f"scheme desconocido: {cfg.scheme}")
    g = grids(cfg)
    nst = 2 * cfg.sub * cfg.nz
    hf = cfg.zeta / nst
    E = np.exp(-0.25j * g.sig * hf)           # exp(-(i/2) sigma hf/2)
    E2 = E * E
    qf = ctrl.qf

    def Nl(ah, q):
        u = sf.ifft2(ah)
        th = ell(g, u.real ** 2 + u.imag ** 2, q)
        return sf.fft2(2j * th * u)

    u = np.array(u0, dtype=complex)
    th = ell(g, np.abs(u) ** 2, qf[0])
    a = sf.fft2(u)
    mass = np.empty(nst + 1)
    mass[0] = np.sum(np.abs(u) ** 2) * g.dA
    if store:
        U = np.empty((nst + 1,) + g.shape, complex)
        TH = np.empty((nst + 1,) + g.shape)
        U[0], TH[0] = u, th
    for i in range(nst):
        k1 = sf.fft2(2j * th * u)
        qm, qe = qf[2 * i + 1], qf[2 * i + 2]
        a = _if_rk4(a, k1, hf, E, E2, lambda ah: Nl(ah, qm), lambda ah: Nl(ah, qe))
        u = sf.ifft2(a)
        th = ell(g, u.real ** 2 + u.imag ** 2, qe)
        mass[i + 1] = np.sum(np.abs(u) ** 2) * g.dA
        if store:
            U[i + 1], TH[i + 1] = u, th
    out = dict(uz=u, mass=mass)
    if store:
        out.update(U=U, TH=TH)
    return out


def _solve_state_strang(cfg: Cfg, ctrl: Control, u0, store: bool = True):
    """Strang split-step (orden 2). mass[m] = int|u|^2 en los nodos del adjunto (paso h/s).
    Guarda U (nodos), V (campo antes del paso no lineal) y THm (theta en el punto medio)."""
    g = grids(cfg)
    nad = cfg.sub * cfg.nz
    ha = cfg.zeta / nad
    E = np.exp(-0.25j * g.sig * ha)
    qf = ctrl.qf
    u = np.array(u0, dtype=complex)
    mass = np.empty(nad + 1)
    mass[0] = np.sum(np.abs(u) ** 2) * g.dA
    if store:
        U = np.empty((nad + 1,) + g.shape, complex)
        V = np.empty((nad,) + g.shape, complex)
        THm = np.empty((nad,) + g.shape)
        U[0] = u
    for n in range(nad):
        v = sf.ifft2(E * sf.fft2(u))
        th = ell(g, v.real ** 2 + v.imag ** 2, qf[4 * n + 2])
        u = sf.ifft2(E * sf.fft2(v * np.exp(2j * th * ha)))
        mass[n + 1] = np.sum(np.abs(u) ** 2) * g.dA
        if store:
            U[n + 1], V[n], THm[n] = u, v, th
    out = dict(uz=u, mass=mass)
    if store:
        out.update(U=U, V=V, THm=THm)
    return out


# ----------------------------------------------------------------------------------------
# Adjunto (con variantes para los controles negativos)
# ----------------------------------------------------------------------------------------

VARIANTS = ('correct', 're', 'amop38', 'amop43')


def solve_adjoint(cfg: Cfg, ctrl: Control, st, u1, variant: str = 'correct'):
    """Integra (p,y) hacia atras desde p(zeta) = u(zeta)-u1. Devuelve (G, p0) con
    G[m] = <y,theta>(z_m) en la malla z_adj(cfg) (paso h/s) y p0 = p(0).
    variant (controles negativos; solo 'correct' es la derivacion buena):
      'correct': p_z=(i/2)lap p+2i th p-2 u y ;  y=ell(+2 Im conj(u)p)
      're'     : igual pero con +2 Re conj(u) p (error de fase)
      'amop38' : p_z=(i/2)lap p+ 2 th p -2 u y ;  y=ell(-2 Re conj(u)p)
      'amop43' : p_z=(i/2)lap p+ 2 th p +2 u y ;  y=ell(-2 Re conj(u)p)"""
    if variant not in VARIANTS:
        raise ValueError(variant)
    if cfg.scheme == 'strang':
        if variant != 'correct':
            raise ValueError("los controles negativos solo estan implementados con scheme='rk4'")
        return _solve_adjoint_strang(cfg, ctrl, st, u1)
    U, TH = st['U'], st['TH']
    g = grids(cfg)
    nad = cfg.sub * cfg.nz
    ha = cfg.zeta / nad
    E = np.exp(0.25j * g.sig * ha)            # exp(Lop*(-ha)/2), Lop=-(i/2)sigma
    E2 = E * E
    qf = ctrl.qf

    def rhs(ah, u, th, q):
        p = sf.ifft2(ah)
        c = np.conj(u) * p
        if variant == 'correct':
            y = ell(g, 2 * c.imag, q); nl = 2j * th * p - 2 * u * y
        elif variant == 're':
            y = ell(g, 2 * c.real, q); nl = 2j * th * p - 2 * u * y
        elif variant == 'amop38':
            y = ell(g, -2 * c.real, q); nl = 2 * th * p - 2 * u * y
        else:
            y = ell(g, -2 * c.real, q); nl = 2 * th * p + 2 * u * y
        return sf.fft2(nl), y

    G = np.empty(nad + 1)
    a = sf.fft2(U[-1] - u1)
    for m in range(nad, 0, -1):
        j = 2 * m                                 # indice del estado (paso h/(2s))
        k1, y = rhs(a, U[j], TH[j], qf[2 * j])
        G[m] = np.sum(y * TH[j]) * g.dA
        a = _if_rk4(a, k1, -ha, E, E2,
                    lambda ah: rhs(ah, U[j - 1], TH[j - 1], qf[2 * (j - 1)])[0],
                    lambda ah: rhs(ah, U[j - 2], TH[j - 2], qf[2 * (j - 2)])[0])
    _, y = rhs(a, U[0], TH[0], qf[0])
    G[0] = np.sum(y * TH[0]) * g.dA
    return G, sf.ifft2(a)


def _solve_adjoint_strang(cfg: Cfg, ctrl: Control, st, u1):
    """Adjunto con Strang: por paso (hacia atras) medio paso lineal, flujo no lineal adjunto
    exacto, medio paso lineal. Devuelve (G, p0) como el adjunto RK4."""
    g = grids(cfg)
    nad = cfg.sub * cfg.nz
    ha = cfg.zeta / nad
    Eb = np.exp(0.25j * g.sig * ha)          # medio paso lineal hacia atras
    qf = ctrl.qf
    U, V, THm = st['U'], st['V'], st['THm']
    p = np.array(U[-1] - u1, dtype=complex)

    def node_G(m, p):
        u = U[m]
        th = ell(g, u.real ** 2 + u.imag ** 2, qf[4 * m])
        c = np.conj(u) * p
        y = ell(g, 2 * c.imag, qf[4 * m])
        return float(np.sum(y * th) * g.dA)

    G = np.empty(nad + 1)
    G[nad] = node_G(nad, p)
    for m in range(nad, 0, -1):
        n = m - 1
        p = sf.ifft2(Eb * sf.fft2(p))
        v, th = V[n], THm[n]
        R = np.exp(-2j * th * ha) * p
        y = ell(g, 2 * (np.conj(v) * R).imag, qf[4 * n + 2])
        p = R + 2.0 * ha * v * y
        p = sf.ifft2(Eb * sf.fft2(p))
        G[n] = node_G(n, p)
    return G, p


# ----------------------------------------------------------------------------------------
# Funcional y gradiente
# ----------------------------------------------------------------------------------------

def evaluate(cfg: Cfg, q, u0, u1, interp: str = 'linear', adjoint: bool = False,
             variant: str = 'correct', qdot=None) -> dict:
    """Evalua J(q) (y opcionalmente el adjunto). q: callable | nodal | (z,q).
    Devuelve dict: J, term, pen, uz, mass, G, ctrl."""
    g = grids(cfg)
    ctrl = make_control(cfg, q, interp, qdot)
    st = solve_state(cfg, ctrl, u0, store=adjoint)
    d = st['uz'] - u1
    term = float(np.sum(np.abs(d) ** 2) * g.dA)
    pen = penalty(cfg, ctrl)
    out = dict(J=term + pen, term=term, pen=pen, uz=st['uz'], mass=st['mass'], ctrl=ctrl)
    if adjoint:
        out['G'], out['p0'] = solve_adjoint(cfg, ctrl, st, u1, variant)
    return out


def J(cfg: Cfg, q, u0, u1, interp: str = 'linear', qdot=None) -> float:
    """Valor del funcional reducido (sin adjunto, sin almacenar el estado)."""
    return evaluate(cfg, q, u0, u1, interp, adjoint=False, qdot=qdot)['J']


def grad_J_nodal(cfg: Cfg, qn, u0, u1, interp: str = 'linear', variant: str = 'correct'):
    """Gradiente del J DISCRETO respecto de los nz+1 valores nodales (incluye bordes; el
    optimizador solo usa los interiores). Devuelve (J, g, info)."""
    if interp not in ('linear', 'cubic'):
        raise ValueError("grad_J_nodal requiere control nodal ('linear' o 'cubic')")
    qn = np.asarray(qn, float)
    out = evaluate(cfg, qn, u0, u1, interp, adjoint=True, variant=variant)
    nad = cfg.sub * cfg.nz
    wa = simpson_weights(nad + 1, cfg.zeta / nad)
    Phi, Phid = interp_matrices(cfg.nz, cfg.sub, cfg.zeta, interp)
    Phia = Phi[::4]
    g_term = -2.0 * (Phia.T @ (wa * out['G']))
    g_pen = np.zeros_like(qn)
    if cfg.kappa != 0.0:
        h = cfg.h
        if interp == 'linear':
            d = np.diff(qn)
            g_pen[:-1] -= 2 * cfg.kappa * d / h
            g_pen[1:] += 2 * cfg.kappa * d / h
        else:
            wf = simpson_weights(out['ctrl'].qf.size, cfg.zeta / (out['ctrl'].qf.size - 1))
            g_pen = 2 * cfg.kappa * (Phid.T @ (wf * (Phid @ qn)))
    return out['J'], np.asarray(g_term + g_pen).ravel(), out


def trapezoid_weights_nodal(cfg: Cfg) -> np.ndarray:
    w = np.full(cfg.nz + 1, cfg.h)
    w[0] = w[-1] = 0.5 * cfg.h
    return w


def grad_J_L2(cfg: Cfg, qn, u0, u1, interp: str = 'linear', variant: str = 'correct'):
    """Gradiente en sentido L2: gradiente nodal / pesos trapezoidales ~ -2G - 2 kappa q''
    (valido en nodos interiores; en los bordes q esta fijo)."""
    Jv, g, info = grad_J_nodal(cfg, qn, u0, u1, interp, variant)
    return Jv, g / trapezoid_weights_nodal(cfg), info


def directional_from_G(cfg: Cfg, G, dq, qdot=None, dqdot=None) -> float:
    """Derivada direccional CONTINUA  -2 int G dq dz + 2 kappa int q' dq' dz para q, dq dados
    como funciones (Simpson en la malla del adjunto y en la malla fina). dq(0)=dq(zeta)=0."""
    za = z_adj(cfg)
    wa = simpson_weights(za.size, za[1] - za[0])
    val = -2.0 * float(np.sum(wa * G * dq(za)))
    if cfg.kappa != 0.0:
        zf = z_fine(cfg)
        wf = simpson_weights(zf.size, zf[1] - zf[0])
        val += 2 * cfg.kappa * float(np.sum(wf * qdot(zf) * dqdot(zf)))
    return val
