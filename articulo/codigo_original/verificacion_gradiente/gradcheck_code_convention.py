"""Gradient check using the notebooks' convention for arrow 2:
time-reversed variable p~(s) = conj(p(zeta-s)), y~(s) = y(zeta-s),
  i p~_s + 1/2 Lap p~ = Gamma~(s, p~, y~),   nu Lap y~ - q(zeta-s) y~ = Omega~(s, p~),
solved with the integrating factor w = exp(i/2 sigma s) FFT(p~),  w_s = -i mu FFT(Gamma~).
"""
import numpy as np
import gradcheck as G   # reuse grid, state solver, J, parameters

F, Fi, sigma, h, nz, zeta = G.F, G.Fi, G.sigma, G.h, G.nz, G.zeta

def ell(Omega, qz):           # nu Lap psi - q psi = Omega
    return np.real(Fi(-F(Omega) / (G.nu * sigma + qz)))

VARIANTS = {
    # notebook as it is now: Gamma~ = -2i(theta p~ + conj(u) y~), Omega~ = 2 Re(u conj(p~))
    "notebook_actual": (lambda th, u, pt, yt: -2j * (th * pt + np.conj(u) * yt),
                        lambda u, pt: 2 * np.real(u * np.conj(pt))),
    # proposed fix: Gamma~ = -2 theta p~ + 2i conj(u) y~, Omega~ = 2 Im(u p~)
    "corregido":       (lambda th, u, pt, yt: -2 * th * pt + 2j * np.conj(u) * yt,
                        lambda u, pt: 2 * np.imag(u * pt)),
}

def grad(us, gamma, omega):
    ths = [G.ell_solve(np.abs(u) ** 2, G.qfun(n * h)) for n, u in enumerate(us)]
    def R(n_fwd, s, w):        # n_fwd: forward-grid index of z = zeta - s
        mu = np.exp(0.5j * s * sigma)
        pt = Fi(w / mu)
        u, th, qz = us[n_fwd], ths[n_fwd], G.qfun(n_fwd * h)
        yt = ell(omega(u, pt), qz)
        return -1j * mu * F(gamma(th, u, pt, yt))
    def g_at(n_fwd, s, w):
        pt = Fi(w / np.exp(0.5j * s * sigma))
        yt = ell(omega(us[n_fwd], pt), G.qfun(n_fwd * h))
        return G.ip(yt, ths[n_fwd]) * G.dqfun(n_fwd * h)
    H = 2 * h
    w = F(np.conj(us[-1] - G.u1))
    vals = [g_at(nz, 0.0, w)]
    for j in range(nz // 2):
        s, n = j * H, nz - 2 * j
        k1 = R(n, s, w); k2 = R(n - 1, s + H / 2, w + H / 2 * k1)
        k3 = R(n - 1, s + H / 2, w + H / 2 * k2); k4 = R(n - 2, s + H, w + H * k3)
        w = w + H / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        vals.append(g_at(n - 2, s + H, w))
    f = np.array(vals)
    return -2 * H / 3 * (f[0] + f[-1] + 4 * f[1:-1:2].sum() + 2 * f[2:-1:2].sum())

eps = 1e-4
fd = (G.J(eps) - G.J(-eps)) / (2 * eps)
print(f"diferencias finitas      dJ[dq] = {fd:+.8f}")
us = G.forward(0.0)
for name, (gm, om) in VARIANTS.items():
    gv = grad(us, gm, om)
    print(f"{name:16s}         dJ[dq] = {gv:+.8f}   rel.err = {abs(gv - fd) / abs(fd):.2e}")
