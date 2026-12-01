"""Gradient check for the nematicon optimal control problem.

State:   i u_z + 1/2 Lap u + 2 u theta = 0,   (-nu Lap + q(z)) theta = |u|^2,  u(0)=u0
Cost:    J(q) = ||u(zeta) - u1||^2   (kappa = 0 to isolate the terminal term)

Compares the finite-difference directional derivative of J in direction dq
(dq(0) = 0) against  -2 int_0^zeta <y, theta>_{L2} dq dz  computed with
several candidate costate systems.
"""
import numpy as np

# ---------------- discretization ----------------
N, Lx = 64, 20.0
x = (np.arange(N) - N // 2) * (Lx / N)
X, Y = np.meshgrid(x, x, indexing="ij")
dA = (Lx / N) ** 2
k = 2 * np.pi * np.fft.fftfreq(N, d=Lx / N)
KX, KY = np.meshgrid(k, k, indexing="ij")
sigma = KX**2 + KY**2          # symbol of -Lap

nu, zeta = 1.0, 2.0
nz = 800                        # forward steps (h); backward uses H = 2h
h = zeta / nz

def qfun(z, eps=0.0):
    return 1.0 + 0.3 * np.sin(z) + eps * dqfun(z)

def dqfun(z):
    return np.sin(1.3 * z)      # dq(0) = 0

u0 = 1.6 * np.exp(-((X - 0.5) ** 2 + Y**2) / 2.0) * (1 + 0.2 * Y)
u1 = 1.0 * np.exp(-(X**2 + (Y - 0.4) ** 2) / 3.0) * np.exp(0.3j * X)

ip = lambda a, b: np.real(np.sum(np.conj(a) * b)) * dA      # <a,b> = Re int conj(a) b
F, Fi = np.fft.fft2, np.fft.ifft2

def ell_solve(rhs, qz):
    """Solve (-nu Lap + q) psi = rhs (real)."""
    return np.real(Fi(F(rhs) / (nu * sigma + qz)))

# ---------------- forward state (integrating-factor RK4) ----------------
def forward(eps):
    def rhs(z, w):
        E = np.exp(-0.5j * sigma * z)
        u = Fi(E * w)
        th = ell_solve(np.abs(u) ** 2, qfun(z, eps))
        return np.exp(0.5j * sigma * z) * F(2j * u * th)
    w = F(u0)
    us = [u0.copy()]
    for n in range(nz):
        z = n * h
        k1 = rhs(z, w)
        k2 = rhs(z + h / 2, w + h / 2 * k1)
        k3 = rhs(z + h / 2, w + h / 2 * k2)
        k4 = rhs(z + h, w + h * k3)
        w = w + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        us.append(Fi(np.exp(-0.5j * sigma * (z + h)) * w))
    return us

def J(eps):
    uz = forward(eps)[-1]
    return ip(uz - u1, uz - u1)

# ---------------- backward costate (RK4 with step H = 2h on stored state) ----
def costate_gradient(us, variant):
    """Integrate p backward from p(zeta) = u(zeta) - u1, return
    G = -2 int <y,theta> dq dz  (Simpson on the H-grid)."""
    ths = [ell_solve(np.abs(u) ** 2, qfun(n * h)) for n, u in enumerate(us)]

    def y_of(p, n):
        u, qz = us[n], qfun(n * h)
        if variant == "derived":       # (-nu Lap + q) y = 2 Im(conj(u) p)
            return ell_solve(2 * np.imag(np.conj(u) * p), qz)
        else:                          # (-nu Lap + q) y = -2 Re(conj(u) p)  [paper 38c/44f]
            return ell_solve(-2 * np.real(np.conj(u) * p), qz)

    def pz(n, p):
        """dp/dz at grid index n, *excluding* the i/2 Lap p term."""
        u, th, y = us[n], ths[n], y_of(p, n)
        if variant == "derived":       # p_z = i/2 Lap p + 2 i theta p - 2 u y
            return 2j * th * p - 2 * u * y
        if variant == "paper_44d":     # i p_z = -1/2 Lap p + 2 i p theta + 2 i u y
            return 2 * th * p + 2 * u * y
        if variant == "paper_38a":     # p_z = i/2 Lap p + 2 theta p - 2 u y
            return 2 * th * p - 2 * u * y
        raise ValueError(variant)

    # integrating factor: p_hat = exp(-i/2 sigma z) W
    def rhsW(n, W):
        z = n * h
        p = Fi(np.exp(-0.5j * sigma * z) * W)
        return np.exp(0.5j * sigma * z) * F(pz(n, p))

    H = 2 * h
    nZ = nz
    W = np.exp(0.5j * sigma * zeta) * F(us[-1] - u1)
    integrand = {}
    def record(n, W):
        p = Fi(np.exp(-0.5j * sigma * n * h) * W)
        integrand[n] = ip(y_of(p, n), ths[n]) * dqfun(n * h)
    record(nZ, W)
    for n in range(nZ, 0, -2):         # step from z_n to z_{n-2}
        k1 = rhsW(n, W)
        k2 = rhsW(n - 1, W - H / 2 * k1)
        k3 = rhsW(n - 1, W - H / 2 * k2)
        k4 = rhsW(n - 2, W - H * k3)
        W = W - H / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        record(n - 2, W)
    f = np.array([integrand[n] for n in range(0, nZ + 1, 2)])
    simpson = H / 3 * (f[0] + f[-1] + 4 * f[1:-1:2].sum() + 2 * f[2:-1:2].sum())
    return -2 * simpson

if __name__ == "__main__":
    eps = 1e-4
    fd = (J(eps) - J(-eps)) / (2 * eps)
    print(f"J(q)                          = {J(0.0):.10f}")
    print(f"finite difference  dJ(q)[dq]  = {fd:+.8f}")
    us = forward(0.0)
    for v in ["derived", "paper_44d", "paper_38a"]:
        G = costate_gradient(us, v)
        print(f"adjoint '{v:10s}'  dJ(q)[dq]  = {G:+.8f}   rel.err = {abs(G - fd) / abs(fd):.2e}")
