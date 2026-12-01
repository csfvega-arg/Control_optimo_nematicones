"""Chequeo independiente (Grupo 2, matematico revisor) de la deduccion del adjunto.
Version 1D transversal (la estructura del sistema adjunto no depende de la dimension).
Estado:  u_z = (i/2) u_xx + 2 i u th ,  (-nu d_xx + q) th = |u|^2.
Se compara  dJ[dq] (kappa=0) por diferencias finitas centradas con  -2 int <y,th> dq dz,
donde p, y resuelven distintas variantes del adjunto:
  'derivado' : p_z = (i/2)p_xx + 2 i th p - 2 u y ,  (-nu d_xx+q) y = +2 Im(conj(u) p)
  'AMOP38'   : p_z = (i/2)p_xx + 2 th p - 2 u y   ,  (-nu d_xx+q) y = -2 Re(conj(u) p)
  'AMOP43'   : p_z = (i/2)p_xx + 2 th p + 2 u y   ,  (-nu d_xx+q) y = -2 Re(conj(u) p)
  'derivado_Re': como 'derivado' pero con Re(conj(u)p) en lugar de Im (error de conjugado/fase)
Integrador: factor integrante + RK4. Estado guardado en pasos h/2, adjunto con paso h.
"""
import numpy as np
N, L = 256, 24.0
x = (np.arange(N) - N//2) * (L/N); dx = L/N
k = 2*np.pi*np.fft.fftfreq(N, d=dx); sig = k**2
nu, zeta = 0.8, 1.5
nz = 300; h = zeta/nz
F, Fi = np.fft.fft, np.fft.ifft
q  = lambda z, e=0.0: 1.2 + 0.4*np.cos(1.7*z) + e*np.sin(2.1*z)*z      # dq(0)=0
dq = lambda z: np.sin(2.1*z)*z
u0 = 1.5*np.exp(-(x-0.4)**2/2)*(1+0.3j*x)
u1 = 0.9*np.exp(-(x+0.3)**2/1.5)*np.exp(0.5j*x)
ip = lambda a, b: np.real(np.sum(np.conj(a)*b))*dx
def ell(rhs, qz): return np.real(Fi(F(rhs)/(nu*sig+qz)))

def forward(e):
    hh = h/2
    def rhs(z, w):
        u = Fi(np.exp(-0.5j*sig*z)*w)
        th = ell(np.abs(u)**2, q(z, e))
        return np.exp(0.5j*sig*z)*F(2j*u*th)
    w = F(u0); us = [u0.copy()]
    for n in range(2*nz):
        z = n*hh
        k1 = rhs(z, w); k2 = rhs(z+hh/2, w+hh/2*k1); k3 = rhs(z+hh/2, w+hh/2*k2); k4 = rhs(z+hh, w+hh*k3)
        w = w + hh/6*(k1+2*k2+2*k3+k4)
        us.append(Fi(np.exp(-0.5j*sig*(z+hh))*w))
    return us
def J(e):
    u = forward(e)[-1]; return ip(u-u1, u-u1)

def grad(us, var):
    ths = [ell(np.abs(u)**2, q(n*h/2)) for n, u in enumerate(us)]
    def yof(p, m):
        c = np.conj(us[m])*p
        s = 2*np.imag(c) if var == 'derivado' else -2*np.real(c) if var != 'derivado_Re' else 2*np.real(c)
        return ell(s, q(m*h/2))
    def nl(p, m):
        u, th, y = us[m], ths[m], yof(p, m)
        return {'derivado': 2j*th*p - 2*u*y, 'derivado_Re': 2j*th*p - 2*u*y,
                'AMOP38': 2*th*p - 2*u*y, 'AMOP43': 2*th*p + 2*u*y}[var]
    def rhsW(m, W):
        z = m*h/2
        p = Fi(np.exp(-0.5j*sig*z)*W)
        return np.exp(0.5j*sig*z)*F(nl(p, m))
    W = np.exp(0.5j*sig*zeta)*F(us[-1]-u1)
    f = np.zeros(nz+1)
    def rec(n, W):
        m = 2*n; p = Fi(np.exp(-0.5j*sig*m*h/2)*W)
        f[n] = ip(yof(p, m), ths[m])*dq(n*h)
    rec(nz, W)
    for n in range(nz, 0, -1):
        m = 2*n
        k1 = rhsW(m, W); k2 = rhsW(m-1, W-h/2*k1); k3 = rhsW(m-1, W-h/2*k2); k4 = rhsW(m-2, W-h*k3)
        W = W - h/6*(k1+2*k2+2*k3+k4); rec(n-1, W)
    simpson = h/3*(f[0]+f[-1]+4*f[1:-1:2].sum()+2*f[2:-1:2].sum())
    return -2*simpson

if __name__ == '__main__':
    e = 1e-4; fd = (J(e)-J(-e))/(2*e)
    print(f"J = {J(0):.10f}   dJ (dif. finitas) = {fd:+.8f}")
    us = forward(0.0)
    for v in ['derivado', 'derivado_Re', 'AMOP38', 'AMOP43']:
        G = grad(us, v); print(f"{v:12s} dJ = {G:+.8f}  err.rel = {abs(G-fd)/abs(fd):.2e}")
