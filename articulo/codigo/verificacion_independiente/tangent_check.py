"""Chequeo independiente (matematico G1): identidad adjunta con el modelo tangente, 1D transversal.
Estado: u_z = (i/2)u_xx + 2i th u, (-nu d2 + q) th = |u|^2.
Tangente: v_z = (i/2)v_xx + 2i th v + 2i u w, (-nu d2+q) w = 2Re(conj(u) v) - th dq.
Adjunto: p_z = (i/2)p_xx + 2i th p - 2 u y, (-nu d2+q) y = 2 Im(conj(u) p), p(zeta)=u(zeta)-u1.
Identidad: <p(zeta), v(zeta)> = - int <y,th> dq dz.   Todo integrado como un unico sistema aumentado
hacia adelante (u,v) y hacia atras (u,p,acumulador) con RK4 clasico sobre la forma con factor integrante.
"""
import numpy as np
N, L = 128, 30.0
x = (np.arange(N)-N//2)*(L/N); dx = L/N
k = 2*np.pi*np.fft.fftfreq(N, d=dx); sig = k**2
nu, zeta, nz = 3.0, 1.5, 3000
h = zeta/nz
q  = lambda z: 1.2 + 0.4*np.cos(2*z)
dq = lambda z: z*np.exp(-z) + 0.3*np.sin(3*z)
F, Fi = np.fft.fft, np.fft.ifft
ell = lambda rhs, qz: np.real(Fi(F(rhs)/(nu*sig+qz)))
ip = lambda a,b: np.real(np.sum(np.conj(a)*b))*dx
u0 = 1.3*np.exp(-(x-0.7)**2/3)*np.exp(0.4j*x)
u1 = 0.9*np.exp(-(x+0.5)**2/2)*(1+0.3j*x)

def rk4(f, zz, Y, hh):
    k1=f(zz,Y); k2=f(zz+hh/2,Y+hh/2*k1); k3=f(zz+hh/2,Y+hh/2*k2); k4=f(zz+hh,Y+hh*k3)
    return Y+hh/6*(k1+2*k2+2*k3+k4)

def fwd_rhs(eps):
    def f(z, Y):
        E = np.exp(-0.5j*sig*z)
        u = Fi(E*Y[0]); v = Fi(E*Y[1])
        qz = q(z)+eps*dq(z)
        th = ell(np.abs(u)**2, qz)
        w = ell(2*np.real(np.conj(u)*v) - th*dq(z), qz)
        return np.array([F(2j*u*th)/E, F(2j*th*v+2j*u*w)/E])
    return f

def forward(eps=0.0):
    Y = np.array([F(u0), np.zeros(N, complex)])
    f = fwd_rhs(eps)
    for n in range(nz): Y = rk4(f, n*h, Y, h)
    E = np.exp(-0.5j*sig*zeta)
    return Fi(E*Y[0]), Fi(E*Y[1])

uz, vz = forward()
J = lambda eps: (lambda uu: ip(uu-u1,uu-u1))(forward(eps)[0])
eps=1e-5
fd = (J(eps)-J(-eps))/(2*eps)
tang = 2*ip(uz-u1, vz)

# backward: integrate (u, p, acc) from zeta to 0 jointly: acc' = <y,th> dq
def bwd(z, Y):
    E = np.exp(-0.5j*sig*z)
    u = Fi(E*Y[0]); p = Fi(E*Y[1])
    th = ell(np.abs(u)**2, q(z))
    y = ell(2*np.imag(np.conj(u)*p), q(z))
    out = np.zeros_like(Y)
    out[0] = F(2j*u*th)/E
    out[1] = F(2j*th*p - 2*u*y)/E
    out[2,0] = ip(y, th)*dq(z)
    return out
E = np.exp(-0.5j*sig*zeta)
Y = np.zeros((3,N), complex); Y[0]=F(uz)/E; Y[1]=F(uz-u1)/E
for n in range(nz): Y = rk4(bwd, zeta-n*h, Y, -h)
integral = -np.real(Y[2,0])      # acc(0)-acc(zeta) = -int_0^zeta
adj = -2*integral
print("u(0) recuperado al retroceder: err =", np.max(np.abs(Fi(Y[0])-u0)))
print(f"FD       J'[dq] = {fd:+.10f}")
print(f"tangente J'[dq] = {tang:+.10f}  rel.err vs FD {abs(tang-fd)/abs(fd):.2e}")
print(f"adjunto  J'[dq] = {adj:+.10f}  rel.err vs tangente {abs(adj-tang)/abs(tang):.2e}")
