"""usage: python3 second.py LAM [small]     Second program for K, no code shared with radial.py and scan.py.
R'' + (w^2 - V) R = 0 as a first-order system for (R, dR/dr*) in the variable r, scipy DOP853, second-order series data next to each horizon."""
import math, sys, time
import numpy as np
from scipy.integrate import solve_ivp, quad_vec
from scipy.optimize import brentq

class Hole2:
    def __init__(s, Lam, Q):
        s.L, s.Q = Lam, Q
        f = s.f; lo = Q*Q/2.0; r0 = brentq(s.df, 0.9*Q*Q, 1.8)      # f has its minimum near r = Q^2 between r_- and r_+
        s.a = brentq(f, lo, r0, xtol=1e-15, rtol=1e-15); s.b = brentq(f, r0, 0.99/math.sqrt(Lam), xtol=1e-15, rtol=1e-15)
        s.c = brentq(f, 0.99/math.sqrt(Lam), 2/math.sqrt(Lam), xtol=1e-15, rtol=1e-15)
        s.k = {q: abs(s.df(q))/2 for q in (s.a, s.b, s.c)}
    def f(s, r): return 1-2/r+s.Q**2/r**2-s.L*r*r/3
    def df(s, r): return 2/r**2-2*s.Q**2/r**3-2*s.L*r/3
    def d2f(s, r): return -4/r**3+6*s.Q**2/r**4-2*s.L/3

def near(b, w, l, m, q, sg, x):
    """R = |x|^(i sg w/f'(q)) (1 + c1 x + c2 x^2) at r = q+x; the constant phase is left out, it is the same for all solutions at one horizon"""
    f1, f2, f3 = b.df(q), b.d2f(q)/2, (12/q**4-24*b.Q**2/q**5)/6; al = 1j*sg*w/f1
    F = np.array([0, f1, f2, f3], complex); Wq = lambda r: l*(l+1)/r**2+b.df(r)/r+m
    W0, W1 = Wq(q), (-2*l*(l+1)/q**3+b.d2f(q)/q-b.df(q)/q**2)
    # f (f R')' + (w^2 - f W) R = 0, coefficients of x^(al+n)
    def L(n, j):   # coefficient of x^(al+n+j) produced by x^(al+n)
        s = al+n; v = sum(F[i]*F[j+2-i]*s*(s-1) for i in range(1, 4) if 1 <= j+2-i <= 3)
        v += sum(F[i]*(j+2-i)*F[j+2-i]*s for i in range(1, 4) if 1 <= j+2-i <= 3)
        return v+(w*w if j == 0 else 0)-(f1*W0 if j == 1 else 0)-(f1*W1+f2*W0 if j == 2 else 0)
    c1 = -L(0, 1)/L(1, 0); c2 = -(L(0, 2)+c1*L(1, 1))/L(2, 0)
    e = np.exp(al*math.log(abs(x))); R = e*(1+c1*x+c2*x*x); dR = e*(al/x*(1+c1*x+c2*x*x)+c1+2*c2*x)
    return np.array([R, b.f(q+x)*dR])

def run(b, w, l, m, r1, r2, y):
    g = lambda r, Y: [Y[1]/b.f(r), (l*(l+1)/r**2+b.df(r)/r+m-w*w/b.f(r))*Y[0]]
    return solve_ivp(g, (r1, r2), np.array(y, complex), method='DOP853', rtol=1e-11, atol=1e-15).y[:, -1]

def split2(b, w, l, m, q, x, Y):
    u, v = near(b, w, l, m, q, 1, x), near(b, w, l, m, q, -1, x); D = u[0]*v[1]-u[1]*v[0]
    return (Y[0]*v[1]-Y[1]*v[0])/D, (u[0]*Y[1]-u[1]*Y[0])/D

def n(b, w, l, m):
    e = 1e-4*(b.b-b.a)
    al, be = split2(b, w, l, m, b.b, e, run(b, w, l, m, b.c-e, b.b+e, near(b, w, l, m, b.c, 1, -e)))
    R2, T2 = split2(b, w, l, m, b.a, e, run(b, w, l, m, b.b-e, b.a+e, near(b, w, l, m, b.b, -1, -e)))
    T, R = 1/al, be/al; co = lambda k: 1/math.tanh(min(300, math.pi*w/k)); ka, kb, kc = b.k[b.a], b.k[b.b], b.k[b.c]
    A = abs(T2)**2
    return abs(T)**2*A*co(kc)+(abs(R)**2*A+abs(R2)**2)*co(kb)+2/math.sinh(min(300, math.pi*w/kb))*(R*T2*R2).real-co(ka)

def K2(b, m, ls=(0, 1, 2), tol=2e-3):
    top = 5*max(b.k.values()); s = 0
    for l in ls:   # w = top x^2
        s += (2*l+1)*quad_vec(lambda x: 2*top*x*top*x*x*n(b, top*x*x, l, m), 1e-3, 1, epsrel=tol, epsabs=1e-10, limit=40)[0]
    return s/(16*math.pi**2*b.a**2)

def main():
    t0 = time.time(); Lam = float(sys.argv[1]); small = 'small' in sys.argv
    r = brentq(lambda r: r*(1-2*Lam*r*r/3)-1, 1.0, 1/math.sqrt(2*Lam)); Qx = r*math.sqrt(1-Lam*r*r)
    if small:
        b = Hole2(Lam, 1.0); print('small', b.a, b.b, b.c, [n(b, w, l, 2*Lam/3) for w, l in ((0.1, 0), (0.1, 1))], 'sec %.2f' % (time.time()-t0)); return
    out = open('lines_second_%.2f.txt' % Lam, 'w')
    for name, m in (('0', 0.0), ('2Lam/3', 2*Lam/3), ('20Lam/3', 20*Lam/3)):
        for s in (0, 0.5, 0.9):
            line = 'SECOND Lam %.2f mass^2 %s s %.3f K %.6e' % (Lam, name, s, K2(Hole2(Lam, 1+s*(Qx-1)), m)); print(line, flush=True); out.write(line+'\n')
    line = 'END second %.2f seconds %.1f' % (Lam, time.time()-t0); print(line); out.write(line+'\n')

if __name__ == '__main__': main()
