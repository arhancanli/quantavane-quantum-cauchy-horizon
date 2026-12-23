"""Two examples of the paper. Floating point, no error bounds.
1) Curvature coupling xi.
T_ab(xi) = T_ab(minimal) - xi nabla_a nabla_b Phi^2 + (terms without VV component), m = mu^2 + 4 xi Lam.
If <Phi^2> = F1 r* + O(1) at the Cauchy horizon, F1 = sum (2l+1) e_l/(8 pi r_-^2), e_l = lim_{w->0} w n_l(w), then K changes by -xi k_- F1/2.
2) Elementary bound (Corollary 6): int w tau_0 (c_c - c_+) dw against k_-^2/12 at (r_-,r_+,r_c) = (0.95,1,2), for m = 0 and m = 2 Lam/3.
The bound is larger than zero in the first case and says nothing in the second."""
import math, sys
from radial import *
from scan import K

LMAX = 1
def shift(b, m, xi, w=1e-3):
    e = [w*direct(b, w, scattering(b, w, l, m)) for l in range(LMAX+1)]
    h = [w/2*direct(b, w/2, scattering(b, w/2, l, m)) for l in range(LMAX+1)]     # half the frequency: checks that the limit is reached
    F = sum((2*l+1)*v for l, v in enumerate(h))/(8*math.pi*b.rm**2)
    return -xi*b.km*F/2, max(abs(x/y-1) for x, y in zip(e[:1], h[:1]))

bad = False
for hole, m, name in (((0.7, 1.0, 2.2), 0.3, 'm = 0.3'), ((0.7, 1.0, 4.0), None, 'm = 2 Lam/3'), ((0.95, 1.0, 4.0), None, 'm = 2 Lam/3')):
    b = Hole(*hole); mm = m if m is not None else 2*b.Lam/3; xi = 1/6
    k = K(b, mm, lmax=LMAX, both=False)[0]; s, err = shift(b, mm, xi)
    print('hole %s %s xi 1/6 mu^2 %.4f: K %.4e  shift %.4e  sum %.4e  (change of e_0 when w is halved %.1e)' % (hole, name, mm-4*xi*b.Lam, k, s, k+s, err))
    if m is not None: bad |= not (k > 0 and k+s < 0)
    else: bad |= not (abs(s) < abs(k) and k*(k+s) > 0)
b = Hole(0.95, 1.0, 2.0)
for m, name, want in ((0.0, '0', True), (2*b.Lam/3, '2 Lam/3', False)):
    v = sum(g*w*abs(scattering(b, w, 0, m)[0])**2*(coth(math.pi*w/b.kc)-coth(math.pi*w/b.kp)) for w, g in nodes(b, 6, 10))
    print('hole (0.95, 1, 2) m = %s: integral for l = 0 %.4e  k_-^2/12 = %.4e' % (name, v, b.km**2/12)); bad |= (v > b.km**2/12) != want
print('RESULT examples: ' + ('NOT AS STATED' if bad else 'the shift reverses the sign at the first hole only; the elementary bound is positive for m = 0 and not for m = 2 Lam/3'))
sys.exit(1 if bad else 0)
