"""usage: python3 scan.py LAM [small]     M = 1, LAM = cosmological constant
K = sum_l (2l+1) int_0^inf w n_l(w) dw / (16 pi^2 r_-^2),  <T_VV> ~ (K/k_-^2) V^-2 at the Cauchy horizon.
Scan of the charge from Q = M (k_+ = k_c there) to the extremal charge, for three field masses, and search for the zero of K."""
import math, sys, time
from radial import *

def K(b, m, lmax=2, per=10, both=True, top=6):
    """K from the printed formula, K from the identity, two-temperature formula, parts for each l"""
    D, I, P = [0.0]*(lmax+1), [0.0]*(lmax+1), 0.0
    for w, g in nodes(b, top, per):
        for l in range(lmax+1):
            S = scattering(b, w, l, m); D[l] += (2*l+1)*g*w*direct(b, w, S)
            if both: I[l] += (2*l+1)*g*w*identity(b, w, l, m, S)
            P += (2*l+1)*g*w*abs(S[0])**2*(coth(math.pi*w/b.kc)-coth(math.pi*w/b.kp))
    N = 16*math.pi**2*b.rm**2
    return sum(D)/N, sum(I)/N, P/N, [v/N for v in (I if both else D)]

def main():
    t0 = time.time(); Lam = float(sys.argv[1]); small = 'small' in sys.argv
    out = open('lines_scan_%.2f.txt' % Lam, 'w')
    def say(s): print(s, flush=True); out.write(s+'\n'); out.flush()
    Qx = extremal_charge(Lam); say('Lam %.2f  extremal charge %.8f' % (Lam, Qx))
    grid = [0, 0.9] if small else [0, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .95, .98, .99, .995]
    worst = 0.0
    for name, m in (('0', 0.0), ('2Lam/3', 2*Lam/3), ('20Lam/3', 20*Lam/3))[:1 if small else 3]:
        val = []; opt = dict(lmax=0, per=2, top=3) if small else dict(lmax=5 if name == '20Lam/3' else 2)
        for s in grid:
            b = from_charge(Lam, 1+s*(Qx-1)); d, i, p, parts = K(b, m, **opt); val.append((s, d))
            e = abs(d-i)/max(abs(d), 1e-300); worst = max(worst, e)
            say('POINT Lam %.2f mass^2 %s s %.3f Q %.7f r- %.5f r+ %.5f rc %.4f k- %.5f k+ %.5f kc %.5f K %.6e identity %.6e two-temperature %.6e parts %s'
                % (Lam, name, s, b.Q/b.M, b.rm, b.rp, b.rc, b.km, b.kp, b.kc, d, i, p, ' '.join('%.2e' % v for v in parts)))
        ch = [(x, y) for x, y in zip(val, val[1:]) if (x[1] > 0) != (y[1] > 0)]
        if not ch: say('SIGN Lam %.2f mass^2 %s no change, sign %s' % (Lam, name, '+' if val[0][1] > 0 else '-'))
        for (lo, vlo), (hi, vhi) in ch:
            for _ in range(2 if small else 14):
                c = (lo+hi)/2; v = K(from_charge(Lam, 1+c*(Qx-1)), m, both=False, **opt)[0]
                if (v > 0) == (vlo > 0): lo = c
                else: hi = c
            b = from_charge(Lam, 1+(lo+hi)/2*(Qx-1))
            say('SIGN Lam %.2f mass^2 %s changes from %s to %s at s %.4f Q/M %.7f k+/kc %.4f k-/kc %.4f' % (Lam, name, *('+' if v > 0 else '-' for v in (vlo, vhi)), (lo+hi)/2, b.Q/b.M, b.kp/b.kc, b.km/b.kc))
    say('AGREE Lam %.2f printed formula against identity, largest relative difference %.2e' % (Lam, worst))
    say('END Lam %.2f seconds %.1f' % (Lam, time.time()-t0))

if __name__ == '__main__': main()
