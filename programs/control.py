"""Controls. 1) numbers read off published figures. 2) with the wrong sign of the interference term the two formulas must disagree."""
import sys
from radial import *
from scan import K

out = open('lines_control.txt', 'w'); ok = True
def say(s): print(s, flush=True); out.write(s+'\n')

b = Hole(1.95, 2.0, 100.0); m = 2*b.Lam/3
for w, ref in ((0.003, 8.9e-8), (0.005, 1.28e-7), (0.010, 4.9e-8)):      # arXiv 1912.06047, figure 10, l = 0, conformal coupling
    v = w*direct(b, w, scattering(b, w, 0, m)); good = abs(v/ref-1) < 0.03; ok &= good
    say('CONTROL figure 10 of 1912.06047: w %.3f  w n_0 = %.4e  read from the figure %.3e  %s' % (w, v, ref, 'agrees' if good else 'DOES NOT AGREE'))
for w in (0.005, 0.010):                                                  # text there: w n_1 "of order 10^-15"
    S = scattering(b, w, 1, m); v, u = w*direct(b, w, S), w*identity(b, w, 1, m, S); good = 2e-16 < u < 5e-15 and abs(v/u-1) < 0.05; ok &= good
    say('CONTROL same hole: w %.3f  w n_1 = %.4e, identity %.4e, text: of order 10^-15  %s' % (w, v, u, 'agrees' if good else 'DOES NOT AGREE'))
for name, Lam, Q, m, ref, bar in (('5b', 0.14, 1.0, 0.28/3, -2.5e-6, 1.5e-7), ('5b', 0.14, 0.9945, 0.28/3, -3.25e-6, 1.5e-7),
                                  ('5a', 0.14, 1.0, 0.0, -1.85e-5, 1.0e-6), ('6', 0.02, 0.97, 0.0, -7.3e-6, 5e-7)):   # arXiv 2006.10991, M = 1
    v = K(from_charge(Lam, Q), m, both=False)[0]; good = abs(v-ref) < bar; ok &= good
    say('CONTROL figure %s of 2006.10991: Lam %.2f Q %.4f  K = %.4e  read from the figure %.3e +- %.1e  %s' % (name, Lam, Q, v, ref, bar, 'agrees' if good else 'DOES NOT AGREE'))
b = from_charge(0.14, 1.0); S = scattering(b, 0.1, 0, 0.0); u = identity(b, 0.1, 0, 0.0, S)
right, wrong = abs(direct(b, 0.1, S)/u-1), abs(direct(b, 0.1, S, flip=True)/u-1); good = right < 1e-8 and wrong > 1e-2; ok &= good
say('CONTROL wrong sign of the interference term: relative difference %.2e (right sign %.2e)  %s' % (wrong, right, 'fails as it must' if good else 'NOT DETECTED'))
say('CONTROL %s' % ('PASSED' if ok else 'FAILED')); sys.exit(0 if ok else 1)
