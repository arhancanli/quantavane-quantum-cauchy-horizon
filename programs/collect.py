"""usage: python3 collect.py [LAM ...]   Reads the files lines_*.txt for these values of the cosmological constant (default 0.14).
The last line printed is the RESULT line."""
import glob, re, sys

L = [x.rstrip('\n') for f in sorted(glob.glob('**/lines_*.txt', recursive=True)) for x in open(f)]
P, S, Z, bad = {}, {}, {}, []
ZERO = {('0.02', '0'): 1.00135, ('0.02', '2Lam/3'): 1.00128, ('0.06', '0'): 1.00614, ('0.06', '2Lam/3'): 1.00577, ('0.14', '0'): 1.02281, ('0.14', '2Lam/3'): 1.02083}   # Q/M in the paper
for x in L:
    a = re.match(r'POINT Lam (\S+) mass\^2 (\S+) s (\S+) .* K (\S+) identity (\S+) two-temperature (\S+) parts (.*)', x)
    if a: P[a[1], a[2], a[3]] = (float(a[4]), float(a[5]), float(a[6]), [float(v) for v in a[7].split()])
    a = re.match(r'SECOND Lam (\S+) mass\^2 (\S+) s (\S+) K (\S+)', x)
    if a: S[a[1], a[2], a[3]] = float(a[4])
    a = re.match(r'SIGN Lam (\S+) mass\^2 (\S+) changes from - to \+ .* Q/M (\S+) ', x)
    if a: Z.setdefault((a[1], a[2]), []).append(float(a[3]))
    if x.startswith(('SIGN', 'AGREE')): print(x)
LAM, MASS = tuple(sys.argv[1:]) or ('0.14',), ('0', '2Lam/3', '20Lam/3'); N = len(LAM)
if 'CONTROL PASSED' not in L: bad.append('control')
P = {k: v for k, v in P.items() if k[0] in LAM}; S = {k: v for k, v in S.items() if k[0] in LAM}
if len(P) != 45*N or len(S) != 9*N: bad.append('points missing: %d of %d, %d of %d' % (len(P), 45*N, len(S), 9*N))
rel = [abs(v[0]-v[1])/abs(v[0]) for v in P.values()] or [9]; d1 = max(rel)      # true relative differences
few = [abs(v[0]) for v in P.values() if abs(v[0]-v[1]) > 1e-6*abs(v[0])]
d2 = max([abs(S[k]-P[k][0])/abs(S[k]) for k in S if k in P] or [9])      # second.py stops at l = 2; the terms with l > 2 are far smaller
if max(few or [0]) > 1e-9: bad.append('formulas differ by more than 1e-6 at |K| = %.1e' % max(few))
if d1 > 1e-3: bad.append('the two formulas differ by %.1e' % d1)
if d2 > 2e-2: bad.append('the two programs differ by %.1e' % d2)
near = [P[a, m, '0.995'][0] for a in LAM for m in MASS if (a, m, '0.995') in P]
start = [P[a, m, '0.000'][0] for a in LAM for m in MASS[:2] if (a, m, '0.000') in P]
if not (len(near) == 3*N and min(near) > 0): bad.append('K is not positive at s = 0.995 in all cases')
if not (len(start) == 2*N and max(start) < 0): bad.append('K is not negative at Q = M in all cases with mass^2 = 0, 2Lam/3')
if any(len(Z.get(k, [])) != 1 or abs(Z[k][0]-v) > 1e-5 for k, v in ZERO.items() if k[0] in LAM): bad.append('zeros of K differ from the paper')
r = [P[k][2]/P[k][0] for k in P if k[2] == '0.995']
print('two-temperature formula divided by K at s = 0.995: %s' % ' '.join('%.4f' % v for v in r))
print('relative difference of the two formulas below 1e-6 at %d of %d points; largest |K| at the others %.1e' % (len(P)-len(few), len(P), max(few or [0])))
print('RESULT %s; formulas agree to %.1e (true relative difference), programs to %.1e; K < 0 at Q = M in %d of %d cases, K > 0 near the extremal charge in %d of %d (floating point, no error bounds)'
      % ('ALL AS PREDICTED' if not bad else 'NOT AS PREDICTED: '+', '.join(bad), d1, d2, sum(v < 0 for v in start), 2*N, sum(v > 0 for v in near), 3*N))
sys.exit(1 if bad else 0)
