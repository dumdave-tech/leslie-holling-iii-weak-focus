"""Check one exact rational sample point in every full-dimensional cell of the (x3, K) decomposition."""
import pickle, time, sys, sympy as sp, flint
MODE = sys.argv[1] if len(sys.argv) > 1 else "low"
from fractions import Fraction as Fr
from cadlib import real_roots
t0 = time.time()
d = pickle.load(open('cad2.pkl', 'rb')); b = pickle.load(open('cad2b.pkl', 'rb'))
p, q, K = sp.symbols('x2 x3 K', positive=True)
N, D1, T = d['N'], d['D1'], d['T']
S = [sp.sympify(s.replace('^', '**')) for s in b['S']]
S = [f.subs({sp.Symbol('x3'): q, sp.Symbol('K'): K}) for f in S]
canon = {}
for f in S:
    P = sp.Poly(f, q, K)
    if P.LC() < 0: P = -P
    canon[str(P.as_expr())] = P.as_expr()
S = [f for f in canon.values() if sp.expand(f - (K - q)) != 0]
print('distinct 2D polys (excluding K - x3):', len(S))
br = sorted(iv for iv in b['breaks'] if iv[1] > 1) if MODE == 'low' else sorted(iv for iv in b['breaks'] if iv[1] > 0 and iv[0] < 1)
for (l1, h1), (l2, h2) in zip(br, br[1:]):
    assert h1 < l2, ('overlapping isolating intervals', float(l1), float(l2))
pts = [1] + [x for iv in br for x in iv]
xs = []
cuts = [Fr(1)] + [Fr(0)]*0
lst = [Fr(1)]
for lo, hi in br: lst += [lo, hi]
# sample strictly between consecutive breakpoints (and after the last)
samples = []
edges = [Fr(1)] + [iv for iv in br]
if MODE == 'low':
    prev = Fr(1)
    for lo, hi in br:
        if lo > prev: samples.append((prev + lo)/2)
        prev = hi
    samples.append(prev + 1); samples.append(prev*2 + 10)
else:
    pts = [Fr(0)] + [x for iv in br for x in iv] + [Fr(1)]
    for lo, hi in zip(pts[0::2], pts[1::2]):
        if lo < hi and 0 <= lo and hi <= 1: samples.append((lo + hi)/2)
print('x3 samples:', len(samples), flush=True)
Nq = sp.Poly(N, p, q, K)
def check(x3s, Ks):
    D1s = sp.Poly(D1.subs({q: x3s, K: Ks}), p); Ts = sp.Poly(T.subs({q: x3s, K: Ks}), p)
    lo, hi = (Fr(1), Fr(x3s)) if MODE == 'low' else (Fr(x3s), Fr(1))
    for P in ((D1s, Ts) if MODE == 'low' else (D1s,)):     # a x2 + c < 0
        a_, c_ = [Fr(str(t)) for t in P.all_coeffs()] if P.degree() == 1 else (Fr(0), Fr(str(P.all_coeffs()[-1])))
        if a_ > 0: hi = min(hi, -c_/a_)
        elif a_ < 0: lo = max(lo, -c_/a_)
        elif c_ >= 0: return 'empty'
    if lo >= hi: return 'empty'
    Nx = sp.Poly(N.subs({q: x3s, K: Ks}), p)
    lo_s, hi_s = sp.Rational(lo.numerator, lo.denominator), sp.Rational(hi.numerator, hi.denominator)
    n = Nx.count_roots(lo_s, hi_s) - (Nx.eval(lo_s) == 0) - (Nx.eval(hi_s) == 0)
    mid = (lo_s + hi_s)/2
    if n == 0 and Nx.eval(mid) < 0: return 'ok'
    return ('FAIL', n, Nx.eval(mid))
ncell = nonempty = fails = 0
for x3s in samples:
    x3r = sp.Rational(x3s.numerator, x3s.denominator)
    kb = []
    for f in S:
        g = sp.Poly(f.subs(q, x3r), K)
        if g.degree() <= 0: continue
        g = sp.Poly(sp.sqf_part(g.as_expr()), K)
        den = sp.ilcm(*[c.q for c in g.all_coeffs()]); co = [int(c*den) for c in reversed(g.all_coeffs())]
        kb += [iv for iv in real_roots(co) if iv[1] > (x3s if MODE == 'low' else 1)]
    kb.sort()
    for (l1, h1), (l2, h2) in zip(kb, kb[1:]):
        if not h1 < l2: kb = None; break
    if kb is None: print('overlap in K at x3=', float(x3s)); fails += 1; continue
    ks = []; prev = Fr(x3s) if MODE == 'low' else Fr(1)
    for lo, hi in kb:
        if lo > prev: ks.append((prev + lo)/2)
        prev = max(prev, hi)
    ks += [prev + 1, prev*2 + 10]
    for Ks in ks:
        ncell += 1
        r = check(x3r, sp.Rational(Ks.numerator, Ks.denominator))
        if r == 'ok': nonempty += 1
        elif r != 'empty': fails += 1; print('FAIL at', float(x3s), float(Ks), r, flush=True)
print(f'cells checked {ncell}, admissible (nonempty x2-interval) {nonempty}, failures {fails}, {time.time()-t0:.0f}s')
