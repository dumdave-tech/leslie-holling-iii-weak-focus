"""Point 1 cell check: at one rational point per 2D cell of (x3, K), every root x2 of N in the admissible
interval (1 < x2 < x3, D1 < 0) has M < 0 there (exact: arb isolation + Sturm counts over Q)."""
import pickle, time, flint, sympy as sp
from fractions import Fraction as Fr
from fparse import parse
from cadlib import real_roots
t0 = time.time()
c3 = flint.fmpz_mpoly_ctx.get(('x2', 'x3', 'K'), 'lex'); c2 = flint.fmpz_mpoly_ctx.get(('x3', 'K'), 'lex')
d = pickle.load(open('MN.pkl', 'rb')); M = parse(d['M'], c3); N = parse(d['N'], c3)
D1 = parse('x3*K^2*x2 - x3*K*x2 - K*x2 + x3*x2 - K^3 + 2*K^2 - x3*K', c3)
P = pickle.load(open('p1c.pkl', 'rb')); S = [parse(s, c2, ('x3', 'K')) for s in P['S']]
canon = {}
for f in S:
    if f.degrees()[1] <= 0: continue
    if str(f).startswith('-'): f = -f
    canon[str(f)] = f
S = [f for f in canon.values() if str(f) not in ('K - x3', '-x3 + K')]
br = sorted(P['breaks'])
for (l1, h1), (l2, h2) in zip(br, br[1:]): assert h1 < l2
samples = []; prev = Fr(1)
for lo, hi in br:
    if lo > prev: samples.append((prev + lo)/2)
    prev = hi
samples += [prev + 1, prev*2 + 10]
X = sp.Symbol('X')
def uni(P3, x3, K):
    """univariate rational poly in x2 (sympy Poly over QQ)"""
    co = {}
    for (i, j, k), c in P3.to_dict().items():
        co[int(i)] = co.get(int(i), 0) + sp.Integer(int(c))*sp.Rational(x3.numerator, x3.denominator)**int(j)*sp.Rational(K.numerator, K.denominator)**int(k)
    return sp.Poly(sum(c*X**i for i, c in co.items()), X, domain='QQ')
def R(f): return sp.Rational(f.numerator, f.denominator)
def check(x3, K):
    D = uni(D1, x3, K); a1, a0 = [Fr(int(c.p), int(c.q)) for c in D.all_coeffs()]
    lo, hi = Fr(1), x3
    if a1 > 0: hi = min(hi, -a0/a1)
    elif a1 < 0: lo = max(lo, -a0/a1)
    if lo >= hi: return 0, 0
    Nx = uni(N, x3, K); Mx = uni(M, x3, K)
    assert sp.gcd(Nx, Nx.diff(X)).degree() == 0
    if Nx.count_roots(R(lo), R(hi)) == 0: return 1, 0
    den = sp.ilcm(*[c.q for c in Nx.all_coeffs()])
    roots = real_roots([int(c*den) for c in reversed(Nx.all_coeffs())])
    nr = 0
    for l, h in roots:
        if h <= lo or l >= hi: continue
        assert lo < l and h < hi, 'root interval straddles boundary'
        for _ in range(200):
            if Mx.count_roots(R(l), R(h)) == 0: break
            m = (l + h)/2; v = Nx.eval(R(m))
            if v == 0: raise Exception('rational root')
            if (v > 0) == (Nx.eval(R(l)) > 0): l = m
            else: h = m
        else: return 'FAIL-refine', (x3, K)
        if not Mx.eval(R(l)) < 0: return 'FAIL', (float(x3), float(K), float(l))
        nr += 1
    return 1, nr
ncell = adm = roots = fails = 0
for x3 in samples:
    kb = []
    for f in S:
        co = {}
        for (i, j), c in f.to_dict().items(): co[int(j)] = co.get(int(j), Fr(0)) + int(c)*x3**int(i)
        deg = max(co); coef = [co.get(j, Fr(0)) for j in range(deg+1)]
        g = sp.Poly(sum(R(c)*X**j for j, c in enumerate(coef)), X, domain='QQ')
        if g.degree() <= 0: continue
        g = sp.Poly(sp.sqf_part(g.as_expr()), X, domain='QQ'); dd = sp.ilcm(*[c.q for c in g.all_coeffs()])
        kb += [iv for iv in real_roots([int(c*dd) for c in reversed(g.all_coeffs())]) if iv[1] > x3]
    kb.sort()
    ok = all(h1 < l2 for (l1, h1), (l2, h2) in zip(kb, kb[1:]))
    if not ok: print('K overlap at x3', float(x3)); fails += 1; continue
    ks = []; prev = x3
    for lo, hi in kb:
        if lo > prev: ks.append((prev + lo)/2)
        prev = max(prev, hi)
    ks += [prev + 1, prev*2 + 10]
    for K in ks:
        ncell += 1; r = check(x3, K)
        if isinstance(r[0], str): fails += 1; print(r, flush=True); continue
        adm += r[0]; roots += r[1]
print(f'x3 samples {len(samples)}, cells {ncell}, admissible {adm}, roots of N checked {roots}, failures {fails}, {time.time()-t0:.0f}s')
