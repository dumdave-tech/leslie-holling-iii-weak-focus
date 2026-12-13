"""2D cylindrical decomposition in (x3, K) for Point 2; check one exact sample per full-dimensional cell."""
import pickle, time, itertools, sympy as sp, flint
from fractions import Fraction as Fr
t0 = time.time()
d = pickle.load(open('cad2.pkl', 'rb'))
p, q, K = sp.symbols('x2 x3 K', positive=True)
ctx = flint.fmpz_mpoly_ctx.get(('x3', 'K'), 'lex')
X3, KK = ctx.gens()
def to_flint(e):
    P = sp.Poly(sp.expand(e), q, K); out = ctx.from_dict({})
    for (i, j), c in P.terms(): out += int(c) * X3**i * KK**j
    return out
S = {}
for k, (c, fl) in d['fl'].items():
    for f, m in fl:
        F = to_flint(f)
        if F.total_degree() == 0: continue
        S[str(F)] = F
S[str(X3 - 1)] = X3 - 1; S[str(KK - X3)] = KK - X3
S = list(S.values()); print('2D projection set:', len(S), 'polys', flush=True)
# univariate projection in x3
U = {}
def addU(g):
    if g == 0: return
    c, fac = g.factor()
    for f, m in fac:
        if f.degrees()[1] <= 0 and f.total_degree() > 0: U[str(f)] = f
for f in S:
    if f.degrees()[1] > 0:
        dk = f.degrees()[1]; lcf = ctx.from_dict({(i, 0): c for (i, j), c in f.to_dict().items() if j == dk}); addU(lcf)
        if dk >= 2: addU(f.discriminant('K'))
    else: addU(f)
print('discriminants done %.0fs' % (time.time()-t0), flush=True)
for f, g in itertools.combinations([f for f in S if f.degrees()[1] > 0], 2):
    addU(f.resultant(g, 'K'))
print('resultants done: %d univariate factors %.0fs' % (len(U), time.time()-t0), flush=True)
from cadlib import real_roots
breaks = []
for f in U.values():
    co = [0]*(f.degrees()[0]+1)
    for (i, j), c in f.to_dict().items(): co[i] += int(c)
    breaks += real_roots(co)
print('x3 breakpoints (all reals):', len(breaks), flush=True)
pickle.dump(dict(S=[str(f) for f in S], U=[str(f) for f in U.values()], breaks=breaks), open('cad2b.pkl', 'wb'))
