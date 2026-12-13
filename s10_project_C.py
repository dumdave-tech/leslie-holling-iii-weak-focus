"""Point 1 projection: S (from Point 2) plus factors of Res_x2(N, M); project to x3."""
import pickle, time, itertools, flint
from fparse import parse
from cadlib import real_roots
t0 = time.time()
ctx = flint.fmpz_mpoly_ctx.get(('x3', 'K'), 'lex')
S = {s: parse(s, ctx, ('x3', 'K')) for s in pickle.load(open('cad2b.pkl', 'rb'))['S']}
for s, m in pickle.load(open('resNM.pkl', 'rb'))['fac']:
    f = parse(s, ctx, ('x3', 'K'))
    if f.total_degree() > 0: S[str(f)] = f
S = list(S.values()); print('2D set', len(S), [f.degrees() for f in S], flush=True)
U = {}
def addU(g):
    if g == 0: return
    c, fac = g.factor()
    for f, m in fac:
        if f.degrees()[1] <= 0 and f.total_degree() > 0: U[str(f)] = f
for f in S:
    if f.degrees()[1] > 0:
        dk = f.degrees()[1]; addU(ctx.from_dict({(i, 0): c for (i, j), c in f.to_dict().items() if j == dk}))
        if dk >= 2: addU(f.discriminant('K'))
    else: addU(f)
print('discriminants %.0fs' % (time.time()-t0), flush=True)
for f, g in itertools.combinations([f for f in S if f.degrees()[1] > 0], 2):
    addU(f.resultant(g, 'K'))
print('resultants: %d univariate factors, max degree %d, %.0fs' % (len(U), max(f.degrees()[0] for f in U.values()), time.time()-t0), flush=True)
breaks = []
for f in U.values():
    co = [0]*(f.degrees()[0]+1)
    for (i, j), c in f.to_dict().items(): co[i] += int(c)
    breaks += [iv for iv in real_roots(co) if iv[1] > 1]
print('x3 breakpoints > 1:', len(breaks), '%.0fs' % (time.time()-t0), flush=True)
pickle.dump(dict(S=[str(f) for f in S], breaks=breaks), open('p1c.pkl', 'wb'))
