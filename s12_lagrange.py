"""Lagrange points of M on the surface N = 0:  N = M = 0 and grad M parallel to grad N."""
import pickle, time, flint
from fparse import parse
t0 = time.time()
c3 = flint.fmpz_mpoly_ctx.get(('x2', 'x3', 'K'), 'lex')
d = pickle.load(open('MN.pkl', 'rb')); M = parse(d['M'], c3); N = parse(d['N'], c3)
gN = [N.derivative(v) for v in ('x2', 'x3', 'K')]; gM = [M.derivative(v) for v in ('x2', 'x3', 'K')]
mins = [gM[i]*gN[j] - gM[j]*gN[i] for i, j in ((0, 1), (0, 2), (1, 2))]
R0 = N.resultant(M, 'x2'); print('R0', R0.degrees(), flush=True)
Rs = [N.resultant(m, 'x2') for m in mins]; print('Rs', [r.degrees() for r in Rs], '%.0fs' % (time.time()-t0), flush=True)
G = R0
for r in Rs: G = G.gcd(r)
c, fac = G.factor(); print('common curve factors:', [(str(f) if len(f) < 8 else f.degrees(), m) for f, m in fac], flush=True)
def strip(P):
    for f, m in fac:
        while True:
            qq, rr = divmod(P, f)
            if rr == 0 and P != 0: P = qq
            else: break
    return P
A = strip(R0); B = [strip(r) for r in Rs]
print('stripped', A.degrees(), [b.degrees() for b in B], flush=True)
U = None
for b in B:
    u = A.resultant(b, 'K'); print('res_K', u.degrees(), '%.0fs' % (time.time()-t0), flush=True)
    U = u if U is None else U.gcd(u)
c, fu = U.factor(); print('x3 candidates:', [(str(f) if len(f) < 8 else f.degrees(), m) for f, m in fu], '%.0fs' % (time.time()-t0))
pickle.dump(dict(fac=[(str(f), m) for f, m in fac], fu=[(str(f), m) for f, m in fu]), open('p1e.pkl', 'wb'))
