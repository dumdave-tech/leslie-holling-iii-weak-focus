"""Exact V3, V5 numerators via python-flint. Field scaled by Q0 = K x2 x3 (K-x2)(K-x3) > 0."""
import sympy as sp, pickle, time, flint
from math import comb
t0 = time.time()
T = pickle.load(open('taylor.pkl', 'rb')); g = pickle.load(open('genL2.pkl', 'rb'))
p, q, K = sp.symbols('x2 x3 K')
Q0 = K*p*q*(K-p)*(K-q)
ctx = flint.fmpq_mpoly_ctx.get(('x2', 'x3', 'K', 'w', 'iw', 'ib'), 'lex')
X2, X3, KK, W, IW, IB = ctx.gens()
def fl(e):
    e = sp.cancel(sp.expand(e)); P = sp.Poly(e, p, q, K); out = ctx.from_dict({})
    for (i, j, k), c in P.terms(): out += flint.fmpq(int(sp.Rational(c).p), int(sp.Rational(c).q))*X2**i*X3**j*KK**k
    return out
TF = {m: fl(e*Q0) for m, e in T['TF'].items()}; TG = {m: fl(e*Q0) for m, e in T['TG'].items()}
al, be, ga = TF[(1, 0)], TF[(0, 1)], TG[(1, 0)]
print('trace zero:', TF[(1, 0)] + TG[(0, 1)] == 0, '%.0fs' % (time.time()-t0), flush=True)
det = -al*al - be*ga
# rotated: X' = -Y + f, Y' = X + g, with u = X, v = (-w Y - al X) ib,  f = Fn/w, g = -(al Fn + be Gn)/w^2
def rotate(C):
    out = {}
    for (i, j), c in C.items():
        if i + j < 2: continue
        # c * X^i * ((-w Y - al X) ib)^j
        for k in range(j + 1):      # choose k factors of (-w Y), j-k of (-al X)
            coef = c * comb(j, k) * (-W)**k * (-al)**(j-k) * IB**j
            m = (i + j - k, k)
            out[m] = out.get(m, ctx.from_dict({})) + coef
    return out
RF = rotate(TF); RG = rotate(TG)
A = {m: RF.get(m, ctx.from_dict({})) * IW for m in g['a']}
B = {m: -(al*RF.get(m, ctx.from_dict({})) + be*RG.get(m, ctx.from_dict({}))) * IW**2 for m in g['b']}
print('rotated coefficients %.0fs' % (time.time()-t0), flush=True)
sym2fl = {g['a'][m]: A[m] for m in g['a']}; sym2fl.update({g['b'][m]: B[m] for m in g['b']})
def evalpoly(expr):
    P = sp.Poly(expr, *sym2fl.keys()); gens = list(sym2fl.keys()); out = ctx.from_dict({})
    for mon, c in P.terms():
        t = flint.fmpq(int(sp.Rational(c).p), int(sp.Rational(c).q))
        term = ctx.from_dict({(0,)*6: t})
        for gsym, e in zip(gens, mon):
            if e: term *= sym2fl[gsym]**e
        out += term
    return out
res = {}
for nm in ('L1', 'L2'):
    E = evalpoly(g[nm]); print(nm, 'raw terms', len(E), '%.0fs' % (time.time()-t0), flush=True)
    res[nm] = E

# reduce: replace w*iw -> 1, then even powers of w -> det, ib -> 1/be (multiply by be^M)
def reduce(E):
    terms = E.to_dict(); out = {}
    maxib = max(m[5] for m in terms); 
    num = ctx.from_dict({})
    # group by (w-exponent net, ib)
    for m, c in terms.items():
        e = m[3] - m[4]
        out.setdefault((e, m[5]), ctx.from_dict({}))
        out[(e, m[5])] += ctx.from_dict({(m[0], m[1], m[2], 0, 0, 0): c})
    es = sorted(set(e for e, _ in out)); print('net w exponents:', es, ' max ib:', maxib, flush=True)
    emin = min(es)
    tot = ctx.from_dict({})
    for (e, k), c in out.items():
        sh = e - emin            # multiply everything by w^(-emin): now exponents >= 0
        assert sh % 2 == 0, ('odd w exponent', e)
        tot += c * det**(sh//2) * be**(maxib - k)
    return tot, emin, maxib
fin = {}
for nm in ('L1', 'L2'):
    tot, emin, mib = reduce(res[nm])
    print(nm, 'final numerator terms', len(tot), ' (divided by w^%d be^%d)' % (-emin, mib), '%.0fs' % (time.time()-t0), flush=True)
    fin[nm] = (tot, emin, mib)

cz = flint.fmpz_mpoly_ctx.get(('x2', 'x3', 'K'), 'lex')
out = {}
for nm in ('L1', 'L2'):
    td = fin[nm][0].to_dict()
    assert all(m[3:] == (0, 0, 0) for m in td)
    den = 1
    for c in td.values(): den = den*int(c.q)//__import__('math').gcd(den, int(c.q))
    P = cz.from_dict({m[:3]: int(c*den) for m, c in td.items()})
    c, fac = P.factor(); out[nm] = (str(c), [(str(f), m) for f, m in fac])
    print(nm, 'numerator content', c, 'factors', [(str(f) if len(f) < 10 else '<%d terms, degrees %s>' % (len(f), f.degrees()), m) for f, m in fac], flush=True)
pickle.dump(dict(L1fac=out['L1'][1], c1=out['L1'][0], L2fac=out['L2'][1], c2=out['L2'][0]), open('exactL2c.pkl', 'wb'))
M = [f for f, m in out['L2'][1] if len(f) > 2000][0]; N = [f for f, m in out['L1'][1] if f.count('+') + f.count('-') > 30][0]
pickle.dump(dict(M=M, N=N), open('MN.pkl', 'wb'))
