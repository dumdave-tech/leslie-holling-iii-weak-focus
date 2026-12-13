import pickle, sympy as sp, flint
from fractions import Fraction as Fr
from fparse import parse
from cadlib import real_roots
x2, x3, K = sp.symbols('x2 x3 K')
N = sp.sympify(pickle.load(open('MN.pkl','rb'))['N'].replace('^','**'))
lc = sp.factor(sp.Poly(N, x2).LC()); print('lc_x2(N) =', lc)
# real zero set of lc in {x3 > 1, K > x3}: projection of its singular / vertical-tangent points and its meeting with K = x3, x3 = 1
L = sp.Poly(sp.expand(lc), x3, K)
crit = sp.factor(sp.resultant(L.as_expr(), sp.diff(L.as_expr(), K), K)); print('Disc_K factors:', crit)
lcK = sp.Poly(L.as_expr(), K).LC(); print('lc_K:', sp.factor(lcK))
edge = sp.factor(L.as_expr().subs(K, x3)); print('on K = x3:', edge)
br = []
for e in [crit, lcK, edge]:
    for f, m in sp.factor_list(e)[1]:
        if sp.Poly(f, x3).degree() > 0:
            co = [int(c) for c in reversed(sp.Poly(f, x3).all_coeffs())]
            br += [iv for iv in real_roots(co) if iv[1] > 1]
br.sort(); print('breakpoints > 1:', [float(l) for l, h in br])
pts = [Fr(1)] + [x for iv in br for x in iv]
samples = [(a + b)/2 for a, b in zip(pts[0::2], pts[1::2]) if a < b] + [pts[-1] + 1]
for s in samples:
    g = sp.Poly(L.as_expr().subs(x3, sp.Rational(s.numerator, s.denominator)), K)
    dd = sp.ilcm(*[c.q for c in g.all_coeffs()])
    r = [iv for iv in real_roots([int(c*dd) for c in reversed(g.all_coeffs())]) if iv[1] > s]
    print('x3 =', float(s), ' roots K > x3:', [float(l) for l, h in r])
