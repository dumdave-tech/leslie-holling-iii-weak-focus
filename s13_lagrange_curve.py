import pickle, sympy as sp, flint
from fparse import parse
c3 = flint.fmpz_mpoly_ctx.get(('x2','x3','K'),'lex')
d = pickle.load(open('MN.pkl','rb'))
x2,x3,K = sp.symbols('x2 x3 K')
def tosp(s): return sp.sympify(s.replace('^','**'))
N = tosp(d['N']); M = tosp(str(parse(d['M'], c3)))
xs = K*(3*K-1)/((2*K-1)*(K+1))
Nc = sp.factor(sp.together(N.subs(x3, xs))); Mc = sp.together(M.subs(x3, xs))
nN = sp.fraction(Nc)[0]; nM = sp.fraction(Mc)[0]
g = sp.gcd(sp.Poly(nN, x2, K), sp.Poly(nM, x2, K))
print('N on curve:', sp.factor(nN)); print('gcd(N,M) on curve:', sp.factor(g.as_expr()))
D1 = x3*K**2*x2 - x3*K*x2 - K*x2 + x3*x2 - K**3 + 2*K**2 - x3*K
for Kv in [sp.Rational(3,2), 3, 10, 100]:
    r = sp.Poly(g.as_expr().subs(K, Kv), x2).nroots() if sp.Poly(g.as_expr(), x2).degree() > 0 else []
    print(Kv, 'x3=', float(xs.subs(K,Kv)), 'common x2:', r, 'D1:', [sp.N(D1.subs({x2:rr, x3:xs, K:Kv}),5) for rr in r])
