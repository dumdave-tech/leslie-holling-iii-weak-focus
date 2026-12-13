import pickle, sympy as sp, flint
from fparse import parse
g = pickle.load(open('genL2.pkl','rb'))
X, Y = sp.symbols('X Y')
# check 2a: test system x' = -y - x r^4, y' = x - y r^4  (V3 = 0, V5 < 0)
r2 = X**2 + Y**2
f = sp.Poly(sp.expand(-X*r2**2), X, Y); gg = sp.Poly(sp.expand(-Y*r2**2), X, Y)
sub = {g['a'][m]: f.coeff_monomial(X**m[0]*Y**m[1]) for m in g['a']}; sub.update({g['b'][m]: gg.coeff_monomial(X**m[0]*Y**m[1]) for m in g['b']})
print('test system: L1 =', g['L1'].subs(sub), ' L2 =', g['L2'].subs(sub))
f = sp.Poly(sp.expand(-X*r2), X, Y); gg = sp.Poly(sp.expand(-Y*r2), X, Y)
sub = {g['a'][m]: f.coeff_monomial(X**m[0]*Y**m[1]) for m in g['a']}; sub.update({g['b'][m]: gg.coeff_monomial(X**m[0]*Y**m[1]) for m in g['b']})
print('test system with -r^2: L1 =', g['L1'].subs(sub))
# check 2b: factor signs of the V5 numerator
d = pickle.load(open('exactL2c.pkl','rb')); print('V5 numerator content', d['c2']); 
for s, m in d['L2fac']:
    print('  factor', s if len(s) < 80 else '<M, %d chars>' % len(s), 'power', m)
for s, m in d['L1fac']:
    print('  V3 factor', s if len(s) < 80 else '<N>', 'power', m)
# check 3: lc_x2(N) on 1 < x3 < K: substitute x3 = 1 + A, K = 1 + A + C
A, C = sp.symbols('A C', positive=True)
c3 = flint.fmpz_mpoly_ctx.get(('x2','x3','K'),'lex')
N = sp.sympify(pickle.load(open('MN.pkl','rb'))['N'].replace('^','**'))
x2, x3, K = sp.symbols('x2 x3 K')
lc = sp.Poly(N, x2).LC()
P = sp.Poly(sp.expand(lc.subs({x3: 1+A, K: 1+A+C})), A, C)
neg = [(m, c) for m, c in P.terms() if c < 0]
print('lc_x2(N) shifted: terms', len(P.terms()), 'negative coefficients', neg)
