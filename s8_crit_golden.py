import pickle, sympy as sp, flint
d = pickle.load(open('cad2.pkl', 'rb')); N = d['N']
p, q, K = sp.symbols('x2 x3 K', positive=True)
ctx = flint.fmpz_mpoly_ctx.get(('x2', 'x3', 'K'), 'lex'); X2, X3, KK = ctx.gens()
def F(e):
    P = sp.Poly(sp.expand(e), p, q, K); out = ctx.from_dict({})
    for (i, j, k), c in P.terms(): out += int(c)*X2**i*X3**j*KK**k
    return out
Nf, N2, N3, NK = F(N), F(sp.diff(N, p)), F(sp.diff(N, q)), F(sp.diff(N, K))
m = X3**2 + X3 - 1
R12 = Nf.resultant(N2, 'x2'); R13 = Nf.resultant(N3, 'x2'); R1K = Nf.resultant(NK, 'x2')
A = R12.resultant(m, 'x3'); B = R13.resultant(m, 'x3'); C = R1K.resultant(m, 'x3')
G = A.gcd(B).gcd(C); c, fac = G.factor()
print('candidate K factors:', [(str(f), mm) for f, mm in fac])
