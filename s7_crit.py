"""Critical points of N on R:  N = N_x2 = N_x3 = N_K = 0.  Project with resultants (python-flint)."""
import pickle, time, sympy as sp, flint
t0 = time.time()
d = pickle.load(open('cad2.pkl', 'rb'))
p, q, K = sp.symbols('x2 x3 K', positive=True)
N = d['N']
ctx = flint.fmpz_mpoly_ctx.get(('x2', 'x3', 'K'), 'lex')
def F(e):
    P = sp.Poly(sp.expand(e), p, q, K); out = ctx.from_dict({})
    X2, X3, KK = ctx.gens()
    for (i, j, k), c in P.terms(): out += int(c)*X2**i*X3**j*KK**k
    return out
Nf, N2, N3, NK = F(N), F(sp.diff(N, p)), F(sp.diff(N, q)), F(sp.diff(N, K))
R12 = Nf.resultant(N2, 'x2'); print('R12 degs', R12.degrees(), '%.0fs' % (time.time()-t0), flush=True)
R13 = Nf.resultant(N3, 'x2'); print('R13 degs', R13.degrees(), '%.0fs' % (time.time()-t0), flush=True)
R1K = Nf.resultant(NK, 'x2'); print('R1K degs', R1K.degrees(), '%.0fs' % (time.time()-t0), flush=True)
g = R12.gcd(R13).gcd(R1K); print('gcd of the three (common curve components):', g.degrees(), flush=True)
pickle.dump(dict(R12=str(R12), R13=str(R13), R1K=str(R1K), g=str(g)), open('crit.pkl', 'wb'))
c, fac = g.factor(); print('common factors:', [(str(f) if f.total_degree() < 6 else f.degrees(), m) for f, m in fac])
lcN = F(sp.Poly(N, p).LC()); print('lc_x2(N):', lcN)
# remove common part and look for isolated common zeros of the cofactors
A1 = R12 // g if False else None
def strip(R):
    for f, m in fac:
        while True:
            qq, r = divmod(R, f)
            if r == 0: R = qq
            else: break
    return R
S12, S13, S1K = strip(R12), strip(R13), strip(R1K)
print('stripped degs', S12.degrees(), S13.degrees(), S1K.degrees(), flush=True)
U1 = S12.resultant(S13, 'K'); print('U1 degs', U1.degrees(), '%.0fs' % (time.time()-t0), flush=True)
U2 = S12.resultant(S1K, 'K'); print('U2 degs', U2.degrees(), '%.0fs' % (time.time()-t0), flush=True)
G = U1.gcd(U2); print('gcd in x3:', G.degrees(), flush=True)
c2, fac2 = G.factor(); print('x3 candidates factors:', [(f.degrees(), m) for f, m in fac2])
pickle.dump(dict(fac=[(str(f), m) for f, m in fac], fac2=[(str(f), m) for f, m in fac2]), open('crit2.pkl', 'wb'))
