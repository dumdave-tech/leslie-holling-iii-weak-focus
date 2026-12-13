"""Generic focal values L1, L2 for X' = -Y + f, Y' = X + g, f, g with symbolic coefficients of degree 2..5,
by the complex normal-form recursion (H = z zb + ...,  dH/dt = sum L_m (z zb)^(m+1))."""
import sympy as sp, pickle, time
from collections import defaultdict
t0 = time.time()
X, Y, z, zb = sp.symbols('X Y z zb')
deg = [(i, n-i) for n in range(2, 6) for i in range(n+1)]
a = {m: sp.Symbol('a%d%d' % m, real=True) for m in deg}
b = {m: sp.Symbol('b%d%d' % m, real=True) for m in deg}
f = sum(c*X**i*Y**j for (i, j), c in a.items()); g = sum(c*X**i*Y**j for (i, j), c in b.items())
Zexpr = sp.expand((f + sp.I*g).subs({X: (z + zb)/2, Y: (z - zb)/(2*sp.I)}))
Z = {m: sp.expand(c) for m, c in sp.Poly(Zexpr, z, zb).as_dict().items()}
Zb = {(k, j): sp.expand(sp.conjugate(c)) for (j, k), c in Z.items()}
H = {(1, 1): sp.Integer(1)}; L = []
for n in range(3, 7):
    R = defaultdict(lambda: sp.Integer(0))
    for (j, k), h in H.items():
        if j + k >= n: continue
        for (p_, q_), c in Z.items():
            if j > 0 and j + k - 1 + p_ + q_ == n: R[(j-1+p_, k+q_)] += j*h*c
        for (p_, q_), c in Zb.items():
            if k > 0 and j + k - 1 + p_ + q_ == n: R[(j+p_, k-1+q_)] += k*h*c
    for j in range(n + 1):
        k = n - j; r = sp.expand(R[(j, k)])
        if j == k: L.append(sp.expand(sp.re(r))); H[(j, k)] = sp.Integer(0); print('L', len(L), 'imag part zero:', sp.expand(sp.im(r)) == 0, 'terms', len(sp.Add.make_args(L[-1])), '%.0fs' % (time.time()-t0), flush=True)
        else: H[(j, k)] = sp.expand(-r/(sp.I*(j - k)))
pickle.dump(dict(L1=L[0], L2=L[1], a=a, b=b), open('genL2.pkl', 'wb'))
