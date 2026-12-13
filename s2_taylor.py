"""Exact V5 numerator in (x2, x3, K) using python-flint rational multivariate arithmetic.
We work with rational functions represented as (numerator, denominator) fmpq_mpoly pairs only where needed:
the model Taylor coefficients have denominators that are monomials/simple factors, so we clear them first."""
import sympy as sp, pickle, time, flint
t0 = time.time()
p, q, K = sp.symbols('x2 x3 K')
U, V = sp.symbols('U V')
a = K/(p*q); b = (1 - a*(p + q + p*q))/K
s = (K*a - K - 2*a - b)/(K*(a + b + 1))
x, y = 1 + U, 1 + V
F = (a*x**2 + b*x + 1)*(K - x)*x**2 - (K-1)*(a+b+1)*x**3*y
G = K*s*y*(x - y)*(a*x**2 + b*x + 1)
def tc(E, i, j): return sp.factor(sp.cancel(sp.diff(E, U, i, V, j).subs({U: 0, V: 0})/(sp.factorial(i)*sp.factorial(j))))
TF = {(i, j): tc(F, i, j) for i in range(6) for j in range(6) if 1 <= i+j <= 5}
TG = {(i, j): tc(G, i, j) for i in range(6) for j in range(6) if 1 <= i+j <= 5}
dens = set()
for e in list(TF.values()) + list(TG.values()): dens.add(sp.fraction(e)[1])
print('distinct denominators:', dens, '%.0fs' % (time.time()-t0))
pickle.dump(dict(TF=TF, TG=TG), open('taylor.pkl', 'wb'))
