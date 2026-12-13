"""Point 2 via projection: eliminate x2 (D1, T linear in x2), then work in (x3, K)."""
import sympy as sp, pickle, time
t0 = time.time()
p, q, K = sp.symbols('x2 x3 K', positive=True)
N = sp.expand(sp.sympify(pickle.load(open('MN.pkl', 'rb'))['N'].replace('^', '**'), locals={'x2': p, 'x3': q, 'K': K}))
D1 = sp.expand(q*K**2*p - q*K*p - K*p + q*p - K**3 + 2*K**2 - q*K)
T = sp.expand(-K**3*p*q - K**3*p + 3*K**3*q + K**2*p*q - 2*K**2*q**2 - 2*K**2*q + K*p*q**2 + K*p*q + K*q**2 - p*q**2)
for nm, e in [('N', N), ('D1', D1), ('T', T)]:
    print(nm, 'degrees (x2,x3,K):', sp.degree(e, p), sp.degree(e, q), sp.degree(e, K))
a1, b1 = sp.Poly(D1, p).all_coeffs(); a2, b2 = sp.Poly(T, p).all_coeffs()
print('D1 = (%s) x2 + (%s)' % (sp.factor(a1), sp.factor(b1)))
print('T  = (%s) x2 + (%s)' % (sp.factor(a2), sp.factor(b2)))
proj = {}
proj['lcN'] = sp.Poly(N, p).LC()
proj['a1'] = a1; proj['a2'] = a2
proj['ResD1T'] = sp.expand(a1*b2 - a2*b1)
proj['ResND1'] = sp.expand(sp.resultant(N, D1, p))
proj['ResNT'] = sp.expand(sp.resultant(N, T, p))
proj['DiscN'] = sp.expand(sp.discriminant(N, p))
proj['N_x2=1'] = sp.expand(N.subs(p, 1)); proj['N_x2=x3'] = sp.expand(N.subs(p, q))
proj['D1_x2=1'] = sp.expand(D1.subs(p, 1)); proj['D1_x2=x3'] = sp.expand(D1.subs(p, q))
proj['T_x2=1'] = sp.expand(T.subs(p, 1)); proj['T_x2=x3'] = sp.expand(T.subs(p, q))
out = {}
for k, e in proj.items():
    fl = sp.factor_list(e)
    out[k] = fl
    print(k, ' factors (deg x3, deg K, #terms):', [(sp.degree(f, q), sp.degree(f, K), len(sp.Add.make_args(sp.expand(f)))) for f, m in fl[1]], '  %.0fs' % (time.time()-t0), flush=True)
pickle.dump(dict(proj=proj, fl=out, a1=a1, b1=b1, a2=a2, b2=b2, N=N, D1=D1, T=T), open('cad2.pkl', 'wb'))
