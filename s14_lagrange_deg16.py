import pickle, flint, mpmath as mp, sympy as sp
from fparse import parse
from cadlib import real_roots
mp.mp.dps = 60
e = pickle.load(open('p1e.pkl','rb'))
c1 = flint.fmpz_mpoly_ctx.get(('x2','x3','K'),'lex')
f16 = [parse(s, c1) for s, m in e['fu'] if parse(s, c1).degrees()[1] == 16][0]
co = [0]*17
for (i,j,k), c in f16.to_dict().items(): co[int(j)] += int(c)
rts = real_roots(co); print('real roots of the degree-16 factor:', [float((l+h)/2) for l,h in rts])
d = pickle.load(open('MN.pkl','rb')); M = parse(d['M'], c1); N = parse(d['N'], c1)
x2,x3,K = sp.symbols('x2 x3 K')
Ns = sp.sympify(d['N'].replace('^','**')); Ms = sp.sympify(str(M).replace('^','**'))
D1 = x3*K**2*x2 - x3*K*x2 - K*x2 + x3*x2 - K**3 + 2*K**2 - x3*K
for l, h in rts:
    if h <= 1: continue
    x3v = mp.findroot(lambda t: mp.polyval(co[::-1], t), mp.mpf(float((l+h)/2)))
    # all K>x3 with N, M sharing a root in x2
    R0 = sp.Poly(sp.resultant(sp.Poly(Ns.subs(x3, sp.Float(x3v, 60)), x2), sp.Poly(Ms.subs(x3, sp.Float(x3v,60)), x2)), K)
    for Kr in R0.nroots(n=40, maxsteps=500):
        if abs(sp.im(Kr)) > 1e-20 or sp.re(Kr) <= x3v: continue
        Kv = sp.re(Kr)
        for z in sp.Poly(Ns.subs({x3: sp.Float(x3v,60), K: Kv}), x2).nroots(n=40):
            if abs(sp.im(z)) > 1e-20: continue
            mv = Ms.subs({x2: sp.re(z), x3: sp.Float(x3v,60), K: Kv})
            if abs(mv) < 1e-10*max(1,abs(Kv))**20:
                print('x3', mp.nstr(x3v,12), 'K', sp.N(Kv,12), 'x2', sp.N(sp.re(z),12), 'in R:', 1 < sp.re(z) < x3v and D1.subs({x2: sp.re(z), x3: sp.Float(x3v,60), K: Kv}) < 0)
