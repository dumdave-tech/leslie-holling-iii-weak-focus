import pickle, flint, time
from fparse import parse
t0=time.time()
ctx = flint.fmpz_mpoly_ctx.get(('x2','x3','K'), 'lex')
d = pickle.load(open('MN.pkl','rb')); M = parse(d['M'], ctx); N = parse(d['N'], ctx)
R = N.resultant(M, 'x2'); print('Res_x2(N,M) degs', R.degrees(), 'terms', len(R), '%.0fs'%(time.time()-t0), flush=True)
c, fac = R.factor(); print('factors', [(f.degrees(), m, len(f)) for f, m in fac], '%.0fs'%(time.time()-t0))
pickle.dump(dict(fac=[(str(f), m) for f, m in fac]), open('resNM.pkl','wb'))
