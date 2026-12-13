import flint, re
def parse(s, ctx, names=('x2','x3','K')):
    s = s.replace(' ', '').replace('-', '+-')
    d = {}
    for t in s.split('+'):
        if not t: continue
        c = 1; e = [0]*len(names)
        for f in t.split('*'):
            if f == '-': c = -c; continue
            neg = f.startswith('-')
            if neg: c = -c; f = f[1:]
            if f.isdigit(): c *= int(f); continue
            v, _, p = f.partition('^')
            e[names.index(v)] += int(p) if p else 1
        d[tuple(e)] = d.get(tuple(e), 0) + c
    return ctx.from_dict(d)
