import flint
from fractions import Fraction as Fr
def arb_bounds(a):
    """Rigorous rational enclosure [lo, hi] of a real arb."""
    m, e = a.mid().man_exp(); r_m, r_e = a.rad().man_exp()
    mid = Fr(int(m)) * (Fr(2)**int(e) if e >= 0 else Fr(1, 2**(-int(e))))
    rad = Fr(int(r_m)) * (Fr(2)**int(r_e) if r_e >= 0 else Fr(1, 2**(-int(r_e)))) if r_m != 0 else Fr(0)
    return mid - rad, mid + rad
def real_roots(coeffs):
    """coeffs: list of ints low->high (squarefree). Returns sorted list of rational isolating intervals of real roots."""
    P = flint.fmpz_poly([int(c) for c in coeffs])
    if P.degree() <= 0: return []
    out = []
    for z, mlt in P.complex_roots():
        z = flint.acb(z)
        if z.imag.is_zero(): out.append(arb_bounds(z.real))
    return sorted(out)
