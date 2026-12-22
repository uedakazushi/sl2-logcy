"""Checks for section 46 (two rows with a polynomial graph row, v0.15).

1. Proposition 46.1: the end inequality of Theorem 28.2 for two graph rows,
   enumerated over small data (number of nonzero roots, orders at 0, poles at
   infinity, coincidence of zero ends).
2. Theorem 46.2: for random F and phi, Q(t,x) = x^k F(x,(t-phi(0))/x) is a
   polynomial not divisible by x, S = (Q(xX+phi(u),x) - Q(xX+phi(0),x))/u is a
   polynomial, and the maps between {uY = F(x,X)} and the two charts are
   mutually inverse (ideal membership).
3. Theorem 46.4: for the normal forms (I), (II), (III_h) on {PQ = 1}, the
   length of the second row, the number of points of Gamma on p = 0, the pole
   orders of t at the two ends and the leading ratios y/p^(n+1) for (III_h).
4. Proposition 46.6: type (I) with gamma != 0 has a second row that is a graph
   with exactly one nonzero pole, as in family (4.1).
Requires SymPy (checked with 1.14.0).
"""
import random
from itertools import product

from sympy import (Poly, Rational, cancel, degree, expand, reduced, resultant,
                   symbols, together, factor_list)

t, x, X, u, Y, W, tau, P, Q = symbols("t x X u Y W tau P Q")
random.seed(46)


def rnd_nonzero():
    c = 0
    while c == 0:
        c = Rational(random.randint(-6, 6), random.randint(1, 3))
    return c


def rnd_poly(var, deg):
    return sum(rnd_nonzero() * var**k for k in range(deg + 1))


# ---------------------------------------------------------------- part 1
def lhs_double_graph(a, g, e, f, pole_inf_x, pole_inf_u, same):
    """(k_x-1)+(k_u-1)+m for P = alpha t - beta, Q = gamma t - delta."""
    kx = a + (e >= 1) + pole_inf_x
    ku = g + (f >= 1) + pole_inf_u
    m = (not pole_inf_x) + (not pole_inf_u)
    zx, zu = (e == 0), (f == 0)
    if zx and zu:
        m += 1 if same else 2
    else:
        m += zx + zu
    ok = (kx - 1) + (ku - 1) + m <= 2
    if ok and kx == 1 and ku == 1:
        # Theorem 28.2: then m = 2 with two distinct values; the zero ends
        # form one group exactly when they share a value.
        ok = (m == 2)
    return ok, kx, ku, m


def check_double_graph():
    allowed = []
    for a, g, e, f in product(range(4), range(4), range(3), range(3)):
        for pix, piu, same in product((0, 1), (0, 1), (False, True)):
            if same and not (e == 0 and f == 0):
                continue
            # alpha constant and beta constant would make t constant on the row
            if a == 0 and e == 0 and not pix:
                continue
            if g == 0 and f == 0 and not piu:
                continue
            ok, kx, ku, m = lhs_double_graph(a, g, e, f, pix, piu, same)
            if ok:
                allowed.append((a, g, e, f, pix, piu, same))
    for a, g, e, f, pix, piu, same in allowed:
        assert a + g <= 1, (a, g)
        if a + g == 1:
            assert e == 0 and f == 0 and same
        else:
            assert not (e == 0 and f == 0 and same)
    print("double graph rows: %d admissible patterns, all bundle type or "
          "family (4.1)" % len(allowed))


# ---------------------------------------------------------------- part 2
def max_weight(F):
    return max(j - i for (i, j) in Poly(F, x, X).monoms())


def check_reduction(F, phi):
    phi0 = phi.subs(u, 0)
    k = max_weight(F)
    assert k >= 0
    Qtx = expand(x**k * F.subs(X, (t - phi0) / x))
    Qtx = cancel(Qtx)
    Qp = Poly(Qtx, t, x)  # raises if not a polynomial
    assert expand(Qtx.subs(x, 0)) != 0, "x divides Q"
    R0 = expand(Qtx.subs(t, x * X + phi0))
    assert expand(R0 - x**k * F) == 0
    S = cancel((expand(Qtx.subs(t, x * X + phi)) - R0) / u)
    Poly(S, x, X, u)  # polynomial
    # H -> charts
    H = [u * Y - F]
    tt = x * X + phi
    WW = x**k * Y + S
    _, rem = reduced(expand(u * WW - Qtx.subs(t, tt)), H, Y, x, X, u)
    assert rem == 0
    # chart 2 -> H: X = (t - phi)/x, Y = (W - S)/x^k satisfies uY = F
    XX = (t - phi) / x
    YY = (W - S.subs(X, XX)) / x**k
    expr = together(u * YY - F.subs(X, XX))
    num = expand(expr.as_numer_denom()[0])
    _, rem = reduced(num, [u * W - Qtx], W, t, x, u)
    assert rem == 0
    return k, Poly(Qtx, x).degree(), Poly(F.subs(x, 0), X).degree()


def standard_forms():
    gam, a_, b_ = Rational(3, 2), Rational(2, 3), Rational(-1, 5)
    forms = {
        "I": (P + gam, Q + 2 * P**2 - P + 1),
        "I0": (P, Q + P**2 + 3),
        "II": (P + Q + gam, (1 + a_) * P + a_ * Q + b_),
        "III": (P + Q + gam, P + 2 * (P + Q + gam)**2 - (P + Q + gam)),
    }
    return forms


def F_in_pq(pexpr, qexpr):
    """Express PQ - 1 in the coordinates p = pexpr, q = qexpr (tame, explicit)."""
    p_, q_ = symbols("p_ q_")
    # invert by elimination: resultants in P, Q
    r1 = resultant(pexpr - p_, qexpr - q_, Q)
    sols = factor_list(r1, P)
    # P is a polynomial in p_, q_ of degree 1 in P for our forms
    lin = [fac for fac, _ in sols[1] if Poly(fac, P).degree() == 1]
    assert lin
    fac = lin[0]
    Psol = -Poly(fac, P).all_coeffs()[1] / Poly(fac, P).all_coeffs()[0]
    Psol = cancel(Psol)
    # solve Q from p = pexpr
    Qsol = None
    for cand_eq in (pexpr - p_, qexpr - q_):
        if Poly(cand_eq, Q).degree() == 1:
            cs = Poly(cand_eq.subs(P, Psol), Q).all_coeffs()
            Qsol = cancel(-cs[1] / cs[0])
            break
    assert Qsol is not None
    F = expand(Psol * Qsol - 1)
    assert expand(pexpr.subs({P: Psol, Q: Qsol}) - p_) == 0
    assert expand(qexpr.subs({P: Psol, Q: Qsol}) - q_) == 0
    return expand(F.subs({p_: x, q_: X}))


def ends_profile(pexpr, qexpr, phi0):
    pt = pexpr.subs({P: tau, Q: 1 / tau})
    qt = qexpr.subs({P: tau, Q: 1 / tau})
    y = expand(pt * qt + phi0)
    num, den = together(y).as_numer_denom()
    dn, dd = Poly(num, tau), Poly(den, tau)
    low = min(m[0] for m in dn.monoms()) - dd.degree()
    high = dn.degree() - dd.degree()
    return (-low if low < 0 else 0, high if high > 0 else 0)


def check_standard_forms():
    phi = 1 + 3 * u - 2 * u**3 + u**4
    out = {}
    for name, (pe, qe) in standard_forms().items():
        F = F_in_pq(pe, qe)
        k, rowlen, mu = check_reduction(F, phi)
        out[name] = (k, rowlen, mu, ends_profile(pe, qe, phi.subs(u, 0)))
    assert out["I0"][2] == 0 and out["I0"][0] == 0      # no match: U_{D,B}
    assert out["I"][2] == 1                             # one line in E
    assert out["II"][2] == 2 and out["II"][1] == 4      # two lines, row length 4
    assert out["I"][1] == 4 and out["III"][1] == 6
    assert out["II"][3] == (2, 2)
    assert out["III"][3] == (3, 3)
    # (III_h): equal leading ratio y/p^(n+1) at both ends
    pe, qe = standard_forms()["III"]
    pt = pe.subs({P: tau, Q: 1 / tau})
    yt = expand(pt * qe.subs({P: tau, Q: 1 / tau}) + 7)
    r_inf = cancel(yt / pt**3).subs(tau, 10**9)
    r_0 = cancel(yt / pt**3).subs(tau, Rational(1, 10**9))
    assert abs(float(r_inf) - 2) < 1e-6 and abs(float(r_0) - 2) < 1e-6
    print("standard forms: rows, lines of E, end profiles", out)
    # random F (not necessarily standard) for the reduction identities
    for _ in range(5):
        F = expand(x * X * rnd_poly(X, 1) + rnd_poly(x, 2) + rnd_nonzero() * X)
        phi2 = rnd_poly(u, random.randint(1, 3))
        check_reduction(F, phi2)
    print("reduction to {uY = F}: identities and inverse maps checked")


def check_family_41():
    gam = Rational(-1, 2)
    H = 2 * P - 3
    pe, qe = P + gam, Q + H
    phi0 = Rational(5, 3)
    pt = pe.subs({P: tau, Q: 1 / tau})
    yt = expand(pt * qe.subs({P: tau, Q: 1 / tau}) + phi0)
    # as a function of the row coordinate p: tau = p - gam
    pp = symbols("pp")
    ty = cancel(yt.subs(tau, pp - gam))
    num, den = ty.as_numer_denom()
    assert Poly(den, pp).degree() == 1 and den.subs(pp, gam) == 0
    assert ty.subs(pp, 0) == phi0
    print("type (I) with gamma != 0: graph row with one nonzero pole, zero end at phi(0)")


if __name__ == "__main__":
    check_double_graph()
    check_standard_forms()
    check_family_41()
