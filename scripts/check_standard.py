"""Checks for section 43 (one-row case with a standard hyperbola, v0.12).

1. Lemma 43.4: tame automorphisms built from affine and de Jonquieres maps;
   those passing condition (i) at the ends of the hyperbola are exactly
   "affine, then one de Jonquieres map" (random words, exact arithmetic).
2. Theorem 43.3: the end vectors of types (I) and (II) and the failure of
   q = P + h(P+Q+gamma) for deg h >= 2 (equal leading ratios at both ends).
3. Proposition 43.5: the isomorphisms of type (I) and the three generators of
   the order-eight group for type (II), via the implicit equations.
Requires SymPy (checked with 1.14.0).
"""
import random
from itertools import product

from sympy import (Poly, Rational, expand, gcd, groebner, resultant, sqrt,
                   symbols, together)

t, s, P, Q, p, q = symbols("t s P Q p q")


def laurent(e):
    num, den = together(expand(e)).as_numer_denom()
    dp = Poly(den, t)
    assert len(dp.terms()) == 1
    (k,), cd = dp.terms()[0]
    return {m[0] - k: c / cd for m, c in zip(Poly(num, t).monoms(),
                                             Poly(num, t).coeffs()) if c != 0}


def pole(e, at):
    """d_e = -ord_e, at in {0, 'inf'}; returns (order, leading coefficient)."""
    d = laurent(e)
    k = min(d) if at == 0 else max(d)
    return (-k if at == 0 else k), d[k]


def restrict(f):
    return expand(f.subs({P: t, Q: 1 / t}))


# ------------------------------------------------------------ part 1
def word(rng, length):
    pp, qq = P, Q
    maps = []
    def affine():
        while True:
            a, b, c_, d = (rng.randint(-2, 2) for _ in range(4))
            if a * d - b * c_:
                return a, b, c_, d, rng.randint(-2, 2), rng.randint(-2, 2)
    A0 = affine()
    pp, qq = A0[0] * pp + A0[1] * qq + A0[4], A0[2] * pp + A0[3] * qq + A0[5]
    nonaff = 0
    for _ in range(length):
        n = rng.randint(2, 3)
        h = sum(rng.randint(1, 3) * t**j for j in range(n + 1))
        pp, qq = pp, qq + h.subs(t, pp)
        nonaff += 1
        if rng.random() < 0.7:
            a, b, c_, d, e, f = affine()
            pp, qq = a * pp + b * qq + e, c_ * pp + d * qq + f
    return expand(pp), expand(qq), nonaff


def condition_i_fails(pp, qq):
    pt, qt = restrict(pp), restrict(qq)
    for at in (0, "inf"):
        a, _ = pole(pt, at)
        b, _ = pole(qt, at)
        if a >= 1 and b >= 1 and gcd(a, a + b) != 1:
            return True
    return False


def one_affine_coordinate(pp, qq):
    return Poly(pp, P, Q).total_degree() <= 1 or Poly(qq, P, Q).total_degree() <= 1


def check_lemma(trials=150):
    rng = random.Random(11)
    passed = 0
    for _ in range(trials):
        pp, qq, k = word(rng, rng.randint(1, 3))
        if not condition_i_fails(pp, qq):
            assert one_affine_coordinate(pp, qq), (pp, qq)
            passed += 1
    print("lemma: %d of %d words pass (i); all have an affine coordinate" % (passed, trials))


# ------------------------------------------------------------ part 2
def end_vector(pt, yt, at):
    a, _ = pole(pt, at)
    b, _ = pole(yt, at)
    return (-a, -b)


def check_types():
    c = Rational(7, 3)
    rng = random.Random(5)
    for _ in range(20):
        g = Rational(rng.randint(-4, 4))
        n = rng.randint(1, 4)
        H = sum(Rational(rng.randint(-3, 3) or 1) * t**j for j in range(n + 1))
        pt, qt = t + g, 1 / t + H
        y = expand(pt * qt + c)
        assert end_vector(pt, y, "inf") == (-1, -1 - n)
        if g != 0:
            assert end_vector(pt, y, 0) == (0, -1)
        Y = expand(t * y)
        assert expand(Y - (g + (1 + c) * t + t * (t + g) * H)) == 0
    for a, g, b in product((2, Rational(1, 2), -3), (0, 1), (0, -2)):
        pt, qt = t + 1 / t + g, (1 + a) * t + a / t + b
        y = expand(pt * qt + c)
        for at in (0, "inf"):
            assert end_vector(pt, y, at) == (-1, -2)
        assert {pole(y, "inf")[1], pole(y, 0)[1]} == {1 + a, a}
        assert expand(t**2 * y - ((t**2 + g * t + 1) * ((1 + a) * t**2 + b * t + a) + c * t**2)) == 0
    for h in (t**2, 2 * t**2 + t - 1, t**3 + 5):
        pt = t + 1 / t + 1
        qt = expand(t + h.subs(t, pt))
        y = expand(pt * qt + c)
        n = Poly(h, t).degree()
        lead_inf = pole(y, "inf")[1] / pole(pt, "inf")[1]**(n + 1)
        lead_0 = pole(y, 0)[1] / pole(pt, 0)[1]**(n + 1)
        assert end_vector(pt, y, 0) == end_vector(pt, y, "inf") == (-1, -n - 1)
        assert lead_inf == lead_0 == Poly(h, t).LC()
    print("types (I), (II) and the failure for deg h >= 2 checked")


# ------------------------------------------------------------ part 3
def implicit(pt, qt):
    """Implicit equation of the image of C*_t -> A^2 for Laurent pt, qt."""
    n1, d1 = together(pt).as_numer_denom()
    n2, d2 = together(qt).as_numer_denom()
    return resultant(expand(p * d1 - n1), expand(q * d2 - n2), t)


def on_curve(F, pt, qt):
    return expand(together(F.subs({p: pt, q: qt}))) == 0


def check_iso():
    lam = Rational(3, 2)
    g, c = Rational(2), Rational(5, 7)
    H = 3 * t**2 - t + 4
    # type (I): (gamma, H(P), c) ~ (lam gamma, lam^{-1} H(P/lam), c)
    F2 = implicit(t + lam * g, 1 / t + H.subs(t, t / lam) / lam)
    assert on_curve(F2, lam * (t + g), (1 / t + H) / lam)
    # type (II)
    a, g, b = Rational(3), Rational(1, 2), Rational(-2)
    def gam2(a_, g_, b_):
        return t + 1 / t + g_, (1 + a_) * t + a_ / t + b_
    for rho in (1, -1):
        F = implicit(*gam2(a, rho * g, rho * b))
        pt, qt = gam2(a, g, b)
        assert on_curve(F, rho * pt, rho * qt)            # alpha*beta = 1: c fixed
        F = implicit(*gam2(-1 - a, rho * g, -rho * b))
        assert on_curve(F, rho * pt, -rho * qt)           # alpha*beta = -1: c -> -c
    # swap p <-> q, renormalized: (g, a, b, c) -> (al*b, -1-a, -g/al, -c), al^2 = 1/(a(1+a))
    al = 1 / sqrt(a * (1 + a))
    F = implicit(*gam2(-1 - a, al * b, -g / al))
    pt, qt = gam2(a, g, b)
    assert on_curve(F, al * qt, -pt / al)
    print("type (I) scaling, the order-four group and the swap of type (II) checked")


if __name__ == "__main__":
    check_lemma()
    check_types()
    check_iso()
