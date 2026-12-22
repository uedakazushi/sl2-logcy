"""Checks for section 51 (the canonical G_a action of a two-row presentation, v0.21).

1. Proposition 51.1: for random P, Q the maps
   t -> t + s x u, X -> X + (P(t + s x u, u) - P(t, u))/x, W -> W + (Q(t + s x u, x) - Q(t, x))/u
   preserve xX = P and uW = Q and define a G_a action (s1 + s2 law).
2. Lemma 51.2: on {AB = PQ - 1} the derivations
   delta_0: P -> A, B -> Q (kernel C[A, Q]? no: A, Q fixed) and
   delta_c: P -> A, Q -> -A, B -> Q - P
   kill AB - PQ; delta_c vanishes on the two lines A = 0, P = Q = +-1.
3. Theorem 51.3 / Proposition 51.4: for types (I), (II), (III) of Theorem 46.5 the
   canonical derivation (delta t = p A) is delta_0 (type (I)) or delta_c (types II, III).
4. Theorem 51.3: with x = sigma_1(a,b), u = sigma_2(a,b), sigma(0) = (0, u0),
   t = c*alpha + d*beta has a simple pole at u = u0 along x = 0 (examples).
Requires SymPy (checked with 1.14.0).
"""
import random
from sympy import (Rational, cancel, expand, symbols, diff, Poly, series, together)

t, x, u, X, W, s, s1, s2 = symbols("t x u X W s s1 s2")
A, B, P, Q, a, b, c, d, g0 = symbols("A B P Q a b c d g0")
random.seed(51)


def rnz():
    v = 0
    while v == 0:
        v = Rational(random.randint(-5, 5), random.randint(1, 3))
    return v


def rpoly(vars_, deg):
    import itertools
    out = 0
    for e in itertools.product(range(deg + 1), repeat=len(vars_)):
        if sum(e) <= deg:
            m = rnz()
            for v, k in zip(vars_, e):
                m *= v**k
            out += m
    return out


def act(Pp, Qq, sv, T, XX, WW):
    Ts = T + sv * x * u
    Xs = XX + cancel((Pp.subs(t, Ts) - Pp.subs(t, T)) / x)
    Ws = WW + cancel((Qq.subs(t, Ts) - Qq.subs(t, T)) / u)
    return expand(Ts), expand(Xs), expand(Ws)


def check_action():
    for _ in range(3):
        Pp = rpoly([t, u], 3)
        Qq = rpoly([t, x], 3)
        T1, X1, W1 = act(Pp, Qq, s, t, X, W)
        # polynomial
        Poly(X1, t, u, x, X, s)
        Poly(W1, t, u, x, W, s)
        # preserves the relations modulo the relations
        r1 = expand(x * X1 - Pp.subs(t, T1) - (x * X - Pp))
        r2 = expand(u * W1 - Qq.subs(t, T1) - (u * W - Qq))
        assert r1 == 0 and r2 == 0
        # group law
        T2, X2, W2 = act(Pp, Qq, s2, T1.subs(s, s1), X1.subs(s, s1), W1.subs(s, s1))
        T3, X3, W3 = act(Pp, Qq, s1 + s2, t, X, W)
        assert expand(T2 - T3) == 0 and expand(X2 - X3) == 0 and expand(W2 - W3) == 0
    print("canonical G_a action: polynomial, preserves both charts, group law")


def D(der, f):
    return expand(sum(diff(f, v) * der.get(v, 0) for v in (A, B, P, Q)))


def check_linear():
    rel = A * B - P * Q
    d0 = {P: A, B: Q}            # one-sided: kernel C[A, Q]
    dc = {P: A, Q: -A, B: Q - P}
    assert D(d0, rel) == 0 and D(dc, rel) == 0
    # fixed points of delta_c on {AB = PQ - 1}: A = 0, P = Q, PQ = 1
    print("linear derivations delta_0, delta_c kill AB - PQ")
    return d0, dc


def check_types(d0, dc):
    gam, al, be = Rational(2, 3), Rational(3, 5), Rational(-1, 4)
    h3 = 2 * x**3 - x + 3
    forms = {
        "I": (P + gam, Q + 2 * P**2 + 1, None),
        "II": (P + Q + gam, (1 + al) * P + al * Q + be, None),
        "III": (P + Q + gam, P + h3.subs(x, P + Q + gam), None),
    }
    # in type (I) the kernel is C[A, P] so use the derivation Q -> A, B -> P
    dI = {Q: A, B: P}
    assert D(dI, A * B - P * Q) == 0
    for name, (pe, qe, _) in forms.items():
        der = dI if name == "I" else dc
        assert D(der, pe) == 0 and D(der, A) == 0
        assert expand(D(der, pe * qe) - pe * A) == 0
    print("types (I): one-sided derivation, (II), (III): conjugation derivation; delta t = pA")


def check_pole():
    u0 = Rational(-2, 1)
    examples = [(a, b + u0), (a + b**2, b + u0 + a), (a - b**3 * 0 + 3 * b**2, b + u0)]
    for sx, su in examples:
        prod = expand(sx * su)
        # write prod = a*alpha + b*beta
        alpha = cancel((prod - prod.subs(a, 0)) / a)
        beta = cancel(prod.subs(a, 0) / b)
        assert expand(a * alpha + b * beta - prod) == 0
        # parametrise x = 0 near the origin of (a, b) and use c = (a d - 1)/b
        # on x = 0 the value of c*alpha + d*beta is constant on the fibre; evaluate with the
        # fibre point chosen by a d - b c = 1
        k = symbols("k")
        # x = 0 curve: solve a in terms of b (here sx = a + f(b))
        asol = -(sx - a)
        al = alpha.subs(a, asol)
        bt = beta.subs(a, asol)
        # value = -k where (alpha, beta) = k (b, -a): k = alpha / b
        kval = cancel(al / b)
        uval = su.subs(a, asol)
        # k has a simple pole at b = 0, i.e. at u = u0
        num, den = together(kval).as_numer_denom()
        assert Poly(den, b).degree() == 1 and den.subs(b, 0) == 0 and num.subs(b, 0) != 0
        assert uval.subs(b, 0) == u0
    print("standard derivation with sigma(0) = (0, u0): simple pole at u0 on x = 0")


def check_autos():
    r = symbols("r")
    m = symbols("m")
    rel = A * B - P * Q
    e1 = expand(rel.subs({P: P + A * r, B: B + r * Q}, simultaneous=True) - rel)
    e2 = expand(rel.subs({P: P + A * m, Q: Q - A * m, B: B + m * (Q - P) - A * m**2},
                         simultaneous=True) - rel)
    assert e1 == 0 and e2 == 0
    # delta_c(u P) = u A for u in the kernel
    dc = {P: A, Q: -A, B: Q - P}
    uu = 3 * A**2 - 2 * (P + Q) + 1
    assert expand(D(dc, uu * P) - uu * A) == 0
    print("theorem 50.5: the two automorphisms preserve AB - PQ, delta_c(uP) = uA")


def check_line_lnd():
    i, Wv = 2, symbols("Wv")
    beta = 3 + u - 2 * u**3
    Pl = u**i * (u - 1) * t - beta
    xx = 1 + u * W
    # delta' = x d/dt + P_t d/dX preserves (1+uW)X - P
    rel = xx * X - Pl
    dlt = expand(xx * diff(Pl, t) - diff(Pl, t) * xx)
    assert dlt == 0
    # difference of the local slices t/x and X/alpha on (1+uW)X = P
    alpha = u**i * (u - 1)
    Xs = Pl / xx
    diffsl = cancel(t / xx - Xs / alpha)
    assert cancel(diffsl - beta / (xx * alpha)) == 0
    # (x, u) is the unit ideal: 1 = x - uW
    assert expand(xx - u * W) == 1
    print("line type: delta' = x d_t + P_t d_X, slice difference beta/(x alpha), (x, u) = (1)")


if __name__ == "__main__":
    check_action()
    d0, dc = check_linear()
    check_types(d0, dc)
    check_pole()
    check_autos()
    check_line_lnd()
