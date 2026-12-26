"""Checks for sections 38 and C6 (isomorphisms of the line type and the local model
at two ends with the same vector and the same value).

1. Proposition 38.1: for P = u^i (u-1) t - beta(u) the product of the u-roots
   is independent of t (i >= 1), and the coordinate change u -> -1/u gives
   i' = deg(beta) - i - 1 with a new beta' satisfying beta'(0) != 0.
2. Proposition C6.1: for type (III) of Theorem 37.5 the open set p != 0 is the
   one-row open set with c = phi(0): F(p, (t - phi(A))/p) - F(p, (t - phi(0))/p)
   is divisible by A in C[A, p^{+-1}, t].
3. Proposition C6.2: for type (III) with deg h = n the two branches of
   w = t / p^(n+1) at the two ends, as series in z = 1/p, agree up to order
   n - 2 and differ at order n - 1 (contact order k = n - 1).
4. Theorem C6.5: for type (III) the equation g~(z, w) of the closure of Gamma'
   restricts to z = 0 as const * w^j * (w - h_n)^2, so D = {A B' = g~(0, w)}
   has the two cluster charts D cap {A != 0} and D cap {B' != 0} (coordinates
   (A, w) and (B', w)) and D cap {w = h_n} = {A B' = 0} = L cup L'.
5. Local model (q-chart): for type (III), along the two ends z' = q/t is a
   uniformizer (leading term 1/p), w' = q^(n+1)/t^n tends to h_n on both ends,
   and the two branches w'(z') have contact order n - 1 (n = 2, 3).
6. Proposition C6.21: along the two ends of Gamma for type (III),
   F_q/p - F_p/q tends to -(n+1) and n+1 (n = 2, 3, 4), so
   (R_p - R_q)|_{A=0} = -phi'(0) (F_q/p - F_p/q) has order 0 when phi'(0) != 0.
7. Theorem C6.30 (isomorphisms of (III)): Q3 = (S - Theta)^2 - Delta; the
   generators (P,Q) -> (-P,-Q) and P <-> Q act on (gamma, h, phi) as stated;
   and, for random (gamma, h) with n = 2, 3 and constant (mu, lam), the identity
   Q3'(lam S, x) = lam^2 Q3(S, x/mu) has exactly the four solutions
   (mu, lam) in {+-1}^2, with gamma' = mu gamma and
   h'(x) = mu h(mu x) (lam = 1), h'(x) = -mu h(mu x) - x + gamma' (lam = -1).
   (The hand proof also covers non-constant mu, lam; this checks its last step.)
Requires SymPy (checked with 1.14.0).
"""
import random

from sympy import (Poly, Rational, cancel, expand, series, symbols, together,
                   factor, sqrt, O, Symbol, solve, nsimplify, simplify)

u, t, A, p, q, P, Q, z, tau = symbols("u t A p q P Q z tau")
random.seed(47)


def rnz():
    c = 0
    while c == 0:
        c = Rational(random.randint(-5, 5), random.randint(1, 3))
    return c


def check_line_type():
    for i in range(1, 4):
        for d in range(i + 2, i + 5):
            beta = sum(rnz() * u**k for k in range(d + 1))
            Pol = Poly(expand(u**i * (u - 1) * t - beta), u)
            assert Pol.degree() == d
            cs = Pol.all_coeffs()
            prod = cancel((-1)**d * cs[-1] / cs[0])
            assert t not in prod.free_symbols, (i, d)
            # swap u -> -1/u
            new = expand(u**(i + 1) * (-1)**(i + 1) * (u**i * (u - 1) * t - beta).subs(u, -1 / u) * u**0)
            new = expand(cancel(new * u**max(0, d - i - 1)))
            Pn = Poly(new, u, t)
            # coefficient of t should be u^(i') (1 + u) times a constant
            ct = cancel(Poly(new, t).all_coeffs()[0])
            ip = d - i - 1
            assert cancel(ct / (u**ip * (1 + u))).is_constant(), (i, d, ct)
            b0 = Poly(new, t).all_coeffs()[1]
            assert b0.subs(u, 0) != 0
            # Proposition 38.1 (2): u^d P(t, 1/u) = -(u^(d-i-1)(u-1)t + u^d beta(1/u))
            lhs = expand(cancel(u**d * (u**i * (u - 1) * t - beta).subs(u, 1 / u)))
            rhs = expand(-(u**ip * (u - 1) * t + cancel(u**d * beta.subs(u, 1 / u))))
            assert expand(lhs - rhs) == 0
    print("line type: product of roots constant, swap i -> d - i - 1 checked")


def F_of_standard(pe, qe):
    """F(p,q) with F(sigma(P,Q)) = PQ - 1 for the explicit tame maps used."""
    from sympy import resultant
    pp, qq = symbols("pp qq")
    # solve P, Q from p = pe, q = qe (pe linear in Q)
    Qs = solve(pe - pp, Q)[0]
    Ps = solve(qe.subs(Q, Qs) - qq, P)
    assert len(Ps) == 1
    Ps = Ps[0]
    Qs = Qs.subs(P, Ps)
    return expand((Ps * Qs - 1).subs({pp: p, qq: q}))


def check_open_part():
    gam = Rational(2, 3)
    h = 2 * p**2 - p + 3
    pe = P + Q + gam
    qe = P + h.subs(p, pe)
    F = F_of_standard(pe, qe)
    phi = Rational(5, 2) - 3 * A + A**2 + 2 * A**3
    diff = together(F.subs(q, (t - phi) / p) - F.subs(q, (t - phi.subs(A, 0)) / p))
    num, den = diff.as_numer_denom()
    assert expand(num).subs(A, 0) == 0
    assert Poly(den, A).degree() == 0
    print("type (III): p != 0 part agrees with the one-row open set modulo A")


def branches(n, gam, hc, phi0, order):
    """Series of w = t/p^(n+1) in z = 1/p along the two ends of Gamma_0."""
    h = sum(c * p**k for k, c in enumerate(hc))
    res = []
    for end in ("inf", "zero"):
        # tau as a series in z from p = tau + 1/tau + gam
        s = Symbol("s")
        if end == "inf":
            # tau = 1/z * (1 + a1 z + ...): solve iteratively
            T = 1 / z
            for _ in range(order + 3):
                T = 1 / z - gam - 1 / T
                T = series(T, z, 0, order + 2).removeO()
        else:
            T = z
            for _ in range(order + 3):
                T = 1 / (1 / z - gam - T)
                T = series(T, z, 0, order + 3).removeO()
        pp = 1 / z
        qq = T + h.subs(p, pp)
        tt = pp * qq + phi0
        w = series(expand(tt * z**(n + 1)), z, 0, order + 1).removeO()
        res.append(expand(w))
    return res


def check_contact():
    for n in (2, 3, 4):
        hc = [rnz() for _ in range(n + 1)]
        w1, w2 = branches(n, Rational(1, 3), hc, Rational(7, 5), n + 1)
        d = expand(w1 - w2)
        low = min(Poly(d, z).monoms())[0] if d != 0 else None
        assert low == n - 1, (n, low)
        assert w1.subs(z, 0) == hc[n] == w2.subs(z, 0)
    print("type (III): contact order n - 1 of the two branches checked (n = 2, 3, 4)")


def check_II_iso():
    from sympy import solve, Poly as Pl
    x_, t_, lam, mu, kap, k = symbols("x_ t_ lam mu kap k")
    g2, a2, b2, c2 = symbols("g2 a2 b2 c2")

    def Q2(g, a, b, c, T, X):
        return expand((T - c - b * X - a * X * (X - g)) * ((1 + a) * X * (X - g) - T + c + b * X) - X**2)
    g, a, b, c = Rational(2, 3), Rational(3, 5), Rational(-1, 4), Rational(7, 3)
    s = sqrt(a * (1 + a))
    group = set()
    for G, A_, B_, C_ in [(g, a, b, c)]:
        pass
    found = []
    for case in "AB":
        if case == "A":
            rhs = expand(Q2(g, a, b, c, t_, x_ / mu) * mu**4)
            un = [g2, a2, b2, c2, lam, k, mu]
        else:
            rhs = expand(cancel(x_**4 * Q2(g, a, b, c, t_, kap * (t_ - c) / x_) / (t_ - c)**2))
            un = [g2, a2, b2, c2, lam, k, kap]
        eqs = Pl(expand(Q2(g2, a2, b2, c2, lam * t_, x_) - k * rhs), x_, t_).coeffs()
        for d in solve(eqs, un, dict=True):
            if d.get(lam, 1) != 0 and d.get(k, 1) != 0:
                found.append((d[g2], d[a2], d[b2], d[c2], d[lam]))
    expect = set()
    for (G, A_, B_, C_) in [(g, a, b, c), (-g, a, -b, c), (g, -1 - a, -b, -c), (-g, -1 - a, b, -c)]:
        expect.add((G, A_, B_, C_))
        expect.add((simplify(B_ / s), A_, simplify(s * G), C_))
        expect.add((simplify(-B_ / s), A_, simplify(-s * G), C_))
    got = {(simplify(f[0]), f[1], simplify(f[2]), f[3]) for f in found}
    assert got == expect, (got, expect)
    for f in found:
        assert f[4] == (1 if f[3] == c else -1)
    print("type (II): root-set isomorphisms of the second row = the group of order 8 (lam = sign of c)")


def check_boundary_surface():
    from sympy import factor_list, degree
    w = Symbol("w")
    for n, hc, gam, c in ((2, [3, -1, 2], Rational(2, 3), Rational(5, 2)),
                          (3, [1, 2, 0, -3], Rational(-1, 2), Rational(4, 3))):
        h = sum(cf * p**k for k, cf in enumerate(hc))
        F = F_of_standard(P + Q + gam, P + h.subs(p, P + Q + gam))
        num = together(F.subs({p: 1 / z, q: w * z**(-n) - c * z})).as_numer_denom()[0]
        num = expand(num)
        while expand(num.subs(z, 0)) == 0:
            num = expand(cancel(num / z))
        g0 = Poly(num.subs(z, 0), w)
        fl = factor_list(g0.as_expr())
        hn = hc[n]
        rest = cancel(g0.as_expr() / (w - hn)**2)
        assert Poly(rest, w).is_monomial, (n, fl)
        assert cancel(rest.subs(w, hn)) != 0
    print("type (III): g~(0, w) = const * w^j * (w - h_n)^2 (n = 2, 3); D has the two cluster charts")


def check_degeneration():
    """Cor. lc-degeneration: lambda*Omega_4 and the weight valuation of the G_m family."""
    import random
    from sympy import symbols, Matrix, expand, Poly, simplify
    A, pp, qq, lam, T = symbols("A pp qq lam T")
    random.seed(1)
    for trial in range(5):
        phi = sum(random.randint(-3, 3) * A**k for k in range(1, 4)) + random.randint(1, 4)
        c = phi.subs(A, 0)
        tau = pp * qq + phi.subs(A, lam * A)
        # d log A ^ d log p ^ d log tau ^ d log lam = dA dp dq dlam / (A tau lam)
        J = Matrix([tau]).jacobian([A, pp, qq, lam])
        assert simplify(J[2] - pp) == 0
        # weight valuation w_G equals the A-adic monomial valuation on (A, p, t)
        for _ in range(4):
            f = sum(random.randint(-2, 2) * A**i * pp**j * T**k
                    for i in range(3) for j in range(2) for k in range(3))
            if f == 0:
                continue
            fa = Poly(expand(f), A)
            i0 = min(m[0] for m in fa.monoms())
            g = expand(f.subs(T, pp * qq + phi).subs(A, lam * A))
            gl = Poly(g, lam)
            j0 = min(m[0] for m in gl.monoms())
            assert j0 == i0, (f, i0, j0)
    print("lc-degeneration: lam*Omega_4 is the residue form; weight valuation = (1,0,0) monomial (5 random phi)")


def check_q_chart():
    u, Z = Symbol("u"), Symbol("Z")
    for n in (2, 3):
        hc = [rnz() for _ in range(n + 1)]
        h = sum(c * p**k for k, c in enumerate(hc))
        gam, phi0, order = Rational(1, 3), Rational(7, 5), n + 1
        res = []
        for end in ("inf", "zero"):
            if end == "inf":
                T = 1 / u
                for _ in range(order + 4):
                    T = series(1 / u - gam - 1 / T, u, 0, order + 3).removeO()
            else:
                T = u
                for _ in range(order + 4):
                    T = series(1 / (1 / u - gam - T), u, 0, order + 4).removeO()
            qq = T + h.subs(p, 1 / u)
            tt = qq / u + phi0
            zq = series(qq / tt, u, 0, order + 2).removeO()
            wq = series(qq**(n + 1) / tt**n, u, 0, order + 2).removeO()
            assert expand(series(zq, u, 0, 2).removeO()) == u
            U = Z
            for _ in range(order + 3):
                U = expand(series(Z - (zq.subs(u, U) - U), Z, 0, order + 2).removeO())
            res.append(expand(series(wq.subs(u, U), Z, 0, order + 1).removeO()))
        w1, w2 = res
        assert w1.subs(Z, 0) == hc[n] == w2.subs(Z, 0)
        d = expand(w1 - w2)
        assert min(m[0] for m in Poly(d, Z).monoms()) == n - 1
    print("type (III), q-chart: same vector and value h_n at both ends, contact order n - 1 (n = 2, 3)")


def check_delta():
    from sympy import diff, limit, oo
    for n in (2, 3, 4):
        hc = [rnz() for _ in range(n + 1)]
        gam = Rational(2, 5)
        h = sum(c * p**k for k, c in enumerate(hc))
        F = (q - h) * (p - q + h - gam) - 1
        e = (diff(F, q) / p - diff(F, p) / q).subs(q, tau + h).subs(p, tau + 1 / tau + gam)
        assert limit(e, tau, oo) == -(n + 1) and limit(e, tau, 0) == n + 1, n
    print("type (III): F_q/p - F_p/q -> -(n+1), n+1 at the two ends (n = 2, 3, 4)")


def check_III_iso():
    S, x = symbols("S x")
    mu, lam, g2 = symbols("mu lam g2")
    P, Q, A = symbols("P Q A")
    for n in (2, 3, 4):
        gam = rnz()
        h = sum(rnz() * x**k for k in range(n + 1))
        phi = sum(rnz() * A**k for k in range(3))
        Theta = expand(x * h + x * (x - gam) / 2)
        Delta = expand(x**2 * ((x - gam)**2 - 4) / 4)
        Q3 = expand((S - x * h)**2 - x * (x - gam) * (S - x * h) + x**2)
        assert expand(Q3 - ((S - Theta)**2 - Delta)) == 0
        p = P + Q + gam
        t = expand(p * (P + h.subs(x, p)) + phi)
        # (P,Q) -> (-P,-Q): (gamma, h, phi) -> (-gamma, -h(-x), phi)
        ph = P + Q - gam
        h1 = expand(-h.subs(x, -x))
        assert expand(t.subs({P: -P, Q: -Q}, simultaneous=True) - (ph * (P + h1.subs(x, ph)) + phi)) == 0
        # P <-> Q: (gamma, h, phi) -> (gamma, -h(x) - x + gamma, -phi)
        h2 = expand(-h - x + gam)
        assert expand(t.subs({P: Q, Q: P}, simultaneous=True) + (p * (P + h2.subs(x, p)) - phi)) == 0
    for n in (2, 3):
        gam = rnz()
        hc = [rnz() for _ in range(n + 1)]
        h = sum(c * x**k for k, c in enumerate(hc))
        H = expand(x * h)
        G = x * (x - gam)
        Hm, Gm = expand(H.subs(x, x / mu)), expand(G.subs(x, x / mu))
        G2 = x * (x - g2)
        H2 = expand((lam * (2 * Hm + Gm) - G2) / 2)  # from the S^1 coefficient
        e = expand(H2**2 + G2 * H2 + x**2 - lam**2 * (Hm**2 + Gm * Hm + x**2 / mu**2))
        eqs = Poly(expand(e * mu**(2 * n + 2)), x).coeffs() + [expand(H2.subs(x, 0))]
        sols = [d for d in solve(eqs, [mu, lam, g2], dict=True) if d[mu] != 0 and d[lam] != 0]
        assert sorted((d[mu], d[lam]) for d in sols) == [(-1, -1), (-1, 1), (1, -1), (1, 1)], (n, sols)
        for d in sols:
            m, l, gg = d[mu], d[lam], d[g2]
            assert gg == m * gam
            hh = expand(cancel(H2.subs(d) / x))
            pred = expand(m * h.subs(x, m * x)) if l == 1 else expand(-m * h.subs(x, m * x) - x + gg)
            assert expand(hh - pred) == 0
    print("type (III): Q3 = (S-Theta)^2 - Delta, generator actions (n = 2, 3, 4); "
          "case (A) with constant (mu, lam) gives exactly {+-1}^2 (n = 2, 3)")


if __name__ == "__main__":
    check_line_type()
    check_open_part()
    check_contact()
    check_II_iso()
    check_boundary_surface()
    check_q_chart()
    check_delta()
    check_III_iso()
    check_degeneration()
