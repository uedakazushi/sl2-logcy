"""Checks for recognition, affine ends and degree estimates.

1. Principal G_a-bundle structures over the punctured plane: local nilpotency
   of the derivations, the Cech classes, the residue and the length of the
   class.  The one-row test example and the third binomial row give classes of
   length two with non-zero residue.
2. Section 32 constraints (Theorem 32.2, Lemma 32.3) on all normalizations of
   the binomial affinizations in a finite window.
3. The two one-row families with a removable line and a monomial q.
4. Cover coordinates, jets, the binomial chart and the exchange inequalities.
5. Local equations at zero, the subset obstruction and the lens model.
6. Cubic ambient model, the three lifts and the normalized changes of coordinates.
7. Small weights, equality binomials and widths for the two modifications.
8. Lattice triangles, ramification indices and transverse interpolation.
9. Cubic Taylor terms for both supports in the quintic exclusion.
10. Translation invariance and pairwise root differences.
11. Surface changes, descent inequalities and the boundary pole.
12. Orbit-linear slopes, interpolation at zero, split centers and the last change.
13. Orbit quadratics, the two matrix identities, equality and split centers.
14. Equal row weights, five leading relations and the polarized discriminant.
15. Curve centers, critical slice of the cone, contact and conjugate disks.
16. Genus estimates, sextic Taylor matrices, jet supports and the two edges for beta=9.
17. Three finite tables for nonconstant leading coefficients of large poles in degree seven.
18. Graph components, mixed tangents and local ramification for pole order sixteen.
19. Scaling identities for short orbits and the small pole pairs.
20. Odd degree, quartic invariant, genus, auxiliary weights and repeated roots.
21. Fixed second row, contact and the auxiliary weight for a quadratic graph.
22. Even degree, the first denominator and the two inverse configurations.
23. Cartier exponents, coefficient gaps and bounded multipliers.
24. Cone weights, edge exponents, reversed polynomials and the last two rank-six cases.
25. Rank five: endpoint weights, two scaling exponents, slope bounds and Gram identity.
26. Two Cartier coefficients for minimal sections and point counts of cubics.
27. Two-sided action, cubic double point and unequal exchange degrees.
28. Moving derivations, cyclic fixed ranks, cubic multiplicities and congruences.
29. Cyclic covers, integral Gram matrices and two boundary components.
30. Common components, Laurent denominators and the free basis of initial forms.
31. Line filtrations, generators of the semigroups and sixth-degree truncation.
32. Plane invariants, degrees of pencils, pair dimensions and first sextic differences.
33. Curve descent, axial identities, the auxiliary nodal curve and seven indices.
34. Largest pole, conic bounds, shifted chart and cusp weights.
35. Odd ruling obstruction, iterated poles and shifted exchanges.
36. Terminal bounds, cover identities, reversed weights and the quadratic relations.
37. The two conics, the final associated graded algebra and the fixed centre.
38. Axis quotients, the two boundary charts and the cyclic-cover shears.
39. Lifts after the first relation, toric faces, exponent bounds and shears.
40. Successive plane relations, a polynomial arc and orders at the origin.
41. The adjacent exponents, conjugate graphs, exceptional pole and integrality.
42. The D4 plane cover, pure powers, exchanges and denominator bounds.
43. Section 18: conic determinant and four root factors per pair.
Requires SymPy (checked with 1.14.0).
"""
from fractions import Fraction
from itertools import product, combinations

from sympy import (Poly, Rational, cancel, expand, factor_list, gcd, gcd_list,
                   igcd, roots, symbols, together)

t, s, x, u, X, W, A, B, p, q, z, c, d = symbols("t s x u X W A B p q z c d")
a_, b_ = symbols("a b")


# ---------------------------------------------------------------- part 1
def laurent_class(expr, a, b, depth=8):
    """Coefficients xi_{ij} (i, j >= 1) of a^{-i} b^{-j} in a Laurent expression."""
    num, den = together(expand(expr)).as_numer_denom()
    num, den = Poly(num, a, b), Poly(den, a, b)
    assert len(den.terms()) == 1, den
    (ea, eb), cd = den.terms()[0]
    xi = {}
    for (ia, ib), cn in num.terms():
        i, j = ea - ia, eb - ib
        if i >= 1 and j >= 1:
            xi[(i, j)] = xi.get((i, j), 0) + cn / cd
    return {k: v for k, v in xi.items() if v != 0}


def length_and_residue(xi):
    """Length of C[a,b]/Ann(theta) and theta(1), theta(a^m b^n)=xi_{m+1,n+1}."""
    from sympy import Matrix
    if not xi:
        return 0, 0
    M = max(i for i, _ in xi) + max(j for _, j in xi)
    mons = [(i, j) for i in range(M) for j in range(M)]
    rows = [[xi.get((i1 + i2 + 1, j1 + j2 + 1), 0) for (i2, j2) in mons]
            for (i1, j1) in mons]
    return Matrix(rows).rank(), xi.get((1, 1), 0)


def is_lnd(der, eqs, gens, order=12):
    """der: dict gen -> image.  Checks der(eqs) in ideal and nilpotency."""
    def D(f):
        return expand(sum(f.diff(g) * der[g] for g in gens))
    for e in eqs:
        r = D(e)
        # reduce modulo the equations by substitution of solved variables
        assert r == 0 or any(cancel(r / e2).is_polynomial(*gens) for e2 in eqs) \
            or cancel(r) == 0, (e, r)
    for g in gens:
        f = g
        for _ in range(order):
            f = D(f)
            if f == 0:
                break
        assert f == 0, g
    return True


def check_bundles():
    # one-row graph type F = q^m p - h(q):  B -> q^m, p -> A
    for m in range(1, 5):
        h = sum((k + 2) * q**k for k in range(m))       # h(0) != 0, deg h < m
        F = q**m * p - h
        der = {A: 0, q: 0, B: q**m, p: A}
        assert expand(A * der[B] - (F.diff(p) * der[p] + F.diff(q) * der[q])) == 0
        assert is_lnd(der, [A * B - F], [A, B, p, q])
        # slices s_q = B/q^m on q != 0, s_A = p/A on A != 0
        cocycle = cancel((p / A - B / q**m).subs(B, F / A))
        assert cancel(cocycle - h / (A * q**m)) == 0
    # the minimal test example of the notes: F = p q^2 + q - 1
    xi = laurent_class((1 - q) / (q**2 * A), q, A)
    ell, r = length_and_residue(xi)
    assert (ell, r) == (2, -1), (ell, r)
    # two-row bundle type P = a u^k t + b(u), Q = c x^l t + e(x)
    for a0, c0, k, l in product((1, 2), (1, 3), range(3), range(3)):
        bu = sum((j + 1) * u**j for j in range(k + 2))
        ex = sum((i + 3) * x**i for i in range(l + 2))
        P = a0 * u**k * t + bu
        Q = c0 * x**l * t + ex
        der = {x: 0, u: 0, t: x * u, X: a0 * u**(k + 1), W: c0 * x**(l + 1)}
        eqs = [x * X - P, u * W - Q]
        for e in eqs:
            assert expand(sum(e.diff(g) * der[g] for g in der)) == 0
        sx, su = W / (c0 * x**(l + 1)), X / (a0 * u**(k + 1))
        coc = cancel((sx - su).subs({W: Q / u, X: P / x}))
        assert cancel(coc - (ex / (c0 * x**(l + 1) * u)
                             - bu / (a0 * x * u**(k + 1)))) == 0
    # third binomial row, normalization (0,0): length 2, residue c - d,
    # theta = (c-d) ev_0 + d_u - d_x and Ann = (x+u) + m^2
    for c1, d1 in ((2, 5), (Rational(1, 3), -1), (7, 3)):
        P = (t - c1) * u - 1                              # u t + b(u)
        Q = (t - d1) * x - 1                              # x t + e(x)
        der = {x: 0, u: 0, t: x * u, X: u**2, W: x**2}
        for e in (x * X - P, u * W - Q):
            assert expand(sum(e.diff(g) * der[g] for g in der)) == 0
        coc = cancel((W / x**2 - X / u**2).subs({W: Q / u, X: P / x}))
        assert cancel(coc - ((c1 - d1) * x * u + x - u) / (x**2 * u**2)) == 0
        xi = laurent_class(coc, x, u)
        assert xi == {(1, 1): c1 - d1, (1, 2): 1, (2, 1): -1}
        ell, r = length_and_residue(xi)
        assert ell == 2 and r == c1 - d1, (ell, r)
        th = lambda i, j: xi.get((i + 1, j + 1), 0)
        # x+u and x^2, x u, u^2 are annihilated: theta((x+u) m) = 0 etc.
        for (i, j) in product(range(3), repeat=2):
            assert th(i + 1, j) + th(i, j + 1) == 0
            assert th(i + 2, j) == 0 and th(i + 1, j + 1) == 0 and th(i, j + 2) == 0
    # filling at infinity with normalization (1,1)
    for c1, d1 in ((2, 5), (7, 3)):
        P = expand((1 - c1 * s) * u - 1)                 # = (-c u) s + (u - 1)
        Q = expand((1 - d1 * s) * x - 1)
        a0, bu = -c1 * u, u - 1
        c0, ex = -d1 * x, x - 1
        assert expand(P - (a0 * s + bu)) == 0 and expand(Q - (c0 * s + ex)) == 0
        xi = laurent_class(ex / (-d1 * x**2 * u) - bu / (-c1 * x * u**2), x, u)
        ell, r = length_and_residue(xi)
        assert ell == 2 and r != 0
    # SL_2 itself: length one
    xi = laurent_class(1 / (x * u), x, u)
    assert length_and_residue(xi) == (1, 1)
    print("bundles: classes, residues and lengths checked")


def orbit_check():
    """Length two: after a linear change Ann = (b) + m^2 and
    xi = r a^{-1}b^{-1} + e a^{-2}b^{-1}; (a,b) -> (k a, b) multiplies r/e by k."""
    for r0, e0, k in product((Rational(1), Rational(-2), Rational(3, 5)),
                             (Rational(1), Rational(4)), (Rational(2), Rational(-1, 7))):
        xi = r0 / (a_ * b_) + e0 / (a_**2 * b_)
        pulled = laurent_class(xi.subs(a_, k * a_), a_, b_)
        assert pulled == {(1, 1): r0 / k, (2, 1): e0 / k**2}
        assert cancel(pulled[(1, 1)] / pulled[(2, 1)] - k * r0 / e0) == 0
    print("orbit: scaling moves the ratio r/e freely; one orbit for length two")


def check_v1_and_row2():
    """Row 1: V_1 = {x X = (t-c)(t-d)u - 1, u W = x - 1} equals
    {Y(1+uW) - W = (t-c)(t-d)} and {u(WX - S^2 + kappa) + X + 1 = 0};
    the derivation dY = dW = 0, du = 2t-c-d, dt = YW is locally nilpotent.
    Row 2 (remark in section 33): the four factors give SL_2."""
    Y, S = symbols("Y S")
    xx = 1 + u * W
    XX = u * Y - 1
    lhs = expand(xx * XX - ((t - c) * (t - d) * u - 1))
    rel = expand(Y * (1 + u * W) - W - (t - c) * (t - d))
    assert expand(lhs - u * rel) == 0
    kappa = (c - d)**2 / 4
    tt = S + (c + d) / 2
    hyp = expand(u * (W * X - S**2 + kappa) + X + 1)
    orig = expand((1 + u * W) * X - ((tt - c) * (tt - d) * u - 1))
    assert expand(hyp - orig) == 0
    der = {Y: 0, W: 0, u: 2 * t - c - d, t: Y * W}
    assert expand(sum(rel.diff(g) * der[g] for g in der)) == 0
    f = u
    for _ in range(3):
        f = expand(sum(f.diff(g) * der[g] for g in der))
    assert f == 0
    # row 2: x = 1 + uW, Y = t - c - W X  gives  (1-u)Y - (1+W)(t-d-uY) = d - c
    XX2 = u * Y - t + d
    assert expand((1 + u * W) * XX2 - ((t - c) * u - (t - d))
                  - u * (Y + u * W * Y - (t - c) - W * (t - d))) == 0
    assert expand((1 - u) * Y - (1 + W) * (t - d - u * Y)
                  - (Y + u * W * Y - (t - c) - W * (t - d)) - (d - c)) == 0
    print("V_1 presentations and the row-2 realization identity checked")


def period_pairing(N=3, Np=8, weights=(0, 1, 2)):
    """B(f,g) = int f g Omega on G_F restricted to weight m and -m:
    (a, b) -> ell0(F^m a b), ell0(h) = Res_t P_h(p(t),q(t)) q'(t), dP_h/dp = h.
    Full rank for the standard hyperbola and the test example."""
    from sympy import Matrix
    def ell0_table(pt, qt, D):
        dq = expand(qt.diff(t))
        tab = {}
        for i in range(D + 1):
            Pi = expand(pt**(i + 1))
            for j in range(D + 1 - i):
                e = expand(Pi * qt**j * dq)
                tab[(i, j)] = Rational(Poly(expand(e * t**(4 * D + 8)), t)
                                       .as_expr().coeff(t, 4 * D + 7), i + 1)
        return tab
    rows = [(i, j) for i in range(N + 1) for j in range(N + 1 - i)]
    cols = [(k, l) for k in range(Np + 1) for l in range(Np + 1 - k)]
    for name, (pt, qt, F) in {"standard": (t, 1 / t, p * q - 1),
                              "test": (t**2 - t, 1 / t, q**2 * p + q - 1)}.items():
        for m in weights:
            Fm = Poly(expand(F**m), p, q)
            D = (Fm.total_degree() if m else 0) + N + Np
            tab = ell0_table(pt, qt, D)
            M = Matrix([[sum(cf * tab.get((uu + i + k, vv + j + l), 0)
                             for (uu, vv), cf in zip(Fm.monoms(), Fm.coeffs()))
                         for (k, l) in cols] for (i, j) in rows])
            assert M.rank() == len(rows), (name, m)
    print("period pairing: full rank for weights", weights)


# ---------------------------------------------------------------- part 2
def branches_at(g, a, b):
    """Number of local branches of g(a,b)=0 at (0,0) from the Newton polygon.
    Raises if an edge polynomial is not square-free (then refine by hand)."""
    P = Poly(expand(g), a, b)
    pts = [(i, j) for (i, j), _ in P.terms()]
    if (0, 0) in pts:
        return 0
    i0 = min(i for i, _ in pts)
    j0 = min(j for _, j in pts)
    assert i0 <= 1 and j0 <= 1, g          # reduced along the axes
    extra = i0 + j0                         # components a = 0 and b = 0
    if extra:
        g = cancel(expand(g) / (a**i0 * b**j0))
        P = Poly(expand(g), a, b)
        pts = [(i, j) for (i, j), _ in P.terms()]
        if (0, 0) in pts:
            return extra
    # lower convex hull facing the origin
    hull = []
    for pt in sorted(set(pts)):
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (x2 - x1) * (pt[1] - y1) - (y2 - y1) * (pt[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(pt)
    # keep the part with decreasing j starting at min i
    lower = []
    for pt in hull:
        if not lower or pt[1] < lower[-1][1]:
            lower.append(pt)
    nb = 0
    coeff = dict(P.terms())
    for (i1, j1), (i2, j2) in zip(lower, lower[1:]):
        di, dj = i2 - i1, j1 - j2
        g0 = igcd(di, dj)
        pi, pj = di // g0, dj // g0
        poly = [coeff.get((i1 + kk * pi, j1 - kk * pj), 0) for kk in range(g0 + 1)]
        e = sum(cf * z**kk for kk, cf in enumerate(poly))
        assert gcd(e, e.diff(z)).as_poly(z).degree() == 0, (g, e)
        nb += g0
    return nb + extra


def ends(R, a, b):
    """Ends of {R(a,b)=0, b!=0} in A^1_a x G_m.  R in C[a,b], b does not divide R.
    Returns finite ends as list of (value, kind) with kind 'zero'/'pole' and the
    number of ends over a = infinity."""
    R = expand(R)
    out = []
    r0 = Poly(R.subs(b, 0), a)
    for cval, mult in roots(r0).items():
        nb = branches_at(R.subs(a, a + cval), a, b)
        out += [(cval, "zero")] * nb
    db = Poly(R, b).degree()
    Rt = expand(b**db * R.subs(b, 1 / b))
    lead = Poly(Rt.subs(b, 0), a)
    for cval, mult in roots(lead).items():
        nb = branches_at(Rt.subs(a, a + cval), a, b)
        out += [(cval, "pole")] * nb
    # over a = infinity: substitute a = 1/sv and count branches over sv = 0
    sv = symbols("sv")
    da = Poly(R, a).degree()
    Rinf = expand(sv**da * R.subs(a, 1 / sv))
    k = 0
    for cval, mult in roots(Poly(Rinf.subs(sv, 0), b)).items():
        if cval == 0:
            continue
        k += branches_at(Rinf.subs(b, b + cval), sv, b)
    k += branches_at(Rinf, sv, b)                    # b -> 0
    Rinf2 = expand(b**Poly(Rinf, b).degree() * Rinf.subs(b, 1 / b))
    k += branches_at(Rinf2, sv, b)                   # b -> infinity
    return out, k


def primitive(R, a, b):
    """Remove a-content t^k and constants and powers of b from R in C[a,b^{+-1}]."""
    num, den = together(expand(R)).as_numer_denom()
    num = Poly(expand(num), a, b)
    cont = gcd_list([Poly(cf, a).as_expr() for cf in Poly(num.as_expr(), b).all_coeffs()])
    num = cancel(num.as_expr() / cont)
    while cancel(num / b).is_polynomial(a, b) and Poly(num, b).TC() == 0:
        num = cancel(num / b)
    # remove powers of a that divide everything (content in a)
    while all(Poly(cf, a).TC() == 0 for cf in Poly(num, b).all_coeffs() if cf != 0):
        num = cancel(num / a)
    return expand(num)


def section28_ok(Ptab, Qtab, alpha, beta, at_infinity):
    if at_infinity:
        Ptab = expand(cancel(Ptab.subs(t, 1 / s)))
        Qtab = expand(cancel(Qtab.subs(t, 1 / s)))
        P = primitive(Ptab.subs(u, s**beta * u), s, u)
        Q = primitive(Qtab.subs(x, s**alpha * x), s, x)
        P, Q = P.subs(s, t), Q.subs(s, t)
    else:
        P = primitive(Ptab.subs(u, t**beta * u), t, u)
        Q = primitive(Qtab.subs(x, t**alpha * x), t, x)
    ex, kx = ends(P, t, u)
    eu, ku = ends(Q, t, x)
    vals = {v for v, _ in ex + eu}
    groups = []
    for v in vals:
        zx = [e for e in ex if e == (v, "zero")]
        zu = [e for e in eu if e == (v, "zero")]
        others = [e for e in ex + eu if e[0] == v and e[1] == "pole"]
        if zx and zu:
            groups.append(v)
        else:
            groups += [v] * (len(zx) + len(zu))
        groups += [v] * len(others)
    m = len(groups)
    N = len(ex) + len(eu) + kx + ku
    ok = (kx - 1) + (ku - 1) + m <= 2 and N >= 4
    if kx == 1 and ku == 1:
        ok = ok and m == 2 and len(set(groups)) == 2
    # Lemma 32.3: no c with ord_c P(t,0) >= 2 and ord_c Q(t,0) >= 2
    p0, q0 = Poly(P.subs(u, 0), t), Poly(Q.subs(x, 0), t)
    if not p0.is_zero and not q0.is_zero:
        for cval, mult in roots(p0).items():
            if mult >= 2 and roots(q0).get(cval, 0) >= 2:
                ok = False
    return ok, (P, Q, N - 4)


def check_section28():
    c1, d1 = 2, 5
    rows = {
        "row1": ((t - c1) * (t - d1) * u - 1, x - 1),
        "row2": ((t - c1) * u - (t - d1), x - 1),
        "row3": ((t - c1) * u - 1, (t - d1) * x - 1),
    }
    window = range(-4, 5)
    for name, (Pt, Qt) in rows.items():
        surv = []
        for inf, al, be in product((False, True), window, window):
            ok, data = section28_ok(Pt, Qt, al, be, inf)
            if ok:
                surv.append((inf, al, be, data))
        print(name, [(inf, al, be, d[2]) for inf, al, be, d in surv])
        if name == "row3":
            assert {(inf, al, be) for inf, al, be, _ in surv} == {(False, 0, 0), (True, 1, 1)}
        if name == "row1":
            assert {(inf, al, be) for inf, al, be, _ in surv} == {(False, 0, 0), (True, 0, 2)}
    # single jump x X = (t-1)u - 1, u W = x^b - t^j at t = 0
    for b0, j0 in ((5, 2), (7, 3), (8, 3)):
        surv = []
        for al, be in product(range(-3, 4), range(-3, 4)):
            ok, data = section28_ok((t - 1) * u - 1, x**b0 - t**j0, al, be, False)
            if ok:
                surv.append((al, be, j0 - al * b0, data[2]))
        print("jump", (b0, j0), surv)
        for al, be, n, e in surv:
            assert be == 0 or (be == -1 and n > 0)
    print("section 32 constraints: survivors as stated")


# ---------------------------------------------------------------- part 3
def check_families():
    for dd in range(1, 7):
        for name, mu, lam in (("A", dd, c), ("B", dd + 1, -c)):
            pt = t**dd * (t - 1)
            qt = lam * t**(-mu)
            if name == "A":
                F = q * (p * q + c)**dd - c**(dd + 1)
            else:
                F = (p * q + c)**(dd + 1) + c**dd * q
            assert cancel(F.subs({p: pt, q: qt})) == 0
            y = cancel(pt * qt + c)
            assert cancel(y - (c * t if name == "A" else c / t)) == 0
            # residue of p dq at t = 0
            e = expand(cancel(pt * qt.diff(t)))
            r = Poly(expand(e * t**(dd + 3)), t).as_expr().coeff(t, dd + 2)
            assert r == (dd * c if name == "A" else (dd + 1) * c), (name, dd, r)
            # the unique line: F - kappa contains q=0 iff kappa = F(p,0)
            kap = F.subs(q, 0)
            fl = factor_list(expand(F - kap))[1]
            comps = [f for f, _ in fl]
            assert any(expand(f - q) == 0 for f in comps)
            # injectivity: p(zeta t) = p(t), q(zeta t)=q(t) forces zeta^mu = 1,
            # and then zeta^dd = 1 or zeta^(dd+1) = 1 gives no collision
            from sympy import exp, I, pi
            for k in range(1, mu):
                zeta = exp(2 * pi * I * k / mu)
                assert cancel(zeta**dd - 1) == 0 or cancel(zeta**(dd + 1) - 1) == 0
    print("families A_d and B_d: equations, y, residues, the disjoint line")


def check_cover_charts():
    w, Y, eps, v = symbols("w Y eps v", nonzero=True)
    for m in range(2, 10):
        assert expand((1-p**(m-1))*(1+p**(m-1))-1) == -p**(2*m-2)
        assert 2*m-2 >= m
        for k in range(1, 10):
            if igcd(m, k) != 1:
                continue
            pp = w**m
            assert cancel(((w**k*Y)**m-pp**k)/w**(k*m)) == Y**m-1
            assert cancel(pp**k*(Y/w**k)**m-1) == Y**m-1
    for b in range(2, 8):
        for m in range(2, 9):
            e = (-1)**b
            xx = ((t-1)*u-t)/X
            UU = (1-e*X**b*t**m)/u
            ZZ = (t*UU-t+1)/X
            assert cancel(u*ZZ+xx+e*t**(m+1)*X**(b-1)) == 0
            assert cancel((e*X**b*t**m).subs({X:-eps**(-m)*v, t:eps**b*z})) == v**b*z**m
    for a in [2,3]:
        R, S = 2*a+1, 5*a+1
        assert Fraction(a+1,R)+Fraction(R,S)>1
        assert Fraction(a+1,R)+Fraction(R,5*R-S)<1
    for R in range(1,15):
        for S in range(1,15):
            for a in (Fraction(1,2), Fraction(2,3), Fraction(4,5)):
                b = Fraction(1,3)
                assert R*(1-b/S)*S*(1-a/R)-a*b == R*S-a*S-b*R
    print("cover charts, curvilinear jets, binomial (II), exchange and determinant")


def check_plane_and_lens():
    # S=R+1. Check both chart identities after t=xA+(t-xA).
    D, L, H, y = symbols("D L H y")
    for R in range(2, 7):
        Q = t**(R+1)+sum((i+1)*x**i*t**(R+1-i) for i in range(1, R+2))+x**(R+2)
        Z = cancel((Q-t**(R+1))/x)
        Q0 = cancel(Q.subs(t, x*A)/x**(R+1))
        assert Q0.is_polynomial(x, A)
        T = t-x*A
        J = cancel((t**R*A+Z-x**R*Q0)/T)
        assert J.is_polynomial(t, x, A)
        X0 = x**R*L-J
        assert expand(T*X0+t**R*A+Z-x**R*(T*L+Q0)) == 0
        assert expand(Q+(x*X0-t**R)*T-x**(R+1)*(T*L+Q0)) == 0
    cases = set()
    for ell in range(1, 32):
        for N in range(3, 32):
            R = 2*ell
            for S in range(R+1, N*ell+1):
                ceiling = (S+N-1)//N
                if (ceiling*S+(ell+1)*R > R*S and
                    (ell-1)*(2*S-R) < S*ceiling and
                    (ell != 1 or N == 4)):
                    cases.add((2, N, R, S))
    assert cases == {(2,4,2,3), (2,3,4,5), (2,4,4,5), (2,3,6,7)}
    def subsets(slopes, order):
        return [set(indices) for n in range(len(slopes)+1)
                for indices in combinations(range(len(slopes)), n)
                if sum(slopes[i] for i in indices) == order]
    slopes = (1, 1, 1, 2)
    assert any(not (I <= J or J <= I)
               for I in subsets(slopes, 1) for J in subsets(slopes, 3))
    for ell in [2, 3]:
        assert Fraction(2*ell-1,4*ell)+Fraction(ell+1,2*ell+1) < 1
    # The ordered cover and the two characters. Only arithmetic is tested.
    assert expand((2*t-c-d)**2-H**2+(H**2-4*(t-c)*(t-d))-(d-c)**2) == 0
    assert expand((x*(X+x+q)-u*(W+u+p)-(d-c)) -
                  ((x*X-u**2-p*u-t+c)-(u*W-x**2-q*x-t+d))) == 0
    for k in range(1, 101):
        n = 2*k+3
        assert all((i+j) % n for i, j in product([1, 2], repeat=2))
        assert (2-1) % n
    assert (1+2) % 3 == 0
    print("local charts, integer bounds and subset obstruction, conic double cover and characters")


def check_cubic_ambient():
    T, V, L, r, lam = symbols("T V L r lam")
    a, b = a_, b_
    U = T**2-x*X
    F = a**5-b**3-p*a**2*b-q*a**3
    P1 = x**3-T*X-p*x*T-q*x**2
    P2 = x**2*T-X**2-p*x*X-q*x*T
    K = (x**2-q*x)*P1-(X+p*x)*P2+(x*T+p*X-q*T+p**2*x)*U
    for poly, target in [(P1,a*F), (P2,b*F), (K,F**2)]:
        assert expand(poly.subs({x:a**2,T:a*b,X:b**2})-target) == 0
    correction = x*(x*T+p*X-q*T+p**2*x)-(X+p*x)**2
    assert expand(x*P2-T*P1-(X+p*x)*U) == 0
    assert expand(x*K-P1**2-correction*U) == 0
    h = z**3+p*z+q
    assert expand(correction.subs({x:h,T:z*h,X:z**2*h})) == 0
    # The chart over u != -4, and a transverse slice at a critical line.
    chart = U.subs(X,x**2*L-A*T-x*(A**2+p)).subs(T,V+x*A)
    assert expand(chart-V**2-3*x*A*V-x**2*(3*A**2+p-x*L)) == 0
    assert expand(chart.subs({x:V*L,A:r})).coeff(V,2) == 1+3*r*L+3*r**2*L**2+p*L**2
    g = z**3+lam**2*p*z+lam**3*q
    assert expand(lam*g.subs(z,lam*z)-lam**4*h) == 0
    print("cubic model: graded generators, critical chart and normalized parameters")


def check_pole_width():
    from math import gcd as int_gcd
    from collections import defaultdict

    # (A,B,H) : (N, lambda, predicted width). Includes every H <= 6.
    rows = {
        (1,3,4): ((0,1,1), Fraction(1,3), Fraction(1,3)),
        (1,3,5): ((0,0,1), Fraction(1,5), Fraction(3,10)),
        (1,4,5): ((0,1,1), Fraction(1,4), Fraction(1,4)),
        (2,3,5): ((1,1,2), Fraction(1,2), Fraction(1,4)),
        (1,3,6): ((0,0,1), Fraction(1,6), Fraction(1,4)),
        (1,4,6): ((0,1,1), Fraction(1,4), Fraction(1,4)),
        (1,5,6): ((0,1,1), Fraction(1,5), Fraction(1,5)),
        (2,3,6): ((1,1,3), Fraction(1,2), Fraction(1,4)),
        (2,5,6): ((1,2,3), Fraction(1,2), Fraction(1,4)),
    }
    small = set()
    for h in range(2, 32):
        for a in range(1, (h+1)//2):
            for b in range(a+1, h):
                if int_gcd(int_gcd(a,b),h) != 1 or b == 2*a:
                    continue
                key = (a,b,h)
                if h <= 6:
                    small.add(key)
                    N, lam, width = rows[key]
                    coeff = [0]+[(x-lam*y)/z for x,y,z in zip(N,key,(1,2,2))]
                    assert max(coeff)-min(coeff) == width
                    assert (width >= Fraction(1,3)) == (h == 4)
                weights = defaultdict(list)
                for i,j,r in product(range(4),range(2),range(2)):
                    if i+2*j+2*r <= 3:
                        weights[a*i+b*j+h*r].append((i,j,r))
                pairs = {tuple(sorted(v)) for v in weights.values() if len(v)>1}
                assert (len(pairs) > 1) == (h == 4)
                assert pairs <= {((0,1,0),(3,0,0)), ((0,0,1),(3,0,0)),
                                 ((0,0,1),(1,1,0))}
    assert small == set(rows)
    # Case I, H=4. Equality with bounds (1,2) forces Z^2 - T.
    weights = defaultdict(list)
    for i,j,r in product(range(2),range(3),range(2)):
        if i+r<=1 and j+r<=2:
            weights[i+2*j+4*r].append((i,j,r))
    assert [v for v in weights.values() if len(v)>1] == [[(0,0,1),(0,2,0)]]
    print("pole width: 9 small weights, restrictions and equality cases")


def check_zero_interpolation():
    """Finite arithmetic checks for the transverse interpolation argument."""
    from math import gcd as gcd_int
    triangles = 0
    for p0, q0 in product(range(1, 25), repeat=2):
        if gcd_int(p0, q0) != 1:
            continue
        weights = [p0*i + q0*j for i in range(q0) for j in range(p0)
                   if p0*i + q0*j < p0*q0]
        assert len(weights) == len(set(weights)) == (p0*q0+p0+q0-1)//2
        triangles += 1
    for e in range(2, 101):
        for b0 in range(e):
            remainders = (b0, (b0+1) % e)
            # Each of the two endpoints occurs e times in the repeated list.
            assert sum(h*h for h in remainders) >= 1
            contribution = sum(h*(e-h) for h in remainders)
            assert contribution >= e-1
            if contribution == e-1:
                assert 0 in remainders and (2*b0+1) % e != 0
    # W, V and J before using the row's prescribed first and second moments.
    h0, m0 = symbols('h0 m0')
    y0 = m0 + h0
    assert expand(2*y0*m0 - y0**2 + y0 - h0*(1-h0) - m0*(m0+1)) == 0
    print("transverse interpolation:", triangles, "triangles; e=2..100; floor identity")


def check_quintic_jets():
    """Cubic terms at (1,1) in the finite table, over the rationals."""
    from math import comb
    from sympy import Matrix
    expected = {
        (1, 8, 2, 4, 14): [B**2*(2*A+B)],
        (1, 8, 2, 4, 20): [(2*A-B)*B*v for v in (A,B)],
        (1, 10, 2, 4, 20): [(A+2*B)**2*(3*A+B)],
        (1, 10, 2, 4, 26): [(2*A-B)*(A+2*B)**2],
        (1, 10, 2, 4, 32): [(2*A-B)**2*(A+2*B)],
        (2, 8, 2, 6, 14): [(A+B)**3, (A+B)*(7*A**2-6*A*B+3*B**2)],
        (2, 8, 2, 6, 20): [(3*A-B)**2*v for v in (A,B)],
        (2, 10, 2, 6, 26): [(A-2*B)*(3*A-B)**2],
        (2, 10, 2, 6, 32): [(3*A-B)**3],
        (2, 10, 2, 8, 20): [(A+B)**3],
        (2, 10, 4, 6, 14): [(4*A-B)*(A+B)**2],
        (2, 10, 4, 6, 20): [(A+B)**3],
    }
    tests = 0
    for case in (1, 2):
        support = [(i, j, r) for i, j, r in product(range(11),range(6),range(6))
                   if (max(i,j)+r <= 5 if case == 1 else i+2*j+2*r <= 10)]
        for m in range(2, 11, 2):
            for a, b in combinations(range(2, m, 2), 2):
                if (a+b >= m if case == 1 else 2*a >= m or b == 2*a):
                    continue
                for weight in range(2, 5*m+1, 6):
                    tests += 1
                    pts = [(i,j) for i,j,r in support
                           if i*a+j*b+r*m == 5*m-weight]
                    jet = Matrix([[comb(i,total-v)*comb(j,v) for i,j in pts]
                                  for total in range(4) for v in range(total+1)])
                    ker = jet[:6,:].nullspace()
                    if not ker:
                        continue
                    actual = jet[6:,:]*Matrix.hstack(*ker)
                    forms = expected.pop((case, m, a, b, weight))
                    pred = Matrix([[Poly(g, A, B).nth(3-v,v) for g in forms]
                                   for v in range(4)])
                    assert actual.rank() == len(ker) == pred.rank()
                    assert actual.row_join(pred).rank() == len(ker)
    assert not expected
    print("quintic Taylor spaces:", tests, "weight tests; 12 nonzero spaces")


def check_translation_forms():
    """Infinitesimal cancellation for the binary quadratic invariants."""
    from math import comb
    from sympy import diff
    for r in range(1, 18):
        coeff = symbols('u0:'+str(2*r+1))
        invariant = coeff[r]**2
        for i in range(1, r+1):
            weight = (-1)**i * Rational(comb(2*r,r),comb(2*r,r-i))
            invariant += 2*weight*coeff[r-i]*coeff[r+i]
        assert expand(sum((i+1)*coeff[i+1]*diff(invariant,coeff[i])
                          for i in range(2*r))) == 0
        assert invariant.subs(dict.fromkeys(coeff[r+1:],0)) == coeff[r]**2
        roots_i = symbols("r0:"+str(r+1))
        first = sum(roots_i)
        second = sum(a*b for a,b in combinations(roots_i,2))
        pairs = sum((a-b)**2 for a,b in combinations(roots_i,2))
        assert expand(r*first**2-2*(r+1)*second-pairs) == 0
    print("translation forms: r=1..17; differential, restriction, root pairs")


def check_row_surfaces():
    """Danielewski descent, the denominator exception and the terminal pole."""
    from math import gcd as igcd_int
    from sympy import diff
    a, b, v, t0, w0 = symbols("a b v t0 w0")
    # uv=H(x), x'=x-bv^r. Check the change, determinant and its inverse.
    for degree in range(3, 10):
        H = 1+x*(w0+x**(degree-1)+a*x)
        for r in range(1, 7):
            xp = x-b*v**r
            du = cancel((H.subs(x,xp)-H)/v)
            assert du.is_polynomial()
            assert expand((u+du)*v-H.subs(x,xp)-(u*v-H)) == 0
            assert diff(xp,x) == 1
            assert expand(du+du.subs({b:-b,x:xp}, simultaneous=True)) == 0
    count = 0
    for Q in range(2, 21):
        for j in range(1, 81):
            for p0 in range(1, Q*j//2+1):
                n = Q*j-p0
                g = igcd_int(n,j)
                if n*p0 < Q*j*g:
                    assert g == p0 and j % p0 == 0
                    count += 1
    for q0 in range(2, 81):
        for s0 in range(2, 81):
            assert (q0+s0+1 > q0*s0) == (q0 == s0 == 2)
    # The split relation and the congruence for the first pole.
    for L in range(3, 31):
        for m in range(3, 41):
            for h in range(1,m):
                k = 2*m-h
                # If h>1 the exponent N=L is impossible.
                assert (L*h+L*k-1) % m != 0
                if h == 1:
                    assert [d for d in range(L,L+2)
                            if (d+k*L-1) % m == 0] == [L+1]
                    assert [i for i in range(1,k) if (i+1)%m == 0] == [m-1]
    print("row surfaces: 42 changes;", count, "descent inequalities; pole congruences")


def check_orbit_linear():
    """Finite checks for the slopes and the two-line intersection calculation."""
    from math import gcd as igcd_int
    from sympy import diff
    tau, lam, alpha, beta, w, a0, b0, j0, T0 = symbols(
        "tau lam alpha beta w a0 b0 j0 T0")
    # Correct the last jet of the root c0 of P(c,D)=w.
    for j in range(1, 11):
        c0 = tau/alpha + d + d**2
        P0 = alpha*(c-c0) + (c-c0)**2
        cp = c0 + T0/tau*d**j
        rem = expand(cp*P0.subs(c, cp) - T0*d**j)
        assert all(rem.coeff(d, i) == 0 for i in range(j+1))
    # F=x*y-alpha*beta and the two Cramer numerators.
    F0 = c*d+alpha*c+beta*d
    na, nb = c*w+c+beta, d*w-alpha
    assert expand(d*na-c*nb-F0) == 0
    assert expand(alpha*na+(c+beta)*nb-w*F0) == 0
    # Terminal type II with A(d)=d*T0.  Use a*d=1+b*c.
    yy = c+beta
    w0 = yy*b0+d*T0+j0
    H = c*(j0-w0)-yy
    UU = -yy*a0-c*T0
    assert expand(H-d*UU-yy*(d*a0-c*b0-1)) == 0
    assert expand(c*diff(UU,a0)+c*yy) == 0
    # Independent necessary bounds after reducing the row weights.
    for l in range(1, 101):
        for h in range(1, l+1):
            if l % h:
                assert l*h//igcd_int(l,h) > l+h
    hits = set()
    for ell in range(4, 61):
        for r in range(1, 61):
            for sign in (-1,1):
                q0 = r*ell+sign
                for t0 in range(max(1,r-1),r+2):
                    n0, rem = divmod(q0*q0-1, ell*t0*(q0-t0))
                    if rem == 0 and n0 >= 2:
                        hits.add((r,sign,t0,n0))
                        assert q0 == 2*ell-1
    assert hits == {(2,-1,1,2)}
    print("orbit-linear: 10 correction jets; Cramer and terminal identities;"
          " split centers ell=4..60, r=1..60")


def check_orbit_quadratics():
    from sympy import Matrix, diff, resultant

    a0, b0, c0, u0, v0, r0, s0, t0 = symbols("a0 b0 c0 u0 v0 r0 s0 t0")
    mat = Matrix([[a0, b0], [b0, c0]])
    adj = mat.adjugate()
    vec = Matrix([u0, v0])
    w0 = adj*vec
    form = vec*vec.T - r0*mat
    val = r0*mat.det()
    assert expand(val**2 + (adj*form).trace()*val + mat.det()*form.det()) == 0
    assert (w0*w0.T-adj*form*adj-val*adj).applyfunc(expand).is_zero_matrix
    m0 = a0*c**2+2*b0*c+c0
    aux = (a0*c+b0)*s0+u0
    assert expand(m0*aux-(a0*c+b0)*(m0*s0+u0*c+v0)-w0[0]+c*w0[1]) == 0
    poly = u0*c**3+v0*c+r0
    rem = c**4+a0*c**2+s0
    g = A*b_**2/2 + poly*b_ + rem
    h = A*b_ + poly
    assert expand(2*(diff(g,b_)*diff(h,c)-diff(g,c)*diff(h,b_))
                  -diff(poly**2-2*A*rem,c)) == 0
    # Pair of reciprocal resultants on u=0, b*c=-1, u*d-b*c=1.
    for m0 in range(4, 10):
        low = x**(m0-1)+x+1
        top = (x+t0)*low-1
        rb = resultant(top,low-z,x)
        rc = resultant(top,x+t0-1/z,x)
        assert cancel(rb+z**m0*rc) == 0
    for ell in range(4, 82, 2):
        for count in range(1, 61):
            for sign in (-1, 1):
                width = ell*count+sign
                for small in range(max(1,(width-3)//2),width//2+1):
                    den = ell*small*(width-small)
                    n, rem0 = divmod(width**2-1,den)
                    assert rem0 or n < 2
    for length in range(3, 201):
        bound = (length+1)//2 + 2
        assert (2*length-1)*(bound-1) < length**2+3*length-1
    print("orbit-quadratic: adjugate, Jacobian, reciprocal resultants m=4..9,"
          " split centers ell=4..80, pole bound L=3..200")


def check_equal_orbit():
    # Highest terms of the five relations, in graded reverse lexicographic order.
    r, v, w, y, z0, D, lam, mu = symbols("r v w y z0 D lam mu")
    U = v-lam*w+mu*r
    f1, f2 = r**2-D*U, r*v-D*y
    f3, f4, f5 = v**2-r*y+lam*D*z0+mu*D*y, v*w+D*z0, w*y+r*z0
    for f, lm in zip([f1,f2,f3,f4,f5], [r**2,r*v,v**2,v*w,w*y]):
        p0 = Poly(f,r,v,w,y,z0,D)
        assert p0.LM(order='grevlex').as_expr() == lm
    assert expand(v*f1-r*f2-D*(-f3+lam*f4-mu*f2)) == 0
    assert expand(v*f2-r*f3-y*f1+lam*D*f5) == 0
    assert expand(w*f2-r*f4+D*f5) == 0
    assert expand(w*f3-v*f4+r*f5-z0*f1-mu*D*f5) == 0
    assert expand(y*f4-v*f5+z0*f2) == 0
    # Exact changes of coordinates in the cubic exclusion.
    j, j2, j1, j0, p0, b0 = symbols("j j2 j1 j0 p0 b0")
    for J in (j*r**2+j1*r+j0, j*r**3+j2*r**2+j1*r+j0):
        U = -(b0+J)/p0
        W = D*U-r**2
        a0 = (1+r*b0)/D
        if J.has(j2):
            Y = a0+j*D*U**2-2*j*U*W+j2*r*U+j1*U
            assert cancel(D*Y-1+p0*U*r+j*W**2-j2*r*W-j1*W+j0*r) == 0
        else:
            eta = -1/p0
            Y = -(a0+(j*r+j1)*U)/p0+j1*U/p0
            T = U-j*W/p0+j1*r/p0+j0/p0
            Z = r*Y-U*T
            assert cancel(D*Y-r*T-eta) == 0
            assert cancel(D*Z-eta*r+W*T) == 0
            assert cancel(r*Z-eta*U+W*Y) == 0
    a0,e0 = symbols("a0 e0")
    lead = (2*a0**2/e0-a0**2/(2*e0))**2-2*e0*a0*(a0/e0)**3
    assert cancel(lead-a0**4/(4*e0**2)) == 0
    p1,p2,h1,h2,g1,g2 = symbols("p1 p2 h1 h2 g1 g2")
    H1,H2 = h1**2-2*p1*g1,h2**2-2*p2*g2
    H12 = h1*h2-p1*g2-p2*g1
    assert expand((p1*h2-p2*h1)**2-p1**2*H2+2*p1*p2*H12-p2**2*H1) == 0
    print("equal row poles: leading terms, five S-polynomial identities,"
          " cubic coordinates, quartic branch, polarization")


def check_weighted_cubic():
    from sympy import symbols, expand, cancel, Poly
    D,S,T,t,u,v,m,n,s = symbols("D S T t u v m n s")
    # Compute the remainder A*D+B under D^2=S*D−T.
    A,B = 0,1
    for coeff in (2*t, t**2+2*u, 2*t*u+2*v, m, n):
        A,B = expand(S*A+B), expand(coeff-T*A)
    A,B = A-s/T,B+s*S/T
    assert cancel(A - (S**4+2*t*S**3+(t**2+2*u)*S**2+(2*t*u+2*v)*S+m
                       -(3*S**2+4*t*S+t**2+2*u)*T+T**2-s/T)) == 0
    assert cancel((S**2-T+t*S+u)**2-A-(u**2+2*t*v-m)
                  - (T*(S+t)**2-2*v*(S+t)+s/T)) == 0
    F = Poly(expand(T*((S+t)*A-B)), T)
    assert F.degree() == 3 and F.nth(3) == -S-t and F.nth(0) == -2*s*S-s*t
    assert Poly(F.nth(2)+2*S**3,S).degree() <= 2
    assert Poly(F.nth(1)-S**5,S).degree() <= 4
    print("weight (2,1): cubic remainder, leading and constant coefficients")


def check_strict_double():
    from sympy import symbols, cancel, poly
    p,L,a,g1,g0,p0,b,c,D,U,X,Y,t,xi = symbols('p L alpha g1 g0 p0 b c D U X Y t xi')
    p1,e = p*a-g1,p*L/2
    P = p*D**2+p1*D+p0
    G0,E = g1*D+g0,e*(D+a)
    J,k0 = (G0-P)/L,p*(p0+g0)
    K = poly(cancel(P**2+2*E*(D*J+1)),D)
    assert K.degree()==2 and cancel(K.nth(2)-(g1**2+k0))==0
    W = (c+L)*U+P
    X0,Y0 = W-g1*D+p0,2*e*b+p*D*U
    b0 = ((U-J)*D-1)/c
    M = (c+L)*U**2+2*P*U+2*E*b
    assert cancel(M-U*X0-(D+a)*Y0)==0
    assert cancel((c*M-W**2+K.as_expr()-L*U*(g1*D-p0-W)).subs(b,b0))==0
    assert cancel((c*Y0-p*D*(X0-p0-g0)+2*e).subs(b,b0))==0
    B = Y*X+(2*g1*Y+k0*U-2*p*xi)*D-L*U*Y-2*p0*Y+2*e*U
    assert cancel(B.subs({X:X0,Y:Y0,xi:M/2}).subs(b,b0))==0
    A = U*X+(D+a)*Y-2*xi
    T = k0+2*g1*t-t**2
    C = T*(t*T-p*(a*t**2+2*p0*t-2*e))/(2*L*p**2*t)
    assert cancel((B-t*A).subs(Y,t*U).subs(U,2*p*xi/T)-4*L*t*p**2*xi*(C-xi)/T**2)==0
    # Nodal discriminant and the reciprocal quartic (g1=k0=0).
    y = symbols('y')
    H = -L*y**4+2*e*y**3+4*p*p0*xi*y**2-4*p**2*xi**2*a*y+8*p**2*xi**3
    quartic = C.subs({g1:0, g0:-p0, t:-2*p*xi/y})
    assert cancel(y**4*(quartic-xi)-xi*H/L)==0
    k,la,be,T1 = symbols("k la be T1")
    assert cancel((T1**2-2*k*la*D**2)**2-4*k**2*la**2*D**4
                  - T1**2*(T1**2-4*k*la*D**2))==0
    print('strict double: two quadrics and centre map')


def check_cubic_evaluation():
    from fractions import Fraction as f
    from math import floor
    def check(case,L,b,m,s,i,j,t,roots,Ps,ns,dis,n_in,n_out):
        assert max(i,j+L,t+2*L)<=b,(case,L,b,m,s,i,j,t)
        assert [L,2,L+1][s]<=m-L-1,(case,L,b,m,s,i,j,t)
        assert n_in == i+j+t+3+2+s
        for r,p,n in zip(roots,Ps,ns):
            assert max(i,j+r,t+2*r,[max(r,1),max(r,2),max(r+1,2)][s]+p)<=n,(case,r,p,n)
        assert n_out==3+floor(sum(ns)-f(dis,2)) and n_in>n_out
    # Piecewise affine bounds, including each breakpoint and its limiting values.
    for L in [f(1),f(4,3),f(3,2),f(5,3),f(2)]:
        check("1a",L,2*L+2,2*L+2,2,4,3,2,(2,1,1),(3,2,2),(6,4,4),4,16,15)
        if L>=f(3,2):
            check("1b",L,2*L+2,2*L+2,2,5,3,2,(2,f(3,2),f(3,2)),(3,f(5,2),f(5,2)),(6,5,5),5,17,16)
        m=max(3*L,5)
        check("2",L,m if L!=f(5,3) else f(14,3),m,1,4,3,1,[f(5,3)]*3,[f(8,3)]*3,[f(14,3)]*3,10,14,12)
        m=max(3*L,L+3)
        check("3",L,m if L!=f(3,2) else 4,m,1,4,2,1,[f(3,2)]*3,[f(5,2)]*3,[f(9,2)]*3,9,13,12)
        m=max(3*L,4)
        check("4a",L,m,m,0,4,2,1,[f(4,3)]*3,[f(7,3)]*3,[4]*3,8,12,11)
        if L==f(4,3):
            check("4b",L,f(10,3),m,0,3,2,0,[f(4,3)]*3,[f(13,6)]*3,[f(7,2)]*3,8,10,9)
        check("5",L,3*L,3*L,0,3,2,1,[1]*3,[2]*3,[3]*3,3,11,10)
    print("cubic evaluation: weighted bounds and all dimension deficits")


def check_equal_contact():
    from math import comb
    from sympy import symbols, Poly, expand
    # Laurent support of the four matrix entries in the two substitutions.
    for m in range(4, 101):
        for j in range(3, m):
            chart_a = [(m,0,0),(m-1,1,0),(m-j,0,1),(m-2,2,0),
                       (m-j-1,1,1),(-m,0,0)]
            chart_d = [(m-1,1,0),(m-2,2,0),(m-j,0,1),
                       (m,0,0),(m-j+1,-1,1),(2-m,-2,0)]
            assert all(i+r+j*s <= m for i,r,s in chart_a)
            assert all((m-2)*r <= 2*i for i,r,s in chart_d)
    for s in range(1, 101):
        for a in range(4*s+1):
            for b in range(4*s-a+1):
                if (a-1)*(b-1) >= 9*comb(s,2):
                    assert s == 1 or (s,a,b) == (2,4,4)
    t, c, z = symbols('t c z')
    for m in range(5, 51):
        k = 2*m-1
        L = k-3
        assert k*L+L+1 == 2*m*L+1
        for j in range(1,L+1):
            assert 2*L+4*j < k*j+L+2
        for r in range(1,L+1):
            assert (m-2)*r > (m-1)*(r-2)
        if m <= 9:
            # The top coefficient after Z = c*eta^(2m)*t + ... .
            eta = symbols('eta')
            Z = (c*t+z)*eta**(2*m) + eta**m
            Q = Z**L + Z**(L-1)*eta**m - eta**(m*(L+1))
            assert expand(Poly(eta*Q,eta).nth(2*m*L+1)-(c*t+z)**L) == 0
    print("equal contact: two charts, genus, intersections and leading powers")


def check_row_secants():
    from sympy import symbols, cancel
    s, j, t, x, v, w, a, b, d, r, u = symbols('s j t x v w a b d r u')
    pf = -1+(1-s)*(1-j)/(1-t)+s*j/t
    assert cancel(pf*t*(1-t)-(s-t)*(j-t)) == 0
    K, H = a*x+d*u, b*x-d
    Tv, Tw = K+H*v, K+H*w
    assert cancel(v*x/Tv-w*x/Tw-x*K*(v-w)/(Tv*Tw)) == 0
    assert cancel(x/Tw-x/Tv-x*H*(v-w)/(Tv*Tw)) == 0
    for m in range(5,101):
        k=2*m-1
        assert 9*m*m>16*k
        for r in range(5,101):
            assert (m*r)**2-2*k*m*r > 2*k*(r-2)**2
        for L in range(3,101):
            assert ((2*L+1)*m+1 <= L*k+2*L+3) == (L>=m-2)
    print("row secants, cross ratios and genus estimates")


def check_conic_poles():
    import sympy as s
    X,T,V,P,Q,B,J1,J2,c0=s.symbols('X T V P Q B J1 J2 c0')
    def verify(e):
        assert s.cancel(e)==0
    q=X*V-T**3-T*J1
    h=T**2*P+V*q
    j0=X*(T*V+P)-T**4-T**2*J1-J2-c0
    verify(X*P+T*q-J2-c0-j0)
    verify(T*h-V*(J2+c0)+P*(q+T*J1)-V*j0)
    verify(X*h-T**2*(J2+c0)-q**2-T*J1*q-T**2*j0)
    f1=X*V-T**3
    f2=X*P+T*Q
    f3=V*Q+T**2*P
    f4=T*B-V*J2+P*Q+T*P*J1
    f5=X*B-T**2*J2-Q**2-T*J1*Q
    verify(P*f1-V*f2+T*f3)
    verify(Q*f1-X*f3+T**2*f2)
    verify(B*f1-V*f5+T**2*f4-(Q+T*J1)*f3)
    verify(B*f2-P*f5-Q*f4-J2*f3)
    verify(X*f4-T*f5+J2*f1-(Q+T*J1)*f2)
    print("3 identities and 5 S-pairs verified")


def check_six_and_disks():
    from sympy import symbols, expand, Poly, binomial
    T,V,L,p,q,x,X,A,z = symbols("T V L p q x X A z")
    U = T**2-x*X
    P1 = x**3-T*X-p*x*T-q*x**2
    P2 = x**2*T-X**2-p*x*X-q*x*T
    K = (x**2-q*x)*P1-(X+p*x)*P2+(x*T+p*X-q*T+p**2*x)*U
    def chart(poly):
        return expand(poly.subs(X,x**2*L-A*T-x*(A**2+p)).subs(T,V+x*A)
                      .subs(x,A**3+p*A+q+V*L))
    for rel in (P1-U*A, P2-U*(x*L-A**2), K-U**2*L):
        assert chart(rel)==0
    assert expand((A-z)*(A**2+A*z+z**2+p)-(A**3+p*A-z**3-p*z)) == 0
    kappa, s, w, t, delta, B = symbols("kappa s w t delta B")
    R = w**3*(1+w)**2-3*kappa*t*w**2*(1+w)+s*t**2*w**2
    assert expand(R.subs(w,kappa*t)).coeff(t,4)==-kappa**4+s*kappa**2
    assert expand(R.diff(w).subs(w,kappa*t)).coeff(t,3)==-kappa**3+2*s*kappa
    for n in range(3,31):
        r=n+1
        def coef(i):
            if i>2*n+1: return 0
            return (A if i%2 else B)*binomial(n,i//2)*(-delta)**(n-i//2)
        c=1
        inv=coef(r)**2
        for i in range(1,r+1):
            c=-c*Fraction(r+i,r-i+1)
            inv+=2*c*coef(r-i)*coef(r+i)
        assert set(Poly(inv,A,B,delta).monoms()) == {(0,2,n-1),(2,0,n)}
    # Swap the two coordinates in the last split case, L=3, m=3s-1.
    for step in range(2,501):
        m, k = 3*step-1, 5*step-2
        assert 2*m>3*step+1 and 7*m+1==6*step+3*k
        assert all(9*step+i*(k-step)<6*step+3*k for i in range(3))
        terms = {(i,j) for i,j in product(range(8),repeat=2)
                 if (step-1)*i+step*j>9*step-3 or (i,j)==(3,6)}
        assert min(i+j for i,j in terms)==9
        assert {(i,j) for i,j in terms if i+j==9}=={(3,6),(2,7)}
        assert all(i>=3 and j>=2 for i,j in terms-{(2,7)})
    opts = [(m,i,j) for m in range(4,13,2) for i in range(2,m,2)
            for j in range(i,m,2) if m-i-j>=4]
    assert opts==[(8,2,2),(10,2,2),(10,2,4),(12,2,2),(12,2,4),(12,2,6),(12,4,4)]
    print("cone chart, sextic coefficients, seven pole patterns and split disks")


def check_split_elimination():
    import sympy as sp
    y, z, a, l, p = sp.symbols("y z a l p")
    V=1+z*y/p
    J=y**3-3*l*y**2*V+3*l**2*y*V**3-l**3*V**5
    assert sp.expand(J.subs(y,l)).coeff(z,1)==l**4/p
    K=(y-l)**3+z*a*y*(y-l)**2
    assert sp.expand(K.diff(y).subs(y,l-z*a*l/3)).coeff(z,2)==-a**2*l**2/3
    for s in range(2,51):
        m=3*s-1
        for j in [1,2]:
            if j==2 and s==2: continue
            e=j*(s+1)-s
            candidates=set()
            for i,b,c,k in product(range(5),range(6),range(7),range(12)):
                if b*c or i*m+2*s*b+(2*s-1)*c+s*k>4*m:continue
                if i*e+b*(s+1)+c*(2*s-1)+s*k>m+3*e:continue
                h=b+1-c+j*(i-3)
                r=3*c+k-1-i
                if h<=0:continue
                if j==2:
                    assert 3*h+2*r<0
                elif -2*r<=5*h:
                    candidates.add((i,b,k))
            if j==1:
                assert candidates=={(2,2,0),(1,2,0),(2,1,1),(3,0,2),(3,1,0),(4,0,0)}
    print("Split disks: both auxiliary weights and cubic identities verified")


from collections import defaultdict

# (m, beta, W, p, l, V_{2i} supports, upper bounds for J, J_t)
CASES = {
    'A': (8, 6, 20, -1, 2, [(1,), (-2, 2)], 5, 4),
    'B': (8, 6, 20, 3, 10, [(-3, 1), (-2, 2)], 5, 4),
    'C': (10, 6, 32, 3, 9, [(1,), (-3, 2), (-2, 3), (-1, 4)], 5, 4),
    'D': (10, 8, 20, -1, 0, [(1,)], 3, 3),
    'E': (10, 8, 26, -1, 2, [(1,), (-3, 2), (-2, 3)], 6, 4),
    'F': (12, 10, 26, -1, -1, [(1,), (2,)], 2, 2),
    'G': (12, 10, 32, -1, 2, [(1,), (2,), (-3, 3), (-2, 4)], 5, 4),
}
EDGE = {'A': (2, -3), 'B': (2, 5), 'C': (2, 6), 'E': (2, -4), 'G': (4, -4)}
SKIP = {
    'A': {(2, -7), (2, 5), (4, -6), (4, 6)},
    'B': {(2, -7), (2, 5), (4, -10), (4, 6), (6, 7), (8, 8)},
    'C': {(2, -9), (2, -4), (2, 6), (4, -8), (4, 7), (6, -7), (6, 8), (8, 9)},
    'D': {(2, -4), (2, 6)},
    'E': {(2, -4), (2, 6), (6, -7)},
    'F': {(2, 7), (4, -4), (6, -3)},
    'G': {(2, -5), (4, -4)},
}


def check_cubic_supports():
    for name, (m, beta, W, p, ell, centers, bound_b, bound_a) in CASES.items():
        s = (W + 1) // 3
        r = 2 * m - 2 - beta - s
        N, d = 3 * s - 5 * r, 2 * len(centers)
        groups = defaultdict(list)
        for i, j, k, h in product(range(7), repeat=4):
            if i * h or i + j + k + h > 6:
                continue
            g = W - m*i - (m-2)*j - (m-beta)*k - (m-4)*h
            e = j + 2*h + p*k - ell
            if g >= 0 and (g or not e):
                groups[g, e].append((k, h))
        for terms in groups.values():
            assert len({k for k, h in terms}) == len(terms)
        # Raw Taylor supports in t before substitution.
        def raw(omit):
            result = defaultdict(set)
            for (g, e), terms in groups.items():
                if (g, e) in omit:
                    continue
                for k, h in terms:
                    for a in range(h + 1):
                        for b in range(h - a + 1):
                            G = g + (beta - 2)*a + (2*m - 4)*b
                            E = e + (p - 1)*a - 2*b
                            if G == 0:
                                result[0, 0].update(range(3, 5 if name in 'DF' else 4))
                            else:
                                result[G, E].update(range(k + a + 1))
            return result

        def coeff(g, delta, V, omit):
            result = set()
            for (q, e), powers in raw(omit).items():
                if q > g:
                    continue
                layer = {(q, e)}
                for n in range(delta, max(powers) + 1):
                    if n in powers:
                        result.update(y for x, y in layer if x == g)
                    layer = {(x + a, y + b) for x, y in layer for a, b in V if x + a <= g}
            return result

        edge = EDGE.get(name)
        end = max(d, max(x for x, _ in SKIP[name]), 0 if edge is None else edge[0]*(3 if name == 'A' else 2))
        omit = set()
        V = set()
        for g in range(2, end + 1, 2):
            for delta in (0, 1):
                assert len(coeff(g, delta, V, omit))*r < (3-delta)*s - g + r
            # All ordinary eliminations have no contribution from older terms.
            for G, E in SKIP[name]:
                if G != g or (G, E) == edge:
                    continue
                assert len(groups[G, E]) in (1, 2)
                for delta in (0, 1):
                    assert E not in coeff(g, delta, V, omit | {(G, E)})
                omit.add((G, E))
            if edge and g == edge[0]:
                # All terms attaining the extreme slope up to 2g (A: 3g).
                # Hence on this edge only v, -3v and (A) 3v^2 contribute
                # to the obstruction -3v^2 respectively v^3.
                e = edge[1]
                stop = g*(3 if name == 'A' else 2)
                extreme = {(a, b) for a, b in raw(omit) if 0 < a <= stop and (b*g-e*a)*e >= 0}
                allowed = {(g, e)}
                if name == 'A':
                    allowed.add((2*g, 2*e))
                assert extreme == allowed, (name, extreme)
                assert len(groups[edge]) == (4 if name == 'A' else 3)
                for a in range(2, stop + 1, 2):
                    cur = {(u, y) for u, y in V if u < a}
                    for b in range(g, a, 2):
                        cur.update((b, y) for y in coeff(b, 2, cur, omit))
                    for delta in (0, 1):
                        assert len(coeff(a, delta, cur, omit))*r < (3-delta)*s - a + r
                if name != 'A':
                    omit.add(edge)
            if g <= d:
                powers = coeff(g, 2, V, omit)
                if name == 'A' and g == 2:
                    powers.discard(-3)
                assert powers <= set(centers[g//2-1]), (name, g, powers)
                V.update((g, y) for y in powers)
        assert omit == SKIP[name]
        # Minkowski sums in the last paragraph.
        I = {(0, 0)} | {(2*i, e) for i, values in enumerate(centers, 1) for e in values}
        L = {(0, 0), (2*m - 4, -2)} | {(g + beta - 2, e + p - 1) for g, e in I}
        counts = defaultdict(set)
        for key, terms in groups.items():
            if key in omit:
                continue
            for k, h in terms:
                layer = {key}
                for step in [I]*k + [L]*h:
                    layer = {(g + a, e + b) for g, e in layer for a, b in step if g + a <= N}
                for g, e in layer:
                    counts[g].add(e)
        assert 3*(d + 2) > N
        for g in range(N + 1):
            n = len(counts[g])
            assert n <= bound_b and (n <= 5 or (name, g) == ('E', 20))
            assert n*r < 3*s-g+r
            if g <= N-d-2:
                assert n <= bound_a and n*r < 2*s-g+r
        print('K=3 jets', name, 'OK')


def check_six_faces():
    """Enumerate the cubic directions and quartic faces over Q."""
    from math import comb
    import sympy as sy
    x, w, A, B = sy.symbols('x w A B')
    patterns=[(1,10,2,4),(1,12,2,4),(1,12,2,6)]
    patterns += [(2,m,a,b) for m,a in ((8,2),(10,2),(12,2),(12,4))
                 for b in range(a+2,m,2) if b!=2*a]
    quartics, cubics = {}, set()
    for case,m,a,b in patterns:
        T = 2*m-a-b
        for W in range(2,6*m+1,2):
            if 2*(W+1)<3*T: continue
            S = [(i,j) for i,j,l in product(range(13),range(7),range(7))
                 if a*i+b*j+m*l==6*m-W and
                 (max(i,j)+l<=6 if case==1 else i+2*j+2*l<=12)]
            if len(S)<4: continue
            F=sy.Matrix([[comb(i,t-u)*comb(j,u) for i,j in S]
                         for t in range(5) for u in range(t+1)])
            K=F[:6,:].nullspace()
            if not K:continue
            key=(case,m,a,b,W)
            Q=F[:10,:].nullspace()
            if Q:
                assert len(Q)==1 and not F.nullspace()
                quartics[key]=sum(z*x**i*w**j for z,(i,j) in zip(Q[0],S))
            if (W+1)%3 or (W+1)>=3*T or 5*(T-(W+1)//3)>W+1:continue
            image=F[6:10,:]*sy.Matrix.hstack(*K)
            conditions=[sum(c[u]*comb(3,u)*A**(3-u)*B**u for u in range(4))
                        for c in image.T.nullspace()]
            if conditions and sy.gcd_list(conditions)==1:continue
            cubics.add(key)
            if a==4 or case==1:
                q=sy.gcd_list(conditions)
                if a==4:
                    assert sy.simplify(q.subs(B,0))==0
                    p=(x**3-1)**3*(x if W!=26 or b==6 else 1)*(w if W==26 else 1)
                else:
                    p=x**2*(x*w**2-1)**3 if m==10 else x**2*(w**2-1)**3
                assert not Q
                assert set(sy.Poly(p,x,w).monoms())<=set(S)
                assert all(v==0 for v in F[:6,:]*sy.Matrix([sy.expand(p).coeff(x,i).coeff(w,j) for i,j in S]))
    expected={(1,10,2,4,32):(x**2-w)**2*(x*w**2-1)**2}
    for m in (8,10,12):
        expected[2,m,2,6,6*m-24]=(x**3-w)**4
        expected[2,m,2,m-2,2*m]=(x*w-1)**4
    for j in range(1,4): expected[2,8,2,6,16+2*j]=(x**3-w)**j*(x*w-1)**(4-j)
    for b in [6,10]:expected[2,12,4,b,24]=(x**3-1)**4
    assert expected.keys()==quartics.keys()
    for key,p in quartics.items():assert not sy.cancel(p/expected[key]).free_symbols
    expected={(1,10,2,4,26),(1,12,2,6,32),(2,8,2,6,14)}
    expected |= {(2,m,2,b,W) for m,b,W,*_ in CASES.values()}
    expected |= {(2,12,4,b,W) for b,W in [(6,26),(6,32),(10,20),(10,26)]}
    assert cubics==expected,(cubics-expected,expected-cubics)
    # At beta=10 W=26 the two top levels have a common rational parameter.
    S=set()
    for i,j,k,h in product(range(7),repeat=4):
        if i*h or i+j+k+h>6 or 3*i+2*j+k+h>7:continue
        if 3*i+2*j+k+h==6:
            S.update(range(j+2*h-k,j+2*h+2*k+1,3))
        elif 3*i+2*j+k+h==7 and h and k>=1:
            S.update(range(j+2*h-k-2,j+2*h+2*k+2,3))
    assert S<=set(range(-6,13,3)),S
    print('Sextic Taylor matrices:',len(cubics),'cubic tuples and',len(quartics),'quartic faces')


def check_cone_nine_edges():
    import sympy as sy
    z,m,n=sy.symbols('z m n')
    a=3*m/2
    A=1+a*z+(m**2/4+2*n)*z**2
    L=z+m*z**2+n*z**3
    K=z**2+(2*m-a)*z**3
    expr=sy.expand(A**2*z**3-3*A*L*K+2*L**3)
    assert sy.expand(A*K-L**2).coeff(z,4)==0
    assert expr.coeff(z,4)==0
    assert sy.expand(expr.coeff(z,5)+(m**2-4*n)/4)==0
    assert sy.expand(expr.coeff(z,6)+m*(5*m**2-24*n)/8)==0
    terms=set()
    for i,j,k,h in product(range(7),repeat=4):
        if i*h or i+j+k+h>6:continue
        g,q=8-3*i-2*j-k-h,i+j+h-3
        if g<0 or (g==0 and q<0):continue
        if g+q<0:
            terms.add((g,q,k))
            continue
        assert q+k<=3 and g+2*q-i>=-3 and g+2*q+2*k<=8
        if g+2*q-i==-3:assert g+q==j==h==0
        if q+k==3: assert i==0 and g<=2
        if g+q==0:assert 0<=k-g<=3 and g+i<=3
    assert terms=={(1,-2,4),(1,-2,5),(2,-3,6)},terms
    print('Exponents and cubic identities for the transcendental residue verified')


def check_section_genera():
    """Hurwitz formula in the proof of the large-pole corollary."""
    from math import gcd
    large = {}
    for m in range(1,101):
        for a,b in [(3,5),(5,3)]:
            for j in range(m%2,201,2):
                if not j and a==5:continue
                d=gcd(m,j)
                M,J=m//d,j//d
                nu=1+int(M%2==J%2==1)
                assert d*nu%2==0 and (b*M+J)%nu==0
                branch=(b*M+J)//nu + int(M%a!=0)+int(J%a!=0)
                g=d*nu//2*((a-1)//2)*(branch-2)
                assert 4*g==(a-1)*(b*m+j-nu*d*((M%a==0)+(J%a==0)))
                if not j:assert g==2*m
                elif a==3:assert 3*g>=7*m
                else:assert 5*g>=14*m
                if g<=36 and m>=13:
                    assert a==3 and j<=72-3*m
                    if j:assert 4*g+4+3*m-4*j>144
                    large.setdefault(m, []).append(j)
    assert large=={13:[1,3,5,7,9],14:[0,2,6],15:[5],16:[0],18:[0]}
    print("Genus bounds and the complete list for D=7, m>=13:",large)


from collections import defaultdict
from itertools import product
from math import comb
from sympy import Matrix, Poly, symbols

def monomial_candidates():
    for m, values in [(13, [1,3,5,7,9]), (14, [2,6]), (15, [5])]:
        for J in values:
            def choices(limit):
                for a, l in product(range(1,m), range(J+1)):
                    t = m*l - J*(m-a)
                    if (m-a-l)%2 == 0 and abs(t) <= limit:
                        yield a, l, t
            for a, l, t in choices(4):
                for b, k, u in choices(4):
                    if a < b and a+b < m and l+k >= J:
                        yield 1,m,J,a,b,t,u
                if 2*a < m and 2*l >= J:
                    for b, k, u in choices(8):
                        if a < b and (b,u) != (2*a,2*t):
                            yield 2,m,J,a,b,t,u

def monomial_support(case,m,a,b,t,u):
    P = defaultdict(list)
    for i,j,k in product(range(15),range(8),range(8)):
        if (max(i,j)+k <= 7 if case == 1 else i+2*j+2*k <= 14):
            P[7*m-a*i-b*j-m*k,t*i+u*j].append((i,j))
    return P

def check_large_poles():
    x,w = symbols("x w")
    A, B = x**3-w, x**2*w-1
    block = {
        (1,3,6,W):[w**((72-W)//6)*(x**2-w)**3*(x*w**2-1)] for W in (66,72)
    }
    block.update({
        (2,3,9,57):[A**2*B**2,A**2*(x**5-3*x**2*w+x*w**3+1)],
        (2,3,9,60):[(x-w**2)*A**3,w*A**4],
        (2,3,9,63):[A**3*B,x**2*A**4],
        (2,3,9,66):[x*A**4],
        (2,3,12,48):[(x**4-w)*(x*w-1)**3],
        (2,3,12,51):[(x**4-w)**2*(x*w-1)**2],
    })
    slopes = set()
    for case,m,J,a,b,t,u in monomial_candidates():
        T = 2*m-a-b
        seen = set()
        for (W,L), P in monomial_support(case,m,a,b,t,u).items():
            if m == 15:
                assert t == u == 0
                if not 3*T+4 <= W+1 < 4*(T-1):
                    continue
                M = Matrix([[comb(i,p)*comb(j,q) for i,j in P]
                            for p in range(4) for q in range(4-p)])
                base = block.pop((case,a,b,W), [])
                assert len(P)-M.rank() == len(base)
                if base:
                    V = [Poly(v,x,w) for v in base]
                    assert all(set(v.monoms()) <= set(P) for v in V)
                    R = Matrix([[v.coeff_monomial(z) for v in V] for z in P])
                    assert (M*R).is_zero_matrix and R.rank() == len(base)
                continue
            assert t
            expected = J+3*(t+u-m)
            h = W+1-3*T
            if h == 0 and L == expected:
                assert len(P) < 4
            if h <= 0 or len(P) < 5:
                continue
            assert len(P) == 5 and W not in seen and case == 2
            seen.add(W)
            if t == -u:
                assert a+b == m and W == 3*m and P == [(j,j) for j in range(5)]
                continue
            assert m == 13 and (t,u) == (2,6) and b == 3*a
            assert (a,J) in [(2,1),(3,5),(4,7)]
            N = L//2
            assert N in range(12,16) and W in ([91-a*N,78-a*N] if N == 12 else [91-a*N])
            assert sorted(P) == sorted((N-3*j,j) for j in (range(1,6) if N == 15 else range(5)))
            for d,g in product(range(1,h),range(1,N-8)):
                if (d+a*g)%13 == 0 and 2*g*h >= (2*N-expected)*d:
                    slopes.add((a,N,h,g,d))
    assert not block
    assert slopes == {(2,15,8,6,1),(3,15,5,4,1),(3,14,8,4,1),(3,13,11,4,1),
                      (4,14,6,3,1),(4,13,10,3,1),(4,12,14,3,1)}
    print("七次の非定数初項の三表を確認")

def check_graph_faces():
    from sympy import Matrix
    from math import comb
    pairs = [(1,2,12),(2,2,6),(2,2,12),(2,2,14),(2,6,10)]
    expected = [
        ([26,38,50],[]), ([],[72,82,84,86,88]), ([],[]),
        ([32,44],[32,34,44,46,48]), ([32,38,44],[32,36,38,42,48])]
    for (case,a,b),table in zip(pairs,expected):
        T=32-a-b
        e=3 if b==6 else (-2 if b==12 else -1)
        found=[]
        for W in range(7*min(16-b,16-a-(a if case==2 else b)),4*T,2):
            if 2*(W+1)<3*T:continue
            P=[(i,j) for i,j,k in product(range(15),range(8),range(8))
               if a*i+b*j+16*k==112-W and
               (max(i,j)+k<=7 if case==1 else i+2*j+2*k<=14)]
            if len(P)<4:continue
            for K in [3,4]:
                if K==3 and ((W+1)%3 or W+1>=3*T):continue
                M=Matrix([[comb(i,p)*comb(j,q) for i,j in P] for p in range(K) for q in range(K-p)])
                N=M.nullspace()
                if not N:continue
                def on_graph(z,u):
                    return [sum(c*comb(j,u) for c,(i,j) in zip(z,P) if i+e*j==d) for d in set(i+e*j for i,j in P)]
                J=Matrix([[comb(i,3-q)*comb(j,q) for i,j in P] for q in range(4)])
                if K==3:
                    assert all(not any(on_graph(v,0)) for v in N)
                    if 2*(W+1)>3*T:
                        V=Matrix([comb(3,q)*(-e)**(3-q) for q in range(4)])
                        N=M.col_join(Matrix.hstack(*V.T.nullspace()).T*J).nullspace()
                        if not N:continue
                assert all(not any(on_graph(v,u)) for v in N for u in range(K)),(case,a,b,W,K)
                if K==4 or any(any(J*v) for v in N):found.append((W,K))
        assert tuple([W for W,j in found if j==k] for k in [3,4]) == table
    print("十六位の極の五通りでグラフの重複度を確認")

def check_short_polar():
    """Scaled equations for the critical values on the two nonvertical charts."""
    t, V, u = symbols('t V u')
    for L in range(3, 11):
        c = symbols('c0:'+str(L+1))
        Q = V*(V+1)**(L+1)-sum(c[j]*t**(j+1)*(V+1)**(L-j) for j in range(L+1))
        H = Poly(Q.diff(V).subs(V,t*u),t)
        assert H.degree()==L+1 and expand(H.LC()-(L+2)*u**(L+1))==0
        # Subtract the derivative term, which vanishes at a critical point.
        F = Poly((Q-V*Q.diff(V)/(L+2)).subs(V,t*u),t)
        assert F.degree()==L+1 and F.LC().subs(u,0)==-c[L]
        Q = V**(L+1)-sum(c[j]*V**(L-j)*(t*V-1)**j for j in range(L+1))
        H = Poly(Q.subs(V,t**L*u),t)
        assert H.degree()==L*(L+1) and expand(H.LC()-u**L*(u-c[L]))==0
    cases={(h,m) for m in range(3,11) for h in range(2,m) if 2*h<m and (m+1)%h==0}
    assert cases=={(2,5),(2,7),(2,9),(3,8)}
    assert [L for L in range(3,201) if (9*L+14)*(L-1)<=4*L*(2*L+1)]==[3]
    print('Critical-value scalings for 3 <= L <= 10 and four small pole pairs verified')


def check_mixed_faces():
    from sympy import Matrix
    from math import comb
    x,w=symbols('x w')
    faces={}
    for case,a,b in [(1,2,4),(1,2,10),(2,4,14)]:
        T=32-a-b
        for W in range(7*min(16-b,16-a-(a if case==2 else b)),4*T,2):
            if 2*(W+1)<3*T:continue
            P=[(i,j) for i,j,k in product(range(15),range(8),range(8))
               if a*i+b*j+16*k==112-W and
               (max(i,j)+k<=7 if case==1 else i+2*j+2*k<=14)]
            if len(P)<4:continue
            K=3 if (W+1)%3==0 and W+1<3*T else 4
            M=Matrix([[comb(i,p)*comb(j,q) for i,j in P] for p in range(K) for q in range(K-p)])
            V=M.nullspace()
            if not V:continue
            assert len(V)==1 and 2*(W+1)>3*T
            faces[case,a,b,W,K]=Poly(sum(v*x**i*w**j for v,(i,j) in zip(V[0],P)),x,w).monic()
    targets={(1,2,4,74,3): x*(x**2-w)*(x**2*w**3-1)**2,
             (1,2,4,84,4): (x**2-w)**3*(w**4-1),
             (1,2,10,32,3): (w*x**3-1)*(x*w**3-1)**2,
             (2,4,14,32,3): (x**4-1)*(x*w**2-1)**2}
    assert faces=={k: Poly(v,x,w).monic() for k,v in targets.items()}
    for s in range(22,26):
        assert 26-s < 85-3*s < s
    print('Mixed tangents for three additional pole configurations checked')


def check_negative_exponent():
    """Negative first Laurent exponent. Support bounds and the auxiliary substitutions."""
    from itertools import product
    from math import comb
    from sympy import symbols, expand
    y,w,u,t,l,p = symbols('y w u t l p')
    assert [(h,m,L) for h,m in [(2,5),(2,7),(2,9),(3,8)]
            for L in range(3,6) if 3*h<=m and L*h<=m+1<=(L+1)*h
            and (m!=9 or L==3)]==[(2,7,3),(2,7,4)]
    for L in (3,4):
        W=9*L-1
        for a in (3,4):
            pairs=[(j,r) for j,r in product(range(1,(W//4+1)//L+1),range(13))
                   if L*r+L-3>=a*(L*j-1) and 0<2*r-5*j<2*(a-1)]
            assert pairs==([(1,3),(1,4),(2,6)] if a==3 else [(1,3),(1,4),(1,5),(2,7)])
        assert ((2*W)//7+1)//L==2
        for j in (1,2):
            base={}
            face={}
            for i,q,b,k in product(range(W//7+1),range(W//4+1),range(W//5+1),range(W//2+1)):
                d=7*i+4*q+5*b+2*k
                if b*q or d>W: continue
                if d==W and not (i==L and b==1 and k==L-3 or i==5): continue
                h=q+1-b+j*(i-L)
                r=4*b+k-i-1
                if 3*h+2*r>0 or (3*h+2*r==0 and h!=0): continue
                if h==r==0:base[i]=q
                if h>0 and -j*r<=4*h:
                    assert (i,h,r) not in face
                    face[i,h,r]=q
            assert base=={i:max(0,j*(L-i)-1) for i in range(L+1)}
            expected={(i,1,-2) for i in range(1,L+1)}|{(i,2,-4) for i in range(3,L+1)}
            if j==1:
                expected|={(i,1,-3) for i in range(2,L+1)}|{(i,1,-4) for i in range(3,L+1)}
                if L==4:expected|={(4,2,-5),(5,2,-6)}
            elif L==4:expected.add((5,3,-6))
            assert set(face)==expected
            if j==2:
                for (i,h,r),q in face.items():
                    assert q+2*i-h==2*L-1
                expr=sum(comb(L,i)*(-l)**(L-i)*u**q*(u**2*t)**i for i,q in base.items())
                assert expand(expr-u**(2*L-1)*((t-l)**L+(u-1)*t**L))==0
    F=(3*l**2*y**2-2*l**3*y-l*y**3)/p
    assert F.subs(y,l)==0 and F.diff(y).subs(y,l)==l**3/p
    print("First Laurent exponent -2. Reduction, supports and coefficient identities verified.")


def check_odd_genera():
    """Endpoints of the full Hurwitz bound, including the poles."""
    from math import gcd
    hits = set()
    for L in range(3, 100):
        for h,m,e in [(1,9,1),(1,9,10),(2,9,5),(1,10,1),(1,10,11),(3,8,3)]:
            for r in (0,1) if e == 1 else (0,):
                g2 = 2+(L-1)*((L+1)*m+e+2*m*r)-gcd(L,e)-gcd(L,m)
                if g2 <= 8*L**2:
                    hits.add((h,m,e,r,L,g2))
    assert hits == {(1,9,1,0,3,72),(3,8,3,0,3,68),(3,8,3,0,4,126)}
    print("Full genus bounds for poles 9, 10 and (h,m)=(3,8) checked")


def check_odd_changes():
    """Check the weight interchange, the quartic and the two local expansions."""
    from sympy import symbols, expand, diff, solve, factorial, binomial
    from itertools import product
    for m in range(3,11):
        for q in range(1,(m-1)//2+1):
            for e in range(1,3*m-q):
                K=3*m-q-e
                for a in range(2,2*m//e+1):
                    for i in range(1,min(K,a*e)):
                        # (L+1)ae <= L(e+i-m+q)+m+1 is affine in L.
                        intercept=m+1-a*e
                        slope=e+i-m+q-a*e
                        if slope<=0 and 3*slope+intercept<0: continue
                        assert a==2 and q>=3 and m-q+2<=e<=m-1
                        assert i>e+m-q and 3*(2*e-i)<2*(q+1) and 3*i>2*(2*m-1)
    for n in range(3,11):
        D=2*n-1
        coeff=symbols('c0:'+str(n+1))
        def falling(m,r):
            return factorial(m)/factorial(m-r) if m>=r else 0
        def term(i,j):
            r=D-1
            return sum((-1)**t*binomial(r,t)*falling(i,t)*falling(D-i,r-t)
                       *falling(j,r-t)*falling(D-j,t) for t in range(r+1))
        h=[sum(coeff[i]*coeff[j]*term(i,j) for i,j in product(range(n+1),repeat=2)
               if i+j==D-1+k) for k in range(3)]
        J=expand(4*h[0]*h[2]-h[1]**2)
        A,B,C=coeff[-3:]
        scale=J.coeff(C,2).coeff(B,2)
        assert scale!=0 and expand((n-1)*J-scale*C**2*((n-1)*B**2-2*n*C*A))==0
    y,z,k,A,C,l=symbols('y z k A C l')
    for r,L in product((1,3),(3,4)):
        allowed={i for i,j in product(range(7),range(10))
                 if r*i+2*j==(r+1)*L-1 and 7*i+4*j<=9*L-1}
        assert allowed==({1,3,5} if r==3 and L==4 else {1,3})
        eps=int(r==3)
        B=1+(eps*y-k)*z/2+(k**2-eps*y*y)*z*z/8
        assert all(expand(B*B+k*z*B-1-eps*z*y).coeff(z,i)==0 for i in range(3))
        J=(B*(y**3+3*l**2*y)-3*l*y**2-l**3 if L==3 else
           y**4+6*l*l*y*y+l**4-4*l*B*(y**3+l*l*y))
        J=expand(J+z*(A*y+C*y**3+(y**5 if 5 in allowed else 0)))
        F=J.coeff(z,1)
        F=expand(F.subs(solve([F.subs(y,l),diff(F,y).subs(y,l)],(A,C))))
        assert expand(diff(F,y,2).subs(y,l))==(4*l**3 if 5 in allowed else 0)
        if r==1: assert F==0 and expand(J.coeff(z,2).subs(y,l))!=0
    for h,p in [(2,2),(3,1)]:
        q=p*h-1
        for L in range(3,38):
            options={(r,t) for r,t in product(range(1,p+1),range(1,6))
                     if 0<h*t-q<r*h and 0<=h*(L*t+L-p-2*r*(L-1))<=(p+2)*h-1}
            assert options==({(1,1)} if p==1 else {(1,2),(2,3)} if L==3 else {(2,3)})
            D0=symbols('D0')
            top=sum(binomial(L-p,j)*k**j*D0**(j-1)*y**(L+2-j) for j in range(L-p+1))
            assert expand(D0*top-y**(p+2)*(y+k*D0)**(L-p))==0
    print("Weights through m=10, quartic, quadratic root and shear coefficients verified.")


def check_odd_exact():
    m, j, L, t, k, e, h, r, y, mu, a = symbols("m j L t k e h r y mu a")
    # K=L+k, k>=epsilon. The displayed deficit must be strictly positive.
    W = L*(m-1+t)-1+e
    deficit = m*L-2*(W-t*(L+k))+(m-2)*t*L
    assert expand(deficit-((m-2)*(t-1)*L+2+2*(k*t-e))) == 0
    assert expand((L-1)*(m-1)+(m-2)+(L+1)-m*L) == 0
    assert expand(14*((2*h+1)**2/7-(2*h+1)-(h-2)**2/2)-(h**2+8*h-40)) == 0
    for order in range(4, 9):
        length = 2*order-1
        for w in range(3*order//2+1, length):
            gap = length-w
            assert gap >= 1 and order-2-gap > 0
            assert length-4-3*gap >= 0
    z0 = y/(1-mu*y**2)
    X0, V0 = a*(z0-y), a*y*z0
    assert cancel(mu*V0**2/X0-X0-a*y) == 0
    # d, exponent of eta, auxiliary weight of each correction.
    i1, i2 = -h-(r+1)*j, h+r*j
    assert expand(r*i1+(r+1)*i2-h) == 0
    assert expand(3*i1+2*i2+h+(r+3)*j) == 0
    assert expand(r*i1+(r-1)*i2+h+2*r*j) == 0
    assert expand(r*(r+1)-(r-1)*r-2*r) == 0
    # Both normalized graphs and the critical multiplicity M in the even case.
    for beta in (1, 2):
        assert expand((beta+1)*i1+beta*i2+h+(r+1+beta)*j) == 0
        z0 = mu*y**beta
        assert cancel((a*z0)**beta/(mu*(a*y*z0)**(beta-1))-a*y) == 0
    M = L+1
    assert expand(2*(m*L+1-M)-(m-2)*(M-1)-m*L) == 0
    for m0 in range(5, 51):
        for b in range(1, m0-1):
            assert 3*(m0-2+b-1)+1 > 2*(b-1)
            for L0 in range(3, 31):
                V = L0*(m0-1-b)-1
                assert m0*L0+1-(1+b)*(L0+1)-V == 1-b
                for t0 in (1,2):
                    for Kgap in (0,1,2):
                        w_max = m0*(L0+1)-(m0-t0)*Kgap
                        if w_max > m0*L0 and w_max >= L0*(m0-1+t0):
                            assert Kgap == 0 or (t0 == 1 and Kgap == 1)
    print("Fixed row, contact gaps, both graph identities and even weights verified.")


def check_even_disc():
    """Check the change of variables and the bounds for D=2M."""
    from math import gcd as int_gcd
    m, h, b, L, e, rho = symbols('m h b L e rho', positive=True)
    j = m-b*h
    E1 = 2*m+1+(1-b)*L*h
    assert expand(h*(-b)-j) == -m
    assert expand(L*j-(E1-m-1)) == expand((L-1)*m-L*h)
    i = b*(2+rho)-(b-1)*L-e
    assert expand(i*h+j*(2+rho)-E1) == rho*m-h*e-1
    assert expand(3*((2*m-h)-(h+1))-1).subs(m,3*h+1).expand() == 12*h+2
    assert expand(12*h+2-4*(3*h+1-u)-(3*(h+u)-1)) == u-3*h-1
    exceptions, inverse = set(), set()
    for m in range(4,81):
        for h in range(1,(m+1)//2):
            if int_gcd(h,m)!=1:
                continue
            for L in range(3,31):
                E = 2*m+1+L*h
                assert E-m*L<=h
                if h*m*L<=E:
                    exceptions.add((h,m,L))
                for b in (1,2):
                    j = m-b*h
                    if j<h:
                        continue
                    E1 = E-b*h*L
                    assert E1<4*j and L*j>E1-m-1
                    if (m-1)%h:
                        continue
                    d = (m-1)//h
                    i = 3*b-(b-1)*L-d
                    if i<0 or d>L:
                        continue
                    assert i<L-1
                    if (d+m*(L+1))*j<=b*((2*L+2)*m+1):
                        inverse.add((h,m,L,b))
    assert exceptions == {(1,4,3)}
    assert inverse == {(1,4,3,2),(2,7,3,2)}
    for h in (1,2):
        m = 3*h+1
        bounds = [(K,W) for K in range(4,9) for W in range(8*m+1)
                  if W+8*h+(m-2*h)*K<=8*m and W>=2*h*K+4*(h+1)]
        assert bounds==[(4,4*m)]
    assert [(L,K,W) for L in range(3,31) for K in range(L,2*L+3)
            for W in [3*L-1] if W+3*L+2*K<=3*(2*L+2)
            and 2*W>=2*K+3*L] == [(3,3,8)]
    table = {}
    for m in range(5,13):
        for h in range(2,(m+1)//2):
            for he in (m+1,2*m+1):
                if he%h:
                    continue
                e = he//h
                allowed = [L for L in range(3,9)
                           if 2+(L-1)*((L+1)*m+e)-int_gcd(L,e)-int_gcd(L,m)
                           <= 2*(2*L+1)**2]
                if allowed:
                    table[m,h,e] = allowed
    assert table == {(5,2,3):list(range(3,9)), (7,2,4):list(range(3,9)),
                     (7,3,5):list(range(3,9)), (8,3,3):list(range(3,9)),
                     (9,2,5):[3,4,5,6], (10,3,7):[3], (11,2,6):[3],
                     (11,3,4):[3], (11,4,3):[3]}
    print("Even disc: monomial change, degree bounds and inverse cases verified.")


def check_cartier():
    # n is the full degree, not the multiplicity of the center equation.
    def parameters(L, a, b, n):
        r = max(2, (a-n+L*n-1)//(L*n))
        s = r*b//a+1
        lam = Fraction(L*r+s, L*a+b)
        theta = a*lam-r
        assert s == b*lam + L*theta
        assert 0 < theta <= n*lam < 1 and theta <= Fraction(1, L)
        assert min(n, a//(L+1))*lam <= Fraction(2*L+1, L*(L+1))
        assert theta != n*lam or (b == 0 and a == (L*r+1)*n)
        return r, s, lam, theta

    count = 0
    for L in range(3, 11):
        for n in range(1, 6):
            for a in range(max(L+1, ((L+2)*n+1)//2), 4*L*n+1):
                for b in range(2*a-(L+2)*n+1):
                    parameters(L, a, b, n)
                    count += 1

    # Direct multiplication, independent of the derivative recurrence.
    examples = [(3, 4, 0, [1, -1]), (3, 7, 0, [1, 1]),
                (3, 65, 0, [1]+[0]*15+[1]), (4, 33, 2, [1, -2, 1]),
                (5, 15, 9, [1, 0, -1]), (3, 14, 0, [1, 4, 3])]
    for L, a, b, P in examples:
        n = len(P)-1
        r, s, lam, theta = parameters(L, a, b, n)
        for ell in (1009, 2017):
            i = int(lam*ell)-3
            assert 0 < i and i*n < ell
            H = [1]
            for _ in range(i):
                coeff = [0]*(len(H)+n)
                for j, x in enumerate(H):
                    for t, y in enumerate(P):
                        coeff[j+t] += x*y
                H = [z % ell for z in coeff]
            assert all(any(H[k:k+n]) for k in range(len(H)-n+1))
            top = int(theta*ell)
            k = n*i if theta == n*lam else next(
                j for j in range(top-n, top) if H[j])
            U, V = r*ell-1-i*a+k, s*ell-1-i*b-L*k
            assert H[k] and 0 <= V <= 2*U and U < 4*a
            assert (a*i-k+U+1, b*i+L*k+V+1) == (r*ell, s*ell)
    print("Cartier: checked", count, "weight triples and 12 modular powers.")


def check_minimal_and_rank():
    """Small exact checks of the recognition and degree bounds. Not a proof of the geometric steps."""
    from math import gcd as integer_gcd
    F = Fraction
    rows = 0
    for n in range(1, 9):
        for a in range(5*n, 25*n+1):
            for b in range(a%2, 25*n-a+1, 2):
                if a+b < 7*n:
                    r, j = (3, 1) if a > 3*b else (2, 2)
                else:
                    N = 4
                    while 3*n*N <= a+b-2*n:
                        N += 2
                    j = b*N//(a+b)+1
                    r = N-j
                    assert j*(a+b-2*n) < (b+3*n)*N
                lam, theta = F(3*r+5*j, 3*a+5*b), F(a*j-b*r, 3*a+5*b)
                assert r > 0 and j > 0 and (r+j)%2 == 0 and r+j >= 4
                assert 0 < theta < n*lam <= F(14, 15)
                assert a*lam-5*theta == r and b*lam+3*theta == j
                rows += 1
    for r in range(3, 151):
        for j in range(1, r):
            if integer_gcd(r, j) == 1 and (j > 1 or r%2 == 0):
                assert integer_gcd(r-j, 2)*(F(3, 2*r)+F(1, 2*j)) < 1
    ell = 1009
    for e in range(2, 11):
        i = 7*ell//(4*e)-4
        for poly in ({0: 1, e: 1}, {0: 1, 1: 4, e: 5}):
            top = ell//4
            coeff = [1]+[0]*(top-1)
            for _ in range(i):
                for k in range(top-1, 0, -1):
                    coeff[k] = sum(c*coeff[k-h] for h,c in poly.items() if h <= k)%ell
            j = next(h for h in range(top-e, top) if coeff[h])
            U, V = 2*ell-1-e*i-j, 3*ell-1-2*(e*i-j)
            assert 0 <= V <= 2*U
    v = x+3
    assert all(i > 0 for i in Poly((v**2-1-v)*(5*v**2-22)-2*(1+2*v)*(v**2-1), x).all_coeffs())
    for e in (5, 7):
        P = (e-1)//2
        sigma, M = F(e, 2)-1, 3*e-5
        assert 2*sigma >= P and 3*sigma >= P+F(P, 2) and 4*sigma >= 2*P
        assert M-e-P >= P and M-P > 2*P
    print("Cone weights, reversed polynomials, rank and last two weights:", rows, "cone cases")


def check_five():
    """Check the endpoint inequalities and the contraction of the Gram matrix."""
    F = Fraction
    half = F(1, 2)
    cases = set()
    for parity in (0, 1):
        # Positive cycles 2, 2, 1. Minimize the Delta-term over m and Delta.
        cost = F(6, 5) if parity else F(12, 5)
        for i, j in product(range(1, 13), range(13)):
            if i%2 == parity or j%2 != parity:
                continue
            w, u = i*half, j*half
            if 12*w+6*max(0, u-w)+cost <= 20:
                cases.add((parity, w, u))
    assert cases == {(1, 1, half), (1, 1, 3*half), (0, half, 0),
                     (0, half, 1), (0, half, 2)}
    # The other possibility after the parity obstruction for four balanced roots.
    assert {(a,b) for a in range(1,10) for b in range(1,a+1)
            if 6*a+4*b+F(12,5) <= 20} == {(1,1), (2,1)}
    residual = set()
    for parity, w, u in cases | {(0, 0, 1), (0, 0, 2)}:
        W = 4*w+u if w else u+1
        for i in range(1, 12):
            eta = i*half
            if i%2 != parity or eta >= W:
                continue
            if eta >= max(w, u) and 3*eta-W > -2 and 5*eta > W:
                continue
            residual.add((w, u, eta))
    assert residual == {(half, 2, 1), (0, 2, 1), (1, half, half), (1, 3*half, half)}
    for P in range(2, 41):
        for tau, rho, residue in [(F(1,3), P-1, P-3+F(1,P)),
                                  (F(2,3), P-2, P-6+F(4,P))]:
            a, sigma = rho+tau, P-tau
            assert (rho*sigma-tau*(a+4*sigma))/P == residue
            assert (residue < F(1,3)) == (P <= (2 if tau == F(1,3) else 5))
    for e in (7,9,11):
        for m in range(1,101):
            for b in range((m+1)//2, 5*m//3+1):
                slope = F(b,m)
                if (e*(slope-1)-half)**2 <= 25*(F(1,4)+F(1, slope.denominator**2)):
                    assert F(2,3) <= slope <= F(3,2)
    v = symbols("v0:4")
    h = symbols("h0:3")
    d = [0, h[0], h[0]+h[1], sum(h)]
    total = sum(v)
    distance = sum(v[i]*v[j]*(d[j]-d[i]) for i,j in combinations(range(4), 2))
    norm = total**2/4-distance
    completed = total**2*(1-sum(h))/4+sum(
        h[i]*(sum(v[i+1:])-total/2)**2 for i in range(3))
    assert expand(norm-completed) == 0
    print("Rank five: endpoint weights, two scaling exponents, slope bounds and Gram identity.")


def check_minimal_log():
    """Extract the two Cartier coefficients by direct bivariate multiplication."""
    from math import comb
    from collections import defaultdict

    count = 0
    for prime in (5, 13, 17, 29, 37, 41):
        q = (prime-1)//4
        for eps in (0, 1):
            for c, tau in ((0, 0), (0, 1), (1, 0), (-2, 3), (3, -4)):
                terms = [(1,2,1), (0,1,-eps), (2,0,1), (1,0,c), (0,0,-tau)]
                poly = {(0,0): 1}
                for i in range(1, prime):
                    acc = defaultdict(int)
                    for (a,b), value in poly.items():
                        for j,k,coeff in terms:
                            if a+j < prime and b+k < prime:
                                acc[a+j, b+k] += value*coeff
                    poly = {m: v%prime for m,v in acc.items() if v%prime}
                    target = poly.get((prime-1,prime-1),0)
                    if i < 3*q:
                        assert target == 0
                    if i == 3*q:
                        assert target == comb(3*q,2*q)%prime != 0
                squares = [x*x%prime for x in range(prime)]
                affine = sum(squares.count((eps**2+4*x*(tau-x*x-c*x))%prime)
                             for x in range(prime))
                assert target == (prime-affine)%prime
                count += 1
    print("Minimal sections: Cartier coefficients and cubic point counts", count)


def check_moving_and_tube():
    from math import gcd as math_gcd
    Y, Z, f, w = symbols("Y Z f w")
    for degree in range(3, 12):
        delta = Y-sum((i+1)*(Z/Y)**i for i in range(degree+1))
        relation = f*w-delta
        assert expand(w*relation.diff(Z)+delta.diff(Z)*relation.diff(f)) == 0
    for L, k in product(range(3, 45), range(1, 100)):
        remaining = set(range(L))
        orbits = 0
        while remaining:
            j = next(iter(remaining))
            while j in remaining:
                remaining.remove(j)
                j = (j+k) % L
            orbits += 1
        assert orbits-1 == math_gcd(L, k)-1
    for multiplicities in ((3,), (2, 1), (1, 2), (1, 1, 1)):
        s = len(multiplicities)
        boundary = Matrix(s, s, lambda i, j: multiplicities[j]-int(i == j))
        assert abs(boundary.det()) == 2
    for m in range(2, 92):
        for n in range(m):
            if 2*n % m == 0 and m == 4:
                assert 2*n*n % m == 0
            if (2*n-2) % m == 0 or (2*n+2) % m == 0:
                assert 2*(n*n-1) % m == 0
            if (2*n-1) % m == 0 or (2*n+1) % m == 0:
                assert 2*n*n % m != 0
    print("Moving actions, cyclic fixed ranks and tube arithmetic OK")


def check_unipotent_and_cubic():
    """Symbolic identities and finite samples, not the geometric arguments."""
    a, b, c, d, t, h, delta, lam, kappa, p = symbols("a b c d t h delta lam kappa p")
    u, z = c-b, (b+c)/2
    assert expand((a+2*t*z+d*t**2)*d-(b+t*d)*(c+t*d)-(a*d-b*c)) == 0
    T = u+delta
    J = z*T-kappa*d**2+lam*d/2
    H = a*T**2-2*kappa*z*T*d+kappa**2*d**3+lam*(z*T-kappa*d**2)+p+lam**2*d/4
    assert expand(d*(H-p)-J**2-T**2*(1-u**2/4)-(a*d-b*c-1)*T**2) == 0
    x, y, q = symbols("x y q")
    for sign in (-1, 1):
        # The degree-two case has a second distinguished finite value.
        F = ((h+sign*lam*(x+q)*x/2)**2-lam**2*x**2*((x+q)**2/4-1))
        assert Poly(F, x).degree() == 2
        assert expand(Poly(F, x).LC()-sign*lam*(h+sign*lam)) == 0
    for degree, s, r in product(range(2, 19), range(1, 15), range(1, 9)):
        for e in range(1, degree*s):
            if e*e*r > degree*s*(e*r-1):
                assert r == 1 and e in (1, degree*s-1)
    for m, n in product(range(1, 10), range(1, 70)):
        for j in range(m*n+1):
            # Two different residues after dividing by d^m.
            assert 2*(j+n//2) <= (2*m+1)*n
    for r, ell in product(range(4, 13), range(2, 13)):
        for direction in (1, -1):
            poles = (0, -1, 0, 1) if ell == 2 and direction == -1 else (1, 2, -1, -2)
            i, prev, cur = (1, 0, 0) if direction == 1 else (0, 0, 0)
            for _ in range(22):
                nxt = max(0, (ell if i % 2 else r)*cur+poles[i % 4])-prev
                prev, cur, i = cur, nxt, i+direction
                if abs(i) >= 3 and i % 2:
                    assert ell*cur > 4
    for L, m in product(range(3, 150), range(3, 30)):
        minimum = Fraction(6*L*(L+1), 2*L+1)-Fraction(1, m)
        assert minimum > 3*L
        if L >= 5 or m >= 4:
            assert minimum > 3*L+1
        assert Fraction(7*L*(L+1), 2*L+1) > 3*L+1+Fraction(1, m)
    print("Unipotent and cubic identities, exchange and degree samples OK")


def check_leading_cover():
    """Finite arithmetic checks, independent of the geometric transport."""
    from math import gcd as int_gcd
    from sympy import Matrix, eye, ones

    for k in range(4, 25):
        for L in range(3, 49):
            for e in range(2, k + 1):
                if k % e:
                    continue
                rank = k - k // e
                if rank <= int_gcd(k, L) - 1:
                    assert L % k == 0
                if L % k or L == k:
                    continue
                d = L // k
                assert d < L - 2*d and L // int_gcd(d, L) == k
                # The Fourier support of k-periodic lists of zero block sums.
                possible = [j for j in range(L) if (j*k) % L == 0
                            and (j*(k//e)) % L != 0]
                assert len(possible) == rank and d in possible
                if k > 12 or d > 4:
                    continue
                rows = []
                for b in range(k//e):
                    for i in range(1, e):
                        v = [0]*k
                        v[b], v[b+i*(k//e)] = -1, 1
                        rows.append(v*d)
                mat = Matrix(rows)
                gram = mat*mat.T
                block = d*(eye(e-1) + ones(e-1))
                assert gram == Matrix.diag(*([block]*(k//e)))
                assert gram.det() == (e*d**(e-1))**(k//e)
    for i in range(1, 27):
        for t0 in range(1, 27):
            for j, s0 in product(range(i), range(t0)):
                det = i*t0-j*s0
                if (i-j) % det == (t0-s0) % det == 0:
                    assert (i, j, s0, t0) == (1, 0, 0, 1)
                if (i+j) % det == (t0+s0) % det == 0:
                    assert i == t0 == j+1 == s0+1 and det == 2*j+1
    y, ybar, z0, lam, t0 = symbols("y ybar z0 lam t0")
    quadric = (lam*z0)**2 + lam**2*y*ybar - Rational(1, 4)
    assert expand(quadric.subs(y*ybar, Rational(1, 4)-z0**2)
                  .subs(lam**2, 1+4*t0)) == t0
    assert expand(((1-lam)*(1+lam)/4).expand().subs(lam**2, 1+4*t0)) == -t0
    print("leading covers: ranks, Fourier support, integral Gram matrices and pairs OK")


def check_common_boundary():
    """Degree bounds for the two models. No topological input is tested."""
    from math import gcd, lcm
    # The upper bound for J is largest at L = 3.
    for D in range(7, 201):
        for k in range(4, 201):
            B = lcm(D, k)
            J = (2*D + 3*k)//6 - 1
            assert D*(B-J) > 2*B
            assert (B//D)*D == (B//k)*k
    # If all shared components point in one direction, the nonshared ones
    # would have to satisfy a divisibility condition in both coordinates.
    for k in range(4, 81):
        for i in range(1, k+1):
            for j in range(i):
                # N/(2l) = (i+j)/(k*(i-j))
                num, den = i+j, k*(i-j)
                if num <= den:
                    continue
                divisor = den//gcd(num, den)
                assert (k-i) % divisor or (k-j) % divisor
    # Change of variables on W, and the leading Laurent coefficients of
    # products of the two extra generators in the two local charts.
    U0, f0, Y0, Z0 = symbols("U0 f0 Y0 Z0")
    u0 = -2-(U0+4/U0)/2
    assert expand((U0+u0+2)**2-u0*(u0+4)) == 0
    for L in range(3, 8):
        delta = Y0 - (Z0/Y0)**L - Z0/Y0 - 1
        for m in range(1, 5):
            assert (delta**m).as_poly(Z0).degree() == L*m
        for q in [Z0*(Z0+1)-f0, Z0**2-f0*(f0+4)]:
            for n in range(1, 7):
                assert (q**n).as_poly(Z0).degree() == 2*n
    # x = S^12, y = S^18 + S^15 + S^14 + eta*S^13. For each
    # truncation, use the exponent of the first nonzero difference for
    # every nontrivial conjugate, with roots indexed by Z/12.
    exponents = [18, 15, 14, 13]
    previous = 12
    degrees, radices = [], []
    for j, e in enumerate(exponents):
        degree = e + sum(max(v for v in exponents[:j] if a*v % 12)
                         for a in range(1, 12//previous))
        assert (degree-e) % previous == 0
        degrees.append(degree)
        if j+1 < len(exponents):
            new = gcd(previous, e)
            radices.append(previous//new)
            previous = new
    assert degrees == [18, 33, 65, 194]
    assert radices == [2, 2, 3]
    assert {sum(a*b for a, b in zip(exps, degrees)) % 12
            for exps in product(*(range(m) for m in radices))} == set(range(12))
    print("Common boundary, Laurent degrees, cancellation and basis residues OK")


def check_line_filtration():
    """Finite semigroup checks, lifts and the two axial congruences."""
    f, y, z, p, q = symbols("f y z p q")
    for L in range(3, 10):
        Q = z*(z+1)-f
        coeff = [j+2 for j in range(L+1)]
        P = sum(coeff[j]*z**(L-j)*y**j for j in range(L+1))-y**(L+1)
        for n in range(L+1):
            H = (sum(coeff[j]*z**(L-n)*(z+1)**j*Q**(n-j)*y**j for j in range(n))
                 + (z+1)**n*(sum(coeff[j]*z**(L-j)*y**j
                                for j in range(n, L+1))-y**(L+1)))
            assert expand(H.subs(f, 0)-(z+1)**n*P) == 0
            assert Poly(H, z).degree() == L+n and Poly(H, z).LC() == coeff[0]
            for j in range(n):
                assert Poly(expand(H).coeff(y, j), z).rem(Poly(Q**(n-j), z)) == 0
        # Minimal degrees via repeated products, independently of the formula.
        reach = {(0, 0): 0}
        for m in range(9):
            for n in range(40):
                opts = [reach.get((m, n), 10**6)]
                if n:
                    opts.append(2+reach[m, n-1])
                if m:
                    opts += [L+j+reach[m-1, n-j] for j in range(min(n, L)+1)]
                reach[m, n] = min(opts)
                assert reach[m, n] == max(2*n, L*m+n)
    U = f*(f+4)
    Q = z*z-U
    X = Q/y
    P1 = y**3-z*X-p*y*z-q*y**2
    P2 = y**2*z-X**2-p*y*X-q*y*z
    K = (y**2-q*y)*P1-(X+p*y)*P2+(y*z+p*X-q*z+p**2*y)*U
    for r, lift in enumerate((1, z, X, P1/f, P2/f, X*P1/f, K/f**2)):
        pol = Poly(lift, z)
        assert pol.degree() == r
        assert cancel(pol.LC()**2 * f**(2*(r//3))*y**(2*(r//2))) == 1
    # A monic degree-six lift, changed in degree <=3.
    G = expand(y**3*K)
    P = z**3+p*y*y*z+q*y**3-y**4
    for degree in range(1, 6):
        # Terms of degree <= 6s-1, regular after division by (f^2 y^3)^s.
        H = expand(G + degree*f*y**3*P1 + f**2*y**2*Q)
        # Use small exact parameters in the series so the expansion stays small.
        for f0, y0 in [(1, 2), (-2, 3), (3, -1)]:
            values = {p: 1, q: 2, f: f0, y: y0}
            L0 = H.subs(values)
            N = expand(L0**degree + (degree-1)*f0**(2*degree)*y0**(3*degree)
                       *z**(6*degree-7)) if degree > 1 else L0
            root = z**6
            for j in range(1, 7):
                root += expand(N-root**degree).coeff(z, 6*degree-j)*z**(6-j)/degree
            assert expand(root-L0) == 0
        assert expand(H.subs(f, 0)-P**2) == 0
        assert expand(H.subs(y, 0)-Q**3) == 0
        assert Poly(H.coeff(f, 1), z).rem(Poly(P, z)) == 0
        for j in (1, 2):
            assert Poly(H.coeff(y, j), z).rem(Poly(Q**(3-j), z)) == 0
    for a0 in range(2, 31):
        for b0 in range(1, a0):
            for c0 in range(1, a0):
                d0 = b0+c0-a0
                assert b0*c0-a0*d0 == (a0-b0)*(a0-c0) > 0
    print("Line semigroups, lifted generators, monic truncation and determinant OK")


def check_line_pencils():
    """Check the coefficient fields, bounds, shifts, and first sextic differences."""
    import sympy as sy
    r, m, n, e, C = symbols("r m n e C")
    pair = 2*r + e*r**2 - C*(1-(m-r)**2/(m*(m-n)))
    assert cancel(sy.discriminant(pair, r)*m*(m-n)/4
                  - (C**2-(2*m+e*m*n)*C+m*(m-n))) == 0
    v, w, y, f = symbols("v w y f")
    for L in range(3, 8):
        F = f/y**L
        for j in range(1, 4):
            # Check the primitives of the two ratios of derivations.
            J1 = v+u**(2*L*j-2)/w**(L*j)
            J2 = v+w**(L*j)/u**(2*L*j+2)
            assert cancel(J1.diff(u) - (2*L*j-2)*u**(2*L*j-3)/w**(L*j)) == 0
            assert cancel(J2.diff(w) - L*j*w**(L*j-1)/u**(2*L*j+2)) == 0
            # Degree over each base axis, using a non-monomial shift as well.
            for psi, df, dy in [(F*(y+1/F+(1/F)**j)**L, L*j, L*(L*j-1)),
                                (y+F+F**j, j, L*j+1), (F, 1, L)]:
                numer, denom = cancel(psi).as_numer_denom()
                for z0, expected in [(f, df), (y, dy)]:
                    assert max(sy.degree(P0, z0) for P0 in (numer, denom)) == expected
        for R in range(2, 101):
            for i in range(-R, R+1):
                d2 = R+2*L*i
                if d2 % 2 == 0 and d2 >= 0:
                    for j in range(1, 5):
                        assert (L*(i-j*d2//2) >= -R) == ((L*j-1)*d2 <= R)
                if R % L == 0:
                    for d0 in range(0, 21):
                        for j in range(1, 5):
                            assert (2*L*(-R//L+j*d0) <= -R) == (2*L*j*d0 <= R)
    for j in range(1, 6):
        for k0 in range(1, 17):
            for l0 in range(1, 17):
                i, h = 3*k0-j, 2*l0-j
                face = min(i, h) == 0
                expected = ((j == 2 and l0 == 1) or
                            (j == 4 and l0 == 2 and k0 >= 2) or
                            (j == 3 and k0 == 1 and l0 >= 2))
                assert face == expected
    for M in range(6, 67, 6):
        for N in range(6, 67, 6):
            for i, j in [(2, 3), (4, 3)]:
                assert M+N > 1+i+j
    a0, b0, c0, d0, k, T = symbols("a0 b0 c0 d0 k T")
    b1, c1 = b0+T*d0, c0+k*T*d0
    a1 = a0+T*(c0+k*b0)+k*T**2*d0
    assert expand(a1*d0-b1*c1-a0*d0+b0*c0) == 0
    assert expand(c1-k*b1-c0+k*b0) == 0
    survivors = []
    for D0 in range(1, 6):
        for B0 in range(D0+1, 6):
            for C0 in range(D0+1, B0+1):
                A0 = B0+C0-D0
                if A0 > 5 or not (B0 % D0 and C0 % D0):
                    continue
                if B0 != C0:
                    survivors.append((A0, B0, C0, D0, None))
                    continue
                for l in range(1, B0):
                    if l != D0 and all((B0-D0-i*l) % D0
                                       for i in range((B0-D0)//l+1)):
                        survivors.append((A0, B0, C0, D0, l))
    assert survivors == [(5, 4, 4, 3, 2)]
    print("Line pencils, pair cost, sextic differences, shear and minimal degrees OK")


def check_line_descent():
    """Cone pencils, axis multiplicities, and the degree-fifteen nodal curve."""
    import sympy as sy
    x, y, z, t, A, B, L, P, Q, H = symbols("x y z t A B L P Q H")
    T = t-1/t
    F = t+1/t-2
    assert cancel(T**2-F*(F+4)) == 0
    assert cancel((F+2+T)/2-t) == 0
    for mult in ((1, 1, 1), (1, 2), (3,)):
        # Row for t=1, and rows for all z=r_i.
        M = sy.Matrix([mult]+[[m-int(i == j) for j, m in enumerate(mult)]
                              for i in range(len(mult))])
        assert M.rank() == len(mult)
        assert list(M*sy.ones(len(mult), 1)) == [3]+[2]*len(mult)
    assert expand((z-A)*(A**2+z*A+z**2+P)-(z**3+P*z+Q)+(A**3+P*A+Q)) == 0
    for q in range(2, 25):
        for j in range(1, q):
            # Semi-invariant numerator after removing a factor w.
            assert ((2*j+2) % (2*q) == 0) == (j == q-1)
            # The denominator of the isotropic expression has degree at most one.
            assert (2*j-q >= -1) == (2*j >= q-1)
            for s in range(2, 25):
                assert q*s-1 >= s and (q*s)//2 >= s
    for n in range(1, 80):
        for e in range(1, 81):
            s = n//int(igcd(n, e))
            if s*e <= n+e-1:
                assert s == 1 or s*e == n
                assert n+e-1 < 2*s*e
                if s > 1:
                    assert 2*(n+e-1-s*e) < n
            if n % 2 == 0:
                assert (5*n-6 > 4*n) == (n >= 8)
    R = x**3+y**5-3*x*y**2*z+y*z**3
    assert expand(5*x*R.diff(x)+3*y*R.diff(y)+4*z*R.diff(z)-15*R) == 0
    assert sy.Matrix((1, 1, -2)).cross(sy.Matrix((0, 4, -3))) == sy.Matrix((5, 3, 4))
    assert cancel(R/(y*z**3) - (A**3/B+B-3*A+1).subs({A:x*y/z**2, B:y**4/z**3})) == 0
    assert expand(sy.discriminant(A**3+B**2-3*A*B+B, B)-(1-A)**2*(1-4*A)) == 0
    assert sy.hessian(R, (x, y)).subs({x:1, y:1, z:1}).det() == 48
    # Derivative degrees and the bound from the nodal curve.
    for j in range(1, 19):
        assert (12+24+18-1-2*j) != 18
    assert [j for j in range(1, 36) if (35-j)*15 >= 2*60*3
            and (j % 2 == 0 or j % 3 == 0)] == [2, 3, 4, 6, 8, 9, 10]
    print("Line descent, axial identities, node and seven indices OK")


def check_line_wall():
    """Numerical constraints in the moving-weight proof; not a proof about actions."""
    from fractions import Fraction
    from itertools import product
    assert sum(Fraction(1, e) for e in (5, 3, 4)) < 1

    def monomials(weights, bound):
        spaces = {}
        for exps in product(*(range(bound//w+1) for w in weights)):
            n = sum(e*w for e, w in zip(exps, weights))
            if n <= bound:
                spaces.setdefault(n, set()).add(exps)
        return spaces

    m = monomials((5, 3, 4), 11)
    assert {d for d in m if len(m[d]) >= 2} == {8, 9, 10, 11}
    assert m[8] == {(1, 1, 0), (0, 0, 2)}
    assert m[9] == {(1, 0, 1), (0, 3, 0)}
    for d in range(8, 12):
        assert len(m[d]) == len({r[2] for r in m[d]}) == 2
    # Twice the weights at the exceptional value q=18.
    m = monomials((15, 9, 36), 56)
    assert m[45] == {(3, 0, 0), (0, 5, 0), (0, 1, 1)}
    assert all(len([v for v in vs if v[2]]) <= 1 for vs in m.values())
    assert not any(46 <= w <= 47 for w in m)
    assert {q for q in range(13, 24) if q % 6 == 0} == {18}
    # All possibilities for an efficient T-linear factor at q=18.
    js = [j for j in range(1, 12) if j % 2 == 0 or j % 3 == 0]
    assert [j for j in js if 2*(18+11-j) >= 45] == [2, 3, 4, 6]
    for j in (6, 8, 9, 10):
        assert 6+11-j < 12
        for p in range(1, 24-j+1):
            if 2*(11+p) >= 45:
                assert p >= 12 and 2*p > p+11
    print("Torus weights, two derivative costs, and the exceptional weight 18 OK")


def check_line_poles():
    """Finite checks of the Laurent bounds and of the power exchanges."""
    from fractions import Fraction as F
    for q in range(2, 65):
        rows = [(1, q+1, j+1, 1) for j in range(1, q)]
        rows += [(q, (q+1)*l, 1, l) for l in range(2, 33)]
        for c, A, B, d in rows:
            D = c*B*(A-c)-A
            assert A > d*c*B and D >= c
            assert D >= (A-c-d)*(c*B-1)
            assert 2*A*c*B-A-c*c*B < 2*c*(A*B-1)
            if D < 2*c:
                assert D == c and q == c*B == 2
                t = F(3, 2)
                assert B*c-t == 1-t*d/A
        for s in range(2, 49):
            bound = (s+q)//(q+1)
            assert 2*bound <= s
            for r in range(1, bound+1):
                b = s-r
                for r0 in range(1, r+1):
                    rho = F(s*(b+r0), (q+1)*(s+r0)*b)
                    assert rho <= F(4, 9) and rho*b <= F(s, q+1)
                    assert rho*b/(1-rho)+1-r <= b
            for j in range(1, s):
                assert (q+1)*j-2*s*q < -q
                if (q+1)*j-s*q >= -q:
                    assert 1 <= s-j <= bound
            for h in range((q+2)//2):
                if s*q <= q+1+h:
                    assert (s, q, h) == (2, 2, 1)
                assert 3*q > q+1+h
    for i in range(1, 200):
        tau = 2+F(i, 100)
        assert 4*(42-3*tau)/(62-5*tau) <= F(20, 7)
        assert F(20, 7)*(tau-2) < 2*tau
    # The four lifts in the third ruling relation.  Work after clearing d^2.
    import sympy as sy
    L, U, r, la, mu, eta, xi = sy.symbols("L U r la mu eta xi")
    c = L*U
    d = L**2+L*r/U**2
    a = (c**3+la*c*U+mu*c+eta*U+xi)/d
    lifts = [c*U**2-a, d*U**2-c**2, d*U**4-2*c**2*U**2+c*a-la*U**3,
             d*U**6-3*c**2*U**4+3*a*c*U**2-a**2-la*U**5-mu*U**4]
    for g, lead in zip(lifts, [U*r, L*r, r**2, r**3/L]):
        terms = sy.cancel(g*d**2).expand().as_ordered_terms()
        for h in [F(3, 2), F(2), F(3)]:
            def weight(term):
                e = term.as_powers_dict()
                return e[L]+e[U]+h*e[r]
            w = weight(lead)+4
            assert all(weight(t) <= w for t in terms)
            if h < 3:
                top = sum(t for t in terms if weight(t) == w)
                correction = la*U**3*r/L if h == F(3, 2) and lead == r**3/L else 0
                assert (top-L**4*(lead+correction)).expand() == 0
    # The two branches at auxiliary weight (3,4,1) on (c,d,U).
    for s in range(1, 161):
        for j in range(s, 2*s):
            assert s*(3*s-j) >= 2*j
    for I in range(1, 110):
        for q in range(I//3+1):
            for h in range((I-3*q)//2+1):
                jmax = min(3*h-2*q, I-3*q-2*h)
                if jmax < 0:
                    continue
                assert 5*(jmax+h) <= 4*I-14*q and 2*h <= I-3*q
            assert 40*q + 2*(4*I-14*q) + 5*(I-3*q) <= 13*I
    for r0 in range(2, 96):
        for q in [2*r0-1, 2*r0, 2*r0*r0+2*r0, 2*r0*r0+2*r0+1]:
            C = F(r0, q) + F(r0, q+2*r0)
            assert C < 1 and C <= F(2*r0, q+1) and C*(q+r0) >= 2*r0
            if q >= 2*r0*r0+2*r0:
                eps = F(2*r0**2, q*q-2*r0**2)
                assert eps*q < 1
                assert (2+eps)*(q-1-r0) < 2*(q-r0)
    for q in range(2, 257):
        C = F(1, q) + F(1, q+2)
        eps = F(2, q*q-2)
        assert q+1-(q+1)*C == q-1-F(2, q*(q+2))
        assert eps*(q-1) <= 1
        if q >= 3:
            assert 1-C >= F(2*q-1, 2*q+5)
        assert 1-C == 1-F(2, 1)/(q+1-F(1, q+1))
        assert (2+eps)*(q-1-F(1, q+1)) == 2*(q-1)
    print("conic: bounds at the two thresholds OK")
    # The pole before the substitution cannot be counted twice.
    y, c0, g0 = sy.symbols("y c0 g0")
    for j in range(1, 8):
        z0 = g0+c0**(j+1)
        a0 = (1+c0**(j+2))/y+c0*z0/y**2
        assert a0.expand().coeff(y, -1) == 1+c0**(j+2)
        for M in range(1, 4):
            h0 = (a0**M*(z0/y)**2).expand()
            for r1 in range(1, 2*M+3):
                assert sy.cancel(h0.coeff(y, -r1)/z0**max(0, r1-M)).is_polynomial(g0, c0)
    for J in range(2, 96):
        q = J*J+J
        for t in range(1, J):
            assert F(J*t, t*(q+1)-J) < F(1, J)
            assert F(J*t+1, J-1) <= t+(1 if t<J-1 else 2)
    print("ruling: initial pole, corrected divisibility and shift threshold OK")
    print("ruling: two branches, Laurent width and rational slopes OK")
    print("two poles, exchanges, square-root bounds and four lifts: OK")


def check_line_next():
    """Finite tests, independent of existence of the actions or of a model."""
    # Standard monomials at the largest pole after dU=Z.
    table = set()
    for v, m, i in product(range(10), range(-10, 11), range(14)):
        r = m + max(0, m) + i
        if r > 0:
            a, b = v + max(0, m), i + max(0, m)
            assert 2*b >= r and a+b >= r
            assert (r, a, b) not in table
            table.add((r, a, b))
    for j, r, s0 in product(range(1, 10), range(1, 15), range(1, 10)):
        for p0 in range(1, (j+1)*s0):
            h = min(j*s0, (j-1)*s0+p0)
            if (s0-1)*h < s0 and s0 > 1:
                assert j == p0 == 1
            for b in range((r+1)//2, r+6):
                assert ((j+1)*s0-p0)*r + 2*p0*b + 2*s0*(max(0, r-b)-r) >= h*r
    # Two-point estimates. The exceptional quadratic needs the kernel argument.
    for q0 in range(2, 49):
        for r in range(1, (q0+1)//2+1):
            for t0 in range(1, 8*r+1):
                u0 = 8*(q0+1+r)-t0
                assert (8*r+t0)*u0 <= 64*r*min(3*q0, 2*q0+2*r)
                if q0 % 2 == 0 and q0 > 2:
                    assert (16*r+t0)*u0 <= 256*r*q0
    for s0 in range(2, 40):
        for ell in range(1, 11):
            b = Fraction(2*s0*ell-1, s0*ell)
            h = 2*s0+1-b
            assert ell*h >= (2*s0-1)*(b-1+Fraction(1, s0))
    # Shifted chart (lambda rescaled to 1), and simultaneous cusp weights.
    P, X0 = symbols('P X0')
    U = (P-X0)/(d-1)
    assert cancel((1+c*(P+U))/d - ((1+c*X0)/d + c*U)) == 0
    for i, j, k in product(range(20), range(20), [0, 1]):
        assert 6*i+10*j+8*k == 3*(2*i+k)+5*(2*j+k)
    print("largest pole, two conic bounds, shifted chart and cusp: OK")


def check_line_ruling_chain():
    """Finite checks for the adjacent plane."""
    r, den, alpha, gamma, P0, V, y, w, T = symbols("r den alpha gamma P0 V y w T")
    odd = 2*r+1
    bound = 2*den**2+(odd-2)*(den-1)
    delta = 2*r*(den+(den-1)*bound)-(r+2*den-1)*(2*odd*den-bound)
    assert expand(delta-(2*r+2*den-1)*(r*(2*den**2-5*den+1)+2*den**2-3*den+1)) == 0
    for s0, r0 in product(range(2, 101), range(1, 101)):
        if s0 != 2 or r0 <= 2:
            assert (2*s0**2-5*s0+1)*r0+2*s0**2-3*s0+1 > 0
    for degree in range(1, 11):
        shifted = V+gamma*y**degree*w/(2*alpha)
        rhs = P0+alpha*y*V**2+gamma*y**(degree+1)*V*w
        assert expand(rhs+gamma**2*y**(2*degree+1)*w**2/(4*alpha)-P0-alpha*y*shifted**2) == 0
        curve = rhs.subs({V: 1, w: T/y**degree})
        assert cancel(curve.subs(y, -P0/(alpha+gamma*T))) == 0
    for r0, step, shift in product(range(1, 16), range(10), range(1, 20)):
        k0 = 2*r0+1
        off = r0*step+shift
        assert 2*off-(k0-2)*step == step+2*shift
        assert (2*k0-1)*step-2*off == k0*step-2*shift
    for den in range(2, 101):
        candidates = {k for k in range(3, 2*den+5, 2)
                      if 2*den**2 + (k-2)*(den-1) < 2*k*den
                      and (den-1)*(k+1) < 2*den**2}
        if den >= 4:
            assert (4*den**2-3*den+1)*(3*den-2) > (4*den+2)*den*(2*den-1)
            candidates.remove(2*den+1)
        expected = {2*den-1}
        if den <= 3:
            expected.add(2*den+1)
        if den >= 6:
            expected.add(2*den-3)
        assert candidates == expected
    for r, step in product(range(2, 20), range(1, 21)):
        for b in range(2, 2*step+1, 2):
            wall = Fraction(2*b, 2*r*step-b)
            assert (wall < Fraction(2, r-1)) == (b < 2*step)
            assert (2*r+1)*step-b > 1
    for m, e, i, ell in product(range(1, 16), range(6), range(8), range(10)):
        now = max(0, (m+1)*e+m*i, m*i-ell)
        prev = max(0, m*e+(m-1)*i, (m-1)*i-ell)
        assert m*now >= (m+1)*prev
        assert m*max(0, m*i-ell) >= (m+1)*max(0, (m-1)*i-ell)
    for m, j in product(range(2, 31), range(1, 101)):
        val = Fraction(j, 101)
        assert (2*m-2+val)*(1+val) >= 2*(m+1)*val
    y, pole = symbols("y pole")
    for J in range(2, 10):
        Q = J+1
        phi = X**Q - sum((i+1)*(y-1)**i*X**(J-i) for i in range(J+1))
        E = (J+1)*y*(y-1)**(J-1)
        assert cancel(phi.subs(X, 0)-(1/y-1)*E) == 0
        assert cancel((y-1)+y*phi.subs(X, 0)/pole-(y-1)*(pole-E)/pole) == 0
        if J >= 4:
            for den in range(2, 101):
                for num in range(den//Q+1, den):
                    val = Fraction(num, den)
                    if val.denominator != den or (den-1)*val*(Q-val) >= den:
                        continue
                    h = Q-1/val
                    assert 0 < h <= 1
                    if h.numerator == 1:
                        assert den == Q*num-1
    # Bounds for descending affine coordinate changes (J >= 3).
    for deg in range(3, 101):
        for r in range(1, deg//3+1):
            for a in range(deg//2+1, deg-r+1):
                assert 4*deg*(a+r) <= 5*a*(deg+r)
                if a == 2:
                    assert (deg, r) == (3, 1)
    for deg in range(3, 24):
        for a in range(deg//2+1, deg):
            for val in range(10*(deg-a)+1, 10*deg):
                b = Fraction(val, 10)
                r = min(deg//3, deg-a)
                gap = 1-Fraction(1, 4*min(a, b))-Fraction(deg*(a+r), 3*a*(deg+r))
                assert gap >= (a+b-deg)/(2*min(a, b))
                if b < a and gap*a < a+b-deg:
                    assert 2*b > deg
    for deg, i, j, l, k in product(range(2, 12), range(10), range(6), range(6), range(6)):
        exp_u, exp_v = i % deg+deg*j, l % 2+2*k
        assert exp_u+deg*(exp_v//2) >= deg*(j+k)
    # Columns of the three monomials in the adjacent plane relation, without R_0.
    for L in range(3, 80):
        for cols in (((1, 1), (2, 0), (0, 3)),
                     ((1, 1, 1), (0, 2, 1), (L, 0, 0))):
            assert all(min(row) == 0 for row in zip(*cols))
    print("odd restriction, pole chain and shifted descent OK")


def check_line_terminal():
    """Ruling poles, cyclic cover, weight reversal and the last numerator."""
    for m in range(3, 35):
        for r in range(1, m - 1):
            k = m - r
            for ell in (0, Fraction(1, 2*m), Fraction(1, m)):
                for s in (m, m + 1, 2*m + 3):
                    z0 = Fraction(1, s)
                    lower = 1 - Fraction(r, m+1) - Fraction(k-1, m) - ell
                    lower -= (1-z0)*(Fraction(1, m)-ell)
                    assert lower == Fraction(r, m*(m+1)) + z0*(Fraction(1,m)-ell)
                    assert lower >= Fraction(1, (s-1)*m*(m+1))
    ell, w, g = symbols('ell w g')
    for J in range(2, 11):
        phi = 1+z**J
        for L in range(1, J):
            cover = w*(g-ell*z**L*w**L)/phi
            assert cancel(z**(J-L)*cover + ell*w**(L+1)
                          - w*(z**(J-L)*g + ell*w**L)/phi) == 0
            if J == 2:
                assert cancel(cover*(g+ell*z*w)+ell**2*w**3
                              - w*(g**2+ell**2*w**2)/phi) == 0
        if J >= 3:
            assert Fraction(J**2-2, 2*J*(J+1)) >= Fraction(1, 4)
    for p0 in range(3, 75):
        for r in range(1, p0//2+1):
            a = p0-r
            for delta in range(1, r):
                b = p0-delta
                estimate = 1-Fraction(1, 3*a)-Fraction(3*p0-1, 6*b)
                assert estimate >= Fraction(b-r, a+b)
                if delta >= Fraction(1, 3)+Fraction((3*r+1)*r, 3*(p0+r)):
                    continue
                assert 2*delta <= r
                assert r*r*(2*p0-r+delta-1)-p0*delta*(r-delta+1)-Fraction(p0*r*r,2) > 0
                if (r-delta)*(a-delta) < r+delta:
                    assert (p0, r, delta) == (4, 2, 1)
    assert Fraction(5,8) < Fraction(7,11)
    assert Fraction(21*(58-12), 9*58-26*12) == Fraction(23,5) > Fraction(9,2)
    e, a1, a0 = symbols('e a1 a0')
    y1 = d-1
    x1 = c*y1+ell*e*d
    U1 = (c**2+a1*c+a0+e*g)/y1
    B1 = (c*(g-ell*c)-1)/d
    S1 = B1+ell*U1
    P3 = c**3+(a1+ell*e)*c**2+a0*c+e
    assert cancel(x1*U1-e*d*S1-P3) == 0
    E1 = cancel(y1**3*(e*d*W+P3.subs(c,-ell*e*d/y1)))
    assert expand(E1.subs(d,1)) == -(ell*e)**3
    assert Poly(E1,d,W).coeff_monomial(d**4*W) == e
    for R, M in product(range(51),range(100)):
        omega = max(5*R-2*M, 2*M-4*R)
        assert R <= 2*omega
    for s0 in range(2, 41):
        b = Fraction(1, s0)
        assert b-b/(1+b) == Fraction(1, s0*(s0+1))
        for R in range(9):
            for i in range(10):
                for l in (max(0, 2*(R-i)), 2*R+1):
                    assert 3*b*R+(Fraction(1,2)-b)*l+(1-b)*i >= (1+b)*R+b*i
    print("Ruling terminal bounds, cover, reversed weights and quadratic relations: OK")


def check_line_fixed():
    """Two conics, the eight generators and both degree bounds."""
    ell, a0, a1, e, g, S, R = symbols('ell a0 a1 e g S R')
    A1 = g+ell*a1
    Delta = A1**2+4*ell*S
    B1 = -2*g*A1-4*ell*(ell*(a0+e*g)-1+S)
    C1 = g**2-4*ell
    V = 2*ell*c+A1*d-g
    eq = ell*c**2+c*(A1*d-g)+d*ell*(a0+e*g)-(d-1)-d*(d-1)*S
    assert expand(V**2-Delta*d**2-B1*d-C1-4*ell*eq) == 0
    gamma = expand(B1**2/4-Delta*C1)
    assert Poly(gamma-4*ell**2*e*g**3, S, g).total_degree() <= 2
    assert expand((Delta*d+B1/2)**2-Delta*V**2-gamma+4*ell*Delta*eq) == 0
    p0, p1, p2, eta, v, G = symbols('p0 p1 p2 eta v G')
    Phi = G**3-p0*G**2-p1*(v-1)*G-p2*(v-1)**2
    E = p2*v*(v-1)
    B = (u-E)/(eta*u+G)-1/eta
    S1 = Phi/u-eta*B
    Psi = G**3-p0*G**2+(p2-p1*G)*(v-1)+G/eta
    assert cancel((eta*u+G)*(u*S1-Psi)+G*(E+G/eta)) == 0
    a, r, alpha, rho = symbols('a r alpha rho')
    rho = eta*p2
    alpha = p1/(2*p2)
    assert cancel((rho*(c+alpha*d))**2 + eta*rho*(p0-p2*alpha**2) - eta*rho*X
                  - eta*rho*(p2*c**2+p1*c+p0-X) -
                  (d-1)*rho**2*(2*alpha*c+alpha**2*(d+1))) == 0
    X1 = u+G
    d1 = 1+(a*X1**3-(v-1)**2-r*X1**2)/u
    c1 = cancel((d1*v-1)/X1)
    U = cancel((c1**2+r-a*X1)/(d1-1))
    T = cancel(v*c1-X1*U)
    A = T-r*X1+a*G**2
    B = cancel(d1-A-a*(2*X1-u)*X1)
    C = cancel(c1-a*(2*X1-u)*v)
    H = cancel(U-a*v**2+a*G*T)
    identities = [
        X1*T-u+v*(v-1), u*B-G*A-v+1, u*C-v*A+T, X1*C-v*(A+B)+1,
        X1*H-v*C+T-a*G*(u+v), u*T+v**2-u-v+G*T,
        u*H-v*C+T-a*G*(u+v)+G*H, v*C+T*A-A-C+B*T,
        v*H+T*C-H+r*v-a*G*(v-T), T*B+G*H-C-a*G**2+r*G-r*v,
        v*B-G*C-1+T, A-T+r*u-a*G**2+r*G,
        A*H-C**2+B*H-a*G*(A+C)-H-r+a*G,
        X1*(A*H-C**2+B*H)-C-(A+B)*(a*G*(u+v)-T),
        T*(A+B)-A-C+v*C, u*(A+B)-X1*A-v+1]
    assert all(cancel(F) == 0 for F in identities)
    z1 = v/u
    h1 = a*G**2/u-z1**2-r
    def leading(F):
        num, den = cancel(F).as_numer_denom()
        def top(P):
            terms = Poly(P, u, v, G).terms()
            m = max(2*i+2*j+k for (i,j,k), _ in terms)
            return sum(b*u**i*v**j*G**k for (i,j,k), b in terms if 2*i+2*j+k == m)
        return top(num)/top(den)
    for F, symbol in zip([G,B,u,v,T,A,C,H],
                         [G,G*h1,u,v,-u*z1**2,u*h1,u*h1*z1,u*h1*z1**2]):
        assert cancel(leading(F)-symbol) == 0
    # Independent semigroup check by iterated multiplication.
    gens = [(0,1,k,0) for k in (0,1)] + [(1,0,k,l) for k in (0,1) for l in range(3)]
    pieces = [{(0,0,0,0)}]
    for J in range(1, 26):
        terms = set()
        for vec in gens:
            wgt = 2*vec[0]+vec[1]
            if wgt <= J:
                terms.update(tuple(t+h for t,h in zip(m,vec)) for m in pieces[J-wgt])
        m, eps = divmod(J, 2)
        assert terms == {(m-j,2*j+eps,k,l) for j in range(m+1)
                         for k in range(m+j+eps+1) for l in range(2*(m-j)+1)}
        for i,j,k,l in terms:
            assert l+2*k <= 2*J and j-eps+l <= 2*m
        pieces.append(terms)
    print("Fixed centre: both conics, lifted relations, symbols and degrees OK")


def check_fixed_kernel():
    """Local quotient indices and shear identities, independent of the graph argument."""
    from math import gcd as integer_gcd
    count = 0
    for n in range(3, 51):
        for ell in range(2, n+1):
            for low in range(1, ell):
                m = n+ell-low
                if integer_gcd(n, ell, low) > 1 or not (n % low and ell % low and m % ell):
                    continue
                deg = [m, n, low, ell]
                edges = [integer_gcd(i,j) for i,j in zip(deg, deg[1:]+deg[:1])]
                if sum(g > 1 for g in edges) <= 1:
                    assert all(w > edges[i-1]*edges[i] for i,w in enumerate(deg))
                    count += 1
    assert count > 0
    # Each chart has one excess exponent, and the axis order is j+k.
    for r,h,low in [(3,4,2),(1,8,3),(6,3,2)]:
        for N in range(1,12):
            vals = {(i+j,i+k,j+l) for i,j,k,l in product(range(N+1), repeat=4)
                    if i+j+k+l == N}
            assert vals == {(i,j,N-j) for i in range(N+1) for j in range(N+1)}
            assert max(r*i+h*j+low*k for i,j,k in vals) == N*(r+h)
    U,V,Z,R,L,K,xx,yy = symbols('U V Z R L K xx yy')
    for j,h in product(range(1,7),range(1,5)):
        N = j+1
        b = N*h-1
        z1 = Z-L*V**h
        b1 = R+K*z1**j
        delta = cancel((b1-R-K*Z**j)/V)
        assert delta.is_polynomial(Z,V,R,L,K)
        u1 = U-L*V**(h-1)*(R+K*Z**j)+z1*delta
        assert expand(u1*V-z1*b1-U*V+Z*(R+K*Z**j)) == 0
        spec = u1.subs({U:xx**N, V:K*yy**N, Z:xx*yy, R:0})
        assert expand(spec-(xx-L*K**h*yy**b)**N) == 0
    print("Fixed pencil: axis orders, boundary chart and cyclic shears OK", count)


def check_next_rings():
    """Checks for the lifted generators, two faces and the small-weight bounds."""
    from math import gcd as integer_gcd
    b, xi, K = symbols('b xi K')
    for i,j in product(range(1,6),range(2,7)):
        a = (1+b*c)/d
        R = b*d**i-K*c**j
        for k in range(min(i,j)+1):
            H = b**(k+1)*d**(i-k)-K*a**k*c**(j-k)
            assert cancel(H-(b/d)**k*R+K*c**(j-k)*(a**k-(b*c/d)**k)) == 0
    for u0,v in [(2,3),(3,5),(4,7),(5,6)]:
        for k in range(u0+1):
            H = (c*xi+1/d)**k*c**(u0-k)-K*(d*xi)**k*d**(v-k)
            assert expand(H).coeff(xi,k) == c**u0-K*d**v
    cases = 0
    for i,j in product(range(1,17),range(2,17)):
        rho = max(Fraction(i,j),Fraction(i+1,j+1))
        p0,L = rho.numerator,rho.denominator
        h = min(i,j)
        c0 = (i+1)*L-j*p0
        e = h*c0
        vectors = [(L,0,0),(p0,1,0),(L-c0,j,0),(p0-c0,j+1,0)]
        vectors += [(e-k*c0,j*k,1) for k in range(h+1)]
        assert min(a for a,b0,k in vectors) == 0
        assert [j*a+c0*b0-j*e*k for a,b0,k in vectors] == [
            j*L,(i+1)*L,j*L,(i+1)*L]+[0]*(h+1)
        assert p0+1 <= i*L
        if abs(i-j) <= 1:
            assert e > 1 and j*e > c0 and e >= (i-1)*L
        for q0 in range(j+1,51):
            for ell in range(i*q0+1,i*q0+31):
                if integer_gcd(q0,ell) > 1:
                    continue
                if q0*(L*ell-p0*q0) < L*((j+1)*ell-i*q0):
                    assert q0 == j+1 or (i == 1 and q0 == j+2 and ell-q0 in (1,2))
                    cases += 1
    for u0 in range(2,11):
        for v in range(u0+1,17):
            if integer_gcd(u0,v) > 1:
                continue
            for g in range(1,4):
                q0,ell,r = u0*g,v*g,u0*v*g
                chi = r-ell-q0
                for n in range(max(ell,chi+q0+1),max(ell,chi+q0+1)+15):
                    M = n-q0
                    for w in range(chi+2,r):
                        assert 2*min(n*u0,M*u0+w) > (M-chi+w)*u0
                        if v == u0+1 and w > u0**2*g:
                            assert n < M-chi+w
    # For each potential monomial t^A R^k, membership in Gamma decides
    # whether the shear removes it. Compare directly with the half-open bound.
    kept = 0
    for u0,v in product(range(2,7),range(3,10)):
        if v <= u0 or integer_gcd(u0,v) != 1:
            continue
        gamma = {a*u0+b*v for a in range(101//u0+1) for b in range(101//v+1)}
        for g in range(1,4):
            right = (u0-1)*v*g
            for n in range(max(right+1,v*g),101):
                for w in range(right-u0*g+2,u0*v*g):
                    rest = [(A,k) for k in range(1+(n-right+w-1)//w)
                            for A,res in [divmod(n-k*w,g)]
                            if not res and A-u0 not in gamma]
                    assert len(rest) <= 1
                    for A,k in rest:
                        assert k >= 1 and right-w < A*g <= right
                        kept += 1
    assert kept
    print("Three graded rings: lifts, faces, inequalities, single terms OK", cases, kept)


def check_next_tower():
    """Check the plane recursion, weights, capacities and derivative formula."""
    from math import gcd as integer_gcd
    # Two corrections on a plane polynomial arc. This tests the algebra only.
    P1 = c**2-d**5
    P2 = P1**2-4*c*d**4
    P3 = P2-8*d**6
    arc = {d:t**4, c:t**10+t**3+t+1}
    def weight(P):
        return Poly(expand(P.subs(arc)),t).degree()
    assert [weight(P) for P in (P1,P2,P3)] == [13,24,23]
    assert [weight(P.diff(c)) for P in (P1,P2,P3)] == [10,23,23]
    assert weight(P3-4*c*P1) < 23
    # At the next attempted correction ord_0 would fail: D=0, excluded by
    # the two-variable dimension argument in the threefold problem.
    assert min(sum(ex) for ex in Poly(P3-4*c*P1,c,d).monoms()) == 3
    counts = [0,0,0]
    def visit(q0,g,pieces,r,depth):
        # Each piece gives (weight, c-degree, radix) for an earlier polynomial.
        U = q0//g
        tau = sum((a-1)*w for w,_,a in pieces)
        E = tau-U*q0
        residues = {}
        for index in product(*(range(a) for _,_,a in pieces)):
            value = sum(i*w for i,(w,_,_) in zip(index,pieces))
            cap = sum(i*m for i,(_,m,_) in zip(index,pieces))
            assert value % q0 not in residues
            residues[value % q0] = (value,cap)
        assert set(residues) == set(range(0,q0,g))
        assert E >= q0//pieces[0][2]
        for w in range(tau-q0+2,r):
            gp = integer_gcd(g,w)
            a = g//gp
            value,cap = residues[(a*w)%q0]
            j,rem = divmod(a*w-value,q0)
            assert not rem and j >= 0
            if w <= tau+1:
                rho = q0+min(0,w-tau)
                assert w > U*rho and all(z > m*rho for z,m,_ in pieces)
                counts[0] += 1
                continue
            assert cap+j >= a*U and w-U*q0 >= 2*gp
            assert tau+(a-1)*w-a*U*q0 == E+(a-1)*(w-U*q0)
            counts[1 if a == 1 else 2] += 1
            if depth and (a > 1 or w == r-1):
                visit(q0,gp,pieces+[(w,U,a)],a*w,depth-1)
    for u0 in range(2,7):
        for v in range(u0+2,11):
            if integer_gcd(u0,v) != 1:
                continue
            for g in range(1,6):
                visit(u0*g,g,[(v*g,1,u0)],u0*v*g,1)
    assert min(counts) > 0
    print("Successive plane relations: arc, residues and capacities OK", counts)


def check_adjacent_tower():
    """Numerical windows for successive plane corrections and two graphs."""
    from math import gcd as integer_gcd
    seen = [0,0,0,0]
    for u0 in range(2,9):
        for g1 in range(2,10):
            q0,ell = u0*g1,(u0+1)*g1
            tau1 = (u0-1)*ell
            for D1 in range((u0-g1)//(u0-1)+1,ell):
                w1 = tau1+D1
                gp = integer_gcd(w1,g1)
                a1 = g1//gp
                j = a1*w1//g1
                i0 = j % u0
                d0 = (j-i0*(u0+1))//u0
                assert d0 >= 0 and d0*q0+i0*ell == a1*w1
                if a1 == 1 and D1 > 0:
                    assert i0+d0 >= u0
                for depth,D in [(1,D1)]+[(2,d) for d in
                        range((u0-g1)//(u0-1)+1,D1)]:
                    k = 1 if depth == 1 else a1
                    U = k*u0
                    tau = tau1+(k-1)*w1
                    chi = tau-q0
                    w = tau+D
                    alpha = Fraction(w,U)
                    rho = min(q0,alpha)
                    assert alpha > Fraction(q0,2)
                    assert alpha >= q0+Fraction(D-g1,u0)
                    # Largest excess V_j-j*alpha in the residue rectangle.
                    assert (u0-1)*(ell-alpha)+(k-1)*(w1-u0*alpha) == alpha-D
                    if D <= 0 or k > 1:
                        theta = Fraction(q0+D,w)
                        assert 0 < theta <= Fraction(2,3)
                        assert (q0+D-rho)/(chi+1+rho) < 1-theta
                        seen[0] += 1
                    if U == 2 and 3*alpha <= 2*q0:
                        assert D < 0 and q0+1-D > alpha
                        assert 2*alpha > q0
                        seen[1] += 1
                    if U >= 4 or (U == 3 and alpha <= q0):
                        # The two simultaneous upper bounds on the pole order.
                        assert chi*((U-1)*alpha-q0) >= (U*alpha+q0)*(D+q0-rho)
                        seen[2] += 1
    for p0,d0 in product(range(2,26),range(1,26)):
        # Endpoints of the affine comparison after the graph factors.
        left = Fraction(p0*d0,p0+d0)
        assert left >= Fraction(2,3)
        for t0 in [Fraction(1,5),Fraction(1,2),Fraction(2,3)]:
            for b0 in [left,d0]:
                assert d0*(b0-t0) >= (1-t0)*((p0+d0)*b0-d0*p0)
                seen[3] += 1
    assert min(seen) > 0
    # Include non-adjacent v and the exceptional r=3,J=2 endpoints.
    for U in range(3,21):
        for u0 in range(2,U+1):
            if U % u0:
                continue
            for den in range(1,41):
                for num in range(1,2*den):
                    if U == 3 and num < den:
                        continue
                    y = Fraction(num,den)
                    h = min(1,u0-(u0-Fraction(1,u0))*y)
                    assert (U-h-y)*(U-1-y) >= (U+y)*(h+max(0,y-1))
    for pole in range(1,41):
        for k in range((pole+1)//2,2*pole+1):
            for T in [1,2,3]:
                assert (3-T)*pole+2*T*k+2*max(0,pole-k) >= 4*pole
    print("Adjacent plane: two graphs, integrality, exceptional poles OK", seen)


def check_first_power():
    """Polynomial identities and finite necessary-condition tests, not existence."""
    from sympy import I
    p, q = symbols("p q")

    def cover(a, b):
        return (a*a+b*b)**2, (a*a-b*b)**2, 2*a*b*(a**4-b**4)

    X, Y, R = cover(p, q)
    assert expand(X*Y*(X-Y)-R**2) == 0
    assert expand(X.diff(p)*Y.diff(q)-X.diff(q)*Y.diff(p)+16*R) == 0
    for a, b in [(I*p, -I*q), (q, -p)]:
        assert all(expand(a0-b0) == 0 for a0, b0 in zip(cover(a,b), (X,Y,R)))

    graphs, pure_z, swapped, linear_u = set(), set(), set(), set()
    for H, N, j in product(range(2, 13), range(3, 16), range(2, 17)):
        # r, t as in the proof. The open interval must be nonempty.
        for r in range(0, 6):
            m = (j-1)*(H-1)+r
            if max(0, m-Fraction(j*H,N)) < min(1, Fraction(1+r,j)):
                graphs.add((j,H,N,m))
        for i in range(1, j):
            if j*((H-1)*N-H)*j+(j-1)*i*N < H*N*j:
                pure_z.add((j,i))
        if N*(j+1) > j*(N-1)*H:
            assert (H,N,j) == (2,3,2)
    assert graphs == ({(2,2,n,1) for n in range(3,8)}
                      | {(2,2,3,2),(2,3,3,2),(2,4,3,3),(3,2,3,2)})
    assert pure_z == {(2,1),(3,1)}
    for N,H,x in product(range(3,11),range(2,10),range(1,41)):
        s = H*x
        for V in range(s+1,N*s//2+1):
            U = N*s-V
            for k in range(1,N):
                e = U-k*x
                if k*V < N*s and 0 < e < s:
                    linear_u.add((N,H,k))
            if N == 3 and H == 4 and U*V < 36*int(igcd(U,x))*x:
                assert U == 7*x and V == 5*x
                if U*V+N*s <= N*s*(3*x-1):
                    swapped.add(x)
    assert linear_u == {(3,2,2), (3,3,2)}
    assert swapped == set(range(24,41))
    remaining = set()
    for H, N in product(range(3, 121), range(3, 81)):
        for m in range(1, (H+N-1)//N+1):
            if (H-1-m)*N*(H+m) < 2*H**2:
                remaining.add((H,m,N))
    assert remaining == {(3,1,3),(3,1,4),(4,1,3),(4,2,3),(5,2,3),(7,3,3)}
    for H,N,t in product(range(3,17),range(3,10),range(1,12)):
        for m in range(1, (H+N-1)//N+1):
            delta = m-Fraction(t,12)
            c = Fraction(H,N*(H+m))
            if H-1-m < 2*c*H:
                continue
            for L in range(1,H+1):
                if L < H and L <= 2+3*delta:
                    continue
                sigma = L-1-delta
                D = sigma-c*L
                assert D > 0
                assert 2*D >= sigma+(m-delta if L == H else -delta)
                for b in range(1,L):
                    if b+delta < c*L:
                        assert L-b > 2+3*delta

    for H,i in product(range(2,18),range(1,24)):
        eps = H-1 + Fraction(i,24)
        rho = (1+eps)*min(3, 2*eps/(eps-1))
        assert rho <= H*(5 if H < 5 else 3)
        beta = rho/(rho-1-eps)
        assert beta == max(Fraction(3,2), 2*eps/(eps+1))
        if eps >= 3:
            assert beta*(eps+1) == 2*eps

    # A Laurent correction with both a pure X^H and a nonlinear term.
    # epsilon = 5/2, H = 3. At infinity first cancel X^3, then X^2 and X.
    x, T, eta = symbols("x T eta")
    A = 2*x*T + 4*x**3 + T**2/x**2 + 3*T + x
    P = -2*x**2 + x
    assert expand(A.subs(T, P+eta)) == 2*x*eta + 1-eta + 2*eta/x + eta**2/x**2
    assert expand(A.subs(T, P+eta/x)) == 2*eta + 1-eta/x + 2*eta/x**2 + eta**2/x**4
    print("D4 cover, pure power graphs, exchanges and denominators: OK")


def check_fricke_discriminant():
    a, b, c, h, m, t, z = symbols("a b c h m t z")
    d = z**2 - (c+t)*z - h + m*t
    twice = Matrix([[2, z, -a], [z, 2, -b], [-a, -b, 2*d]])
    quartic = (z**2-4)*d + a**2 + b**2 - a*b*z
    assert expand(-twice.det()/2 - quartic) == 0
    u, v = symbols("u v")
    factors = (1-u/v)*(1-v/u)*(1-u*v)*(1-1/(u*v))
    assert cancel(factors - (u+1/u-v-1/v)**2) == 0


if __name__ == "__main__":
    check_fricke_discriminant()
    check_first_power()
    check_adjacent_tower()
    check_next_tower()
    check_next_rings()
    check_fixed_kernel()
    check_line_fixed()
    check_line_terminal()
    check_line_ruling_chain()
    check_line_next()
    check_line_poles()
    check_line_descent()
    check_line_wall()
    check_line_pencils()
    check_line_filtration()
    check_common_boundary()
    check_leading_cover()
    check_moving_and_tube()
    check_unipotent_and_cubic()
    check_minimal_log()
    check_five()
    check_minimal_and_rank()
    check_cartier()
    check_even_disc()
    check_odd_exact()
    check_odd_changes()
    check_odd_genera()
    check_negative_exponent()
    check_mixed_faces()
    check_short_polar()
    check_graph_faces()
    check_large_poles()
    check_section_genera()
    check_six_faces()
    check_cubic_supports()
    check_cone_nine_edges()
    check_split_elimination()
    check_row_secants()
    check_conic_poles()
    check_six_and_disks()
    check_equal_contact()
    check_weighted_cubic()
    check_strict_double()
    check_cubic_evaluation()
    check_equal_orbit()
    check_orbit_quadratics()
    check_orbit_linear()
    check_row_surfaces()
    check_translation_forms()
    check_quintic_jets()
    check_zero_interpolation()
    check_pole_width()
    check_cubic_ambient()
    check_plane_and_lens()
    check_cover_charts()
    check_bundles()
    orbit_check()
    check_v1_and_row2()
    period_pairing()
    check_section28()
    check_families()
