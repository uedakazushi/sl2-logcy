"""Checks for the recognition section (sections 42 and 48, v0.49).

1. Principal G_a-bundle structures over the punctured plane: local nilpotency
   of the derivations, the Cech classes, the residue and the length of the
   class.  The one-row test example and the third binomial row give classes of
   length two with non-zero residue.
2. Section 28 constraints (Theorem 28.2, Lemma 28.3) on all normalizations of
   the binomial affinizations in a finite window.
3. The two one-row families with a removable line and a monomial q.
4. Cover coordinates, jets, the binomial chart and the exchange inequalities.
5. Local equations at zero, the subset obstruction and the lens model.
6. Cubic ambient model, the three lifts and the normalized changes of coordinates.
7. Small weights, equality binomials and widths for the two modifications.
8. Congruences on ramification indices from transverse intersections.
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
    Row 2 (remark in section 29): the four factors give SL_2."""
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
    # Lemma 28.3: no c with ord_c P(t,0) >= 2 and ord_c Q(t,0) >= 2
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
    print("section 28 constraints: survivors as stated")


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


def check_zero_twin_rows():
    """Congruences in Corollary 48.117. The tail lists the other zero ends."""
    def tails(n, start=1):
        yield ()
        for f in range(start, n + 1):
            for rest in tails(n - f, f):
                yield (f,) + rest

    def possible(e, tail):
        if e == 2:
            # In the range <= 12, a multiple of four is required.
            if not any(f % 4 == 0 for f in tail):
                return False
            # b even for an odd index. Mod 4 representatives suffice
            # for b^2 mod 8 and for the parity of (sum f*b)/2.
            choices = [range(0, 4, 2 if f % 2 else 1) for f in tail]
            for m, *other in product(range(4), *choices):
                pairs = list(zip((2, 2) + tail, [m+1, m] + other))
                if sum(b for f, b in pairs if f % 2 == 0) % 2:
                    continue
                p_plus_q = sum(f*b for f, b in pairs) // 2
                pq_mod_2 = (1 + p_plus_q) % 2
                if (sum(f*b*b for f, b in pairs) - 2 - 4*pq_mod_2) % 8 == 0:
                    return True
        else:
            assert e == 3
            if not any(f % 3 == 0 for f in tail):
                return False
            # Only indices divisible by 3 can contribute modulo 9.
            active = [f for f in tail if f % 3 == 0]
            for m, *other in product(range(3), repeat=1 + len(active)):
                # Each nonzero winding coefficient modulo 3 is a sign.
                if not any((2*m + 1 + sum(c*b for c,b in zip(signs,other))) % 3 == 0
                           for signs in product((-1,1), repeat=len(active))):
                    continue
                if (3*((m+1)**2 + m*m) + sum(f*b*b for f,b in zip(active,other)) - 3) % 9 == 0:
                    return True
        return False

    survivors = [(e, tail) for e in (2,3) for tail in tails(12-2*e)
                 if possible(e, tail)]
    print("zero ends: (e, other indices) passing congruences up to 12", survivors)
    assert survivors and all(2*e + sum(tail) == 12 for e,tail in survivors)


if __name__ == "__main__":
    check_zero_twin_rows()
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
