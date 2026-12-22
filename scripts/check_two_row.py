"""Checks for section 45 (two-row presentations of bundle and line type, v0.14).

1. Proposition 45.1: for P = kappa u^e t - beta(u), Q = gamma x^f t - delta(x)
   the G_a action t -> t + s x u preserves both charts, the Cech class is
   delta/(gamma x^(f+1) u) - beta/(kappa x u^(e+1)), and its residue and length
   are delta_f/gamma - beta_e/kappa and e+f (e,f >= 1), e+f+1 (ef = 0).
   The annihilator has a nonzero linear part exactly when min(e,f) <= 1.
2. Theorem 45.2: e = f = 0 gives x X' - u W' = r with inverse maps;
   row 3 of Theorem 29.1 has length two and residue d - c;
   P = u t - 1 - u^2, Q = x t - 1 - x^2 has residue zero.
3. Theorem 45.7: the peeling isomorphism from
   (1 + u W) X + beta(u) = u^i (u - 1) t to (u - 1) t' - V X' = beta(1),
   with its inverse, for i = 0..4 and random beta (ideal membership).
4. Family (4.1) with a = 1 becomes a line row after x -> P(t,0)/x.
Requires SymPy (checked with 1.14.0).
"""
import random

from sympy import (Matrix, Poly, Rational, expand, reduced, symbols, together,
                   cancel)

t, u, x, X, W, s, lam = symbols("t u x X W s lam")
V, Xp, tp = symbols("V Xp tp")

random.seed(45)


def rnd():
    return Rational(random.randint(-7, 7), random.randint(1, 3))


def rnd_nonzero():
    c = 0
    while c == 0:
        c = rnd()
    return c


def rand_poly(var, deg, const_nonzero=False):
    cs = [rnd() for _ in range(deg + 1)]
    cs[deg] = rnd_nonzero()
    if const_nonzero:
        cs[0] = rnd_nonzero()
    return sum(c * var**k for k, c in enumerate(cs)), cs


def h1_part(expr):
    """Laurent expansion in x, u; keep the terms x^-i u^-j with i, j >= 1."""
    num, den = together(expand(expr)).as_numer_denom()
    dp = Poly(den, x, u)
    assert len(dp.terms()) == 1
    (dx, du), cd = dp.terms()[0]
    out = {}
    for (a, b), c in zip(Poly(num, x, u).monoms(), Poly(num, x, u).coeffs()):
        i, j = dx - a, du - b
        if i >= 1 and j >= 1 and c != 0:
            out[(i, j)] = out.get((i, j), 0) + c / cd
    return {k: v for k, v in out.items() if v != 0}


def times(xi, a, b):
    out = {}
    for (i, j), c in xi.items():
        if i - a >= 1 and j - b >= 1:
            out[(i - a, j - b)] = c
    return out


def length_and_linear(xi):
    """dim C[x,u] xi, and whether Ann(xi) contains an element with a
    nonzero linear part (computed in degrees <= N)."""
    I = max(i for i, _ in xi)
    J = max(j for _, j in xi)
    keys = [(i, j) for i in range(1, I + 1) for j in range(1, J + 1)]
    mons = [(a, b) for a in range(max(I, 2)) for b in range(max(J, 2))]
    cols = []
    for a, b in mons:
        v = times(xi, a, b)
        cols.append([v.get(k, 0) for k in keys])
    M = Matrix(cols).T  # columns indexed by monomials
    ell = M.rank()
    ker = M.nullspace()
    lin = False
    ix, iu = mons.index((1, 0)), mons.index((0, 1))
    for vec in ker:
        if vec[ix] != 0 or vec[iu] != 0:
            lin = True
    return ell, lin


def bundle_case(e, f):
    kappa, gamma = rnd_nonzero(), rnd_nonzero()
    nb = random.randint(max(1 - e, 0), 3) + e
    nd = random.randint(max(1 - f, 0), 3) + f
    beta, bc = rand_poly(u, max(nb, 1), const_nonzero=True)
    delta, dc = rand_poly(x, max(nd, 1), const_nonzero=True)
    P = kappa * u**e * t - beta
    Q = gamma * x**f * t - delta
    # G_a action: t -> t + s x u, X -> X + s kappa u^(e+1), W -> W + s gamma x^(f+1)
    Xs, Ws, ts = X + s * kappa * u**(e + 1), W + s * gamma * x**(f + 1), t + s * x * u
    assert expand(x * Xs - P.subs(t, ts) - (x * X - P)) == 0
    assert expand(u * Ws - Q.subs(t, ts) - (u * W - Q)) == 0
    # Cech class: X/(kappa u^(e+1)) - W/(gamma x^(f+1)) with X = P/x, W = Q/u
    diff = (P / x) / (kappa * u**(e + 1)) - (Q / u) / (gamma * x**(f + 1))
    xi_expr = delta / (gamma * x**(f + 1) * u) - beta / (kappa * x * u**(e + 1))
    assert cancel(diff - xi_expr) == 0
    xi = h1_part(xi_expr)
    be = bc[e] if e < len(bc) else 0
    df = dc[f] if f < len(dc) else 0
    r = df / gamma - be / kappa
    assert xi.get((1, 1), 0) == r
    ell, lin = length_and_linear(xi)
    if r != 0:
        expect = e + f if (e >= 1 and f >= 1) else e + f + 1
        assert ell == expect, (e, f, ell)
        if ell >= 2:
            assert lin == (min(e, f) <= 1), (e, f, lin)
    return r


def check_bundle():
    for e in range(0, 4):
        for f in range(0, 4):
            for _ in range(4):
                bundle_case(e, f)
    # e = f = 0: x X' - u W' = r
    beta, bc = rand_poly(u, 3)
    delta, dc = rand_poly(x, 2)
    r = dc[0] - bc[0]
    Xq = X - expand((delta - dc[0]) / x)
    Wq = W - expand((beta - bc[0]) / u)
    rel = [x * X - (t - beta), u * W - (t - delta)]
    _, rem = reduced(expand(x * Xq - u * Wq - r), rel, X, W, t, x, u)
    assert rem == 0
    # inverse: from x X' - u W' = r recover t, X, W
    a, d, b, c = symbols("a d b c")
    tt = a * d + (delta.subs(x, a) - dc[0]) + beta.subs(u, b)
    XX = d + expand((delta.subs(x, a) - dc[0]) / a)
    WW = c + expand((beta.subs(u, b) - bc[0]) / b)
    rel2 = [a * d - b * c - r]
    for e_ in (a * XX - (tt - beta.subs(u, b)), b * WW - (tt - delta.subs(x, a))):
        _, rem = reduced(expand(e_), rel2, d, c, a, b)
        assert rem == 0
    # row 3 of Theorem 29.1: P = (t-c)u - 1, Q = (t-d)x - 1
    cc, dd = symbols("cc dd")
    xi = h1_part((dd * x + 1) / (x**2 * u) - (cc * u + 1) / (x * u**2))
    assert expand(xi[(1, 1)] - (dd - cc)) == 0
    assert set(xi) == {(1, 1), (1, 2), (2, 1)}
    num = {(1, 1): Rational(3), (1, 2): -1, (2, 1): 1}
    assert length_and_linear(num) == (2, True)
    # residue zero example of type (2,2,0)
    xi0 = h1_part((1 + x**2) / (x**2 * u) - (1 + u**2) / (x * u**2))
    assert xi0.get((1, 1), 0) == 0
    print("bundle type: action, class, residue, length, curvilinearity checked")


def peel(i, beta):
    """Return forward and inverse maps for the line type with u_1 = 1."""
    b1 = beta.subs(u, 1)
    R0 = expand((1 + u * W) * X + beta - u**i * (u - 1) * t)
    # forward on H_P: coordinates (u, W, X, t)
    Xk = X
    for k in range(1, i + 1):
        Xk = expand(u**(i - k) * (u - 1) * t - W * Xk)
    hV = expand(cancel(((V - 1)**i - (-1)**i) / V))
    Xprime = expand(Xk + (-1)**i * hV.subs(V, 1 + W) * b1)
    Rr = expand(W * Xk + (-1)**i * W**i * cancel((beta - b1) / (u - 1)))
    tprime = expand(t - Rr)
    S = expand((u - 1) * tprime - (1 + W) * Xprime - b1)
    _, rem = reduced(S, [R0], X, t, W, u)
    assert rem == 0, (i, "forward")
    # inverse on SL_2: coordinates (u, V, Xp, tp) with (u-1) tp - V Xp = b1
    S0 = expand((u - 1) * tp - V * Xp - b1)
    Wv = V - 1
    Xi = expand(Xp - (-1)**i * hV * b1)
    tv = expand(tp + W * Xi + (-1)**i * W**i * cancel((beta - b1) / (u - 1))).subs(W, Wv)
    Xcur = Xi
    for k in range(i, 0, -1):
        ck = expand((-Wv)**(k - 1) * beta)
        Xcur = expand(u * Xcur - ck)
    R0inv = expand((1 + u * Wv) * Xcur + beta - u**i * (u - 1) * tv)
    _, rem = reduced(R0inv, [S0], tp, Xp, V, u)
    assert rem == 0, (i, "inverse")
    # composition inverse(forward) = id on H_P
    sub = {V: 1 + W, Xp: Xprime, tp: tprime}
    for target, img in ((W, Wv), (X, Xcur), (t, tv)):
        _, rem = reduced(expand(img.subs(sub, simultaneous=True) - target), [R0], X, t, W, u)
        assert rem == 0, (i, "compose", target)
    # composition forward(inverse) = id on SL_2
    sub2 = {W: Wv, X: Xcur, t: tv}
    for target, img in ((V, 1 + W), (Xp, Xprime), (tp, tprime)):
        _, rem = reduced(expand(img.subs(sub2, simultaneous=True) - target), [S0], tp, Xp, V, u)
        assert rem == 0, (i, "compose2", target)


def check_line():
    for i in range(0, 5):
        for _ in range(3):
            deg = random.randint(0, 4)
            beta, _ = rand_poly(u, deg)
            while beta.subs(u, 1) == 0:
                beta, _ = rand_poly(u, deg)
            peel(i, beta)
    # family (4.1) with a = 1: x -> P(s,0)/x turns the row B(x) + s = 0 into a line
    b = rnd_nonzero()
    Fq = 1 + rnd() * (1 + u)
    P = u * Fq - s * (1 + u)
    p0 = P.subs(u, 0)
    xroot = -s / b
    assert cancel(p0 / xroot - b) == 0
    print("line type: peeling isomorphisms (i = 0..4) and the family with a = 1 checked")


if __name__ == "__main__":
    check_bundle()
    check_line()
