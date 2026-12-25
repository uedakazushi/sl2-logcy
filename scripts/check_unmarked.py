"""Symbolic checks for unmarked-model, cubic-open and cone comparisons (SymPy)."""
import sympy as s

t, x, u, v, V, a = s.symbols("t x u v V a")
D = t + 1
f = t*D - V*x


def check_charts(L):
    coeffs = s.symbols(f"p0:{L+1}")
    lead = coeffs[L]
    p = sum(c*v**i for i, c in enumerate(coeffs))
    Q = s.expand(x**L*(x-p.subs(v, t/x)))
    q = s.cancel((Q+lead*t**L)/x)
    assert q.is_polynomial(t, x)
    num_b = -lead*t**(L-1)*V+D*q
    assert s.expand(x*num_b - lead*f*t**(L-1) - D*Q) == 0
    # On x!=0 on the center, t=xv, V=v(1+xv), x=p(v).
    for F in (Q, num_b):
        on_chart = s.expand(F.subs({V:v*(1+x*v), t:x*v}))
        assert s.cancel(on_chart/(x-p)).is_polynomial(v, x, *coeffs)
    if L == 3:
        T = 2*t-u
        assert s.expand(4*(t**2-D*u) - (T**2-u*(u+4))) == 0
        Q0 = s.expand((2*x)**3*(2*x-2*p.subs(v, T/(2*x))))
        assert s.cancel((Q0-16*Q)/u).is_polynomial(t, x, u)
        # h=2p. The involution squares to the identity and swaps the
        # two roots on x=0, where its denominator is nonzero on U.
        Qh = s.expand(x**3*(x-2*p.subs(v, t/x)))
        N = t**2/(a**2-1)
        U = N*Qh/(Qh.subs(x, 0)*u)
        P = (t-a*u)**2-u*(u+4)
        assert s.cancel(U.subs(u, U)-u) == 0
        assert s.cancel(P.subs(u, U.subs(x, 0))-N*P/u**2) == 0


def check_front():
    # Laurent parameters for the two angles, with the third fixed by the sum.
    U, W = s.symbols("U W", nonzero=True)
    points = (U, W, 1/(U*W))
    c = s.Matrix([(r+1/r)/2 for r in points])
    h = s.Matrix([(r-1/r)/(2*s.I) for r in points])
    jac = s.Matrix.hstack(c, s.I*U*c.diff(U), s.I*W*c.diff(W))
    assert s.cancel(jac.det()-s.prod(c)+1) == 0
    assert s.cancel(c.dot(h)+2*s.prod(h)) == 0
    # In the chart t=s-X.Y the conormal is dt+2Y.dX.
    for q in U, W:
        assert s.cancel(2*s.prod(h).diff(q)+2*h.dot(c.diff(q))) == 0


def check_cross_ratios():
    z, w, z0 = s.symbols("z w z0")
    lines = [(1, 0), (0, 1), (1, 1), (1, z)]

    def det(i, j):
        a, b = lines[i]
        c, d = lines[j]
        return a*d-b*c

    # alpha samples in the four intervals, in units of pi, eta=pi/4.
    # Track both the sheet and the chamber. Quotient coordinates are det(-,v_j).
    def period(loop, expected):
        labels = []
        for i in (1, 7, 9, 15):
            signs = [int(a % 16 > 8) for a in loop(i)]
            assert all(a % 8 for a in loop(i))
            signs_upper = sum(signs) % 2 == 0
            assert signs_upper == (len(labels) % 2 == 1)
            if sum(signs) > 1:
                signs = [1-b for b in signs]
            labels.append(signs.index(1)+1 if any(signs) else 0)
        assert labels == expected
        i, j, k, l = labels
        return s.cancel(det(j, k)*det(l, i)/(det(j, i)*det(l, k)))

    X = period(lambda i: (i, -i-2, 2), [2, 0, 1, 3])
    Y = period(lambda i: (2, i, -i-2), [3, 0, 2, 1])
    assert X == 1-z and Y == 1/z
    X, Y = X/X.subs(z, z0), Y/Y.subs(z, z0)
    assert s.cancel((1-z0)*X*Y-Y+z0) == 0
    assert s.cancel((X-X.subs(z, w))/(w-z) - 1/(1-z0)) == 0

    # Hom differential A -> (det(A v_i(z), v_i(w)))_{i=0}^3.
    matrix = s.Matrix([[a*d, b*d, -a*c, -b*c] for (a,b),(c,d)
                       in zip(lines, lines[:3]+[(1, w)])])
    assert matrix[:3, :].rank() == 3
    assert s.cancel(matrix.det()/(z-w)) in (1, -1)
    assert matrix.subs(w,z)*s.Matrix([1,0,0,1]) == s.zeros(4,1)


def check_primitive():
    rho, delta = s.symbols("rho delta", positive=True)
    chi = s.Function("chi")(rho)
    # Coefficient of d arg z in -d(Psi) o J on the balanced lift.
    w2 = rho**2+delta*rho*s.diff(rho*chi, rho)
    coeff = (2*rho**2 - 2*w2 + 2*delta*rho
             - 2*delta*rho*s.diff(rho*(1-chi), rho))
    assert s.expand(coeff) == 0


if __name__ == "__main__":
    for degree in range(3, 11):
        check_charts(degree)
    check_primitive()
    check_front()
    check_cross_ratios()
    print("OK: charts L=3..10, cubic change and involution, radial primitive, front, two characters, Hom matrix")
