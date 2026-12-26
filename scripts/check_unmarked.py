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
    assert s.expand(matrix.det()) == w-z
    assert matrix.subs(w,z)*s.Matrix([1,0,0,1]) == s.zeros(4,1)


def check_darboux():
    # Real coordinates of r, lambda and w.  For a positive real multiplier
    # sqrt(g), Im(conj(sqrt(g)*z) d(sqrt(g)*z)) = g Im(conj(z) dz).
    X = s.symbols("r0 r1 l0 l1 w0 w1", real=True)
    a, b, c, d, e, h = X
    delta = s.Symbol("delta", positive=True)
    r2, l2 = a*a+b*b, c*c+d*d
    triple = (a+s.I*b)*(c+s.I*d)*(e+s.I*h)
    psi = r2*l2 + e*e+h*h + delta*(r2+l2) - 2*s.re(triple)
    pullback = (-2*b*(delta+l2), 2*a*(delta+l2),
                -2*d*(delta+r2), 2*c*(delta+r2), -2*h, 2*e)
    for i, coord in enumerate(X):
        lam = (-1 if i % 2 == 0 else 1) * s.diff(psi, X[i ^ 1])
        assert s.expand(pullback[i] - lam - 2*s.diff(s.im(triple), coord)) == 0
    # Translation of the root coordinate on the affine quadric.
    A, B, Z, k, P = s.symbols("A B Z k P")
    AA, ZZ = A-k*(2*Z+1)+k*k*B, Z-k*B
    assert s.expand(ZZ*(ZZ+1)-AA*B - (Z*(Z+1)-A*B)) == 0
    assert s.expand(AA.subs({A:v*(1+v*P), B:P, Z:v*P}) - (v-k)*(1+(v-k)*P)) == 0


def check_real_sphere():
    """Isolate all intersections in three examples of Lemma 5.2 over QQ."""
    v, x, y = s.symbols("v x y", real=True)
    R = 20
    # The coordinates (x,y-x) preserve orientation and separate the roots by y.
    z = x + s.I*(y-x)
    for p in ((v-1)**3, v**3+v+1, (v-1)**2*(v+2)**2):
        F = (R**2+x**2+(y-x)**2)*p.subs(v,z)+s.conjugate(z)
        A, B = map(s.expand, F.as_real_imag())
        G = s.groebner([A,B], x,y, order="grevlex", domain=s.QQ).fglm(order="lex")
        # Triangular basis x-X(y), P(y).  Every real root gives exactly one point.
        assert [g.LM().exponents[0] for g in G.polys] == [1,0]
        P = s.Poly(G[1], y, domain=s.QQ)
        J = A.diff(x)*B.diff(y)-A.diff(y)*B.diff(x)
        D = s.Poly(G.reduce(J)[1], y, domain=s.QQ)
        intervals = P.intervals(eps=s.Rational(1,10**60))
        assert len(intervals) == s.degree(p,v)
        for (a,b),m in intervals:
            assert m == 1
            # Horner evaluation by rational interval arithmetic.
            lo = hi = 0
            for c in D.all_coeffs():
                ends = (a*lo,a*hi,b*lo,b*hi)
                lo,hi = min(ends)+c, max(ends)+c
            assert lo > 0


def check_primitive():
    rho, delta = s.symbols("rho delta", positive=True)
    chi = s.Function("chi")(rho)
    # Coefficient of d arg z in -d(Psi) o J on the balanced lift.
    w2 = rho**2+delta*rho*s.diff(rho*chi, rho)
    coeff = (2*rho**2 - 2*w2 + 2*delta*rho
             - 2*delta*rho*s.diff(rho*(1-chi), rho))
    assert s.expand(coeff) == 0


def check_quadric_derivations():
    """Corollary 5.6. Both triangular derivations preserve the denominator."""
    X, Y, Z = s.symbols("X Y Z")
    quadric = Z*(Z+1) - X*Y
    for a0, b0 in ((X, Y), (Y, X)):
        def derive(g):
            return a0*g.diff(Z) + (2*Z+1)*g.diff(b0)
        assert derive(quadric) == 0 and derive(derive(derive(b0))) == 0


def check_cusp():
    """Proposition 6.1. The shear is strict at every time of the isotopy."""
    P, U, h, t, v = s.symbols("P U h t v")
    height = h-8*t*P**3/27
    base = U+4*t*P**2/9
    for q in (P, U, h):
        assert s.expand(height.diff(q)+P*base.diff(q)-(h.diff(q)+P*U.diff(q))) == 0
    tip = {P: -3*v/2, U: 0, t: 1}
    assert height.subs(tip) == h+v**3 and base.subs(tip) == v**2


def check_contact_tube():
    """Lemma 8.2. Check the sign and the conformal term with height-dependent b."""
    # The coordinate pairs not involved in the momentum shift are spectators.
    x, p, h, v, a, w, c = s.symbols("x p h v a w c")
    coords = (x, p, h, v, a, w, c)
    gamma = s.Matrix([p, 0, 1, a, 0, c, 0])
    J = gamma.jacobian(coords)
    b = s.Function("b")(x, p, h)
    F = -w*b
    dF = s.Matrix([F.diff(q) for q in coords])
    field = s.Matrix(s.symbols("X0:7"))
    # (J-J.T) X lists d(gamma)(X,partial_q).  Determine X from its definition.
    equations = list((J-J.T)*field-F.diff(h)*gamma+dF) + [gamma.dot(field)-F]
    X, = s.linsolve(equations, tuple(field))
    assert s.Matrix(X).subs({v: 0, w: 0}) == s.Matrix([0, 0, 0, 0, 0, 0, b])
    assert F.diff(h).subs(w, 0) == 0
    assert (J*s.Matrix(X)+s.Matrix(X).jacobian(coords).T*gamma
            - F.diff(h)*gamma).applyfunc(s.expand) == s.zeros(7, 1)


def check_positive_front():
    """Research notes. Compare velocities and front tangents at two unit covectors."""
    p, q = s.symbols("p q", real=True)
    radius = s.sqrt(p**2 + q**2)
    H = radius/2 + p**2/radius
    gradient = s.Matrix([H.diff(p), H.diff(q)])
    tangent = s.Matrix([-q, p])
    velocity = s.hessian(H, (p, q))*tangent
    for sign in (-1, 1):
        point = {p: 1/s.sqrt(2), q: sign/s.sqrt(2)}
        assert gradient.subs(point) == s.Matrix([s.sqrt(2), 0])
        assert velocity.subs(point) == tangent.subs(point)


if __name__ == "__main__":
    for degree in range(3, 11):
        check_charts(degree)
    check_darboux()
    check_real_sphere()
    check_primitive()
    check_front()
    check_cross_ratios()
    check_quadric_derivations()
    check_cusp()
    check_contact_tube()
    check_positive_front()
    print("OK: charts L=3..10, cubic change and involution, Darboux pullback, translation, "
          "positive real intersections R=20 (3, 3, 4), radial primitive, front, two characters, "
          "Hom matrix, quadric derivations, cusp, contact tube, positive front crossing")
