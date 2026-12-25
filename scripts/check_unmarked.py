"""Symbolic checks for unmarked-model, cubic-open and quadric-cones (SymPy)."""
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


def check_cross_ratios():
    z = s.symbols("z")
    lines = [(1, 0), (0, 1), (1, 1), (1, z)]

    def det(i, j):
        a, b = lines[i]
        c, d = lines[j]
        return a*d-b*c

    def period(i, j, k, l):
        return s.cancel(det(i, j)*det(k, l)/(det(k, j)*det(i, l)))

    X, Y = period(2, 0, 1, 3), period(3, 0, 2, 1)
    assert s.cancel(X-1/(1-z)) == 0 and Y == z
    assert s.cancel(X-X*Y-1) == 0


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
    check_cross_ratios()
    print("OK: charts L=3..10, cubic change and involution, radial primitive, cross ratios")
