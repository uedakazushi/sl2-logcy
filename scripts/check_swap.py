"""Finite checks of the exchange formula and the singular scheme."""
from fractions import Fraction
from itertools import product

from sympy import QQ, cancel, diff, groebner, symbols


def H(q, u, s):
    return (-1)**(q-1) * u**q - s * (1+u)


def K(a, x, s, k):
    return k * x**(a-1) * (x-1) + s


def exchange(a, q, k, point):
    x, u, s, w, v = point
    assert x*w == H(q, u, s) and u*v == K(a, x, s, k)
    S, U = k/s, w/s
    W = S*u
    X = H(a, U, S)/W
    V = K(q, X, S, k)/U
    assert X*W == H(a, U, S) and U*V == K(q, X, S, k)
    return X, U, S, W, V


def check():
    x, u, s, k, t = symbols("x u s k t")
    for n in range(2, 11):
        assert cancel(H(n, -1/x, k/s) + K(n, x, s, k)/(s*x**n)) == 0
        assert cancel(K(n, -1/u, k/s, k) -
                      k*(-1)**(n-1)*H(n, u, s)/(s*u**n)) == 0
    for a, q in product(range(2, 9), repeat=2):
        X, U, S, coeff = map(Fraction, (2, 3, 5, 7))
        p = X, U, S, H(q, U, S)/X, K(a, X, S, coeff)/U
        p1 = exchange(a, q, coeff, p)
        assert exchange(q, a, coeff, p1) == p
    for a, q in product(range(3, 9), repeat=2):
        m = a-1
        g = (-1)**(q-1)*u**q + k*x**m*(1-x) - x*u*t
        basis = groebner([g, diff(g, x), diff(g, u), diff(g, t)],
                         t, x, u, order="lex", domain=QQ.frac_field(k))
        expected = [x*u, x**m, u**q, t*x-(-1)**(q-1)*q*u**(q-1),
                    t*u-k*m*x**(m-1)]
        assert set(basis.exprs) == set(expected)
        def vanishes(poly):
            return basis.reduce(poly)[1] == 0
        assert vanishes(x*u) and vanishes(x**m) and vanishes(u**q)
        assert not vanishes(x**(m-1)) and not vanishes(u**(q-1))
    print("OK: 18 rational identities, 49 round trips, 36 Jacobian ideals")


if __name__ == "__main__":
    check()
