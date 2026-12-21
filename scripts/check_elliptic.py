"""Exact, finite checks for the elliptic case, sections 11–14 (v0.3)."""
from itertools import product

import sympy as sp


def check_ends():
    possibilities = {(d, m) for d, m in product(range(1, 10), repeat=2)
                     if m*d <= 9 and 12-d == m*(12-m*d)}
    assert {(d, m) for d, m in possibilities if m > 1} == {(4, 2), (3, 3)}
    assert {(d, m) for d, m in possibilities if m*d == 8 and d != 8} == {(4, 2)}
    # Refine by inserting sums of neighbouring multiplicities at corners.
    chains = {(0, 1), (0, 1, 2)}
    for _ in range(6):
        chains |= {m[:j]+(m[j-1]+m[j],)+m[j:] for m in chains for j in range(1, len(m))}
    for m in chains:
        a = [None]*len(m)
        a[-1] = m[-1]-1
        for j in range(len(m)-1, 0, -1):
            a[j-1], remainder = divmod(1+m[j-1]*a[j], m[j])
            assert not remainder
        assert a[0] == 1 and min(a) >= 0
        for j in range(1, len(m)-1):
            assert m[j]*(a[j-1]+a[j+1]) == a[j]*(m[j-1]+m[j+1])
    return len(chains)


def check_pencils():
    T, t = sp.symbols("T t")
    A = (1, 2, 4, 7)
    def determinant(mu, c):
        return sp.Matrix.diag(*(a-T for a in A)).row_join(sp.Matrix(mu)/2).col_join(
            sp.Matrix([[*(sp.Rational(x, 2) for x in mu), c+T]])).det(method="berkowitz")
    D = sp.prod(a-T for a in A)
    for mu in [(0, 0, 0, 0), (1, 3, -2, 4), (1, 0, 0, 0)]:
        expr = T*D - sum(sp.Rational(b*b, 4)*sp.cancel(D/(a-T)) for a, b in zip(A, mu))
        assert sp.expand(determinant(mu, 0)-expr) == 0
        assert (sp.discriminant(expr, T) == 0) == (mu == (1, 0, 0, 0))
        for k in range(4):
            pencil = sp.expand(expr - D*t**(2*k+1))
            delta = sp.Poly(sp.discriminant(pencil, T), t)
            assert delta.degree() == 8*(2*k+1)
            assert delta.LC() == sp.discriminant(D, T)
    assert sp.expand(sp.discriminant((T-t)*D, T)
                     - sp.discriminant(D, T)*D.subs(T, t)**2) == 0


if __name__ == "__main__":
    count = check_ends()
    check_pencils()
    print(f"{count} chains, 3 pencil determinants, 12 degrees and leading coefficients: OK")
