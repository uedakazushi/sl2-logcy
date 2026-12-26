"""Exact, finite checks for the elliptic case, sections 11–14."""
from itertools import product

import sympy as sp


def check_ends():
    possibilities = {(d, m) for d, m in product(range(1, 10), repeat=2)
                     if m*d <= 9 and 12-d == m*(12-m*d)}
    assert {(d, m) for d, m in possibilities if m > 1} == {(4, 2), (3, 3)}
    assert {(d, m) for d, m in possibilities if m*d == 8 and d != 8} == {(4, 2)}
    # If both terminal surfaces remained, the coefficient of uv would give 17.
    assert all(d*(m+n) != 17 for d in range(1, 10)
               for m, n in product(range(1, 4), repeat=2))
    return len(possibilities)


def check_chain():
    """Compare intersection on a ruled component with the minors in §§11, 13."""
    left, m, right, d = sp.symbols("m_prev m m_next d", positive=True)
    a, b, c, shift = sp.symbols("a_prev a a_next shift")
    # (C_prev, C_next) are disjoint sections with squares md and -md.
    # V_j restricted to itself is determined by the full fiber.
    self_restriction = -sp.Matrix([left, right]) / m

    def restrict(x, y, z):
        return sp.Matrix([x, z]) + y*self_restriction

    A = restrict(a, b, c)
    delta, successor = m*a - left*b, right*b - m*c
    assert sp.expand(m*d*A[0] - d*delta) == 0
    assert sp.expand(m*sum(A) - (delta - successor)) == 0
    shifted = restrict(a + shift*left, b + shift*m, c + shift*right)
    assert (shifted - A).applyfunc(sp.expand) == sp.zeros(2, 1)
    # The backwards recursion in (13.1) forces degree zero on a ruling.
    assert sp.cancel(sum(A).subs(a, (left + right)*b/m - c)) == 0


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


def check_nodal_pencil():
    # A ramified branch and a constant section meet in a node above t=2.
    T, t = sp.symbols("T t")
    M = sp.diag(-T, 1-T, 2-T, 3-T, T-t)
    M[0, 4] = M[4, 0] = 1
    pencil = M.det()
    assert sp.expand(pencil + (T**2-t*T+1)*(1-T)*(2-T)*(3-T)) == 0
    assert M.subs({T: 1, t: 2}).rank() == 3
    fibre = sp.Poly(pencil.subs(t, 2), T)
    assert sp.roots(fibre) == {1: 3, 2: 1, 3: 1}
    disc = sp.discriminant(pencil, T)
    assert sp.degree(disc, t) == 8
    assert sp.limit(disc/(t-2)**3, t, 2) not in (0, sp.oo, -sp.oo)
    # The ordinary node adds two to the order, ramification adds one.
    assert 2*1 + (2-1) == 5 - len(sp.roots(fibre)) + 1


if __name__ == "__main__":
    check_nodal_pencil()
    count = check_ends()
    check_chain()
    check_pencils()
    print(f"{count} degree/multiplicity pairs, chain identities, 3 pencil determinants, 12 degrees and leading coefficients, nodal pencil: OK")
