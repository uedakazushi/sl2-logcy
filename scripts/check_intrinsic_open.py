"""Symbolic checks for §44.  Run with Python 3 and SymPy, without -O."""
from itertools import permutations, product
from fractions import Fraction
import sympy as sp

x, t, u, v = sp.symbols("x t u v")
# D4: the four roots with support {i,j} give a squared difference.
pair = sp.prod(1 - u**i * v**j for i, j in product((-1, 1), repeat=2))
assert sp.cancel(pair - (u + 1/u - v - 1/v)**2) == 0

# For the triangle, old entries of the inverse persist under node blowups.
# Check all choices up to four blowups, including repeated subdivisions.
def check_boundary(matrix, n):
    inv = matrix.inv()
    size = matrix.rows
    for i in range(size):
        j = (i + 1) % size
        assert inv[i, i] == 0 and inv[i, j] == sp.Rational(1, 2)
        if n:
            child = sp.diag(matrix, -1)
            child[i, i] -= 1
            child[j, j] -= 1
            child[i, j] = child[j, i] = 0
            for k in (i, j):
                child[k, size] = child[size, k] = 1
            order = list(range(size))
            order.insert(i + 1, size)
            check_boundary(child.extract(order, order), n - 1)
    assert all(a >= 0 for a in inv)

check_boundary(sp.ones(3) - 2 * sp.eye(3), 4)

# Integer monodromy estimate: each positive cycle contributes one fixed vector.
seen = set()
for perm in permutations(range(4)):
    for signs in product((-1, 1), repeat=4):
        if sp.prod(signs) != 1:
            continue
        M = sp.zeros(4)
        for i, j in enumerate(perm):
            M[j, i] = signs[i]
        cycles = []
        todo = set(range(4))
        while todo:
            i = min(todo)
            length, sign = 0, 1
            while i in todo:
                todo.remove(i)
                length += 1
                sign *= signs[i]
                i = perm[i]
            cycles.append(sign * length)
        r = 4 - (M - sp.eye(4)).rank()
        assert r == sum(c > 0 for c in cycles)
        if r == 3:
            assert sorted(cycles) == [1, 1, 2]
        seen.add((perm, signs))
assert len(seen) == 192
assert [sum(Fraction(3-i, m) for i in range(m)) for m in range(1, 5)] == [
    3, Fraction(5, 2), 2, Fraction(3, 2)]

def disc(a, b, c, d):
    F = (x**2 - 4)*(x**2 - a*x - d) + b**2 + c**2 - x*b*c
    return sp.discriminant(F, x)

# Same smooth fibre at zero. The first pencil is SL2 with m=3.
D6 = disc(1, 3, 5+t, 7-3*t)
D5 = disc(1, 3, 5, 7+t)
assert D6.subs(t, 0) == D5.subs(t, 0) != 0
assert (sp.degree(D6, t), sp.degree(D5, t)) == (6, 5)
assert sp.expand(disc(0, 0, 0, 1+t) - 64*(t-3)**4*(t+1)) == 0

# Diagonal pair with four distinct eigenvalues and constant term 5+t.
# The infinity section and the fibre at zero are smooth.
quintic = sp.prod(x-a for a in range(1, 5)) * (x-5-t)
D8 = sp.discriminant(quintic, x)
assert sp.degree(D8, t) == 8 and D8.subs(t, 0) != 0
print("OK: period identity, boundary (depth 4), 192 signed permutations, degrees 5/6/8")
