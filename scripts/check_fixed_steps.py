"""Finite checks for the three fixed-point arguments (Python 3, exact arithmetic)."""
from fractions import Fraction as F
from itertools import product
from math import prod


def diagonal():
    # Width estimate in the quartic case after XQ - kappa TB.
    for delta in (F(0), F(1, 5)):
        assert F(9, 20) * (5 - 3 * delta) < 4 * (F(7, 12) - F(11, 30) * delta)
    for i, j in product(range(51), repeat=2):
        d = 4 * i + 5 * j
        assert 20 * (i + j + d // 5) <= 9 * d
    # In the inverse case both Laurent faces are needed.
    for i, j, k in product(range(18), range(18), range(18)):
        a, b = i + 4 * k, j - k
        assert min(a, a + 4 * b) >= 0
        assert (a - 4 * max(0, -b), max(b, 0), max(-b, 0)) == (
            i + 4 * min(j, k), j - min(j, k), k - min(j, k))
    print("diagonal: two endpoints, graph degrees, inverse Laurent faces")


def third():
    # The three affine bounds for n_0/I in the last three cases.
    for J, p, end in [(2, 1, F(3, 2)), (3, 2, F(5, 2)), (3, 3, F(19, 6))]:
        m = 3 * (2 * p + 1) - 2 * J
        for s in (F(p), end):
            bound = max(s / (6 * p), (p + s / (2 * p)) / (3 + m), F(p, m + 2))
            assert bound <= (1 + s) / (5 + m)
    # Verify interval and allocation after factoring X^h0 (1-X)^k.
    count = 0
    for U, p, J in product(range(2, 8), range(1, 5), range(1, 12)):
        for A, B, rem in product(range(15), range(10), range(p * U)):
            zs = [z for z in range(min(B, A // J) + 1)
                  if B - z <= A - J * z + rem + p * U * z]
            if not zs:
                continue
            z0 = zs[0]
            assert zs == list(range(z0, zs[-1] + 1))
            for k, z in enumerate(zs):
                slots = A - J * z + rem + p * U * z0 + min(p * U, J - 1) * k
                assert 0 <= B - z <= slots
                count += 1
    print("third: degree bounds at six endpoints and", count, "allocations")


def cost(b, radices):
    # n_{j-1}-weighted sum of digits in reverse order.
    out, n = 0, prod(radices)
    for k in reversed(radices):
        n //= k
        b, digit = divmod(b, k)
        out += digit * n
    return out


def mixed():
    count = 0
    for depth in (2, 3, 4):
        for radices in product((2, 3, 4), repeat=depth):
            prev = radices[:-1]
            k, n = radices[-1], prod(prev)
            for a, exp, p in product(range(6), range(90), range(5)):
                u, digit = divmod(exp, k)
                M = u + p
                current = a + exp // (n * k) >= cost(exp, radices) + n * k * p
                def previous(z):
                    return a + (M - z) // n >= cost(M - z, prev) + n * (digit + k * z)
                assert previous(p) == current
                if previous(p) and p:
                    assert previous(p - 1)
                count += 1
    # Normal monomials in c,d over the two invariant linear forms.
    degrees = [i + 2 * j for i in range(2) for j in range(100)]
    assert sorted(degrees) == list(range(200))
    print("mixed: triangular change for", count, "indices, orbit degrees")


if __name__ == "__main__":
    diagonal()
    third()
    mixed()
