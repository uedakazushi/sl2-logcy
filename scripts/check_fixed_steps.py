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


def plane_chain():
    # The table gives the character of each coordinate and the exponent
    # vectors of f, Y and Z.  Check both invariance and the full index.
    for index, weights, rows in (
        [(6, (1, 2, 3), [(0, 3, 0), (0, 0, 2), (1, 1, 1)])]
        + [(2*m, (1, 1, -2), [(0, 0, m), (0, 2, 1), (1, 1, 1)]) for m in range(3, 30)]
        + [(m, (1, -1, 0), [(0, m, m), (0, 0, 1), (1, 1, 1)]) for m in range(3, 30)]
    ):
        assert all(sum(a*b for a, b in zip(weights, v)) % index == 0 for v in rows)
        (_, a, b), (_, c, d), _ = rows
        assert abs(a*d-b*c) == index
    count = 0
    # Compute z_i upwards by differentiating each new polynomial.
    for m in range(5):
        for h in product(range(2, 6), repeat=m):
            for jumps in product((1, 2, 4), repeat=m):
                S, derivative, n, delta = 9, 0, 1, sum(jumps)-9
                budget = F(0)
                for ratio, drop in zip(h, jumps):
                    z = derivative+delta
                    budget += (S+delta)*F(ratio-1, n*ratio)
                    derivative += (ratio-1)*z
                    delta -= drop
                    n *= ratio
                assert S+delta == 0
                assert budget == S+F(derivative+delta, n)
                assert m-1 < budget
                count += 1
    print("plane: 55 covers and", count, "chains")


def new_endpoints():
    # Last inequalities in the two diagonal cases and the first jump.
    assert F(3, 13)*F(15, 8)*F(9, 4) < 1
    assert F(2, 13)*F(9, 5)*F(13, 4) < 1
    for delta in (F(2, 3), F(1)):
        for w in (1+delta, 4-2*delta):
            gap = F(8, 3)-w
            assert 3*(2+gap)*(1+delta) > (2+delta)*(F(4, 3)*w/(2-delta)+3*gap)
    for u, p, y, bound in [(4, 2, F(4, 7), F(1, 49)), (5, 1, F(5, 7), F(4, 49))]:
        assert (u-1-y)*(u-1-(1+y)/p)-(u+y+(1+y)/p) == bound
    print("diagonal bounds and first jump endpoints")


def norms_and_groups():
    count = 0
    for i, j in product(range(101, 201), range(101, 200)):
        e, epsilon = F(i, 100), F(j, 100)
        d = (2*epsilon if epsilon <= e else 2*e if 2*e >= 3 or epsilon == 2*e-1
             else e+epsilon)
        assert epsilon*(10+3*e-e**2)*(d+1-e) >= 2*(epsilon+2-e)*d*(epsilon+2)
        assert 2*(12-3*e) >= 10+3*e-e**2
        count += 1
    print("quadratic norm:", count, "rational pairs")
    # Monomial Phi, Psi on a diagonal cyclic cover, including negative degrees.
    from math import gcd
    count = 0
    for g, w, k, e, j in product(range(1, 10), range(1, 10), range(1, 6),
                                  range(-6, 7), range(6)):
        # t_* = t^g, R_* = t^w X^k, Q_* = t^e X^j.
        # Compute the order in the lattice quotient directly.
        order = next(b for b in range(1, g*k+1)
                     if (b*j) % k == 0 and (b*e - b*j//k*w) % g == 0)
        a = gcd(g, w)
        b = a//gcd(a, e)
        v = next(v for v in range(g//a) if (b*e-v*w) % g == 0)
        deg_phi, power_psi = k*g//a, b*j-k*v
        assert order == b*(deg_phi//gcd(deg_phi, power_psi))
        count += 1
    print("monomial field indices:", count, "lattice quotients")


if __name__ == "__main__":
    diagonal()
    third()
    mixed()
    plane_chain()
    new_endpoints()
    norms_and_groups()
