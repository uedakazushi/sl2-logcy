"""Exact finite checks for the reduction to three cases above zero in §43.

The proofs do not assume these bounds. The tests distinguish the numerical
reductions from the geometric input (in particular, Proposition 43.10).
"""
from itertools import product
from math import gcd


def without_integer_gap(M, N, R, S):
    """Necessary inequalities before (43.1) when neither column straddles an integer."""
    if M*N <= 4 or 2*R > M*S or 2*S > N*R:
        return False
    k, K = R//M, (R+M-1)//M
    h, H = S//N, (S+N-1)//N
    return H*S + K*R > R*S and h*(N*R-S) < R*K and k*(M*S-R) < S*H


def check_degree_five():
    # (7,5) = j v + v', |det(v, v')| = 1, and both slopes in [1,2].
    choices = set()
    for e in range(1, 5):
        for a in range(e, 2*e+1):
            if abs(5*a-7*e) != 1:
                continue
            for j in range(1, 5):
                b, d = 7-j*a, 5-j*e
                if 0 < d <= b <= 2*d:
                    assert 2*a <= 3*e and 2*b <= 3*d
                    choices.add((j, (a, e), (b, d)))
    assert len(choices) == 3
    print("Degree five, two directions:", sorted(choices))


def one_pole_vectors(limit):
    """A single vector or j copies of (a,e) and one (b,d) with |ad-be| = 1."""
    for n in range(1, limit+1):
        for a in range(n+1):
            if gcd(a, n) == 1:
                yield [(a, n)]
    for e in range(1, limit):
        for a in range(e+1):
            if gcd(a, e) != 1:
                continue
            for j in range(1, (limit-1)//e+1):
                for d in range(1, limit+1-j*e):
                    for sign in (-1, 1):
                        b, remainder = divmod(a*d+sign, e)
                        if not remainder and 0 <= b <= d:
                            yield [(a, e)]*j + [(b, d)]


def check_multiplicities():
    count = 0
    for points in one_pole_vectors(100):
        S = sum(a for a, e in points)
        N = sum(e for a, e in points)
        if N > S+1 and S >= 3:
            assert sum(e for a, e in points if a == e) <= S-2
            assert sum(e for a, e in points if a > 0) >= S+2
            count += 1
    assert count == 21958
    print("Multiplicity tests for N>S+1:", count)


def check_integer_gap():
    kept = set()
    for ell in range(1, 51):
        R = 2*ell
        for N in range(3, 51):
            for S in range(R+1, N*ell+1):
                H = (S+N-1)//N
                if H*S + (ell+1)*R <= R*S or H*S <= (ell-1)*(2*S-R):
                    continue
                assert S == R+1 and H == ell and (N-2)*(ell-1) < 3
                # Local smoothness (Proposition 43.10) forces N=4 for (R,S)=(2,3).
                if ell == 1 and N != 4:
                    continue
                kept.add((2, N, R, S))
    assert kept == {(2, 4, 2, 3), (2, 4, 4, 5), (2, 3, 4, 5), (2, 3, 6, 7)}
    print("Before the subset test:", sorted(kept))
    # For (2,4,4,5), the two sums 1 and 3 come from incomparable subsets.
    weights = (1, 1, 1, 2)
    I, J = {0}, {1, 3}
    assert [sum(weights[i] for i in subset) for subset in (I, J)] == [1, 3]
    assert not (I <= J or J <= I)


if __name__ == "__main__":
    sizes, sums = range(1, 16), range(2, 101)
    candidates = {x for x in product(sizes, sizes, sums, sums) if without_integer_gap(*x)}
    assert candidates == {(2, 3, 3, 4), (3, 2, 4, 3), (5, 1, 7, 3), (1, 5, 3, 7)}
    print("Before the degree-five test:", sorted(candidates))
    check_degree_five()
    check_multiplicities()
    check_integer_gap()
