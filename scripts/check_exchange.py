"""Coordinate identities and finite tests of the valuation arguments in §§39–40."""
from itertools import product

from sympy import cancel, symbols


def check(m, period):
    x, u, a, b, c = symbols("x u a b c")
    coefficients = [1, a, b, c][:m+1]
    current_x, current_u = x, u
    for _ in range(period):
        current_x = cancel(sum(v * current_u**j for j, v in enumerate(coefficients))
                           / current_x)
        current_u = cancel((1 + current_x) / current_u)
        coefficients = [cancel(v / coefficients[-1]) for v in reversed(coefficients)]
    scale = a**2 if m == 1 else 1
    if cancel(current_x - x) != 0 or cancel(current_u - scale*u) != 0:
        raise AssertionError((m, current_x, current_u))
    print(f"m={m} pairs={period} x'=x u'=({scale})*u")


def exchange(row, other):
    shift = sum(max(v, 0) for v in other)
    return tuple(shift - v for v in row)


def check_two_values():
    """The same alternating exchanges must match both marked fibers."""
    steps = 0
    for m in range(2, 22):
        for e in range(1, m + 1):
            # Multiply all valuations by the ramification index e.
            for start in (0, 1):
                c = [(e,), (1,)*e + (0,)*(m-e)]
                d = [(e,), (0,)*m]
                for k in range(100):
                    if d == [(-e,), (0,)*m]:
                        assert c[0] == (0,), (m, e, start, k)
                    j = (k + start) % 2
                    for pair in (c, d):
                        pair[j] = exchange(pair[j], pair[1-j])
                    steps += 1
    print(f"Two marked fibers: {steps} simultaneous states checked")


def check_right_end():
    """Section 40. At the right end the first exchange replaces z_(g-1)."""
    # A horizontal valuation sees the degree term at a pole and the
    # constant term at a nonnegative order, independently of the base.
    for n in (2, 4):
        m = 4 // n
        for p in range(m, 30):
            for g in range(2, 20, 2):
                x, u = (g, -p), (g-1, 1-n*p)
                for step in range(1, 5):
                    if step % 2:
                        u = (g+step, n*min(x[1], 0) - u[1])
                    else:
                        x = (g+step, m*min(u[1], 0) - x[1])
                    if step == 3:
                        assert (x, u) == ((g+2, p-m), (g+3, 1))
                assert (x, u) == ((g+4, m-p), (g+3, 1))
    print("Right end for mn=4: fourth axis and horizontal orders checked")


def check_cutoff():
    """Check both orders for mn >= 4, m+n <= 6, entries in [-2, 2]."""
    cases = periodic = 0
    for m in range(1, 6):
        for n in range(1, 7-m):
            if m*n < 4:
                continue
            for vector in product(range(-2, 3), repeat=m+n):
                initial = vector[:m], vector[m:]
                a, b = initial
                rising = False
                for k in range(12):
                    # Compare Z_i and Z_(i+1) using the signed squares.
                    x, y = sum(a), sum(b)
                    up = len(b)*x*abs(x) < len(a)*y*abs(y)
                    assert not rising or up, (initial, k)
                    rising = up
                    a, b = b, exchange(a, b)
                    if k == 3:
                        returns = (a, b) == initial
                assert returns != rising, initial
                periodic += returns
                cases += 1
    print(f"Valuation pairs: {cases} checked, {periodic} return after four exchanges")


if __name__ == "__main__":
    for degree, count in [(1, 5), (2, 6), (3, 4)]:
        check(degree, count)
    check_two_values()
    check_right_end()
    check_cutoff()
