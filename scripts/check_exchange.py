"""Verify coordinate identities for the two-row exchanges with mn < 4."""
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


if __name__ == "__main__":
    for degree, count in [(1, 5), (2, 6), (3, 4)]:
        check(degree, count)
