"""Symbolic checks in the proof for affine two-row ends (section 48)."""
from sympy import expand, symbols, resultant
from itertools import combinations

M, N, p, q, a, b = symbols("M N p q a b")
L = lambda x, y: N*x*x - M*N*x*y + M*y*y
D = M*N*q*a - M*q*b - N*p*a
det = p*b - q*a
assert expand(L(p,q)*L(a,b) - (D**2 + M*N*D*det + M*N*det**2)) == 0
assert expand(L(a, N*a-b) - L(a,b)) == 0
assert expand(L(M*b-a, b) - L(a,b)) == 0
print("Polar identity and invariance under the two exchanges: OK")

z, y, A, B, C, T = symbols("z y A B C T")
assert expand(resultant(T-B-A*(2*z-1)*C, z*(z-1)-y, z)
              - ((T-B)**2 - A**2*(1+4*y)*C**2)) == 0
print("Quadratic relation for three poles: OK")

def partitions(n, minimum=1):
    if n == 0:
        yield ()
        return
    for j in range(minimum, n+1):
        yield from ((j,)+part for part in partitions(n-j, j))

for r in range(1, 26):
    for part in partitions(r):
        if len(part) < 2:
            continue
        edges = sum(i*j for i, j in combinations(part, 2))
        if edges <= r:
            assert (part == (1, r-1) or part in [(2,2), (1,1,1)])
        if edges <= r-1:
            assert part == (1, r-1)
print("Multiplicity constraints for 1..25 points: OK")
