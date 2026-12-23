"""Symbolic checks in the proof for affine two-row ends (section 48)."""
from sympy import cancel, expand, symbols, resultant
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

# Sections 48.24-25. Follow the actual order sums, with alternating exchanges.
for m, n in ((1, 2), (2, 1), (1, 3), (3, 1)):
    r, s = 1, 0
    period = 2*(m*n+1)
    singles = []
    for j in range(period):
        if s == 0 and abs(r) == 1:
            singles.append(j)
        if j % 2:
            s = n*max(r, 0)-s
        else:
            r = m*max(s, 0)-r
    assert (r, s) == (1, 0) and singles == list(range(4))
    for offset in range(1, period, 2):
        assert set(singles).intersection((j+offset) % period for j in singles)

for m, n in ((4, 1), (2, 2)):
    heights = [2//n, 1]  # absolute horizontal weights, starting at index -1
    shifts = [1, n]
    for i in range(40):
        mult = m if i % 2 == 0 else n
        heights.append(mult*heights[-1]-heights[-2])
        shifts.append(mult*shifts[-1]-shifts[-2])
        assert shifts[-1]*2 == n*(i+3)*heights[-1]
        assert heights[-1] == heights[-3]
for m in range(4, 41):
    for r, s in ((m-1, 1), (m*(m-2), m-1)):
        for j in range(40):
            assert r >= 2*s+1 and s >= 1
            r, s = m*(r-s)-r, r-s
print("Single ends, isotropic shifts and outward exchanges: OK")

x, w, c1, c2, c3 = symbols("x w c1 c2 c3")
X = (1+c1*w+c2*w**2+c3*w**3)/x
U, V = (x-1)/w, (X-1)/w
aux = (U+V-c1)/w
assert cancel(U*V+aux-c2-c3*w) == 0
assert cancel(x*(U*aux-c3)-(U**3-c1*U**2+c2*U-c3)) == 0
print("Cubic exchange identities: OK")
