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

# Gluing of two quadratic rows. Work before imposing F=0.
C, D, H, x, u, p, q, a = symbols('C D H x u p q a')
def conic(x, u):
    return C*x**2+D*u**2-H*x*u+C*q*x+D*p*u+C*D

F = conic(x, u)
assert cancel(conic(H*u/C-x-q, u)-F) == 0
assert cancel(conic(x, H*x/D-u-p)-F) == 0
W = (H*x-D*(u+p))/C
X = (H*u-C*(x+q))/D
assert cancel(D*x**2+C*W**2-H*x*W+D*(q*x+p*W)+D**2-D*F/C) == 0
assert cancel(C*u**2+D*X**2-H*u*X+C*(p*u+q*X)+C**2-C*F/D) == 0

# Linear part at H=infinity. Two eigenvalues suffice for all powers.
H = 1/a+C*D*a
W, X = (H*x-D*u)/C, (H*u-C*x)/D
assert cancel(u-D*a*X-a**2*C**2*(W-D*a*x)) == 0
assert cancel(X-C*a*u-(x-C*a*W)/(a**2*D**2)) == 0
x1 = H*u/C-x
u1 = H*x1/D-u
assert cancel(u1-C*a*x1-(u-C*a*x)/(C*D*a**2)) == 0
assert cancel(x1-D*a*u1-(x-D*a*u)*C*D*a**2) == 0
print("Quadratic involutions, conic charts and eigenspaces: OK")

X, Y, Z, lam, mu, v, f = symbols("X Y Z lam mu v f")
def lift(X, Y, Z):
    return lam*X+2*mu*Z+mu+mu**2*Y/lam, Y/lam, Z+mu*Y/lam
X1, Y1, Z1 = lift(X, Y, Z)
assert cancel(Z1*(Z1+1)-X1*Y1-Z*(Z+1)+X*Y) == 0
w = lam*v+mu
assert all(cancel(a-b) == 0 for a,b in zip(lift(v*(1+v*f), f, v*f),
                                             (w*(1+w*f/lam), f/lam, w*f/lam)))
print("Affine map preserving the quadric and transporting its line: OK")

# Primitive directions and exchange formulas for the three-pole model.
from fractions import Fraction
for b in range(2, 18):
    K, D = 2*b, 2*b+1
    p = Fraction(1)
    for j in range(20):
        e, g = p.numerator, p.denominator
        assert p*p-K*p+K > 0 and 1 <= p < b
        for _ in range(j):
            e, g = K*(e-g)-e, e-g
        assert (e, g) == (1, 1)
        p = (K-p)/(K-p-1)
    r, s = D, K
    for _ in range(20):
        assert r > s >= K and r*r-D*r*s+D*s*s == D
        r, s = D*s-r, (D-1)*s-r
print("Three-pole primitive directions and recurrences: OK")
