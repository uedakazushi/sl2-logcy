"""Symbolic checks in the proof for affine two-row ends (sections 40 and C7)."""
from sympy import cancel, expand, symbols, resultant
from itertools import combinations

M, N, p, q, a, b = symbols("M N p q a b")
L = lambda x, y: N*x*x - M*N*x*y + M*y*y
D = M*N*q*a - M*q*b - N*p*a
det = p*b - q*a
assert expand(L(p,q)*L(a,b) - (D**2 + M*N*D*det + M*N*det**2)) == 0
twice_B = M*N*(p*b+q*a)-2*(N*p*a+M*q*b)
assert expand(twice_B-2*D-M*N*det) == 0
assert cancel(twice_B/(p*a)-M*(q/p-b/a)**2+L(1,q/p)+L(1,b/a)) == 0
assert expand(4*L(p,q)*L(a,b)-twice_B**2-M*N*(4-M*N)*det**2) == 0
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

# Follow the actual order sums, with alternating exchanges.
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

# On the divisor at infinity put W=1 and diagonalize the gluing itself.
# X'/W starts at lam**3/D**3 and gains lam**2/(C*D) at every gluing.
lam = symbols("lam")
H = lam+C*D/lam
x0 = lam/D
u0 = (H*x0-C)/D
X0 = (H*u0-C*x0)/D
x1 = H*u0/C-x0
u1 = H*x1/D-u0
assert cancel(u0-lam**2/D**2) == cancel(X0-lam**3/D**3) == 0
assert cancel(C*u0/X0-C*D/lam) == 0
assert cancel(x1/x0-lam**2/(C*D)) == cancel(u1/u0-lam**2/(C*D)) == 0
print("Degree 2k+3 of the conormal bundle: initial ratio and multiplier OK")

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

# Section C7. A direction after the third pole, then reflection to the axis.
for K in range(2, 17, 2):
    for k in range(1, 14, 2):
        if K+k == 3:
            continue
        slope = Fraction(1)
        for _ in range(6 if K >= 4 else 1):
            E, G = slope.numerator, slope.denominator
            m, n = K*G, k*G
            ray = Fraction(0)
            for length in range(9):
                cur = ray
                for _ in range(length):
                    assert m*cur > 1
                    cur = n-cur/(m*cur-1)
                assert cur == 0
                for angle in (ray, n-ray):
                    value = (E+angle)/G
                    D = K+k
                    assert (value**2-D*value+D < 0 or value in (1, D-1)
                            or (k == 1 and value == Fraction(K,K-1)))
                ray = (n-ray)/(m*(n-ray)-1)
            if K >= 4:
                slope = (K-slope)/(K-slope-1)
print("Directions after the third pole and horizontal inequalities: OK")

# Test the integer bounds for a minimum among long-row coordinates.
for a in range(2, 24):
    for r in range(1, 60):
        for ell in range(1, r//2+1):
            lower = (a*r-1+ell-1)//ell
            upper = (a*r+1)//ell
            for A0 in range(lower, upper+1):
                for B0 in range(max(A0, 4*a-A0), upper+1):
                    ellprime = (a*r+1)//A0
                    if ell+ellprime < r:
                        continue
                    assert r == 2*ell and ellprime == ell
                    assert A0 >= 2*a or (r == 2 and A0 == 2*a-1)
                    if A0+B0 >= 5*a:
                        assert a == 2 and ell == 1 and A0 == B0 == 5
for i in range(1, 40):
    for j in range(i):
        e = 2*i-1 + 2*j
        assert 2*e % 4 == 2
print("Minimum long-row degrees and width bounds: OK")

# The affine surface yz=1-v^2 and the graph of the involution.
U, V, v = symbols("U V v")
v1, y1, z1 = (U-V)/(U+V), 2*U*V/(U+V), 2/(U+V)
assert cancel(y1*z1+v1**2-1) == 0
assert cancel(y1/(1-v1)-U) == cancel(y1/(1+v1)-V) == 0
print("Quadric projection identities: OK")

# Cubic standard degree in the quadratic gluing family.
# The two end corrections and the inequalities on the four cones.
for k in range(1, 21):
    n0 = 2*k+1
    def sigma(i):
        return n0 + 2*max(0, -2-i, i-2*k-1)
    def constant_degree(i):
        return sigma(i) + int(i in (-2, 2*k+1))
    for i in range(-50, 2*k+51):
        assert sigma(i-1)+sigma(i+1) == 2*constant_degree(i)
        assert constant_degree(i) == constant_degree(2*k-1-i)
    for i in range(-50, k):
        N, B = constant_degree(i+1), constant_degree(i)
        a, b = (3*sigma(i)-1)//2, (3*sigma(i+1)-1)//2
        slack = 3-Fraction(a,N)-Fraction(b,B)
        if i >= -3:
            assert slack >= Fraction(1,N) and 3*N-a-b == 1
            if i == -3:
                assert slack > Fraction(1,N)
        else:
            h = -4-i
            r = Fraction(a, N-h)
            s = (b-r*(h+1))/B
            assert (B, N) == (N+2, n0+2*h+2)
            assert slack == Fraction(N-5, N*(N+2))
            assert s >= 0 and 3-r-s > Fraction(1,N)
            assert 3-r-s == (N-5+r*(N-2*h))/(N*(N+2))
            assert (3*N-a-3*h, b-3*(h+1)) == ((3*n0+1)//2, (3*n0-1)//2)
        assert min(3-Fraction(2,N)-Fraction(b,B),
                   3-Fraction(a,N)-Fraction(2,B)) >= Fraction(1,2)
print("Cubic weights, symmetry and four cones: OK")

# k=1. Compute both ends from the recurrence, not from the coefficient table.
z, e, m, lam, P0, P1 = symbols("z e m lam P0 P1")
H = z+(1+e)/z
y = {-1: 1, 0: z}
for j in (1, 2, 3, 4, -2, -3):
    step = 1 if j > 0 else -1
    y[j] = expand(H*y[j-step]-y[j-2*step])
    assert expand(y[j]*y[j-2*step]-y[j-step]**2-e) == 0
def coeffs(j):
    expr = expand(y[j]/z**(j+1))
    assert expr.coeff(e, 0) == 1
    return expr.coeff(e, 1), expr.coeff(e, 2)
assert coeffs(-2) == (1,0) and coeffs(-3) == (2+z**2,1)
R3, S3 = coeffs(3)
R4, S4 = coeffs(4)
assert R3 == 3/z**2+2/z**4+1/z**6 and S3 == 3/z**4+2/z**6
assert R4 == 4/z**2+3/z**4+2/z**6+1/z**8 and S4 == 6/z**4+6/z**6+3/z**8
D = 5*m-1
P = [P0, P1, -D*lam*P1-D*(D+1)*lam**2*P0/2]
def corrections(L):
    q, t = [0]*3, [0]*3
    for j, pj in enumerate(P):
        u, v = m-L+j, L-j
        first = expand(u*R3+v*R4)
        second = expand(u*S3+v*S4+u*(u-1)*R3**2/2+v*(v-1)*R4**2/2+u*v*R3*R4)
        for i in range(j, 3):
            q[i] += first.coeff(z,j-i-2)*pj
            t[i] += second.coeff(z,j-i-4)*pj
    return q,t
def condition(c, d):
    return c[2]+d*lam*c[1]+d*(d+1)*lam**2*c[0]/2
q, t = corrections(1)
assert expand((q[1]+(5*m+1)*lam*q[0]).subs(P1, -(5*m+2)*lam*P0)
              -(2*m+1)*lam*P0) == 0
q, t = corrections(0)
assert expand(condition(q,D-1)-2*m*((1+D*lam**2)*P0+lam*P1)) == 0
assert cancel(condition(t,D-2).subs(P1,-(1/lam+D*lam)*P0)
              -m*(2*m-1)*lam**2*P0) == 0
print("Cubic k=1: exchange coefficients and two residual identities: OK")
