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

# Two genuinely different positions of the constant linear term.
y, z, w, A, B, C = sp.symbols("y z w A B C")
for theta in (y, z):
    g = x*y*z+y**2+z**2-theta+t*(x**2-y)
    branch = sp.discriminant(g.subs(y, x**2), z)
    # For theta=y choose a different constant d to separate the points.
    if theta == y:
        g -= t
        branch = sp.discriminant(g.subs(y, x**2-1), z)
    assert sp.degree(branch,x)==6 and sp.discriminant(branch,x)!=0
    crit = sp.groebner([g]+[g.diff(a) for a in (x,y,z)]+[t*w-1],w,y,z,x,t,order="grevlex")
    powers = [p.LM(order=crit.order).exponents for p in crit.polys]
    assert crit.is_zero_dimensional
    def dim(length):
        return sum(all(any(a<b for a,b in zip(m,p)) for p in powers)
                   for m in product(range(length),repeat=5) if sum(m)<length)
    assert dim(7)==dim(8)==6
    b,c=(1+t,0) if theta==y else (t,1)
    Q=(x**2-4)*(x**2-int(theta==y))+(b*b+c*c-x*b*c)/t
    D=sp.cancel(t**3*sp.discriminant(Q,x))
    assert D.subs(t,0)!=0 and sp.degree(D,t)==6
q=A*z+w**2*A**2+z**2-C*w*z
center=sp.solve([q.diff(A),q.diff(z)],(A,z),dict=True)[0]
assert sp.cancel(q.subs(center)-C**2*w**4/(1-4*w**2))==0
print("OK: both genus-two examples, critical lengths 6, widths 3+3, vertex resolution")

# The conductor over the affine line has two simple branch points.
X, Y, Z, lam, rr = sp.symbols("X Y Z lambda r")
f = X*Y*Z + Y**2 + Z**2
assert sp.cancel(f.subs({X:lam+1/lam,Y:-lam*Z}))==0
assert sp.discriminant(f.subs(Z,1),Y)==X**2-4
assert sp.expand(f.subs({Y:rr*Y,Z:rr*Z})-rr**2*f)==0
# p=u^2, d=u, a=b=c=0.  The two large roots have order -1/2.
# This is a local check, not an assertion of global realizability.
F0=(X**2-4)*(u**2*X**2-u)
assert sp.cancel(sp.discriminant(F0/u**2,X)*u**5-64*(1-4*u)**4)==0
assert all((2*i+j==0)==(i==0 and j==0)
           for i,j in product(range(-10,11),range(2)))
print("OK: conductor normalization, quadratic transform, local width 5")
