"""Symbolic identities and finite integer checks for sections 18–19, 26–27 and 30–32 (v0.7)."""
from itertools import product

from sympy import cancel, expand, symbols

x, y, z, a, b, c, h, m, t, u, v = symbols("x y z a b c h m t u v")
Q = x**2 + y**2 + m*x*y - a*x - b*y + m**2 - c*m - h
F = x**2 + y**2 + z**2 + x*y*z - a*x - b*y - (c+t)*z - h + m*t
assert expand(F.xreplace({z: u+m, t: u+v+x*y+2*m-c}) - Q + u*v) == 0
for w, w1 in [(x, a-y*z-x), (y, b-x*z-y), (z, c+t-x*y-z)]:
    assert expand(F.subs(w, w1) - F) == 0
    assert expand(w1.subs(w, w1) - w) == 0
for i, j in product((-1, 1), repeat=2):
    e = i*j
    signs = {x: i*x, y: j*y, z: e*z, a: i*a, b: j*b, c: e*c, t: e*t, m: e*m}
    assert expand(F.xreplace(signs) - F) == 0
assert expand(F.xreplace({x: y, y: x, a: b, b: a}) - F) == 0

s, r, sigma, A, B, J, P = symbols("s r sigma A B J P")
delta = 1/(4-sigma**2)
eps = -sigma*delta
p2, q2 = (2+sigma)*(r+z)**2, (2-sigma)*(r-z)**2
ab, squares = s**2*(p2+q2)/4, s**2*(p2-q2)/2
assert expand(ab-s**2*(r**2+sigma*r*z+z**2)) == 0
assert cancel(delta*squares+eps*ab-s**2*r*z) == 0
L = A*B+s*J-s+s**2*P
R = (x-eps)*A*B-delta*(A**2+B**2)+s*x*J-s*x+s**2*(1+x*P)
assert expand(x*L-eps*A*B-delta*(A**2+B**2)+s**2-R) == 0

# Maximum derivative occurs at N=-(2h+n). Clear 2(k-1) before comparing.
count = 0
for k, a in product(range(2, 11), range(1, 11)):
    for d in range(a+1):
        if k == 2 and d == a:
            continue
        for j, h, n in product(range(6), range(6), range(3)):
            twice_i = 2*j+2*(k-1)*h+k*n
            assert (a*(k-1)-1)*twice_i >= d*(2*h+n)*(k-1)
            count += 1
print(f"Fricke and nodal identities OK, {count} slope checks OK")

# Sections 26–27. The conic determinant, the two square values, and
# completing a polynomial with two pairs of close roots.
from sympy import Matrix, Poly, discriminant
a, b, c, d, p = symbols("a b c d p")
form = Matrix([[2, x, -b], [x, 2, -c], [-b, -c, 2*(p*x**2-a*x-d)]])
quartic = (x**2-4)*(p*x**2-a*x-d)+b**2+c**2-x*b*c
assert expand(form.det()+2*quartic) == 0
for e in (-1, 1):
    assert expand(quartic.subs(x, 2*e)-(b-e*c)**2) == 0
w1, w2 = symbols("w1 w2")
g = (x-u)*(x-v)-(w1**2+w2**2)/2
pair = ((x-u)**2-w1**2)*((x-v)**2-w2**2)
assert Poly(expand(pair-g**2), x).degree() == 1
# The standard pencils with one linear coefficient, all with m^2 != 4.
samples = 0
for M, A, B in product((-3, 0, 1, 3), range(3), range(3)):
    model = quartic.subs({p: 1, a: A, b: B, c: t+1, d: 2-M*t})
    disc = Poly(discriminant(model, x), t)
    assert disc.degree() == 6
    assert disc.LC() == 16*(4-M**2)**2
    samples += 1
print(f"Conic determinant and square completion OK, {samples} quartic discriminants OK")

# Section 30. Split coordinate on the conic and the surviving even models.
lam = symbols("lambda")
theta = lam-1/lam
coord = theta*(y+lam*z)+d-lam*b
norm = coord*coord.subs(lam, 1/lam)
conic = y**2+x*y*z+z**2-b*y-d*z
assert cancel(norm-(b**2+d**2-x*b*d-(x**2-4)*conic).subs(x, lam+1/lam)) == 0
for n in range(3, 9):
    model = (t+x**n)**2+(x**2-4)*(x**2-1)
    assert Poly(discriminant(model, x), t).degree() == 2*n+2
print("Split norm and six even-model discriminant degrees OK")

# Sections 31–32. Delete vertices from E_l and check the printed table.
from itertools import combinations
def parabolic_types(rank, omitted):
    edges = [(i, i+1) for i in range(rank-2)]+[(2, rank-1)]
    rows = set()
    for skip in combinations(range(rank), omitted):
        vertices = set(range(rank))-set(skip)
        adj = {i: {j for j in vertices if (i,j) in edges or (j,i) in edges}
               for i in vertices}
        if max(map(len, adj.values())) > 2:
            continue
        sizes = []
        while vertices:
            part = {vertices.pop()}
            while new := set().union(*(adj[i] for i in part))-part:
                part.update(new)
            vertices -= part
            sizes.append(len(part))
        rows.add("".join(map(str, sorted(sizes, reverse=True))))
    return rows

for rank, row1, row2 in [(6, "5 41 221", "4 31 22 211"),
                         (7, "6 51 42 321", "5 41 32 311 221 2111"),
                         (8, "7 61 43 421", "6 51 42 411 33 321 2211")]:
    assert parabolic_types(rank, 1) == set(row1.split())
    assert parabolic_types(rank, 2) == set(row2.split())

X, Y, Z, V, xi = symbols("X Y Z V xi")
z1 = -Y/lam-2*Z-lam*V
z2 = z1.subs(lam, 1/lam)
T = Y+V+(lam+1/lam)*Z
assert cancel(z1*z2-T**2-theta**2*(Y*V-Z**2)) == 0
assert cancel(theta**2*Y+z1/lam+lam*z2+2*T) == 0
u0 = -(1+xi/lam)/(xi+1/lam)
v0 = lam+1/lam+u0+1/u0
assert cancel(v0-theta**2*xi/((xi+lam)*(xi+1/lam))) == 0
assert cancel(u0*u0.subs(xi, 1/xi)-1) == 0
count = 0
for height in range(1, 21):
    for j, p in product(range(2*height+1), range(-height, height+1)):
        for gap, bound in enumerate((2*height+j+2*abs(p),
                                     max(3*height-2*p, 2*height+j+2*p),
                                     max(4*height-j-2*p, 2*height+j+p))):
            if bound >= 3*height:
                continue
            if gap == 0:
                assert height-j-abs(p) >= 0
            elif gap == 1:
                assert p > 0 and height-j-2*p >= 0
            else:
                assert p > 0 and height-j-p >= 0
            count += 1
print(f"E diagrams, vertex identities and {count} lifting inequalities OK")
