"""Symbolic identities and finite integer checks for sections 18–19, 26, 30–31 and C3–C4."""
from itertools import product

from sympy import cancel, expand, symbols

x, y, z, a, b, c, h, m, t, u, v = symbols("x y z a b c h m t u v")
Q = x**2 + y**2 + m*x*y - a*x - b*y + m**2 - c*m - h
F = x**2 + y**2 + z**2 + x*y*z - a*x - b*y - (c+t)*z - h + m*t
assert expand(F.xreplace({z: u+m, t: u+v+x*y+2*m-c}) - Q + u*v) == 0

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

# The three involutions and the quartic pencils are checked in
# d4-logcy/computations/intrinsic.py, alongside the intrinsic classification.
from sympy import Matrix, Poly, discriminant
a, b, c, d, p = symbols("a b c d p")

# Section 30. Split coordinate and even-degree examples.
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

# Section 26. Delete vertices from E_l and check the printed table.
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

# Sections 31 and C3–C4. A and C are independent before specializing their orders.
A, C, b, d, P, H, l = symbols("A C b d P H l")
theta = lam-A*C/lam
split = theta*(Y+lam*Z/A)+d-lam*b/A
dual = split.subs(lam, A*C/lam)
D = X**2-4*A*C
F = D*P+C*b**2+A*d**2-X*b*d
J = A*Y**2+X*Y*Z+C*Z**2-b*Y-d*Z+P
assert cancel(A*split*dual-(F-D*J).subs(X, lam+A*C/lam)) == 0
assert cancel((D*Y+A*C/lam*split+lam*dual-X*d+2*C*b).subs(X, lam+A*C/lam)) == 0
assert cancel((D*Z-A*(split+dual-2*d)-X*b).subs(X, lam+A*C/lam)) == 0
K = (u**2-4*A*C)*(u*H+P)+C*b**2+A*d**2-u*b*d
assert expand(F.xreplace({A:l*A,C:l*C,b:l*b,d:l*d,X:l*u,P:l*(u*H+P)})-l**3*K) == 0
assert expand(discriminant(K.subs(H,0), u)-(b**2-4*A*P)*(d**2-4*C*P)) == 0
a, R, L, B, D, h0, h1, h2 = symbols("a R L B D h0 h1 h2")
for e in range(1, 24, 2):
    r, s = (a*R, a**3*L) if 3*e % 4 == 1 else (a**3*L, a*R)
    b1, d1 = (a*B, a**3*D) if 3*e % 4 == 1 else (a**3*D, a*B)
    x1 = a**2*X
    J = r**2+x1*r*s+s**2-b1*r-d1*s+x1**3+a**2*h2*x1**2+h1*x1+a**2*h0
    J1 = R**2-B*R+h1*X+h0+a**4*(L**2+X*R*L-D*L+X**3+h2*X**2)
    assert expand(J-a**2*J1) == 0
print("Twisted norm, inverse, scaled pencil, axis discriminant and 12 weight substitutions OK")

# Local computations for C4, including alternative Pfaffian charts.
from sympy import Matrix
W, T, S, M, H, Q, L, B, b, p, z0 = symbols("W T S M H Q L B b p z0")
R = A*Y**2+C*Z**2-b*Y-d*Z-P
xnew = B-Y*Z-p*X
assert expand((xnew**2+xnew*(Y*Z-B)+p*R)
              -p*(X*Y*Z+p*X**2-B*X+R)) == 0
D = Matrix([[0,T,Q,-W,L],[-T,0,M,H,-Z],[-Q,-M,0,Y,X],
            [W,-H,-Y,0,p],[-L,Z,-X,-p,0]])
def pfaffian4(m):
    return m[0,1]*m[2,3]-m[0,2]*m[1,3]+m[0,3]*m[1,2]

v = Matrix([(-1)**i*pfaffian4(D.minor_submatrix(i,i)) for i in range(5)])
eqs = Matrix([Y*Z+X*H-p*M, X*W+Y*L+p*Q, Z*W-L*H-p*T,
              X*T+Z*Q+L*M, Y*T-W*M-H*Q])
assert (v-Matrix([-eqs[0],-eqs[1],-eqs[2],-eqs[3],eqs[4]])).applyfunc(expand).is_zero_matrix
assert (D*v).applyfunc(expand).is_zero_matrix
g1,g2,g3,g4,g5 = eqs.subs({L:Y-p*b,Q:p*B})
s0 = Z*T-M*H
assert expand(X*s0+p*(Z**2*B+M**2-b*Z*M)-Z*g4+M*g1) == 0
assert expand(Y*s0-p*(M*(T-b*H)+H*Z*B)-Z*g5-M*g3) == 0
assert expand(W*s0-p*(T**2-b*H*T+H**2*B)-T*g3-H*g5) == 0

# A local discriminant and all numerical bounds for small ranks.
a, h, xi = symbols("a h xi")
assert expand(discriminant(z0**2*xi**2-(4*a+2*z0*b)*xi+b**2-4*h,xi)
              -16*(a**2+a*z0*b+z0**2*h)) == 0
for r, h in product(range(5,51),range(1,21)):
    assert r+1+max(r+3,9)*h < r*(r-1)*h
    assert r+1+6*(2*h) < r*(r-1)*h
    assert 2*(3*r+7) < 3*r*(r-1)
    assert r+4+(r+14)*h < 2*r*(r-1)*h
    for j in range(1,r-2):
        assert 2*(r+1+(j+3)*(r-1)*h) < r*(r-1)*(j+2)*h
# A step of the recurrence (also valid when the last divisor is smaller).
rho, L, H, h, A, m, W, W0, W1, q, q1 = symbols("rho L H h A m W W0 W1 q q1")
first = Z*W + A*(h+X*H)-p*W0
second = X*W0+L*W+q
step = Z*W0 - L*A*H-rho*W1
assert expand(X*rho*W1+p*L*W0+Z*q-L*A*h-Z*second+X*step+L*first) == 0
# Second change of scale with pi^ell=l, pi^k=p.
l, p, gamma, delta, p0, H, h, b, v = symbols("l p gamma delta p0 H h b v")
Fw = (X**2-4*l**2*p**2*gamma)*(l*p**2*p0+X*(p*h+X*H)) + l*p**2*gamma*(l*p*b)**2+l*(l*p**2*delta)**2-X*l*p*b*l*p**2*delta
Kv = (v**2-4*gamma)*(p0+v*(h+l*v*H))+gamma*b**2+delta**2-v*b*delta
assert expand(Fw.subs(X,l*p*v)-l**3*p**4*Kv) == 0
assert expand(X*(W*T+L*Q*H)+L*M*W+Q*(L*h+p*T)-W*eqs[3]+Q*eqs[2].subs({H:h+X*H})) == 0
assert expand(Z*(W*T+L*Q*H)-(L*h+p*T)*T+L**2*H*M-T*eqs[2].subs({H:h+X*H})-L*H*eqs[3]) == 0
print("Vieta, recurrence, scaled discriminant, Pfaffians, division identities, small-root discriminant and degree bounds OK")

# Local coordinates at the two axes, and the next five Pfaffians.
pi_l, Dp, Rp, U, V, A1, B1, S = symbols("pi_l Dp Rp U V A1 B1 S")
from sympy import Matrix
rows = Matrix([
    [0,pi_l,U,B1,x],[-pi_l,0,A1,V,z],[-U,-A1,0,S,Dp],
    [-B1,-V,-S,0,-Rp],[-x,-z,-Dp,Rp,0]])
def minor_pfaffian(i):
    sub = rows.minor_submatrix(i, i)
    return sub[0,1]*sub[2,3]-sub[0,2]*sub[1,3]+sub[0,3]*sub[1,2]
assert [expand(minor_pfaffian(i)) for i in range(5)] == [
    z*S-A1*Rp-Dp*V, x*S-U*Rp-Dp*B1, x*V-z*B1-pi_l*Rp,
    x*A1-z*U+pi_l*Dp, pi_l*S-U*V+B1*A1]
alpha,beta,gamma,delta,P0 = symbols("alpha beta gamma delta P0")
den = 1-4*alpha*gamma*z**2
Lc = (beta-2*alpha*delta*z)/den
Yc = delta*z-2*gamma*z**2*Lc
Qcrit = P0+((gamma*beta**2+alpha*delta**2)*z**2-beta*delta*z)/den
assert cancel(alpha*Yc**2+(Lc-beta)*Yc+gamma*z**2*Lc**2-delta*z*Lc+P0-Qcrit)==0
root = symbols("root")
slope = -2*alpha/(1+root)
assert cancel((alpha+slope+gamma*z**2*slope**2).subs(gamma,(1-root**2)/(4*alpha*z**2)))==0

# Count the action of one reflection on labelled roots, including opposites.
for r in range(5,51):
    roots = {(i,j,si,sj) for i in range(r) for j in range(i+1,r)
             for si,sj in product((-1,1),repeat=2)}
    def reflect(pair):
        i,j,si,sj = pair
        i,j = (1-i if i<2 else i),(1-j if j<2 else j)
        return (i,j,si,sj) if i<j else (j,i,sj,si)
    assert sum(reflect(pair)!=pair for pair in roots)==2*(4*r-7)
    assert (r-1)*((r-3)*21+1) >= 2*(4*r-6)*(r+1)
    if r>=6:
        assert (r-1)*((r-5)*50+1) >= 2*(4*r-6)*(r+1)
    for m in (0,2,3):
        n=r-m
        assert (n-1+2*m)*n+m*(m-1)==r*(r-1)
print("Two axes, critical value, Pfaffians, signed roots and slope bounds OK")

# Section C3. Work with pi^h=u, pi^L=v, pi^p=A, pi^epsilon=c.
x,y,z,u,v,A,c,B,D,P,J,H,lam = symbols("x y z u v A c B D P J H lam")
def model_terms(x,y,z,A,C,b,d,P,lam):
    theta=lam-A*C/lam
    return (A*y**2+x*y*z+C*z**2-b*y-d*z+P,
            (x**2-4*A*C)*P+C*b**2+A*d**2-x*b*d,
            theta*(y+lam*z/A)+d-lam*b/A)
small=model_terms(x,y,z,1,c,B,D,P,lam)
big=model_terms(u*x,v*y,A*v*z/u,A,u**2*c/A,A*v*B,u*v*D,A*v**2*P,u*lam)
for lhs,rhs,scale in zip(big,small,(A*v**2,A*v**2*u**2,u*v)):
    assert cancel(lhs-scale*rhs)==0
C,b,d,a=symbols("C b d a")
base=model_terms(x,y,z,A,C,b,d,P,lam)
swap=model_terms(x,z,y,C,A,d,b,P,lam)
assert cancel(swap[2]+lam/C*base[2].subs(lam,A*C/lam))==0
target=model_terms(a*x,H*y/a,H*J*z/(a**2*A),J,a**2*A*C/J,
                   H*J*b/(a*A),H*d,H**2*J*P/(a**2*A),a*lam)
for lhs,rhs,scale in zip(target,base,(H**2*J/(a**2*A),H**2*J/A,H)):
    assert cancel(lhs-scale*rhs)==0
print("Bounded model, ruling swap, diagonal isomorphism and split coordinates OK")

# Section 26. Use doubled weights for integral arithmetic.
for rank in range(4, 17):
    vector = [[2 * int(i == j) for i in range(rank)] for j in range(rank)]
    spin = [[1] * rank] + [
        [1 - 2 * (i in (0, j)) for i in range(rank)] for j in range(1, rank)
    ]
    for weights in (vector, spin):
        size = 2 * (rank - 1) if weights is vector else rank * (rank - 1) // 2
        assert size > rank + 1
        for count in range(1, rank + 1):
            total = [sum(col) for col in zip(*weights[:count])]
            degree = sum(abs(total[i] + sign * total[j])
                         for i, j in combinations(range(rank), 2) for sign in (-1, 1))
            assert degree == 2 * count * (size - (count - 1))

# Section 27. A single positive cycle with width at most one.
from math import gcd
cases = set()
for rank in range(4, 51):
    for e in range(-32, 33):
        for omitted in (0, 2 + e % 2):
            length = rank - omitted
            for twice_gap in range(3):
                twice_k = length * e + twice_gap
                if twice_k % 2 or gcd(twice_k // 2, length) != 1:
                    continue
                if (2 * rank - length - 1) * twice_gap <= 2:
                    cases.add((rank, length, e % 2, twice_gap))
assert cases == {(5, 2, 1, 0)}
print("D-type weight cancellation and the single positive cycle checked")
