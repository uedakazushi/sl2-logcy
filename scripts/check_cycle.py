"""Symbolic identities and finite integer checks for sections 18–19 (v0.4)."""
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
