"""Exact identities in the two small degrees and the remaining cubic model."""
from pathlib import Path
import contextlib
import io
import sympy as s

u, v, p, q, B, z = s.symbols("u v p q B z")
h = u**3 + p*u + q
assert s.rem(h.diff(u)**2*(-3*u**2-4*p)+4*p**3+27*q**2, h, u) == 0

# Run the actual finite check printed in the manuscript.
src = (Path(__file__).resolve().parents[1] / "papers/sections/line-cubic-primitive.tex").read_text()
code = src.split(r"\begin{verbatim}")[1].split(r"\end{verbatim}")[0]
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(code, {})
pairs = [tuple(map(int, line.split()[:2])) for line in buf.getvalue().splitlines()]
assert pairs == [(4,9),(5,12),(5,14),(5,24),(5,27),(5,42),(5,54),(7,12),(7,20)]
print("Numerical candidates before eliminating small cases:", pairs)

V = u*v + u**2 + p
G = v**2 + V - h*(u+B)
Vp = V + (B**2-B*v)/2
Yp = h - (q-B*p-B-B**3-v)/2
poly = s.rem(Vp**2-Yp**2,G,v)
res = s.expand(poly - poly.coeff(u,4)*G/G.expand().coeff(u,4))
assert not res.has(u)
assert s.factor(4*s.discriminant(res,v)+(3*B**2+4*p)*(B**3+B*p-q)**2) == 0
sub = {p:-3*z**2, B:-2*z}
E = v+q+2*z**3-2*z
assert s.expand(4*res.subs(sub)+E**2) == 0
w = -u**2
for j in range(1,7):
    cj = s.expand(G.subs(sub).subs(v,w)).coeff(u,4-j)/2
    w += s.expand(cj)*u**(2-j)
C = (Vp+Yp).subs(sub)
error = s.expand((E+64*C**2+4*(6*z-5)*C).subs(v,w))
assert all(error.coeff(u,i) == 0 for i in [1,2])
assert s.expand(error.coeff(u,0)+3*(2*q+4*z**3-3*z)/2) == 0
assert s.groebner([error.coeff(u,i) for i in (0,-1,-2)], q,z).contains(s.S.One)

x,a,k,y=s.symbols("x a k y")
H=a**3/x**2+q
M=-1+k*u*(u**3+q)
assert s.expand((M**3-3*M)**2-u**2*(M**2-4)*((M**2-1)/u)**2-4)==0
norm = s.resultant(y**3-x, y**2+y+1-k*a*H*y**2/x,y)
f = x+1/x-2+3*k*a*H*(1/x-1)+3*k**2*a**2*H**2/x-k**3*a**3*H**3/x**2
assert s.cancel(norm/x-f) == 0
print("Pell, discriminant, Laurent jet and elimination identities OK")
