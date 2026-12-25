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

code2 = src.split(r"\begin{verbatim}")[2].split(r"\end{verbatim}")[0]
buf2 = io.StringIO()
with contextlib.redirect_stdout(buf2):
    exec(code2, {})
assert buf2.getvalue().splitlines() == ["3 8 3 5 6 7", "5 16 5 3 15 14"]
basis = []
for i in range(4):
    for j in range(3):
        lo = -((3 + 7*i + 28*j)//12)
        hi = (3 - 9*i - 32*j)//12
        basis.extend((m, i, j) for m in range(lo,hi+1))
assert basis == [(0,0,0),(-2,3,0)]
for weight in [(9,32),(-7,-28)]:
    assert len({(weight[0]*i+weight[1]*j)%12 for i in range(4) for j in range(3)}) == 12
print("Degree 12 pole basis and two prime-square rows OK")

# Characteristic exponents and the common monomial basis.
from math import gcd

def chains(n,t,b):
    # The last entry (g,k,l) has k=g.  l is the adjusted pole order.
    def step(g,rem,cap,A):
        d=n//g
        if A and rem%(g-1)==0:
            l=rem//(g-1)
            if l<cap and (g==3 or l>0) and gcd(g,l-b*d)==1:
                yield A+[(g,g,l)]
        for l in range(1, min(cap,rem) if g%3 else cap):
            h=gcd(g,l-b*d)
            if 1<h<g:
                k=g//h
                yield from step(h,rem-(k-1)*l,k*l,A+[(g,k,l)])
    return list(step(n,t-b,2*t,[]))

def ordered(n,expected):
    checked=0
    for t in range(4,n):
        r=t-2
        for b in range(n//2+1):
            A,C=chains(n,t,b),chains(n,t,-b)
            for a in A:
                for c in C:
                    ds=sorted({n//g for g,k,l in a+c})
                    if any(y%x for x,y in zip(ds,ds[1:])): continue
                    checked+=1
                    def poles(chain,b):
                        return [next(l*(d//(n//g))-b*d for g,k,l in chain
                                     if n//g<=d<k*(n//g)) for d in ds]
                    P,Q=poles(a,b),poles(c,-b)
                    w=[x+y for x,y in zip(P,Q)]
                    if min(w)<0:continue
                    H={}
                    for z in range(n):
                        digits=[z//x%(y//x) for x,y in zip(ds,ds[1:]+[n])]
                        p=sum(i*j for i,j in zip(digits,P))
                        H[p%n]=sum(i*j for i,j in zip(digits,w))
                    assert len(H)==n
                    def good(e):
                        B=H[e%n]-e
                        if 3<=e<r and B!=e:return False
                        return B>=r or (B==e and e not in (1,2))
                    if not all(good(e) for e in range(1-r,r)):continue
                    if any(H[(i+j)%n]>H[i]+H[j] for i in H for j in H):continue
                    yield t,b,a,c,w,H
    assert checked==expected, (n,checked,expected)
    print("n =",n,"ordered pairs:",checked)

counts={8:10,10:2,12:946,14:2,15:749,16:63,18:23505,20:55,
        21:3382,22:4,24:510944,26:6,27:175338,28:113,32:622,64:16850}
rows=[]
for n,count in counts.items():
    for t,b,a,c,w,H in ordered(n,count):
        rows.append((n,t,b))
        assert a[0]==(n,n//3,1) and c[0]==(n,n//3,2)
        assert w==[3,5] and n+2*(1-b)==2*(2+b)-n==3<t-2
assert rows==[(15,11,7),(21,14,10),(27,17,13)]
print("Before reduction modulo h:",rows)

def nonordered(n,expected):
    assert n%3
    cnt=0
    for t in range(4,n):
        r=t-2
        for b in range(n//2+1):
            A,C=chains(n,t,b),chains(n,t,-b)
            for a in A:
                for c in C:
                    ds=sorted({n//g for g,k,l in a+c})
                    if all(y%x==0 for x,y in zip(ds,ds[1:])):continue
                    cnt+=1
                    def obstruction():
                        for d in ds:
                            def pole(chain,b):
                                for g,k,l in chain:
                                    D=n//g
                                    if D<=d<k*D:
                                        if d%D:return None
                                        return l*(d//D)-b*d
                            P,Q=pole(a,b),pole(c,-b)
                            if P is None or Q is None:continue
                            if P+Q<0:return True
                            for m in range(1,n+1):
                                h=(r-1-m*P)//n
                                E,F=m*P+h*n,m*Q-h*n
                                if F<r and (E!=F or E in (1,2) or d==1 and m<=2 and E==3):
                                    return True
                        return False
                    if not obstruction():yield t,b,a,c
    assert cnt==expected
    print("n =",n,"incomparable pairs:",cnt)
for n,cnt in {10:2,14:3,20:45,22:4,26:4,28:69}.items():
    assert list(nonordered(n,cnt))==[]
