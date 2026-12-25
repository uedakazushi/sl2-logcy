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

# Signed pole orders of the two expansions. The exponent b is NOT reduced mod n.
from math import gcd


def factor_cost(n):
    p, total = 2, 0
    while p*p <= n:
        while n%p == 0:
            n //= p
            total += p-1
        p += 1
    return total+n-1


def degrees(budget, first=2):
    yield 1
    for p in range(first, budget+2):
        if all(p%i for i in range(2,p)):
            for q in degrees(budget-p+1,p):
                yield p*q


def chains(n, s, total, m):
    # s=b or -b. total counts only positive stages.
    # m=None for an ordinary end, otherwise the last (g,k,l) is (3,3,-m).
    def visit(g, rem, cap, A):
        d = n//g
        if m is not None and g == 3:
            if A and rem == 0 and gcd(3,-m-s*d)==1:
                yield A+[(d,-m)]
            return
        for l in range(1,min(cap,rem+1)):
            h = gcd(g,l-s*d)
            if h == g or (m is not None and h%3):
                continue
            k = g//h
            r = rem-(k-1)*l
            if r < 0:
                continue
            if h == 1:
                if A and r == 0:
                    yield A+[(d,l)]
            else:
                yield from visit(h,r,k*l,A+[(d,l)])
    yield from visit(n,total,total+1,[])


def pairs(n,t,m):
    low = factor_cost(n)-t
    if m is None:
        low = max(0,low)
        hi = t-factor_cost(n)
    else:
        hi = t+2*m-factor_cost(n//3)
    for b in range(low,hi+1):
        if m is not None and (m+b*(n//3))%3 != t%3:
            continue
        B = list(chains(n,-b,t+b,None))
        if B:
            for A in chains(n,b,t-b+2*(m or 0),m):
                for C in B:
                    yield b,A,C


def low_poles(n,t,b,A,C):
    # Test powers of Q[d] on the special curve, in the intersection of the
    # ranges where the intermediate-degree lemma applies on both sides.
    def order(chain,d,s):
        D,l = next((D,l) for D,l in reversed(chain) if D<=d)
        return l*(d//D)-s*d if d%D==0 else None
    r = t-2
    for d in sorted({D for D,l in A+C}):
        P,Q = order(A,d,b),order(C,d,-b)
        if P is None or Q is None:
            continue
        if P+Q<0:
            return False
        for i in range(1,min(8,n)+1):
            j = (r-1-i*P)//n
            E,F = i*P+n*j,i*Q-n*j
            if F<r and (E!=F or E in (1,2) or (d==1 and i<=2)):
                return False
    return True


def top_degree(n,b,A,C):
    # Highest coefficient for the remainder of Y modulo f.
    def value(chain,z):
        return sum((z//D%(N//D))*max(0,l)
                   for (D,l),(N,_) in zip(chain,chain[1:]+[(n,0)]))
    P = [value(A,i)-b*i for i in range(n//3)]
    Q = [value(C,i)+b*i for i in range(n)]
    u = next(i for i,x in enumerate(P) if (x-3)%n==0)
    v = next(i for i,x in enumerate(Q) if (x-3)%n==0)
    for d in range(max(3,u,v),n):
        p = value(A,d)-b*d
        j = (3-p)//n
        if Q[d]-n*j<=3 and (p+n*j<3 or d==u):
            return True
    return False


def test(n,t,m,counts):
    first = {}
    for b,A,C in pairs(n,t,m):
        counts[0]+=1
        key = b,A[0],C[0]
        if key not in first:
            first[key] = low_poles(n,t,b,A[:1],C[:1])
        if first[key] and low_poles(n,t,b,A,C):
            counts[1]+=1
            if m is None or top_degree(n,b,A,C):
                counts[2]+=1
                yield n,t,b,A,C


def finite_ranges():
    cutoff, max_m = 150, 24
    regular = [0, 0, 0, 10, 2, 9, 1]
    triple = [25, 3, 159, 6, 268, 39, 363, 11, 4843, 22, 1391, 459, 7497, 31, 28545, 92, 14784, 1319, 14649, 146, 194941, 228, 37255, 1404, 113210]
    after_poles = [0, 0, 0, 0, 1, 0, 4, 0, 29, 0, 5, 2, 49, 0, 33, 0, 57, 0, 21, 0, 360, 0, 81, 0, 547]
    for t in range(4,11):
        counts = [0]*3
        for n in degrees(t):
            if n>=8 and n>t:
                yield from test(n,t,None,counts)
        assert counts == [regular[t-4],0,0]
        print("ordinary",t,counts,flush=True)
    for m in range(max_m+1):
        counts = [0]*3
        t = 11+3*m
        for n in range(t+1,(t+2*m+1)**2//4+1):
            if n%3==0 and factor_cost(n)<=t+m+1:
                yield from test(n,t,m,counts)
        assert counts == [triple[m],after_poles[m],0]
        print("triple",m,counts,flush=True)
    counts = [0]*3
    for n in range(12,cutoff+1,3):
        for m in range(max_m+1,(n-12)//3+1):
            yield from test(n,11+3*m,m,counts)
    assert counts == [6491954,0,0]
    print("remaining small degrees",cutoff,counts,flush=True)


assert not list(finite_ranges())

# The bound 7 concerns a suffix of the minus chain, not a cutoff on n.
def short_suffixes():
    def visit(g, residue, budget, cap, seq):
        if g == 1:
            yield seq
            return
        for l in range(1, min(cap, budget+1)):
            h = gcd(g, l+residue)
            k = g//h
            cost = (k-1+int(not seq))*l
            if k > 1 and cost <= budget:
                yield from visit(h, k*residue, budget-cost, k*l,
                                 seq+[(k,l)])

    def weight(seq, j):
        w = 0
        for k,l in seq:
            j, digit = divmod(j,k)
            w += l*digit
        assert j == 0
        return w

    chains = [(g,z,seq) for g in range(3,65) for z in range(g)
              for seq in visit(g,z,7,8,[])]
    print("suffixes and largest g",len(chains),max(g for g,z,seq in chains))
    assert len(chains) == 65 and max(g for g,z,seq in chains) == 24
    rows = [(g,z,i,seq) for g,z,seq in chains for i in range(1,(g-1)//3+1)
            if i%seq[0][0] and z*i%g==0
            and weight(seq,i)<=3 and weight(seq,g-i)<=4]
    print("complementary degrees", rows)
    assert len(rows)==5 and all(g in (4*i,5*i) for g,z,i,seq in rows)
    assert [(g,z,i) for g,z,i,seq in rows if i*seq[0][1]==3] == [(15,5,3)]
    assert gcd(15,1-5)%3 != 0


short_suffixes()
