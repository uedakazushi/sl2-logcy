"""Exploration (not a proof): does Proposition 39.2 with a freely chosen weight a

exclude the large-e range of D5, case 2 of Theorem 38.3?  Data are sampled
within the bounds (40.5), Corollary 40.3 (sum w_i <= 21) and e-2p <= 41,
with e about 400.  For each sample, a runs over (0, e/2) in steps of 1/4 and the
hypotheses of Proposition 39.2 are tested.  Result (seed 5): most samples admit
no such a, because the hypothesis "k' = 0 or v(beta) = rho" fails; see the
research notes (v0.35 and later).
"""
import random
from fractions import Fraction as Fr
def try_data(e,p,v,vb,vd,step=Fr(1,4)):
    # v = [v0,v1,v2,v3] valuations of P_i^c (v3=0); vb=v(beta), vd=v(d); None = infinity
    INF=10**9
    vb = INF if vb is None else vb; vd = INF if vd is None else vd
    best=None
    a=step
    while 2*a < e:
        vals=[v[i]+i*a for i in range(4)]
        mn=min(vals); kp=vals.index(mn)
        rho=Fr(mn-p,2); tau=a-rho; sig=p-tau
        if rho>0 and tau>=0 and sig>0 and vd>2*a and vb>=rho and (kp==0 or vb==rho):
            eps=(rho*sig-tau*(a+(kp+1)*sig))/p
            integral=(2*a).denominator==1 and (2*rho).denominator==1
            if eps>=Fr(1,3) or (integral and eps>0):
                return a
        a+=step
    return None
random.seed(5)
fails=0; tot=0
for trial in range(3000):
    e=random.choice([400,401,402,403])
    p=Fr(random.randint(2*e//4-41, (e-1)//2))  # e-2p<=41, p<e/2 (p integer)
    if not (0<p<Fr(e,2)) or e-2*p>41: continue
    sw=random.randint(0,21)               # sum w_i <= 21
    M=Fr(5*e,2)-sw
    lb=[M-e-i*Fr(e,2) for i in range(4)]
    v=[max(lb[i],0)+random.choice([0,0,0,1,2,5,30,10**6]) for i in range(3)]+[Fr(0)]
    v=[Fr(int(x)) if x<10**5 else Fr(10**6) for x in v[:3]]+[Fr(0)]
    vbl=max(Fr(M-e+p,2)-p,0); vdl=max(Fr(M-p,2),0)
    vb=None if random.random()<0.1 else Fr(int(vbl)+random.choice([0,0,1,3,20]))
    vd=None if random.random()<0.1 else Fr(int(vdl)+1+random.choice([0,0,1,3,20]))
    tot+=1
    if try_data(e,p,v,vb,vd) is None:
        fails+=1
        if fails<=8: print("no a:", dict(e=e,p=p,v=[str(x) for x in v],vb=vb,vd=vd,sw=sw))
print("tested",tot,"no-contradiction cases",fails)
