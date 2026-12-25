"""E-type end monodromies (Corollary 29.1 and Remark 29.2).

For L = E_l (l = 6, 7, 8), with the Dynkin diagram of Section 9 (a chain of l-1
nodes and one node attached to the third), this script
1. recomputes the table of Corollary 29.1: the A-type parabolic subdiagrams with
   r_inf = 1, 2 nodes removed, recorded by the ranks of their components;
2. for every entry T_inf of the table, finds (by random conjugation, fixed seed)
   T_0 = an A-type parabolic Coxeter element with r_0 >= 1 and reflections
   s_1, ..., s_k (nodal finite fibres) with
       T_0 s_1 ... s_k T_inf = 1,  sum of codim Fix = 2l,
       sum of the moving lattices = L (Smith normal form),
       <T_0, T_inf> absolutely irreducible on L (commutant of dimension one),
   so that Theorem 22.1 (both equalities and the condition on sub-local systems),
   Corollary 29.1 at both ends and r_inf <= 2 (Theorem 23.1) all hold.
The conclusion (Remark 29.2) is that these lattice-theoretic constraints do not
exclude the E types.  Requires NumPy and SymPy.
"""

import numpy as np, itertools, random, sympy
from sympy.matrices.normalforms import smith_normal_form
def setup(l):
    edges=[(i,i+1) for i in range(l-2)]+[(l-1,2)]   # chain of l-1 nodes, extra node at the 3rd
    C=2*np.eye(l,dtype=int)
    for a,b in edges: C[a,b]=C[b,a]=-1
    return edges,C
def run(l, trials=4000, seed=0):
    random.seed(seed)
    edges,C=setup(l); I=np.eye(l,dtype=int)
    R=lambda b: I-np.outer(b,b@C)
    S=[R(I[i]) for i in range(l)]
    def codim(M): return int(np.linalg.matrix_rank((M-I).astype(float)))
    def comp(Sset):
        par={v:v for v in Sset}
        def f(v):
            while par[v]!=v: v=par[v]
            return v
        deg={v:0 for v in Sset}
        for a,b in edges:
            if a in Sset and b in Sset: par[f(a)]=f(b); deg[a]+=1; deg[b]+=1
        if any(d>2 for d in deg.values()): return None
        sz={}
        for v in Sset: sz[f(v)]=sz.get(f(v),0)+1
        return ''.join(map(str,sorted(sz.values(),reverse=True))) or '0'
    cox={}
    for k in range(l):
        for Sset in itertools.combinations(range(l),k):
            t=comp(set(Sset))
            if t is None: continue
            M=I.copy()
            for i in Sset: M=M@S[i]
            cox.setdefault((l-k,t),M)
    table={r:sorted({t for (rr,t) in cox if rr==r},key=lambda s:(-len(s),s)) for r in (1,2)}
    def rand_w(n=4*l*l):
        M=I.copy()
        for _ in range(n): M=S[random.randrange(l)]@M
        return M
    def inv(M): return np.round(np.linalg.inv(M)).astype(int)
    roots=set()
    for _ in range(3000):
        w=rand_w(); 
        for i in range(l): roots.add(tuple(w[:,i]))
    roots=[np.array(r) for r in roots if next(x for x in r if x)>0]
    def comm_dim(gens):
        rows=[]
        for g in gens:
            for i in range(l):
                for j in range(l):
                    row=np.zeros(l*l)
                    for k in range(l):
                        row[i*l+k]+=g[k,j]; row[k*l+j]-=g[i,k]
                    rows.append(row)
        return l*l-np.linalg.matrix_rank(np.array(rows))
    def refl_factor(P):
        fac=[];Q=P.copy()
        while codim(Q)>0:
            c=codim(Q)
            for b in roots:
                if codim(R(b)@Q)==c-1: fac.append(b);Q=R(b)@Q;break
            else: return None
        return fac
    def index(vecs):
        M=sympy.Matrix([list(map(int,v)) for v in vecs])
        if M.rank()<l: return 0
        D=smith_normal_form(M,domain=sympy.ZZ); d=1
        for i in range(l): d*=D[i,i]
        return abs(d)
    ex={}
    for rinf in (1,2):
        for tinf in table[rinf]:
            Tinf=cox[(rinf,tinf)]
            for _ in range(trials):
                (r0,t0)=random.choice([k for k in cox if 1<=k[0] and k[0]+rinf<=l])
                w=rand_w(); T0=w@cox[(r0,t0)]@inv(w)
                P=inv(T0)@inv(Tinf)
                if codim(P)!=r0+rinf: continue
                if comm_dim([T0,Tinf])!=1: continue
                fac=refl_factor(P)
                if fac is None: continue
                vecs=list((I-T0).T)+list((I-Tinf).T)+fac
                if index(vecs)!=1: continue
                # sanity: product T0 * s_1...s_k * Tinf = 1
                Q=T0.copy()
                for b in fac: Q=Q@R(b)
                # P = s_k ... s_1 ordering: refl_factor gives s_k...s_1 P = 1 => P = s_1...s_k
                Pchk=I.copy()
                for b in fac: Pchk=Pchk@R(b)
                assert (Pchk==P).all()
                assert (T0@P@Tinf==I).all()
                ex[(rinf,tinf)]=((r0,t0),len(fac)); break
    return table, ex
PAPER = {6: (['221', '41', '5'], ['211', '22', '31', '4']),
         7: (['321', '42', '51', '6'], ['2111', '221', '311', '32', '41', '5']),
         8: (['421', '43', '61', '7'], ['2211', '321', '411', '33', '42', '51', '6'])}
for l in (6,7,8):
    table,ex=run(l)
    assert sorted(table[1])==sorted(PAPER[l][0]) and sorted(table[2])==sorted(PAPER[l][1]), (l, table)
    print(f"E{l}: r_inf=1 types {table[1]}, r_inf=2 types {table[2]}")
    for k,v in sorted(ex.items()): print("   T_inf",k,"-> example T_0",v[0],"nodal fibers",v[1])
    missing=[(r,t) for r in (1,2) for t in table[r] if (r,t) not in ex]
    assert not missing, (l, missing)
print("Corollary 29.1 table confirmed; every T_inf type admits lattice-admissible monodromy data (E6, E7, E8)")
