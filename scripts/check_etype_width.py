"""Integral lower bounds for E-type period orders. Python 3 and SymPy."""
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm

import sympy as sp


def parabolic_chains(C, J):
    rest = set(range(C.rows)) - set(J)
    adj = {a: {b for b in rest if C[a,b] == -1} for a in rest}
    if any(len(ns) > 2 for ns in adj.values()):
        return None
    chains = []
    while rest:
        a = min(j for j in rest if len(rest & adj[j]) <= 1)
        chain = [a]
        rest.remove(a)
        while rest & adj[a]:
            a, = rest & adj[a]
            chain.append(a)
            rest.remove(a)
        chains.append(chain)
    return chains


def weights(chain):
    m = len(chain) + 1
    for p in range(1, m):
        if gcd(p, m) == 1:
            yield {i: sp.Rational(min(k,p) * (m-max(k,p)), m)
                   for k, i in enumerate(chain, 1)}


def verify_roots(C, M):
    """Enumerate all roots, and check the counts used in 29.10--29.12."""
    l = C.rows
    I = sp.eye(l)
    simple = [tuple(I[:,j]) for j in range(l)]
    roots = set(simple)
    todo = simple[:]
    while todo:
        v = todo.pop()
        for i in range(l):
            reflected = list(v)
            reflected[i] -= sum(C[i,j]*v[j] for j in range(l))
            x = tuple(reflected)
            if x not in roots:
                roots.add(x)
                todo.append(x)
    assert len(roots) == l * {6:12, 7:18, 8:30}[l]
    positive = sp.Matrix(sorted(v for v in roots if min(v) >= 0))
    assert 2 * positive.rows == len(roots)
    assert positive.T * positive == (len(roots)//l) * M
    # A nonzero projection to the one-dimensional fixed space is measured
    # by the coefficient of the single omitted simple root.
    for j in range(l):
        chains = parabolic_chains(C, (j,))
        if chains is None:
            continue
        order = lcm(*(len(a)+1 for a in chains))
        assert sum(1 for v in positive[:,j] if v > 0) > order
    if l in (6,7):
        j = 0 if l == 6 else 5
        assert max(positive[:,j]) == 1
        assert sum(positive[:,j]) == (16 if l == 6 else 27)


def check(l):
    d = 9-l
    C = 2*sp.eye(l)
    for a, b in [(j,j+1) for j in range(l-2)] + [(2,l-1)]:
        C[a,b] = C[b,a] = -1
    M = C.inv()
    h = [2*sum(M[:,j]) for j in range(l)]
    assert C.det() == d
    verify_roots(C, M)
    # The independent estimates in the proof without enumeration of weights.
    row_bounds = [min(h[i] / M[j,i] for i in range(l)) for j in range(l)]
    assert row_bounds == {6:[12,9,7,9,12,11], 7:[17,11,8,10,13,18,14],
                          8:[23,13,9,11,14,19,29,17]}[l]
    assert min(x for j,x in enumerate(row_bounds) if j != 2) == l+3
    diagrams = [parabolic_chains(C, (j,)) for j in range(l)]
    order = max(lcm(*(len(a)+1 for a in diagram)) for diagram in diagrams if diagram)
    assert order == {6:10, 7:15, 8:30}[l]
    assert {6:36, 7:63, 8:120}[l] - l*(l-1)//2 > order
    # A generating character of the discriminant group, as residues mod d.
    a = 5 if l == 7 else 0
    z = list(d*M[a,:])
    assert gcd(d, *map(int, z)) == 1
    bounds = {0: [], 1: []}
    for r in range(1, l+1):
        best, minimizers = {}, {}
        for J in combinations(range(l), r):
            chains = parabolic_chains(C, J)
            if chains is None:
                continue
            for generators in product(*map(weights, chains)):
                w = sp.zeros(l,1)
                for g in generators:
                    for i, x in g.items():
                        w[i] = x
                c = C*w
                u = [(-c[j]) % 1 for j in J]
                lower = sum(h[j]*x for j,x in zip(J,u))
                assert lower.is_integer
                for j, x in zip(J,u):
                    c[j] += x
                assert all(x.is_integer for x in c)
                residue = sum(x*y for x,y in zip(z,c))
                for k in range(d+1):
                    for extra in combinations_with_replacement(J, k):
                        D = int(lower) + sum(h[j] for j in extra)
                        if D == 0:
                            continue
                        b = int((residue + sum(z[j] for j in extra)) % d != 0)
                        if D < best.get(b, sp.oo):
                            best[b], minimizers[b] = D, set()
                        if D == best[b]:
                            minimizers[b].add(tuple((j+1, x+extra.count(j))
                                                     for j,x in zip(J,u)))
        for b in sorted(best):
            bounds[b].append(best[b])
            if r <= 2:
                print(f"E{l} r={r} nonzero={b} D={best[b]}",
                      sorted(minimizers[b]))
        if r == 1:
            assert minimizers[0] == {((3, sp.Rational(1, (6,12,30)[l-6])),)}
    return bounds


if __name__ == "__main__":
    assert check(6) == {0:[7,10,11,16,21,22], 1:[3,4,7,8,15,16]}
    assert check(7) == {0:[8,11,16,17,26,33,34], 1:[5,8,9,16,17,26,27]}
    assert check(8) == {0:[9,14,19,28,29,46,57,58], 1:[]}
