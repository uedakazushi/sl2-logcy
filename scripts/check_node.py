"""Integral and rational checks for the two nodal obstructions in section 48.

Run python3 scripts/check_node.py. The argument and the full bounds are in
papers/sections/node.tex and papers/sections/special-intersection.tex.
Case 67 has root orders (2,4 ; 2,2,3), case 45 has (1,3 ; 1,2,2).
"""
from fractions import Fraction
from itertools import product
from math import gcd

HALF = Fraction(1, 2)


def midpoints(case):
    bound = 6 if case == 67 else 8
    for r in range(1, bound+1):
        for s in range(r+1, 2*r):
            if case == 45 and s > 10:
                continue
            if gcd(gcd(r, s), 2) == 1:
                yield r, s


def jumps(case, i, j, middle):
    """(l,h,p,q) sorted by increasing exponent within each axis.

    The two u-groups have orders (2,3) or (1,2). In case 67 only
    the midpoint has a branch of order 3, with multiplicity one.
    """
    for k, m in product(range(i+1), range(j+1)):
        if case == 67 and middle and m == 0:
            continue
        choices = [int(middle)] if case == 67 else range(m+1)
        for low, last in product(range(k+1), choices):
            yield low, k-low, m-last, last


def allowed(delta, jump, a, b):
    low, high, first, last = jump
    return (0 < a < b < 2*a and
            (not low or b <= delta) and (not high or b <= delta+2) and
            (not first or a <= delta) and (not last or a <= delta+1))


def add(row, jump, d):
    return tuple(c+d*n for c, n in zip(row, jump))


def paths(case, i, j, x, y, upper, sign):
    """All admissible half-path incidence vectors. The intercept sum drops."""
    if gcd(x, y) != 1:
        return
    if i == j == 0:
        if 0 < x < y < 2*x:
            yield (0, 0, 0, 0)
        return
    delta = 2 if case == 67 else 1
    for jump in jumps(case, i, j, False):
        low, high, first, last = jump
        k, m = low+high, first+last
        det = k*y-m*x
        if sign*det <= 0:
            continue
        t = Fraction(k*(delta-j)+2*high-m*(delta-i)-last, det)
        if not 0 < t < upper:
            continue
        p, d = t.numerator, t.denominator
        if k*p > i or m*p > j or not allowed(delta, jump, i+x*t, j+y*t):
            continue
        for row in paths(case, i-k*p, j-m*p, x+k*d, y+m*d, t, sign):
            yield add(row, jump, d)


def states(case, r, s):
    delta = 2 if case == 67 else 1
    for jump in jumps(case, r, s, True):
        low, high, first, last = jump
        k, m = low+high, first+last
        if not allowed(delta, jump, Fraction(r,2), Fraction(s,2)):
            continue
        if (2*delta-s)*k+4*high != (2*delta-r)*m+2*last:
            continue
        for i, j in product(range(r-k+1), range(s-m+1)):
            x, y = r-2*i, s-2*j
            # A straight midpoint is permitted in case 45.
            if k+m and k*y-m*x <= 0:
                continue
            if gcd(x,y) != 1 or gcd(2*k-x,2*m-y) != 1:
                continue
            yield jump, (i,j,x,y), (r-i-k,s-j-m,2*k-x,2*m-y)


def run(case):
    rows = []
    print(case, "r s | states | left feasible | path pairs")
    for r, s in midpoints(case):
        count = left_count = pairs = 0
        for jump, left, right in states(case,r,s):
            count += 1
            first = list(paths(case,*left,HALF,1))
            if not first:
                continue
            left_count += 1
            for one, two in product(first, paths(case,*right,HALF,-1)):
                pairs += 1
                row = add(add(one,two,1),jump,2)
                rows.append((r,s,*row))
        print(r,s,"|",count,"|",left_count,"|",pairs)
    print("Paired paths before lattice test",rows)
    if case == 67 and rows:
        raise SystemExit("A path in case 67 survived.")
    if case == 45 and any(abs(g-b) == 1 for r,s,a,b,c,g in rows):
        raise SystemExit("A saturated row in case 45 survived.")


def ramified_norms():
    """Negative self-intersection in the index-two ramified case."""
    for a in range(1, 27):
        for b in range(a, 27):
            if gcd(a, b) != 1:
                continue
            # Coincident rays. Both possible center configurations.
            if 26 in (a*b*(a+b), a*b*(b-a)):
                raise SystemExit("Coincident rays give norm 26.")
            if b <= 4:
                values = [n*n+gcd(a,n)*b*b+gcd(b,n)*a*a+n*a*b for n in range(1,5)]
                print("h1,h2 and norms <=26:",a,b,[v for v in values if v<=26])
                if 26 in values:
                    raise SystemExit("Distinct rays give norm 26.")


if __name__ == "__main__":
    run(67)
    run(45)
    ramified_norms()
