"""Intersection numbers in section 44 and nodal obstructions in section C8.

Run python3 scripts/check_node.py. The argument and the full bounds are in
papers/sections/{special-intersection,node,special-intersection-alt}.tex.
Case 67 has root orders (2,4 ; 2,2,3), case 45 has (1,3 ; 1,2,2).
Cases 2 and 3 refer to the ramification index in case 45.
"""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

HALF = Fraction(1, 2)


ORDERS = {
    67: (2, 4, 2, 3),
    45: (1, 3, 1, 2),
    2: (1, 3, Fraction(3, 2), 2),
    3: (1, 3, Fraction(5, 3), Fraction(5, 3)),
}


def cone(case, a, b):
    return (a > 0 and b > 0 and (case == 3 or b < 2*a)
            and (case in (2, 3) or a < b))


def midpoints(case):
    for r in range(1, 7 if case == 67 else 9):
        for s in range(1, 12 if case == 67 else 11):
            if cone(case, r, s) and gcd(gcd(r, s), 2) == 1:
                yield r, s


def jumps(case, i, j, middle):
    """(l,h,m1,m2) with the sole order-three branch at 1/2 for case 67."""
    for k, m in product(range(i+1), range(j+1)):
        if case == 67 and middle and m == 0:
            continue
        choices = range(m+1)
        if case == 67:
            choices = [int(middle)]
        if case == 3:
            choices = [0]
        for low, last in product(range(k+1), choices):
            yield low, k-low, m-last, last


def balance(case, jump, a, b):
    low, high, first, last = jump
    y1, y2, q1, q2 = ORDERS[case]
    return low*(y1-b) + high*(y2-b) - first*(q1-a) - last*(q2-a)


def allowed(case, jump, a, b, d):
    low, high, first, last = jump
    y1, y2, q1, q2 = ORDERS[case]
    return (cone(case, a, b) and
            (not low or b <= y1) and (not high or b <= y2) and
            (not first or a <= q1) and (not last or a <= q2) and
            (case not in (2, 3) or d*first % case == 0))


def add(row, jump, d):
    return tuple(c+d*n for c, n in zip(row, jump))


def paths(case, i, j, x, y, upper, sign):
    """All admissible half-path incidence vectors. The intercept sum drops."""
    if gcd(x, y) != 1:
        return
    # An oriented edge strictly separates (1,1) from the polygon.
    outside = sign*(x*(1-j)-y*(1-i)) < 0
    if i == j == 0:
        if cone(case, x, y):
            yield (0, 0, 0, 0), outside
        return
    for jump in jumps(case, i, j, False):
        low, high, first, last = jump
        k, m = low+high, first+last
        det = k*y-m*x
        if sign*det <= 0:
            continue
        t = Fraction(balance(case, jump, i, j), det)
        if not 0 < t < upper:
            continue
        p, d = t.numerator, t.denominator
        if k*p > i or m*p > j or not allowed(case, jump, i+x*t, j+y*t, d):
            continue
        for row, flag in paths(case, i-k*p, j-m*p, x+k*d, y+m*d, t, sign):
            yield add(row, jump, d), outside or flag


def states(case, r, s):
    for jump in jumps(case, r, s, True):
        low, high, first, last = jump
        k, m = low+high, first+last
        if not allowed(case, jump, Fraction(r,2), Fraction(s,2), 2):
            continue
        if balance(case, jump, Fraction(r,2), Fraction(s,2)) != 0:
            continue
        for i, j in product(range(r-k+1), range(s-m+1)):
            x, y = r-2*i, s-2*j
            # A straight midpoint is permitted except in case 67.
            if k+m and k*y-m*x <= 0:
                continue
            if gcd(x,y) != 1 or gcd(2*k-x,2*m-y) != 1:
                continue
            yield jump, (i,j,x,y), (r-i-k,s-j-m,2*k-x,2*m-y)


def run(case):
    rows = []
    counts = [0]*5
    print(case, "r s | states | left feasible | path pairs")
    for r, s in midpoints(case):
        count = left_count = pairs = 0
        for jump, left, right in states(case,r,s):
            count += 1
            first = list(paths(case,*left,HALF,1))
            if not first:
                continue
            left_count += 1
            for (one, fl), (two, fr) in product(first, paths(case,*right,HALF,-1)):
                pairs += 1
                row = add(add(one,two,1),jump,2)
                rows.append((r,s,*row))
                if case in (2, 3):
                    a, b, nc, last = row
                    c = nc // case
                    if nc % case or a+3*b != (2*case-1)*c+2*last:
                        raise ArithmeticError(row)
                    if (gcd(c-b, last) if case == 2 else gcd(b,c)) == 1:
                        counts[3] += 1
                        counts[4] += int(fl or fr)
        counts[0] += count
        counts[1] += left_count
        counts[2] += pairs
        if case in (67, 45):
            print(r,s,"|",count,"|",left_count,"|",pairs)
    if case in (2, 3):
        print("states, left, pairs, primitive, outside:", counts)
        expected = {2: [1624,300,84,15,0], 3: [1880,346,56,10,0]}
        if counts != expected[case]:
            raise SystemExit("Check the ramified enumeration.")
        return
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


def diagonal_terms():
    """Verify the last substitutions in the proof using transverse slices."""
    for row, norm, diagonal in [((3, 2, 2, 2, 2), 25, 31), ((2, 1, 1, 1, 1), 8, 12)]:
        e, f = sum(row[:2]), sum(row[2:])
        assert sum(v*v for v in row) == norm
        assert e*f + gcd(e, f) == diagonal != norm
    # The additional local test in 01_research_notes.md.
    for b, c in [(3, 1), (0, 1), (1, 2)]:
        a, d = 3*c-b, b
        e, f = a+b, 2*c+d
        assert a+3*b == 3*c+2*d and gcd(e, f) == 1
        assert a*a + b*b + 2*c*c + d*d - e*f == 5
    for a, b, c, surplus in [(5, 0, 1, 13), (0, 5, 3, 7), (9, 2, 3, 13)]:
        e, f = a+b, 3*c
        assert a+3*b == 5*c and gcd(e, f) == 1
        assert a*a + b*b + 3*c*c - e*f == surplus
    print("Section 44: two unramified rows and the six alternative substitutions verified.")


def ramified_forms():
    """Recover the binary forms from the weighted Gram diagonals in section 44."""
    assert {-x*x % 7 for x in range(7)} == {0, 3, 5, 6}
    for index, determinant, discriminant, factor in [(2, 3, 21, 3), (3, 6, 56, 1)]:
        def evaluate(b, c):
            if index == 2:
                a, d = 3*c-b, b
                assert a+3*b == 3*c+2*d
                e, f = a+b, 2*c+d
                norm = a*a+b*b+2*c*c+d*d
            else:
                a = 5*c-3*b
                assert a+3*b == 5*c
                e, f = a+b, 3*c
                norm = a*a+b*b+3*c*c
            return e, f, norm-e*f

        e1, f1, A = evaluate(1, 0)
        e2, f2, C = evaluate(0, 1)
        B = evaluate(1, 1)[2] - A - C
        assert abs(e1*f2-e2*f1) == determinant
        assert (A, B, C) == {2: (3, -9, 5), 3: (10, -24, 13)}[index]
        assert B*B-4*A*C == discriminant != isqrt(discriminant)**2
        # All residues modulo 3 and 7, and the possible factor 2 in the gcd.
        for b, c in product(range(42), repeat=2):
            e, f, delta = evaluate(b, c)
            assert delta == A*b*b+B*b*c+C*c*c
            assert (delta+(factor*c-2*b)**2) % 7 == 0
            if e % 3 == f % 3 == 0:
                assert (b-c) % 3 == (delta+c*c) % 3 == 0
            if gcd(b, c) == 1:
                assert determinant % gcd(e, f) == 0
                assert delta not in (0, gcd(e, f))
        print("Section 44: index", index, "form", (A, B, C), "discriminant", discriminant)


if __name__ == "__main__":
    diagonal_terms()
    ramified_forms()
    run(67)
    run(45)
    ramified_norms()
    run(2)
    run(3)
