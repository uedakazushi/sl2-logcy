"""Finite checks for the three fixed-point arguments (Python 3, exact arithmetic)."""
from fractions import Fraction as F
from itertools import product
from math import prod


def diagonal():
    # Width estimate in the quartic case after XQ - kappa TB.
    for delta in (F(0), F(1, 5)):
        assert F(9, 20) * (5 - 3 * delta) < 4 * (F(7, 12) - F(11, 30) * delta)
    for i, j in product(range(51), repeat=2):
        d = 4 * i + 5 * j
        assert 20 * (i + j + d // 5) <= 9 * d
    # In the inverse case both Laurent faces are needed.
    for i, j, k in product(range(18), range(18), range(18)):
        a, b = i + 4 * k, j - k
        assert min(a, a + 4 * b) >= 0
        assert (a - 4 * max(0, -b), max(b, 0), max(-b, 0)) == (
            i + 4 * min(j, k), j - min(j, k), k - min(j, k))
    print("diagonal: two endpoints, graph degrees, inverse Laurent faces")


def third():
    # The three affine bounds for n_0/I in the last three cases.
    for J, p, end in [(2, 1, F(3, 2)), (3, 2, F(5, 2)), (3, 3, F(19, 6))]:
        m = 3 * (2 * p + 1) - 2 * J
        for s in (F(p), end):
            bound = max(s / (6 * p), (p + s / (2 * p)) / (3 + m), F(p, m + 2))
            assert bound <= (1 + s) / (5 + m)
    # Verify interval and allocation after factoring X^h0 (1-X)^k.
    count = 0
    for U, p, J in product(range(2, 8), range(1, 5), range(1, 12)):
        for A, B, rem in product(range(15), range(10), range(p * U)):
            zs = [z for z in range(min(B, A // J) + 1)
                  if B - z <= A - J * z + rem + p * U * z]
            if not zs:
                continue
            z0 = zs[0]
            assert zs == list(range(z0, zs[-1] + 1))
            for k, z in enumerate(zs):
                slots = A - J * z + rem + p * U * z0 + min(p * U, J - 1) * k
                assert 0 <= B - z <= slots
                count += 1
    print("third: degree bounds at six endpoints and", count, "allocations")


def cost(b, radices):
    # n_{j-1}-weighted sum of digits in reverse order.
    out, n = 0, prod(radices)
    for k in reversed(radices):
        n //= k
        b, digit = divmod(b, k)
        out += digit * n
    return out


def mixed():
    count = 0
    for depth in (2, 3, 4):
        for radices in product((2, 3, 4), repeat=depth):
            prev = radices[:-1]
            k, n = radices[-1], prod(prev)
            for a, exp, p in product(range(6), range(90), range(5)):
                u, digit = divmod(exp, k)
                M = u + p
                current = a + exp // (n * k) >= cost(exp, radices) + n * k * p
                def previous(z):
                    return a + (M - z) // n >= cost(M - z, prev) + n * (digit + k * z)
                assert previous(p) == current
                if previous(p) and p:
                    assert previous(p - 1)
                count += 1
    # Normal monomials in c,d over the two invariant linear forms.
    degrees = [i + 2 * j for i in range(2) for j in range(100)]
    assert sorted(degrees) == list(range(200))
    print("mixed: triangular change for", count, "indices, orbit degrees")


def plane_chain():
    # The table gives the character of each coordinate and the exponent
    # vectors of f, Y and Z.  Check both invariance and the full index.
    for index, weights, rows in (
        [(6, (1, 2, 3), [(0, 3, 0), (0, 0, 2), (1, 1, 1)])]
        + [(2*m, (1, 1, -2), [(0, 0, m), (0, 2, 1), (1, 1, 1)]) for m in range(3, 30)]
        + [(m, (1, -1, 0), [(0, m, m), (0, 0, 1), (1, 1, 1)]) for m in range(3, 30)]
    ):
        assert all(sum(a*b for a, b in zip(weights, v)) % index == 0 for v in rows)
        (_, a, b), (_, c, d), _ = rows
        assert abs(a*d-b*c) == index
    count = 0
    # Compute z_i upwards by differentiating each new polynomial.
    for m in range(5):
        for h in product(range(2, 6), repeat=m):
            for jumps in product((1, 2, 4), repeat=m):
                S, derivative, n, delta = 9, 0, 1, sum(jumps)-9
                budget = F(0)
                for ratio, drop in zip(h, jumps):
                    z = derivative+delta
                    budget += (S+delta)*F(ratio-1, n*ratio)
                    derivative += (ratio-1)*z
                    delta -= drop
                    n *= ratio
                assert S+delta == 0
                assert budget == S+F(derivative+delta, n)
                assert m-1 < budget
                count += 1
    print("plane: 55 covers and", count, "chains")


def new_endpoints():
    # Last inequalities in the two diagonal cases and the first jump.
    assert F(3, 13)*F(15, 8)*F(9, 4) < 1
    assert F(2, 13)*F(9, 5)*F(13, 4) < 1
    for delta in (F(2, 3), F(1)):
        for w in (1+delta, 4-2*delta):
            gap = F(8, 3)-w
            assert 3*(2+gap)*(1+delta) > (2+delta)*(F(4, 3)*w/(2-delta)+3*gap)
    for u, p, y, bound in [(4, 2, F(4, 7), F(1, 49)), (5, 1, F(5, 7), F(4, 49))]:
        assert (u-1-y)*(u-1-(1+y)/p)-(u+y+(1+y)/p) == bound
    print("diagonal bounds and first jump endpoints")


def norms_and_groups():
    count = 0
    for i, j in product(range(101, 201), range(101, 200)):
        e, epsilon = F(i, 100), F(j, 100)
        d = (2*epsilon if epsilon <= e else 2*e if 2*e >= 3 or epsilon == 2*e-1
             else e+epsilon)
        assert epsilon*(10+3*e-e**2)*(d+1-e) >= 2*(epsilon+2-e)*d*(epsilon+2)
        assert 2*(12-3*e) >= 10+3*e-e**2
        count += 1
    print("quadratic norm:", count, "rational pairs")
    # Monomial Phi, Psi on a diagonal cyclic cover, including negative degrees.
    from math import gcd
    count = 0
    for g, w, k, e, j in product(range(1, 10), range(1, 10), range(1, 6),
                                  range(-6, 7), range(6)):
        # t_* = t^g, R_* = t^w X^k, Q_* = t^e X^j.
        # Compute the order in the lattice quotient directly.
        order = next(b for b in range(1, g*k+1)
                     if (b*j) % k == 0 and (b*e - b*j//k*w) % g == 0)
        a = gcd(g, w)
        b = a//gcd(a, e)
        v = next(v for v in range(g//a) if (b*e-v*w) % g == 0)
        deg_phi, power_psi = k*g//a, b*j-k*v
        assert order == b*(deg_phi//gcd(deg_phi, power_psi))
        count += 1
    print("monomial field indices:", count, "lattice quotients")


def terminal_tests():
    # Small e, including the exceptional contact e=2-2 delta.
    count = 0
    for i in range(1, 12):
        d = F(i, 100)
        sigma = F(3, 2)-d
        for j in range(1, 101):
            e = 1+F(j, 100)
            width = 2*sigma if e == 2-2*d else e+sigma
            g = sigma*(10+3*e-e*e)
            ell = 2*sigma+F(3, 2)*(2-e)
            assert g > (4-d)*ell
            val = (width+1-e)*g-width*(4-d)*ell
            if e == 2-2*d:
                expected = d*(2*d-3)*(3*d-1)
            else:
                expected = (d*(2*d-5)*(4*d-1)+(d-1)*(2*d-3)*(e-1)
                            +(9+10*d-4*d*d)*(e-1)**2)/4
            assert val == expected and val > 0
            count += 1
    print("diagonal last two roots:", count, "rational pairs")

    # Third type U=5. Values at the extremal arguments in the three ranges.
    def boundary(t, y):
        s = 5/(1+t)
        return (s-1)*(5-y+t*(5-s))-(9+y)
    assert boundary(F(1), F(5, 6)) == F(1, 6)
    assert boundary(F(37, 32), F(5, 8)) == F(35567, 152352)
    assert boundary(F(30, 29), F(5, 6)) == F(44659, 605694)

    # Highest c term in the Laurent correction, elimination of a/(N-a).
    count = admissible = 0
    for q in range(2, 25):
        for l in range(q+1, 3*q+1):
            for r in range(2, 9):
                for pole in range((l-1)//q+1, (r*l-1)//q+1):
                    delta = r*l-pole*q
                    for n in range(1, 10):
                        for a in range(n+1):
                            count += 1
                            cost = delta*a + (pole*q-l+1)*(n-a)
                            if cost <= q*min(a, r*(n-a)):
                                admissible += 1
                                assert 0 < a < n
                                assert (r-1)*(delta+l-q) <= q-1
    assert admissible > 0
    print("Laurent coefficient:", count, "cases,", admissible, "admissible")

    # Denominator exception. Work with q times the fractional error.
    cases = sharp = 0
    charts = [(6, 3), (6, 4)]
    for L in range(3, 61):
        charts.extend([(L, 1), (2*L, 2), (2*L, 2*L-1)])
    for q, u in charts:
        for r in range(2, q+2):
            cases += 1
            e = (-r*u) % q
            if (r-1)*e > (r-1)*(q+u)-q+1:
                sharp += 1
                assert u in (1, 2) and q % u == 0
                assert e == q-r*u and (r*r-1)*u+1 < q
    assert sharp
    print("strict denominator bound:", cases, "cases,", sharp, "exceptions")

    # Numerical consequences of the h-derivative and the quadratic shear.
    cases = sharp = 0
    for q in range(2, 61):
        for l in range(q+1, 5*q+1):
            for k in (2, 3, 4):
                for e in range((k-1)*l//q+1, (k*l-1)//q+1):
                    cases += 1
                    w = k*l-e*q
                    if k*(2*l-q) < 2*(w+l-1):
                        sharp += 1
                        assert k == 2 and e == (l-1)//q+1
                        assert 2 <= l % q < q
    assert sharp
    print("equal off-diagonal degrees:", cases, "cases,", sharp, "quadratic")

    # Lower bound on the order at the collision versus degree minus
    # the order at the origin. No rounding of rational endpoints.
    cases = 0
    for K in range(1, 17):
        for q in range(3, 81):
            for v in range(2, q):
                tau = (2*K-2)*q+v-1
                theta = F(K-1, K+1)
                lower = ((q-v)*theta+v)/(tau+q+2*v)
                upper = F(tau, tau+3*q)-theta
                assert lower > upper
                assert upper == F((K-1)*q+2*v-2, (K+1)*((2*K+1)*q+v-1))
                cases += 1
    print("two-root collision:", cases, "strict rational bounds")
    # Verify the substitution from ad-bc=1 and the two roots.
    import sympy as sp
    d, h, lam, kap, z1 = sp.symbols("d h lam kap z1", nonzero=True)
    for K in range(1, 8):
        c = d**K*h
        z = d**(K-1)*z1
        a = (1+c*(kap*c+z))/d
        w1 = d**(2-2*K)*(a-kap*d**K*z/lam)
        assert sp.expand(w1-h*z1+kap*d*(z1-lam*h**2)/lam-d**(1-2*K)) == 0
        diff = (w1-d**(1-2*K)).subs(z1, lam)-lam
        assert sp.expand(diff - (h-1)*(kap*d*(h+1)+lam)) == 0
    print("collision substitution and two roots: K=1..7")


def contact_tests():
    from math import gcd
    # Count lattice points in the triangle used in the normalization estimate.
    count = 0
    for s, t in product(range(1, 14), repeat=2):
        if gcd(s, t) != 1:
            continue
        for mult in range(1, 8):
            u = s*t*mult
            size = sum((u-i*s+t-1)//t for i in range(t*mult))
            assert 2*s*t*size == u*(u+s+t-1)
            count += 1
    print("delta triangles:", count)

    # Check the strict estimates on the first face and the possible
    # conic on the wall. The restrictions on the chart precede the test.
    cases = wall = 0
    pairs = [(6, 3), (6, 4)]
    for q in range(6, 43, 2):
        pairs.extend([(q, 2), (q, q-1)])
    for K in range(1, 9):
        for q, v in pairs:
            if K == 1 and v == 2 and q > 6:
                continue
            rho = F(v, q)
            N = 2*K+1
            for m in range(4, 22):
                for e in range(1, m-2):
                    alpha = F(e, m-2)
                    if alpha <= rho:
                        continue
                    A = K-F(1, 2)+alpha
                    B = K-1+2*alpha
                    S = alpha-rho
                    V = 2*A+F(v-1, q)
                    assert A*B-S*V > 0
                    assert B*(V-B) < 3*(A*B-S*V)
                    assert V < min(3*B, A+2*B, 2*A+B)
                    assert 4*S < 2*A
                    if 2*A < m*S < V:
                        assert 1 <= (e-2*K+1)*q-m*v <= v-2
                        assert m > 6
                    cases += 1
            s, t = q-v, N*q+v-1
            if (K,v) != (1,2):
                assert F(q*N,s) > 5
                if N*q//s == 5:
                    assert K == 2 and v == 2 and q > 12
                if N*q//s == 6 and not (K == 2 and v == 2 and q >= 8):
                    assert (K,q,v) == (1,6,3)
                pure = 2*(1-rho)*(N+rho)/((K+1)*N)
                assert (N+1)*pure < N-rho and pure < 1
            if F(1,2) <= F(v-1,q):
                assert F(q*(2*N+1),2*s) > 10
                mixed = (F(1,K+1)+F(1,K))*(1-rho)*(N+rho)/(N+F(1,2))
                assert mixed < 1-rho/(K+1)
            for n in range(3, 101):
                w = F(n*N*q,2)
                if n == 3 and K == 1:
                    assert w > max(3*s, s+t)
                else:
                    assert w*(w-s-t+gcd(s,t)) > s*t*(n-1)*(n-2)
                wall += 1
    print("contact bounds:", cases, "first faces,", wall, "genus bounds")


def width_tests():
    import sympy as sp
    d, c, z, k, P, R, sigma, beta, h, lam = sp.symbols(
        "d c z k P R sigma beta h lam")
    a = (1+c*z+k*c**2)/d
    W = a-P*z-sigma*c-R
    x = c-d*P
    y = z+k*(c+d*P)-sigma*d-beta
    R0 = 1+k*(d*P)**2-(sigma*d+beta)*d*P-d*R
    assert sp.expand(d*W-beta*c-x*y-R0) == 0
    for K, end in ((1,6), (2,5), (2,6)):
        zz = sum(lam**(i-1)/k**(i-2)*h**i*d**(K+1-i)
                 for i in range(2,end+1))
        ww = sp.expand(a.subs({c:d**K*h, z:zz})-k/lam*d**K*zz)
        assert sp.expand(ww-1/d-lam**(end-1)*h**(end+1)
                         *d**(2*K-end)/k**(end-2)) == 0
    count = 0
    for N in range(1,65):
        for excess in range(3*N//7+1):
            # p = excess/3 and 3*nprime = 3*N+offset
            for offset in range(excess+1):
                for j in range(excess//3+1):
                    room = 3*N+offset-3*j
                    # 4*b <= 3*(nprime-j)+p
                    b = (3*room+excess)//12
                    left = 3*N+offset-2*j-room//3-b-N
                    assert 12*left >= 3*N-2*excess
                    assert 24*left > 3*N+excess
                    count += 1
    print("Laurent width:", count, "bounds and 4 identities")


def shifted_tests():
    import sympy as sp
    u, y = sp.symbols('u y')
    for n in range(1, 6):
        g = sum((i + 1) * y**i for i in range(n + 1))
        h = g.subs(y, u*y)
        a = sp.resultant(g, g.diff(y), y)
        assert a and sp.expand(sp.resultant(h, h.diff(y), y) - u**(n*n)*a) == 0
    faces = widths = 0
    for K, m in product(range(1, 9), range(5, 51)):
        for e in range(1, m-2):
            t = F(e, m-2)
            for r0, eps, rho in ((F(1,2), F(1,2), F(2,3)), (0, 1, F(5,6))):
                if (not r0 and K < 2) or t <= rho or 2*K-1-e+r0*m <= -eps:
                    continue
                A, B = K-F(1,2)+t, K-1+2*t
                S, V = t-r0, 2*A+eps
                assert S < A and 2*S <= B and 4*S < 2*A
                assert V < min(3*B, A+2*B, 2*A+B)
                assert 0 < B*(V-B) < 3*(A*B-S*V)
                faces += 1
    for L in range(2, 15):
        for M, n, i in product(range(1, 2*L-1), range(2, 11), range(11)):
            D2 = 2*M*n+i
            upper = ((2*n-1)*D2-2*M*n*n)//L
            for S in (F(1,2), F(1)):
                if S == 1 and (L < 4 or M < 2):
                    continue
                T = M+S
                w = (D2//(2*S)+1)*S
                assert w*(w-T)/(S*T) > upper, (L,M,n,D2,S)
                widths += 1
    print("shifted: resultant 5, faces", faces, "widths", widths)


def second_width_tests():
    pairs = cases = 0
    for L in range(4, 36):
        for t in [0, *range(2, L)]:
            minimum = F(L*L+L*t-t*t, 2*L-t)
            assert minimum >= F(L+t, 2)
            for m in range(1, 21):
                for a in range(m+1):
                    assert t*m + max((L-t)*a, L*(m-a)) >= minimum*m
                    pairs += 1
            if not t or L < 5:
                continue
            sigma = 1-1/minimum
            assert sigma*L/2-1 > (1-sigma)*t
            assert sigma*t >= t-1
            for n, extra in product(range(2, 9), range(13)):
                D = n*t+F(extra, 2)
                w = int(sigma*D)+1
                upper = int(F(2, L)*((2*n-1)*D-t*n*n))
                assert F(w*(w-t), t) > upper
                cases += 1
    # L=4, t=2. The graph factor has A=4, B=2, P=1, and order 2.
    assert F(4,4) + F(2,3) + F(1,3) == 2
    for i, j in product(range(-16, 17), range(17)):
        A, B, P = 4*i+2*j, -4*i+2*j, i+j
        assert 8*P == 3*A+B
    for D in range(1, 101):
        for m in range(3*D//10+1):
            assert F(D,4)+F(D,3)+F(D-m,6) <= D-m
    print('second width: denominator', pairs, 'resultant', cases)


def edge_determinant_tests():
    import sympy as sp
    # Test the two presentations on a nonreduced filtered algebra of length six.
    # This is a test of the algebra, with no ambient isomorphism assumed.
    x, y, u = sp.symbols("x y u")
    B = x**3 - sp.Rational(16, 3)*x + sp.Rational(10, 3)
    f = 2*x*y + B
    g = 1+y*y+y*(x*x-sp.Rational(7, 2))
    Q = sp.Poly(sp.resultant(g, f, y), x, domain=sp.QQ).monic()
    assert Q.degree() == 6 and Q.gcd(Q.diff()).degree() > 0
    def mod(a):
        return sp.Poly(a, x, domain=sp.QQ).rem(Q).as_expr()
    Y = mod(-sp.invert(2*x, Q.as_expr(), x)*B)
    def vec(a):
        z = sp.Poly(mod(a), x)
        return sp.Matrix([z.nth(i) for i in range(6)])
    def poly(c):
        return sum(v*u**i for i, v in enumerate(c))
    def div(a, p):
        return sp.Poly(a, u, domain=sp.QQ).exquo(p).as_expr()
    def red(a, p):
        return sp.Poly(a, u, domain=sp.QQ).rem(p).as_expr()
    for t in (0, sp.Rational(1, 2), 1):
        U = y+t*x*x+x
        Ux = U.subs(y,Y)
        powers = [sp.Integer(1)]
        for i in range(6):
            powers.append(mod(powers[-1]*Ux))
        basis = sp.Matrix.hstack(*map(vec,powers[:6]))
        inv = basis.inv()
        p = sp.Poly(u**6-poly(inv*vec(powers[6])), u, domain=sp.QQ)
        assert p.gcd(p.diff()).degree() > 0
        r, s = (poly(inv*vec(z)) for z in (x,Y))
        last = [div(a.subs({x:r,y:s}),p) for a in (f,g,u-U)]
        # After restriction the first two columns are ordinary partials.
        M = sp.Matrix([f,g,u-U]).jacobian([x,y]).subs({x:r,y:s})
        det = red(M.row_join(sp.Matrix(last)).det(),p)
        mi = sp.invert(det, p.as_expr(),u)
        assert sp.degree(mi,u) == 3
        low = (1,x,x**2,Y,x*Y)
        for a in low:
            assert red(mi*poly(inv*vec(a)),p).coeff(u,5) == 0
        assert red(mi*u**2,p).coeff(u,5) != 0
    print("length six with a repeated root: inverse determinants of degree three checked")


def section_bound_tests():
    from math import comb
    # Test the integral reweighting at the first length above the bound.
    checked = 0
    for K in range(1, 31):
        assert 2*comb(2*K+1, K) == comb(2*K+2, K+1)
        for j in range(1, 11):
            for i in range(K+1):
                if j == 1 and i:
                    continue
                M = j*(K+1)-i
                L = comb(M+K, K)+1
                q = 2*L
                n = j*(K*q+q-1)-i*q
                deg = [(n+a*q)//(q-1) for a in range(K+1)]
                assert all(z <= M+a for a,z in enumerate(deg))
                assert prod(deg[1:]) < L*prod(range(1,K+1))
                checked += 1
    print('section bounds:', checked, 'cases and 30 half-length identities')


def section_face_tests():
    import sympy as sp
    A, j, K = sp.symbols('A j K')
    M = j*A-K
    lhs = (A-1)*(M-K-1)-(A-K)*(j*A+1)
    assert sp.expand(lhs-((j*(K-1)-2*(K+1))*A+3*K+1)) == 0

    # Compare the graph coefficients with the remainder of polynomial
    # multiplication, without solving the common-zero equations.
    s, delta = sp.symbols('s delta')
    count = 0
    for K in range(1, 4):
        # Keep coefficients generic, including the one at infinity.
        H = sp.symbols('h0:'+str(K+1))
        U = sum(h*s**(a+1) for a, h in enumerate(H))
        for j in range(2, 5):
            B = sp.Poly(U**j, s)
            for i in range(K+1):
                M = j*(K+1)-i
                # Coefficients of U^j/(1-delta U) by formal division.
                terms = []
                for k in range(M+K+1):
                    terms.append(B.nth(k)+delta*sum(
                        H[a]*terms[k-a-1] for a in range(min(k,K+1))))
                # Modulo the K coefficients above M, compute the residual
                # via convolution.  Last degree must give delta*H_K*F_0.
                for k in range(M+1,M+K+2):
                    rem = B.nth(k)+delta*sum(
                        H[a]*terms[k-a-1] for a in range(k-M-1,K+1))
                    if k == M+K+1:
                        assert rem == delta*H[K]*terms[M]
                    else:
                        expected = terms[k]-delta*sum(
                            H[a]*terms[k-a-1] for a in range(k-M-1))
                        assert sp.expand(rem-expected) == 0
                count += 1
    print("first face: symbolic slope identity and", count, "graph remainders")


def section_potential_tests():
    import sympy as sp
    from math import comb
    # Universal signs on the first face (X,Y are nonnegative).
    h,m,X,Y = sp.symbols("h m X Y")
    R = lambda i: (i+1)*prod((m-t)/(h*(m-i)+t+1) for t in range(i))
    num = sp.together(R(3)-2*R(1)*R(2)+R(1)**3).as_numer_denom()[0]
    coeffs = sp.Poly(num.subs({h:X+2,m:X+Y+3}),X,Y)
    assert coeffs.coeff_monomial(1) > 0 and min(coeffs.coeffs()) > 0
    N,s = X+4,Y+2
    for eps in [0,1]:
        M,a = N*s+eps-1,s-1
        diff = (N-1)*(M-3*a)*(M-3*a-1)-(N-2)*(M-2*a)**2
        assert max(sp.Poly(diff,X,Y).coeffs()) < 0
    # Conic comparison: no other integer values are possible.
    pairs = [(n,w) for n in range(1,9) for w in range(1,23)
             if 5*n < 2*w and 5*w <= 14*n]
    possible = []
    for n,w in pairs:
        upper = 2*((2*w-3*n-1)//2)
        if 8*w*(w-7) <= 7*upper*(upper-4):
            possible.append((n,w))
    assert possible == [(3,8)]
    # Extraction of the three coefficients and the primitive, term by term.
    x,y = sp.symbols("x y")
    for m in range(16):
        for e in range(m+3):
            def coeff(i):
                return (comb(m,e-i)*x**(e-i)*y**(m-e+i)
                        if 0 <= e-i <= m else 0)
            phi = (sp.Rational(comb(m+1,e),m+1)*x**e*y**(m+1-e)
                   if e <= m+1 else 0)
            assert sp.expand(sp.diff(phi,x)-coeff(1)) == 0
            assert sp.expand(sp.diff(phi,y)-coeff(0)) == 0
            assert sp.expand(sp.diff(coeff(2),y)-sp.diff(coeff(1),x)) == 0
    print("potential: two symbolic signs, conic bounds and coefficients through 15")


def section_period_tests():
    import sympy as sp
    u,Y,h,p,t,z,A,b = sp.symbols("u Y h p t z A b")
    X,Z,f = u*(1+u*Y+2*h),u*Y+h,h*(1+h)
    assert sp.expand(Z*(1+Z)-X*Y-f) == 0
    assert sp.Matrix([X,Y,Z]).jacobian([u,Y,h]).det().expand() == sp.diff(f,h)
    # On the cylinder Y=t p(u), f=(1-t)p(u)w with w=sk.
    w = sp.Symbol("w")
    assert sp.cancel(sp.Matrix([t*p,(1-t)*p*w]).jacobian([t,w]).det()
                     /((1-t)*p*w)-p/w) == 0
    # The primitive on the cubic zero scheme, including a translation.
    R = (u-A)**4/4-b*(u-A)
    assert sp.expand(sp.diff(R,u)-((u-A)**3-b)) == 0
    assert sp.rem(R+3*b*(u-A)/4,(u-A)**3-b,u) == 0
    # Coefficient of the interpolating cylinder for each monomial c^m d^{-e}.
    for K in range(1,6):
        H = sp.symbols("H0:"+str(K+1))
        C = sum(H[i]*z**(K-i) for i in range(K+1))
        power = sp.Poly(1,z)
        for m in range(5):
            nxt = power*sp.Poly(C,z)
            for e in range((m+1)*K+2):
                psi = nxt.nth(e)/sp.Integer(m+1)
                for i in range(K+1):
                    rhs = power.nth(e-K+i) if e >= K-i else 0
                    assert sp.expand(sp.diff(psi,H[i])-rhs) == 0
            power = nxt
    print("period: chart, cylinder, cubic and coefficient tests for K=1..5")


def edge_tests():
    import sympy as sp
    from math import comb
    # Weighted initial equations of the central fibre for lambda=kappa=1.
    # Count standard monomials directly, without using the length formula.
    for K in range(1, 4):
        h = sp.symbols('h0:'+str(K+1))
        jet = []
        for i in range(2*K):
            a = sum(h[j]*h[i-j] for j in range(K+1) if 0 <= i-j <= K)
            a += sum(h[j]*jet[i-1-j] for j in range(min(i, K+1)))
            jet.append(sp.expand(a))
        eq = jet[K:] + [h[K]**2+h[K]*jet[K-1]]
        gb = sp.groebner(eq, *h, order='grevlex', domain=sp.QQ)
        assert gb.is_zero_dimensional
        lead = [p.LM(order=gb.order).exponents for p in gb.polys]
        current = {(0,)*(K+1)}
        count = 0
        while current:
            count += len(current)
            new = set()
            for a in current:
                for i in range(K+1):
                    b = a[:i] + (a[i]+1,) + a[i+1:]
                    if not any(all(x >= y for x, y in zip(b, t)) for t in lead):
                        new.add(b)
            current = new
        assert count == comb(2*K+2, K+1)
        # Reciprocal of 1-sH(s). Its nth coefficient represents the other class.
        n = K+1
        e = [sp.Integer(1)]
        for i in range(1,2*n+1):
            e.append(sp.expand(sum(h[j]*e[i-1-j] for j in range(min(i,n)))))
        assert all(gb.reduce(e[i])[1] == 0 for i in range(n+1,2*n+1))
        for cls in (-h[K], e[n]):
            t = sp.Integer(1)
            for i in range(n):
                t = gb.reduce(sp.expand(t*cls))[1]
                assert t != 0
            assert gb.reduce(sp.expand(t*h[0]))[1] == 0
        if K == 1:
            b, e2 = -h[1], e[2]
            point = gb.reduce(sp.expand(b*b))[1]
            assert point != 0 and gb.reduce(sp.expand(e2*e2))[1] == point
            assert gb.reduce(sp.expand(b*e2))[1] == 0
            for t in (0, sp.Rational(1, 2), 1):
                sq = gb.reduce(sp.expand(((1-t)*b-t*e2)**2))[1]
                assert sq == ((1-t)**2+t**2)*point and sq != 0
            # The nodal graph at p0=beta=1 has contact through order 8.
            x, v = sp.symbols('x v')
            psi = sp.series(x/sp.sqrt(1-x), x, 0, 8).removeO()
            assert psi.coeff(x, 2) == sp.Rational(1, 2)
            g = sp.expand((1-x)*(v+psi)**2-x**2)
            assert min(i+8*j for i,j in sp.Poly(g, x, v).monoms()) == 9
            print("central fibre K 1: three squares and nodal contact 9/4 checked")
        print("central fibre K", K, "length", count, "both top powers nonzero")
    x, c, k, lam, eta, mu, b1, b2, b3 = sp.symbols('x c k lam eta mu b1 b2 b3')
    B = mu*x**3+b1*x**2+b2*x+b3
    D = sp.resultant(k*c**2+(lam*x**2+eta)*c+1, 2*lam*x*c+B, c)
    assert sp.expand(D-(k*B**2-2*lam*x*(lam*x**2+eta)*B+4*lam**2*x**2)) == 0
    assert sp.expand(D.coeff(x,6)-mu*(k*mu-2*lam**2)) == 0
    for q in range(6, 1002, 2):
        S = F(5,9) if q==6 else F(1,2)
        eps = 1-F(2,q)
        assert (S-F(1,q))*(q+3) >= 3+eps-F(2,q)
        assert 4*S+3+eps < 6
    for n, D2 in product((2,3),range(4,8)):
        if 2*n <= D2:
            assert ((2*n-1)*D2-2*n*n)//3 < F((D2+1)*(D2-3),4)
    # Verify the polynomial positivity arguments for the next denominator.
    u,v = sp.symbols('u v', nonnegative=True)
    for L, t in ((u+v+7,u+4),(u+6,u+4),(u+6,u+5)):
        ell = L+1
        a = ell/(ell+L-t)
        b = 1/L+1/ell
        sigma = 1-2/(L*a) if L==u+v+7 else 1-2*(L*a+t)/(L*a*(2*t+(L-t)*a))
        T = t-1
        for val in (sigma-b, sigma*(2*sigma-T/t)-b*T/t,
                    sigma/b-1-T+sigma*t, sigma*t-t+2, sigma*L*((2 if t==u+5 else 1)*ell+t)/(L+ell)-T):
            for poly in sp.fraction(sp.cancel(val)):
                P = sp.Poly(poly,u,v)
                assert P.eval({u:0,v:0})>0 and min(P.coeffs())>=0
    print('edge: central resultant, 498 cutoffs, 6 small widths, 15 signs')


def edge_pole_tests():
    # Truncation detects a geometric progression, including its last step.
    import sympy as sp
    d, c, x, y, alpha = sp.symbols("d c x y alpha")
    for m in range(1, 10):
        P = sum(c**m*(alpha/d)**e for e in range(m+2))
        assert sp.expand((d-alpha)*P-d*c**m+c**m*alpha**(m+2)/d**(m+1)) == 0
        potential = sum(sp.binomial(m+1,e)*x**e*y**(m+1-e)*alpha**e
                        for e in range(m+2))/(m+1)
        assert sp.expand(potential-(y+alpha*x)**(m+1)/(m+1)) == 0
    # q*W/I versus q times the maximum loss per c-degree.
    count = 0
    for L in range(3, 32):
        q = 2*L
        for v in (2, q-1):
            for m in range(2, 4*q+1):
                for Nq in range(m*v-q, 0, -q):
                    for gap in range(5):
                        A = (v-2 if not gap else v+q*(gap-1)) + min(Nq,L)
                        assert m*A > Nq+q*gap+v-1
                        count += 1
    # c=d^(1/2)x,b=d^(-1/2)z. On a fixed p-h ray only the
    # highest total degree needs the bound, because ad=1+bc.
    for p,h in product(range(25),repeat=2):
        for t in range(1,51):
            if 2*min(p,h) >= t+p-h:
                assert p+h >= t and 2*h >= t
    print("edge poles: 9 truncations, half-weight rays, strict bounds",count)


def section_orbit_tests():
    # Number of conjugates, and the two bounds for rD in the proof.
    from math import gcd
    import sympy as sp
    checks = 0
    for r in range(2, 101):
        for k in range(2, 3*r+1):
            if k % r:
                assert (k-1)*(r-gcd(r,k)) > 1
        for extra in range(1, 11):
            if extra*(r-1) <= r:
                assert extra == 1 or (r,extra) == (2,2)
        for N in range(r, r+8):
            if N < 3:
                continue
            for M in (N+1,N*2,N*3,N*5) if r == N else (4,5,11,1000):
                for m in range(r-1,r+4):
                    # m = rD. r*b = M*(m-1)+1.
                    rb = M*(m-1)+1
                    if rb % r or (rb-r*(M-1))*(N-1) > M*r:
                        continue
                    assert m <= r
                    if r == N:
                        assert m != r-1
                    checks += 1
    B,H,C,k,T,A,b = sp.symbols("B H C k T A b")
    expr = (A*B-b*T)**2-k**2*A**2*C
    assert sp.expand(expr - A**2*(B**2-k**2*C-T*H)
                     - T*(A**2*H-2*b*A*B+b**2*T)) == 0
    p,u,v,w,z,t = sp.symbols("p u v w z t")
    A1,A2 = 1+p*(u-v),1+p*(u-w)
    assert sp.expand(A1*(z-t) - (A1*z-A2*t) - (A2-A1)*t) == 0
    for M in range(15,5000,10):
        d = (M-3)//2
        assert 2*d == M-3 and 5 < d < M-5
    print("section orbits: bounds",checks,"two reductions, odd multiples of five")


def repeated_edge_tests():
    import sympy as sp
    u, v, w = sp.symbols('u v w')
    count = 0
    for z, h, c0 in [(1,v+4,2), (2,v+3,2), (3+w,v+2,1)]:
        r = 2+u
        t, L = r+h, r+h+z
        ell = L+r
        # A = L*ell. Write sigma = S/A, B = B0/A, a = ell/(ell+z).
        A = L*ell
        S = A-(r+1)*(ell+z)
        B0 = ell+L
        signs = [S-B0, S*(2*t*S-h*A)-B0*h*A,
                 S*L*(c0*ell+t)-h*A*(L+ell)]
        if c0 == 2:
            signs.append(2*ell*t*S-h*(ell*(A-ell)+A*t))
        for expr in signs:
            P = sp.Poly(expr, u, v, w)
            assert P.eval({u:0,v:0,w:0})>0 and min(P.coeffs())>=0
            count += 1
    terminal = set()
    for K in range(6, 201):
        L = K+1
        indices = {2}
        for r in range(2, L-4):
            if r in indices:
                indices.update((r+1, r+2))
        for r in indices:
            if r > L-5:
                assert L-4 <= r <= L-3
                terminal.update((b-r, i) for b in range(r+1,L)
                                for i in range(1,L-b))
    assert terminal == {(1,1),(2,1),(1,2)}
    print("repeated edge: polynomial signs", count, "terminal", sorted(terminal))


if __name__ == "__main__":
    diagonal()
    third()
    mixed()
    plane_chain()
    new_endpoints()
    norms_and_groups()
    terminal_tests()
    contact_tests()
    width_tests()
    shifted_tests()
    second_width_tests()
    edge_tests()
    edge_determinant_tests()
    section_bound_tests()
    section_face_tests()
    section_potential_tests()
    section_period_tests()
    edge_pole_tests()
    section_orbit_tests()
    repeated_edge_tests()
