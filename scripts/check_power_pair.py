"""二乗型 h=2 で二点とも極となる場合の整数条件の検査。Python 3 と SymPy を使用する。"""
from math import gcd
from fractions import Fraction as F
from sympy import divisors
from collections import Counter

def common():
    """両群が水平部と深く接触する場合。u, U はそれぞれ u1, u2。"""
    for u in [1, 2]:
        for U in [1, 2]:
            for d in range(1, 301):
                v = u + U * d
                if u >= U * d:
                    continue
                for L in range(3, 1 + (15 if u > U or v >= 54 * u else max(15, 2 * U * d * d // u))):
                    k = L - 2
                    for s, l in [(1, 2), (2, 1), (2, 3)]:
                        if v % 2 == 0 and (s == 2 or (L - 3) % v != 0):
                            continue
                        for a in [0] if s == 1 else range(6) if l == 1 else [1]:
                            for sig in [-3, -1, 1, 3] if s == 1 else [0] if l == 1 else [4]:
                                if l == 3 and L != 6:
                                    continue
                                if ((2 - 3 - sig) * L - 12 if s == 1 else (2 * a - 9) * L - 6 if l == 1 else (3 + 18 * a - 4 * sig) * L - 30) % v:
                                    continue
                                for m in divisors(u * (L - 2) + 2 * U * d):
                                    if m * d <= L * v:
                                        continue
                                    t = F(m * d, v) - L
                                    c = 1 if s == 1 else -a
                                    cc = -2 if s == 1 else F(k, 2) + a * L
                                    p = t * (s * L * (3 + sig) - l * l * cc) - s * L * k
                                    q = t * (s * (3 + sig) + l * l * c) - s * k - 2 * l
                                    if not p:
                                        assert q, (u, U, d, L, s, l, m, t)
                                        continue
                                    D = q / p
                                    if D < 1 or D % 1 or (D > 1 and D % 2) or D * k % s:
                                        continue
                                    D = int(D)
                                    S = s * (L * D - 1)
                                    E = S - l
                                    if E % v:
                                        continue
                                    C = int(cc * D + c)
                                    n = E // v
                                    if (l * C - 3 - sig) % v:
                                        continue
                                    B = m * d * n
                                    N = B + l * L
                                    if N % s or (N * C + 2) % S:
                                        continue
                                    if U == 1 and (l == 1 and C >= 3 or (k + gcd(k, 2) - 2) * D > 2):
                                        continue
                                    yield (u, U, d, L, s, l, D, a, sig, m, t, N, C, E)

def axis_degrees(L, s, l, k, j, g4, b4):
    """j と S の許容範囲を降下し、正の分母と D の条件を用いる。"""
    p = j * g4 - 4 * l * L
    q = 4 * j * l * l * k // s
    if p <= 0:
        return
    if L == 3:
        R = l * L * (q - p * j) * (g4 * q - (b4 - 4 * l * k) * p)
        if R:
            for v in divisors(abs(R)):
                if not (v + q) % p:
                    yield ((v + q) // p)
            return
        assert (s, l) == (2, 3) and j in (9, 54, 63)
        Dmax = 150
    else:
        Dmax = (6 * (j - l) + 2 * l) // (l * (k + gcd(k, 2) - 2))
    for D in range(1, Dmax + 1):
        if D > 1 and D % 2 or k * D % s:
            continue
        S = s * (L * D - 1)
        if S > j and p * S > q and (not l * L * (S - j) * (g4 * S - b4 + 4 * l * k) % (p * S - q)):
            yield S

def pairs():
    """第二群が中心に近い場合。切断数の検査前の組を列挙。"""
    for L in range(3, 40):
        k = L - 2
        for s, l in [(1, 2), (2, 1), (2, 3)]:
            ll = L // gcd(L, 2)
            for j in range((1 + l // ll) * ll, max(64 * L, 16 * L * l, 8 * k * L * l) + 1, ll):
                e2 = j - l
                for a in range(8 if l == 1 else 2) if s == 2 else [0]:
                    for sig in [0] if l == 1 else [-5, -3, -1, 1, 3] if l == 2 else [-2, 2, 4]:
                        g4 = 4 * (L * (4 + sig) - 2) - l * l * (2 * a * L + k if s == 2 else -8)
                        b4 = 4 * l * L + 4 * l * l * k // s
                        for S in axis_degrees(L, s, l, k, j, g4, b4):
                            if S <= j or S % s:
                                continue
                            A = S // s
                            if (A + 1) % L:
                                continue
                            D = (A + 1) // L
                            if D > 1 and D % 2 or k * D % s:
                                continue
                            e1 = S - j
                            C = k * D // 2 + A * a if s == 2 else 1 - 2 * D
                            G = S * (L * (4 + sig) - 2) - l * l * L * C - l * L
                            assert 4 * G == g4 * S - b4
                            if G <= 2 * l or G * e2 <= 2 * l * e1:
                                continue
                            den = j * G - l * L * e1
                            num = l * L * e1 * (G + l * k)
                            if den <= 0 or num % den:
                                continue
                            B = num // den
                            N = B + l * L
                            H = N - s * L
                            if H <= 0 or N % s or (N * C + 2) % S or (k * H + s * L * L) % S:
                                continue
                            rho2 = F(L * (4 + sig) - 2 - F(2 * l, e2), l * L)
                            rho = F(L * (4 + sig) - 2 - F(G, e1), l * L)
                            if e1 * rho % 1 or e2 * rho2 % 1 or B * rho % 1:
                                continue
                            if l > 1 and rho2 > F(sig, l - 1) and e2 % l:
                                continue
                            if l > 1 and rho > F(sig, l - 1) and (e1 % l or B % l):
                                continue
                            if l > 1 and rho < F(sig, l - 1) and e1 * rho % l:
                                continue
                            if l > 1 and rho2 < F(sig, l - 1) and e2 * rho2 % l:
                                continue
                            if l > 1 and rho < F(sig, l - 1) and B * rho % l:
                                continue
                            if F(L * L, A) + F(H, s) * (F(k, A) + F(2, L)) <= k * L - 1:
                                continue
                            if L >= 4 and (k + gcd(k, 2) - 2) * D - 2 > F(6 * e2, l):
                                continue
                            yield (s, l, L, D, a, sig, e1, e2, B, rho, rho2, G, N)

def cuts(r):
    """切断数 n1 を検査し、両微分の極位数の制約を課す。"""
    for s, l, L, D, a, sig, e1, e2, B, rho, rho2, G, N in r:
        k = L - 2
        A = L * D - 1
        S = s * A
        C = k * D // 2 + A * a if s == 2 else 1 - 2 * D
        H = N - s * L
        b = (N * C + 2) // S
        I = e1 * b - L * e1 * rho - 2
        assert not I % 1
        I = int(I)
        assert I == B * C - B * rho - e2 * rho * B / l - L
        for n in divisors(gcd(B, e1)):
            if n * rho % 1:
                continue
            u = e1 // n
            m = B // n
            if I % u and I % m:
                continue
            Pu = F(L * L, A) + F(H, s) * (F(k, A) + F(2, L))
            Ymax = F(3 * e2, l)
            lam = rho if l == 1 or rho <= F(sig, l - 1) else l * rho - sig
            if (I % u == 0 and gcd(m, I // u) == 1 or m == 1) and B * (F(2, e1) + lam / l) >= Pu:
                continue
            if (I % m == 0 and gcd(u, I // m) == 1 or u == 1) and e1 * (F(L, B) + lam / l) >= Ymax:
                continue
            yield (s, l, L, D, e1, e2, B, rho, rho2, n, u, m, I, Pu, Ymax)
if __name__ == '__main__':
    same = list(common())
    rows = list(pairs())
    survivors = list(cuts(rows))
    counts = Counter((x[:2] for x in rows))
    print('両群が深く接触', len(same))
    print('第二群が中心に近い場合の切断比較前', dict(counts))
    print('切断比較後', len(survivors))
    assert not same, same
    assert counts == {(2, 1): 13, (2, 3): 2}
    assert not survivors, survivors
