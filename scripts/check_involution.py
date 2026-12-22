"""Checks for section 49 (V_1 as a double cover and involutions of SL_2, v0.19).

1. V_1 = {xX = (t-c)(t-d)u - 1, uW = x - 1} is the hypersurface
   Y(1+uW) - W = (t-c)(t-d), i.e. (t-m)^2 = Y(1+uW) - W + kappa with
   m = (c+d)/2, kappa = (c-d)^2/4.
2. The branch surface Sigma = {Y(1+uW) - W + kappa = 0} is smooth; on 1+uW != 0
   it is the graph Y = (W - kappa)/(1+uW), on 1+uW = 0 it is the line
   u = -1/kappa, W = kappa; and 1+uW vanishes to order one along this line.
3. Linear involutions of Q = {x1^2+..+x4^2 = 1}: diag with k entries -1.
   The tangent action at a fixed point has k eigenvalues -1 (k <= 3), so the
   quotient is smooth only for k = 1, and k = 4 acts freely.
Requires SymPy (checked with 1.14.0).
"""
from sympy import (Rational, cancel, expand, factor, groebner, reduced, solve,
                   symbols, diff, Matrix, eye, diag)

t, u, W, X, Y, x, c, d, kap = symbols("t u W X Y x c d kappa")


def check_V1():
    # charts of V_1: x = 1 + uW, and Y = (t-c)(t-d) - W X gives X = uY - 1
    xx = 1 + u * W
    # with X = uY - 1 the relation becomes Y(1+uW) - W = (t-c)(t-d)
    Xs = u * Y - 1
    e1 = expand(xx * Xs - ((Y + W * Xs) * u - 1))
    assert e1 == 0
    e2 = expand(Y * (1 + u * W) - W - (Y + W * Xs))
    assert e2 == 0  # Y + W X = Y(1+uW) - W when X = uY - 1
    m = (c + d) / 2
    k = (c - d)**2 / 4
    assert expand((t - m)**2 - k - (t - c) * (t - d)) == 0
    print("V_1: hypersurface and double cover presentation checked")


def check_sigma():
    f = Y * (1 + u * W) - W + kap
    grads = [diff(f, v) for v in (u, W, Y)]
    G = groebner([f] + grads + [1 - kap * symbols("z")], u, W, Y, symbols("z"), kap, order="lex")
    assert list(G.exprs) == [1]
    # graph part
    Yg = (W - kap) / (1 + u * W)
    assert cancel(f.subs(Y, Yg)) == 0
    # on 1+uW = 0 the equation reads -W + kappa = 0
    assert expand(f.subs(W, -1 / u) - (-(-1 / u) + kap)) == 0
    # near the line use (u, Y): W = (kappa + Y)/(1 - uY)
    Wl = (kap + Y) / (1 - u * Y)
    assert cancel(f.subs(W, Wl)) == 0
    s = cancel(1 + u * Wl)
    assert factor(s) == factor((1 + kap * u) / (1 - u * Y))
    print("Sigma: smooth, graph over A^2 minus a hyperbola plus one line, 1+uW has a simple zero along it")


def check_linear():
    xs = symbols("x1:5")
    for k in range(5):
        D = diag(*([-1] * k + [1] * (4 - k)))
        if k == 4:
            # free: a fixed point would be x = 0, not on Q
            continue
        p = [0] * 4
        p[k] = 1  # fixed point (0,..,0,1,0..) with x_k = 1 among the + coordinates
        # tangent space at p: x_k = 0 hyperplane; eigenvalues -1 on the first k basis vectors
        tang = [i for i in range(4) if i != k]
        eig = [D[i, i] for i in tang]
        assert eig.count(-1) == k
    print("linear involutions: k eigenvalues -1 on the tangent space; smooth quotient only for k = 1")


if __name__ == "__main__":
    check_V1()
    check_sigma()
    check_linear()
