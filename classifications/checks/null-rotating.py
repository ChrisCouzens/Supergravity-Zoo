"""Ungauged null class with a != 0.

build(): H = 1 and a rigid rotation a = (gamma/2)(-x2, x1, 0), for which (4.18) holds and
(4.21) gives nabla^2 F = gamma^2/3; F = gamma^2 r^2/18 plus a random harmonic quadratic. Tests the
du ^ dx term of the field strength and the antisymmetric W_[ij] term. (The special harmonic part
F = gamma^2 [(x1^2+x2^2)/36 + x3^2/9] gives the maximally supersymmetric plane wave.)

extra(): H = 1 + P/r and a = c(u) z_hat / H^3, which satisfies (4.18) because H^3 a is curl-free.
Here F has no closed form, so we use that the field equations are linear in F: every component
except E_uu must vanish for any F, and E_uu must equal kappa (nabla^2 F - S) with S the right-hand
side of (4.21) built from W_ij = D_u H delta_ij - H nabla_j a_i and D_u = d_u - a.nabla.
"""
from zoo.helpers import *

PARAMS = {'gamma': rr('0.3', 2), 'h1': rr(-1, 1), 'h2': rr(-1, 1)}
COORDS = {u: rr(0, 3), v: rr(0, 3), x1: rr(-2, 2), x2: rr(-2, 2), x3: rr(-2, 2)}
SUPERCHARGES = 4

def null_metric(H, a, Fc):
    """ds^2 = -H^{-1}(F du^2 + 2 du dv) + H^2 (dx + a du)^2 on (u, v, x1, x2, x3)."""
    g = sp.zeros(5)
    g[0, 0] = -Fc / H + H**2 * sum(ai**2 for ai in a)
    g[0, 1] = g[1, 0] = -1 / H
    for i in range(3):
        g[0, 2 + i] = g[2 + i, 0] = H**2 * a[i]
        g[2 + i, 2 + i] = H**2
    return g

def build(p):
    G = p['gamma']
    a = [-G / 2 * x2, G / 2 * x1, 0]
    Fc = G**2 * (x1**2 + x2**2 + x3**2) / 18 + p['h1'] * (x1**2 - x2**2) + p['h2'] * x1 * x3
    A = [G / (2 * s3) * x3, 0, 0, 0, 0]
    return [u, v, x1, x2, x3], null_metric(1, a, Fc), A, None

def extra(Rn):
    from zoo.check import check_point
    P = rr('0.3', 2)(Rn)
    xs = [x1, x2, x3]
    rad = sp.sqrt(x1**2 + x2**2 + x3**2)
    H = 1 + P / rad
    cu = 1 + sp.sin(u) / 3
    a = [0, 0, cu / H**3]
    A = [0, 0, s3 / 2 * P * x3 * (-x2) / (rad * (x1**2 + x2**2)), s3 / 2 * P * x3 * x1 / (rad * (x1**2 + x2**2)), 0]
    Du = lambda e: sp.diff(e, u) - sum(a[i] * sp.diff(e, xs[i]) for i in range(3))
    W = [[Du(H) * (1 if i == j else 0) - H * sp.diff(a[i], xs[j]) for j in range(3)] for i in range(3)]
    Wii = sum(W[i][i] for i in range(3))
    sym = sum(((W[i][j] + W[j][i]) / 2)**2 for i in range(3) for j in range(3))
    asym = sum(((W[i][j] - W[j][i]) / 2)**2 for i in range(3) for j in range(3))
    S = 2 * H**2 * Du(Wii) + 2 * H * sym + sp.Rational(2, 3) * H * asym
    X = [u, v, x1, x2, x3]
    pt = [rr(0, 3)(Rn), rr(0, 3)(Rn), rr('0.3', 2)(Rn), rr('0.3', 2)(Rn), rr('0.3', 2)(Rn)]
    out = []
    Es = {}
    for name, Fc in [('0', 0), ('x1^2', x1**2), ('x1^2+x2^2', x1**2 + x2**2)]:
        best = None
        for sig in (1, -1):
            E, M = check_point(X, null_metric(H, a, Fc), A, None, pt, sig, full=True)
            mres = max(abs(m) for m in M)
            if best is None or mres < best[1]:
                best = (E, mres)
        E, mres = best
        Es[name] = E
        out.append(mres)
        out.append(max(abs(E[i][j]) for i in range(5) for j in range(5) if (i, j) != (0, 0)))
    kappa = (Es['x1^2'][0][0] - Es['0'][0][0]) / 2
    out.append(abs((Es['x1^2+x2^2'][0][0] - Es['0'][0][0]) - 4 * kappa))       # linearity in F
    Snum = sp.N(S.subs(dict(zip(X, pt))), 60)
    out.append(abs(-Es['0'][0][0] / kappa - Snum))                             # E_uu = kappa (lap F - S)
    return max(out)
