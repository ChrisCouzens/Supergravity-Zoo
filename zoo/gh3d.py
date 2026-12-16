"""Multi-centre Gibbons-Hawking solutions with centres anywhere in R^3 (no axial symmetry needed
beyond the triholomorphic U(1) along psi). Same construction as zoo/gh.py, in Cartesian coordinates
(t, x, y, z, psi):

    H = h0 + sum h_j/r_j, etc.;  curl chi = grad H;  curl xi = -grad K;
    curl omega_hat = H grad M - M grad H + 3/2 (K grad L - L grad K) = sum_j D_0j grad(1/r_j)
                     + sum_{i<j} D_ij [(1/r_i) grad(1/r_j) - (1/r_j) grad(1/r_i)].

For each pair i < j we use coordinates adapted to the line through x_j and x_i (n = (x_i - x_j)/d):

    Omega_ij = P_ij + (M_i - M_j + 1)/d,  P_ij = -(u.w)/(r_i r_j d) dphi',  M_i = cos(theta'_i) dphi',

with u = x - x_i, w = x - x_j and phi' the angle around that line. Omega_ij has no Dirac string at all,
and curl Omega_ij = pair source + (grad(1/r_i) - grad(1/r_j))/d. What remains is a monopole of
strength E_k at each centre (written with a vertical string). Regularity - no Dirac-Misner strings -
is E_k = 0 for every centre: these are the bubble equations for arbitrary positions.
"""
import sympy as sp
from zoo.helpers import t, ps, s3

X3 = sp.symbols('x y z', real=True)

def _vec(p):
    return sp.Matrix([sp.sympify(c) for c in p])

def _dphi_around(n, base):
    """1-form d(phi) around the line through `base` with unit direction n, as Cartesian components."""
    x = sp.Matrix(X3) - base
    c = n.cross(x)
    rho2 = c.dot(c)
    return [c[i] / rho2 for i in range(3)]

def pieces(data):
    P = [_vec(p) for p in data['centres']]
    N = len(P)
    r = [sp.sqrt((sp.Matrix(X3) - p).dot(sp.Matrix(X3) - p)) for p in P]
    co = lambda key: [sp.sympify(data[key][0])] + [sp.sympify(c) for c in data[key][1]]
    h, k, l, m = co('H'), co('K'), co('L'), co('M')
    fn = lambda cs: cs[0] + sum(cs[j + 1] / r[j] for j in range(N))
    H, K, L, M = fn(h), fn(k), fn(l), fn(m)
    D = lambda i, j: (h[i] * m[j] - m[i] * h[j]) + sp.Rational(3, 2) * (k[i] * l[j] - l[i] * k[j])
    ez = sp.Matrix([0, 0, 1])
    def vert(j):                     # cos(theta_j) dphi_j with vertical axis through centre j
        cth = (X3[2] - P[j][2]) / r[j]
        return [cth * v for v in _dphi_around(ez, P[j])]
    chi = [sum(h[j + 1] * vert(j)[a] for j in range(N)) for a in range(3)]
    xi = [-sum(k[j + 1] * vert(j)[a] for j in range(N)) for a in range(3)]
    om = [sp.Integer(0)] * 3
    E = [D(0, j + 1) for j in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            d = sp.sqrt((P[i] - P[j]).dot(P[i] - P[j])); n = (P[i] - P[j]) / d
            u = sp.Matrix(X3) - P[i]; w = sp.Matrix(X3) - P[j]
            dph = _dphi_around(n, P[j])
            Mi = (u.dot(n)) / r[i]; Mj = (w.dot(n)) / r[j]
            coef = -(u.dot(w)) / (r[i] * r[j] * d) + (Mi - Mj + 1) / d
            Dij = D(i + 1, j + 1)
            om = [om[a] + Dij * coef * dph[a] for a in range(3)]
            E[i] -= Dij / d; E[j] += Dij / d
    for j in range(N):
        om = [om[a] + E[j] * vert(j)[a] for a in range(3)]
    return dict(P=P, r=r, H=H, K=K, L=L, M=M, chi=chi, xi=xi, om_hat=om, E=E, h=h, k=k, l=l, m=m, N=N)

def build(data):
    Q = pieces(data)
    H, K, L, M = Q['H'], Q['K'], Q['L'], Q['M']
    f = 1 / (K**2 / H + L)
    mu = K**3 / H**2 + sp.Rational(3, 2) * K * L / H + M
    Xc = [t, X3[0], X3[1], X3[2], ps]
    e5 = [0] + Q['chi'] + [1]
    om = [mu * e5[i] for i in range(5)]
    for a in range(3):
        om[1 + a] += Q['om_hat'][a]
    hb = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            hb[i, j] = e5[i] * e5[j] / H
    for a in range(3):
        hb[1 + a, 1 + a] += H
    e0 = [1] + om[1:]
    g = sp.Matrix(5, 5, lambda i, j: -f**2 * e0[i] * e0[j] + hb[i, j] / f)
    B = [K / H * e5[i] for i in range(5)]
    for a in range(3):
        B[1 + a] += Q['xi'][a]
    A = [s3 / 2 * (f * e0[i] - B[i]) for i in range(5)]
    return Xc, g, A, None

def regularity(data, horizons=()):
    """E_k = 0 at every centre (no Dirac-Misner strings), mu -> 0 at infinity if h0 = 0, and mu = 0 at
    every Gibbons-Hawking centre that is not a horizon (approached along a generic direction)."""
    Q = pieces(data)
    conds = list(Q['E'])
    H, K, L, M = Q['H'], Q['K'], Q['L'], Q['M']
    mu = K**3 / H**2 + sp.Rational(3, 2) * K * L / H + M
    eps = sp.Symbol('eps', positive=True)
    dirn = sp.Matrix([sp.Rational(3, 13), sp.Rational(4, 13), sp.Rational(12, 13)])
    for j in range(Q['N']):
        if Q['h'][j + 1] != 0 and j not in horizons:
            pt = Q['P'][j] + eps * dirn
            mj = sp.together(mu.subs({X3[a]: pt[a] for a in range(3)}))
            c1 = sp.limit(eps * mj, eps, 0); conds.append(c1)
            conds.append(sp.limit(mj - c1 / eps, eps, 0))
    if sp.sympify(data['H'][0]) == 0:
        ksum = sum(Q['k'][1:]); hs = sum(Q['h'][1:])
        # mu -> K L / H * 3/2 + M at infinity: (3/2)(sum k)(l0)/(sum h) + m0 (k0 = 0 assumed)
        conds.append(sp.Rational(3, 2) * ksum * Q['l'][0] / hs + Q['m'][0])
    return conds
