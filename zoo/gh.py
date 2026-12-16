"""Axisymmetric multi-centre Gibbons-Hawking solutions of 5d minimal supergravity.

Centres sit on the z-axis of R^3 at z = a_j. Each harmonic function is c_0 + sum_j c_j / r_j:

    H = h0 + sum h_j/r_j,  K = k0 + sum k_j/r_j,  L = l0 + sum l_j/r_j,  M = m0 + sum m_j/r_j.

The solution is the verified general construction (classifications/5d-minimal-ungauged.yaml):

    ds^2 = -f^2 (dt + omega)^2 + f^{-1} [H^{-1}(dpsi + chi)^2 + H (drho^2 + dz^2 + rho^2 dphi^2)],
    f^{-1} = K^2/H + L,   omega = mu (dpsi + chi) + omega_hat,   mu = K^3/H^2 + 3KL/(2H) + M,
    curl chi = grad H,   curl omega_hat = H grad M - M grad H + 3/2 (K grad L - L grad K),
    A = (sqrt3/2) [ f (dt + omega) - (K/H)(dpsi + chi) - xi ],   curl xi = -grad K,

with chi, xi, omega_hat solved in closed form:  curl[(z - a_j)/r_j dphi] = grad(1/r_j)  and
curl[w_ij dphi] = (1/r_i) grad(1/r_j) - (1/r_j) grad(1/r_i),  w_ij = -(rho^2 + (z-a_i)(z-a_j)) / (r_i r_j (a_i - a_j)).

regularity() returns the conditions for a globally regular solution: omega_hat = 0 on every segment of
the axis (no Dirac-Misner strings), mu -> 0 at infinity when the base is asymptotically R^4, and mu = 0
at each Gibbons-Hawking centre that is not a horizon. These are the bubble equations.
Coordinates: (t, rho, z, phi, psi).
"""
import sympy as sp
from zoo.helpers import t, ph, ps, rho, s3

Z = sp.Symbol('z', real=True)

def _coeffs(data, key):
    c0, cs = data[key]
    return [sp.sympify(c0)] + [sp.sympify(c) for c in cs]

def pieces(data):
    a = [sp.sympify(x) for x in data['centres']]
    n = len(a)
    r = [sp.sqrt(rho**2 + (Z - aj)**2) for aj in a]
    fn = lambda cs: cs[0] + sum(cs[j + 1] / r[j] for j in range(n))
    h, k, l, m = (_coeffs(data, x) for x in 'HKLM')
    H, K, L, M = fn(h), fn(k), fn(l), fn(m)
    cos = [(Z - a[j]) / r[j] for j in range(n)]
    w = {(i, j): -(rho**2 + (Z - a[i]) * (Z - a[j])) / (r[i] * r[j] * (a[i] - a[j])) for i in range(n) for j in range(i + 1, n)}
    D = lambda i, j: (h[i] * m[j] - m[i] * h[j]) + sp.Rational(3, 2) * (k[i] * l[j] - l[i] * k[j])   # index 0 = constant
    c0 = sp.sympify(data.get('omega_const', 0))
    om_hat = c0 + sum(D(0, j + 1) * cos[j] for j in range(n)) + sum(D(i + 1, j + 1) * w[(i, j)] for (i, j) in w)
    chi = sum(h[j + 1] * cos[j] for j in range(n))
    xi = -sum(k[j + 1] * cos[j] for j in range(n))
    return dict(a=a, r=r, H=H, K=K, L=L, M=M, chi=chi, xi=xi, om_hat=om_hat, h=h, k=k, l=l, m=m, D=D, n=n)

def build(data):
    P = pieces(data)
    H, K, L, M = P['H'], P['K'], P['L'], P['M']
    f = 1 / (K**2 / H + L)
    mu = K**3 / H**2 + sp.Rational(3, 2) * K * L / H + M
    X = [t, rho, Z, ph, ps]
    e5 = [0, 0, 0, P['chi'], 1]                         # dpsi + chi
    om = [mu * e5[i] for i in range(5)]; om[3] += P['om_hat']
    h = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            h[i, j] = e5[i] * e5[j] / H
    h[1, 1] += H; h[2, 2] += H; h[3, 3] += H * rho**2
    e0 = [1] + om[1:]
    g = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            g[i, j] = -f**2 * e0[i] * e0[j] + h[i, j] / f
    B = [K / H * e5[i] for i in range(5)]; B[3] += P['xi']
    A = [s3 / 2 * (f * e0[i] - B[i]) for i in range(5)]
    return X, g, A, None

def regularity(data, horizons=()):
    """Expressions that must vanish for a regular solution (see module docstring).
    horizons: indices of centres that are horizons (mu may diverge there)."""
    P = pieces(data)
    a, n, D = P['a'], P['n'], P['D']
    order = sorted(range(n), key=lambda j: a[j])
    # sample points on each axis segment: below all, between consecutive, above all
    zs = [a[order[0]] - 1] + [(a[order[i]] + a[order[i + 1]]) / 2 for i in range(n - 1)] + [a[order[-1]] + 1]
    def axis_value(z0):
        s = lambda j: sp.sign(z0 - a[j])
        val = sum(D(0, j + 1) * s(j) for j in range(n))
        val += sum(-D(i + 1, j + 1) * s(i) * s(j) / (a[i] - a[j]) for i in range(n) for j in range(i + 1, n))
        return val
    vals = [axis_value(z0) for z0 in zs]
    conds = [v - vals[0] for v in vals[1:]]            # omega_hat constant along the axis (the constant is gauge)
    H, K, L, M = P['H'], P['K'], P['L'], P['M']
    mu = K**3 / H**2 + sp.Rational(3, 2) * K * L / H + M
    if sp.simplify(P['h'][0]) == 0:                     # asymptotically R^4: mu -> 0 at infinity
        R_ = sp.Symbol('R_', positive=True)
        conds.append(sp.limit(mu.subs({rho: 0, Z: R_}), R_, sp.oo))
    eps = sp.Symbol('eps', positive=True)
    for j in range(n):
        if P['h'][j + 1] != 0 and j not in horizons:
            mj = sp.together(mu.subs({rho: 0, Z: a[j] + eps}))
            c_m1 = sp.limit(eps * mj, eps, 0)               # coefficient of 1/eps must vanish ...
            conds.append(c_m1)
            conds.append(sp.limit(mj - c_m1 / eps, eps, 0))  # ... and so must the finite part
    return [sp.simplify(c) for c in conds], vals[0]

def regular_data(data, horizons=()):
    """Return data with omega_const set so that omega_hat vanishes on the axis (after the other
    regularity conditions have been imposed by the caller)."""
    conds, v0 = regularity(data, horizons)
    d = dict(data); d['omega_const'] = -v0
    return d, conds
