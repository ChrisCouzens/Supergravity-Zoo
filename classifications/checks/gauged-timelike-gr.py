"""Gauged timelike class, checked on the Gutowski-Reall black hole written in Gauntlett-Gutowski form
(Kähler base with non-constant scalar curvature):

    ds^2(B) = drho^2 + a^2 (sigma_1^2 + sigma_2^2) + b^2 sigma_3^2,
    a = alpha l sinh(rho/l),  b = 2 alpha^2 l sinh(rho/l) cosh(rho/l),
    f^{-1} = 1 + (4 alpha^2 - 1) / (12 alpha^2 sinh^2(rho/l)),
    omega = Psi sigma_3,  Psi = -2 alpha^2 l sinh^2 [1 + (4alpha^2-1)/(4alpha^2 sinh^2) + (4alpha^2-1)^2/(96 alpha^4 sinh^4)],
    A = (sqrt3/2) f [dt + l (4alpha^2-1)^2 / (144 alpha^2 sinh^2(rho/l)) sigma_3].

build() gives the solution (field equations, 2 supercharges). extra() checks the general formulas of
classifications/5d-minimal-gauged.yaml on it, with chi = -2 sqrt3 / l, X = d(a^2 sigma_3) and
Re_mn = (1/2) R_mnpq X^pq: f = -2 chi^2 / R, G+ self-dual and X anti-self-dual for one orientation,
F = (sqrt3/2) d[f(dt+omega)] - G+/sqrt3 - chi X/(2f), and lambda^1 = (1/4) G-_mn X^mn.
"""
import itertools
from zoo.helpers import *

rh = sp.Symbol('rho', positive=True)
PARAMS = {'alpha': rr('0.6', '1.5'), 'ell': rr('0.6', 2)}
COORDS = {t: rr(0, 5), rh: rr('0.3', 2), th: rr('0.2', '2.9'), ph: rr(0, 6), ps: rr(0, 12)}
SUPERCHARGES = 2

def pieces(p):
    al, ell = p['alpha'], p['ell']
    S, C = sp.sinh(rh / ell), sp.cosh(rh / ell)
    a, b = al * ell * S, 2 * al**2 * ell * S * C
    f = 1 / (1 + (4 * al**2 - 1) / (12 * al**2 * S**2))
    Psi = -2 * al**2 * ell * S**2 * (1 + (4 * al**2 - 1) / (4 * al**2 * S**2) + (4 * al**2 - 1)**2 / (96 * al**4 * S**4))
    hb = sp.Matrix([[1, 0, 0, 0], [0, a**2, 0, 0],
                    [0, 0, a**2 * sp.sin(th)**2 + b**2 * sp.cos(th)**2, b**2 * sp.cos(th)], [0, 0, b**2 * sp.cos(th), b**2]])
    Aext = ell * (4 * al**2 - 1)**2 / (144 * al**2 * S**2)
    return al, ell, a, b, f, Psi, hb, Aext

def build(p):
    al, ell, a, b, f, Psi, hb, Aext = pieces(p)
    s3v = [0, 0, 0, sp.cos(th), 1]
    e0 = [1] + [Psi * w for w in s3v[1:]]
    g = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            g[i, j] = -f**2 * e0[i] * e0[j] + (hb[i - 1, j - 1] / f if i and j else 0)
    A = [s3 / 2 * f] + [s3 / 2 * f * Aext * w for w in s3v[1:]]
    return [t, rh, th, ph, ps], g, A, ell

def extra(Rn):
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    al, ell, a, b, f, Psi, hb, Aext = pieces(p)
    chi = -2 * s3 / ell
    Y = [rh, th, ph, ps]; n = 4
    hi = sp.simplify(hb.inv())
    Gm = [[[sum(hi[i, l] * (sp.diff(hb[l, j], Y[k]) + sp.diff(hb[l, k], Y[j]) - sp.diff(hb[j, k], Y[l])) for l in range(n)) / 2
            for k in range(n)] for j in range(n)] for i in range(n)]
    Riem = lambda i, j, k, l: sp.diff(Gm[i][j][l], Y[k]) - sp.diff(Gm[i][j][k], Y[l]) + sum(Gm[i][k][m] * Gm[m][j][l] - Gm[i][l][m] * Gm[m][j][k] for m in range(n))
    Ric = sp.Matrix(n, n, lambda j, l: sum(Riem(i, j, i, l) for i in range(n)))
    Rsym = sp.simplify(sum(hi[j, l] * Ric[j, l] for j in range(n) for l in range(n)))
    sq = sp.sqrt(hb.det())
    lapR = sum(sp.diff(sq * hi[i, j] * sp.diff(Rsym, Y[j]), Y[i]) for i in range(n) for j in range(n)) / sq
    pt = {rh: COORDS[rh](Rn), th: COORDS[th](Rn), ph: COORDS[ph](Rn), ps: COORDS[ps](Rn)}
    N = lambda e: sp.N(sp.sympify(e).subs(pt), 50)
    hN = hb.subs(pt).evalf(50); hiN = hi.subs(pt).evalf(50)
    Rup = [[[[N(Riem(i, j, k, l)) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    Rdn = [[[[sum(hN[i, m] * Rup[m][j][k][l] for m in range(n)) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    Rs = N(Rsym)
    d1 = lambda w: sp.Matrix(n, n, lambda i, j: sp.diff(w[j], Y[i]) - sp.diff(w[i], Y[j]))
    X = d1([0, 0, a**2 * sp.cos(th), a**2]).subs(pt).evalf(50)
    Xup = hiN * X * hiN
    Re = sp.Matrix(n, n, lambda m, q: sum(Rdn[m][q][r][s] * Xup[r, s] for r in range(n) for s in range(n)) / 2)
    fN = N(f)
    Gp = -(s3 / chi) * (Re - Rs / 4 * X)
    om = [0, 0, Psi * sp.cos(th), Psi]
    Ff = (s3 / 2) * d1([f * w for w in om]).subs(pt).evalf(50) - Gp / s3 - chi / (2 * fN) * X
    Fsol = (s3 / 2) * d1([f * Aext * w for w in [0, 0, sp.cos(th), 1]]).subs(pt).evalf(50)
    def hodge(M):
        Mu = hiN * M * hiN; out = sp.zeros(n); sqN = sp.sqrt(hN.det())
        for pm in itertools.permutations(range(4)):
            sg = sp.combinatorics.Permutation(list(pm)).signature()
            out[pm[2], pm[3]] += sqN * sg * Mu[pm[0], pm[1]] / 2
        return out
    dot = lambda M: sum(M[i, j] * Xup[i, j] for i in range(n) for j in range(n)) / 4
    Gminus = fN * d1(om).subs(pt).evalf(50) - Gp
    ReRe = sum(Re[i, j] * (hiN * Re * hiN)[i, j] for i in range(n) for j in range(n))
    lam1 = (s3 / (chi * Rs)) * (N(lapR) / 2 + sp.Rational(2, 3) * ReRe - Rs**2 / 3)
    res = [abs(fN + 2 * chi**2 / Rs),                                      # f = -2 chi^2 / R
           max(abs(x) for x in Ff - Fsol),                                 # F formula (base components)
           max(abs(x) for x in hodge(X) + X), max(abs(x) for x in hodge(Gp) - Gp),   # X ASD, G+ SD
           abs(dot(Gminus) - lam1)]                                        # lambda^1
    return max(res)
