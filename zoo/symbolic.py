"""Symbolic checker for 5d minimal (gauged) supergravity.

Canonical conventions (GGHPR-style):
  signature (+,-,-,-,-)
  Riemann R^a_{bcd} = d_c Gamma^a_{bd} - d_d Gamma^a_{bc} + Gamma^a_{ce}Gamma^e_{bd} - Gamma^a_{de}Gamma^e_{bc}
  Ricci R_{bd} = R^a_{bad}
  Einstein:  E_ab = R_ab + 2 s_E (F_ac F_b^c - 1/6 g_ab F^2) - (4/l^2) g_ab = 0   (s_E fixed by the RN test)
  Maxwell:   M = d*F + (2/sqrt3) F^F = 0,  with  (*F)_{cde} = 1/2 sqrt|g| eps_{abcde} F^{ab},
             eps_{01234} = sigma (orientation of the chart, recorded per solution)
"""
import itertools, random
import sympy as sp

def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s

PERMS = [(p, perm_sign(p)) for p in itertools.permutations(range(5))]

class Sol:
    def __init__(self, X, g, A, params=None, ell=None):
        self.X = list(X); self.g = sp.Matrix(g); self.A = [sp.sympify(a) for a in A]
        self.ell = ell; self.params = params or {}

def tensors(sol, simp):
    X, g = sol.X, sol.g
    n = 5
    gi = simp(g.inv())
    dg = [[[sp.diff(g[a, b], X[c]) for c in range(n)] for b in range(n)] for a in range(n)]
    Gam = [[[simp(sum(gi[a, d] * (dg[d][b][c] + dg[d][c][b] - dg[b][c][d]) for d in range(n)) / 2)
             for c in range(n)] for b in range(n)] for a in range(n)]
    Ric = sp.zeros(n)
    for b in range(n):
        for d in range(b, n):
            r = 0
            for a in range(n):
                r += sp.diff(Gam[a][b][d], X[a]) - sp.diff(Gam[a][b][a], X[d])
                for e in range(n):
                    r += Gam[a][a][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][a]
            Ric[b, d] = Ric[d, b] = r
    F = sp.Matrix(n, n, lambda a, b: sp.diff(sol.A[b], X[a]) - sp.diff(sol.A[a], X[b]))
    return gi, Ric, F

def residuals(sol, sE=1, sigma=1, simp=lambda e: e):
    X, g = sol.X, sol.g
    gi, Ric, F = tensors(sol, simp)
    Fup = gi * F * gi            # F^{ab}
    Fmix = F * gi                # F_a^c  (F_{ac} g^{cb})
    F2 = sum(F[a, b] * Fup[a, b] for a in range(5) for b in range(5))
    lam = 0 if sol.ell is None else 4 / sol.ell**2
    E = sp.Matrix(5, 5, lambda a, b: Ric[a, b] + 2 * sE * (sum(Fmix[a, c] * F[b, c] for c in range(5)) - g[a, b] * F2 / 6) - lam * g[a, b])
    detg = g.det()
    sq = sp.sqrt(detg)  # det g > 0 for signature (+,-,-,-,-)
    # (*F)_{cde}
    def starF(c, d, e):
        tot = 0
        for (p, s) in PERMS:
            if p[2] == c and p[3] == d and p[4] == e:
                tot += s * Fup[p[0], p[1]]
        return sigma * sq * tot / 2
    idx3 = list(itertools.combinations(range(5), 3))
    S = {t: starF(*t) for t in idx3}
    def Scomp(c, d, e):
        key = tuple(sorted((c, d, e)))
        if len(set(key)) < 3: return 0
        perm = [key.index(c), key.index(d), key.index(e)]
        return perm_sign(perm) * S[key]
    M = {}
    for (a, b, c, d) in itertools.combinations(range(5), 4):
        # (d*F)_{abcd} = sum antisymmetrised derivative
        dS = (sp.diff(Scomp(b, c, d), X[a]) - sp.diff(Scomp(a, c, d), X[b])
              + sp.diff(Scomp(a, b, d), X[c]) - sp.diff(Scomp(a, b, c), X[d]))
        FF = 2 * (F[a, b] * F[c, d] - F[a, c] * F[b, d] + F[a, d] * F[b, c])  # (F^F)_{abcd}
        M[(a, b, c, d)] = dS + 2 / sp.sqrt(3) * FF
    return E, M

def check(sol, sE=1, sigma=1, points=6, symbolic=False, seed=1):
    """Return (max |E|, max |M|) over random sample points, or symbolic simplification."""
    E, M = residuals(sol, sE, sigma)
    comps = [E[a, b] for a in range(5) for b in range(a, 5)] + list(M.values())
    nE = 15
    if symbolic:
        out = [sp.simplify(c) for c in comps]
        return all(o == 0 for o in out[:nE]), all(o == 0 for o in out[nE:])
    rnd = random.Random(seed)
    worstE = worstM = 0
    free = set().union(*[c.free_symbols for c in comps if c != 0]) if any(c != 0 for c in comps) else set()
    for _ in range(points):
        subs = {}
        for s in free:
            if s in sol.params:
                subs[s] = sol.params[s](rnd)
            else:
                subs[s] = sp.Rational(rnd.randint(11, 97), rnd.randint(7, 31))
        vals = [abs(sp.N(c.subs(subs), 40)) for c in comps]
        worstE = max(worstE, max(vals[:nE])); worstM = max(worstM, max(vals[nE:]) if vals[nE:] else 0)
    return worstE, worstM
