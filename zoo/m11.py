"""Equations-of-motion checker for eleven-dimensional supergravity solutions given as JSON.

Conventions (theories.yaml, 11d; Gauntlett-Pakis hep-th/0212008), signature (-,+,...,+):

    Einstein  R_MN = 1/12 (G_MPQR G_N^PQR - 1/12 g_MN G^2)
    Maxwell   d*G + 1/2 G ^ G = 0
    Bianchi   dG = 0

G^2 = G_{MNPQ}G^{MNPQ}. Hodge star and orientation exactly as in zoo/iib.py, with eps_{0..10} = sigma in
the solution's own coordinate order; both signs are tried. The geometry, finite-difference and ODE
machinery is that of zoo/iib.py, loaded as a separate module with N = 11.

JSON format: as iib/README.md, but with eleven coordinates, no dilaton, no frame, and the single field
"G" (a four-form in the dX basis).
"""
import importlib.util, pathlib, random
import mpmath as mp
import sympy as sp

_spec = importlib.util.spec_from_file_location('zoo._iib11', pathlib.Path(__file__).with_name('iib.py'))
B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(B)
B.N = N = 11
TOL, DPS, DPS_NUMERIC = B.TOL, B.DPS, B.DPS_NUMERIC
load_json, passes = B.load_json, B.passes


def load_solution(spec):
    s = dict(spec)
    for k in ('dilaton', 'frame', 'C0', 'F1', 'H', 'F3', 'F5', 'F5_electric'):
        if k in s:
            raise ValueError(f'{k} is not an 11d field')
    if 'G' in s and 'G_dual' in s:
        raise ValueError('give G or G_dual, not both')
    dual = 'G_dual' in s
    G = s.pop('G_dual') if dual else s.pop('G', '0')
    sol = B.load_solution(s)          # N = 11: parses coordinates, definitions, odes, metric
    X = sol['X']; names = [c['name'] for c in sol['coords']]
    flocal = {**{n: x for n, x in zip(names, X)}, **sol['P'],
              'sqrt': sp.sqrt, 'log': sp.log, 'exp': sp.exp, 'd': B.make_d(X)}
    flocal.update({'d' + n: B.Form({(i,): sp.Integer(1)}, 1) for i, n in enumerate(names)})
    for sy in sol['odes']:              # ODE unknowns first: definitions may use them
        flocal.update(dict(zip(sy['names'], sy['funcs'])))
    for k, v in spec.get('definitions', {}).items():
        flocal[k] = B._parse(v, flocal)
    Gf = B.Form.of(B._parse(G, flocal))
    want = 7 if dual else 4
    if Gf.c and Gf.deg != want:
        raise ValueError(f'G{"_dual" if dual else ""} should be a {want}-form, got a {Gf.deg}-form')
    sol['forms'] = {'G': Gf}
    sol['g_dual'] = dual
    return sol


class Compiled(B.Compiled):
    def __init__(self, sol):
        saved = B.FORM_KEYS
        B.FORM_KEYS = ('G',)
        try:
            sol = dict(sol, f5_full=True)
            super().__init__(sol)
            self.g_dual = sol.get('g_dual', False)
        finally:
            B.FORM_KEYS = saved

    def bundle(self, x, p, sigma):
        geo = B.Geo(self.metric(x, p), self.blocks)
        ys = self.ode.values(x, p) if self.ode.sys else []
        G = {I: self.ev(f, x, p, ys) for I, f in self.forms['G'].items()}
        if self.g_dual:      # given W = *G (a 7-form); in 11d Lorentzian signature **W = -W, so G = -*W
            W = G
            return {'G': B.scale(-1, geo.star(W, sigma)), 'sG': W}, geo, 0
        return {'G': G, 'sG': geo.star(G, sigma)}, geo, 0


def check_point(cmp, x, p, sigma):
    R = range(N)
    F, geo, _ = cmp.bundle(x, p, sigma)
    G, gi = geo.G, geo.gi
    dG, ddG, _, _ = (B.numeric_derivs if cmp.numeric else B.exact_derivs)(cmp, x, p)
    W = geo.which
    dgi = [[[-sum(gi[a][pp] * dG[pp][q][c] * gi[q][b] for pp in R for q in R if gi[a][pp] and gi[q][b])
             for c in R] for b in R] for a in R]
    Gam = [[[sum(gi[a][dd] * (dG[dd][b][c] + dG[dd][c][b] - dG[b][c][dd]) for dd in R if gi[a][dd]) / 2
             for c in R] for b in R] for a in R]
    dGam = [[[[sum(dgi[a][dd][e] * (dG[dd][b][c] + dG[dd][c][b] - dG[b][c][dd])
                   + gi[a][dd] * (ddG[dd][c][b][e] + ddG[dd][b][c][e] - ddG[b][c][dd][e]) for dd in R if W[a] == W[dd]) / 2
               for e in R] for c in R] for b in R] for a in R]
    Ric = [[sum(dGam[a][b][dd][a] - dGam[a][b][a][dd]
                + sum(Gam[a][a][e] * Gam[e][b][dd] - Gam[a][dd][e] * Gam[e][b][a] for e in R) for a in R)
            for dd in R] for b in R]
    Gf = F['G']
    C = geo.contract(Gf, 4)
    G2 = geo.square(Gf, 4)
    out = {'Einstein': B.residual({(a, b): Ric[a][b] for a in R for b in R},
                                  {(a, b): -(C[a][b] - G[a][b] * G2 / 12) / 12 for a in R for b in R})}
    memo = {}
    def at(y):
        k = tuple(y)
        if k not in memo:
            memo[k] = cmp.bundle(y, p, sigma)[0]
        return memo[k]
    dsG = B.ext_d(lambda y: at(y)['sG'], x, cmp.active)
    dGf = B.ext_d(lambda y: at(y)['G'], x, cmp.active)
    out['Maxwell'] = B.residual(dsG, B.scale(mp.mpf(1) / 2, B.wedge(Gf, Gf)))
    out['Bianchi dG'] = B.residual(dGf)
    return out


def check_solution(sol, nparam=2, npts=2, seed=7, verbose=False):
    dps = DPS_NUMERIC if sol['derivatives'] == 'numeric' else DPS
    with mp.workdps(dps):
        cmp = Compiled(sol)
        if cmp.numeric and dps < DPS_NUMERIC:
            return check_solution(dict(sol, derivatives='numeric'), nparam, npts, seed, verbose)
        rng = random.Random(seed)
        worst = {1: {}, -1: {}}
        for _ in range(nparam):
            p = [mp.mpf(sp.N(B._draw(rng, v), dps + 10)) for v in sol['params'].values()]
            for _ in range(npts):
                x = [mp.mpf(sp.N(B._draw(rng, c['range']), dps + 10)) for c in sol['coords']]
                for sigma in (1, -1):
                    for k, (res, size) in check_point(cmp, x, p, sigma).items():
                        old = worst[sigma].get(k)
                        if old is None or res / max(1, size) > old[0] / max(1, old[1]):
                            worst[sigma][k] = (res, size)
        worst['mode'] = 'numeric' if cmp.numeric else 'exact'
        return worst
