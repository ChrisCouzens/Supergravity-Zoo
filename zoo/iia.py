"""Equations-of-motion checker for (massive) type IIA supergravity solutions given as JSON.

Built on zoo/iib.py (parser, forms, ODEs, curvature, Hodge star). Conventions: Einstein frame, signature
(-,+,...,+), Romans mass F0 = m,

    2 kappa^2 L = R*1 - 1/2 dphi^*dphi - 1/2 e^{5phi/2} m^2 *1 - 1/2 e^{3phi/2} F2^*F2
                  - 1/2 e^{-phi} H^*H - 1/2 e^{phi/2} F4^*F4 + (Chern-Simons),
    H = dB,  F2 = dC1 + m B,  F4 = dC3 - H^C1 + m/2 B^B,  so  dF2 = m H,  dF4 = H^F2.

Equations checked (F_MF_N = F_{M P..}F_N^{P..}, F^2 = F_{M..}F^{M..}):

    Einstein  R_MN = 1/2 d_M phi d_N phi + 1/16 e^{5phi/2} m^2 g_MN + 1/2 e^{3phi/2}(F2_M F2_N - 1/16 g F2^2)
                     + 1/4 e^{-phi}(H_M H_N - 1/12 g H^2) + 1/12 e^{phi/2}(F4_M F4_N - 3/32 g F4^2)
    dilaton   Box phi = 5/4 e^{5phi/2} m^2 + 3/8 e^{3phi/2} F2^2 - 1/12 e^{-phi} H^2 + 1/96 e^{phi/2} F4^2
    F4        d(e^{phi/2} *F4)  = S1 H ^ F4
    F2        d(e^{3phi/2} *F2) = S2 e^{phi/2} H ^ *F4
    H         d(e^{-phi} *H)    = S3 e^{phi/2} F2 ^ *F4 - S3 S1 1/2 F4 ^ F4 - S3 S2 m e^{3phi/2} *F2
    Bianchi   dm = 0, dH = 0, dF2 = m H, dF4 = H ^ F2

The m-term and F4^F4 term in the H equation are fixed by integrability with the Bianchi identities.
S2 = -1 is fixed numerically by the D2-brane spindle uplift (iia/ads/ads2-d2-spindle.json), the first
calibration solution with H^*F4 != 0; a naive reading of the action had suggested +1 (the relative sign
depends on the orientation/Hodge-star convention of zoo/iib.py). S1 multiplies the two terms with one
Hodge star fewer than the rest, so its sign is equivalent to the orientation sigma (both are tried); we
take S1 = +1. S3 = +1 is fixed by scripts/calibrate_iia.py on the (0,4) black string chain, whose 11d lift
passes the 11d checker; the D8-brane calibrates the Romans-mass terms. The Hodge star is that of zoo/iib.py; sigma = +-1 is tried as there.
"""
import random
import mpmath as mp
import sympy as sp
from zoo import iib
from zoo.iib import N, TOL, DPS, DPS_NUMERIC, Form, Geo, add, scale, wedge, residual, ext_d, _draw, load_json

S1, S2, S3 = 1, -1, 1     # fixed by calibration
KEYS = ('F2', 'H', 'F4')
ALLKEYS = KEYS + ('F4_dual',)   # F4_dual: the string-frame 6-form *_10 F4; then F4 = -*_s F4_dual


def load_solution(spec):
    base = {k: v for k, v in spec.items() if k not in ('F0', 'F2', 'H', 'F4', 'F4_dual', 'C0', 'F1', 'F3', 'F5', 'F5_electric')}
    if 'F4' in spec and 'F4_dual' in spec:
        raise ValueError('give F4 or F4_dual, not both')
    sol = iib.load_solution(base)
    fl = sol['flocal']
    sol['F0'] = sp.sympify(iib._parse(spec.get('F0', 0), fl).c.get((), 0)) if isinstance(iib._parse(spec.get('F0', 0), fl), Form) \
        else sp.sympify(iib._parse(spec.get('F0', 0), fl))
    forms = {k: Form.of(iib._parse(spec.get(k, 0), fl)) for k in ALLKEYS}
    for k, deg in (('F2', 2), ('H', 3), ('F4', 4), ('F4_dual', 6)):
        if forms[k].c and forms[k].deg != deg:
            raise ValueError(f'{k} should be a {deg}-form, got a {forms[k].deg}-form')
    sol['iia_forms'] = forms
    return sol


class Compiled(iib.Compiled):
    def __init__(self, sol):
        empty = {k: Form({}, dg) for k, dg in zip(iib.FORM_KEYS, (1, 3, 3, 5))}
        super().__init__(dict(sol, forms=empty, f5_full=True))
        X, Ps = sol['X'], list(sol['P'].values())
        args = X + Ps + self.ode.Y
        lam = lambda e: sp.lambdify(args, self.ode.reduce(e), modules='mpmath')
        self.m = lam(sol['F0'])
        self.iforms = {k: {I: lam(v) for I, v in sol['iia_forms'][k].c.items()} for k in ALLKEYS}
        free = set(sol['g'].free_symbols) | sol['phi'].free_symbols | sp.sympify(sol['F0']).free_symbols
        for k in ALLKEYS:
            for v in sol['iia_forms'][k].c.values():
                free |= v.free_symbols
        self.active = [i for i in range(N) if X[i] in free]

    def bundle(self, x, p, sigma):
        geo = Geo(self.metric(x, p), self.blocks)
        ys = self.ode.values(x, p) if self.ode.sys else []
        ph = self.ev(self.phi, x, p, ys)
        m = self.ev(self.m, x, p, ys)
        F = {k: {I: self.ev(f, x, p, ys) for I, f in self.iforms[k].items()} for k in ALLKEYS}
        if F['F4_dual']:   # string-frame *F4 given: F4 = -*_s W = -e^{-phi/2} *_E W (6-form, ** = -1)
            F['F4'] = scale(-mp.exp(-ph / 2), geo.star(F['F4_dual'], sigma))
        F.pop('F4_dual')
        B = dict(F)
        B['m'] = {(): m}
        B['sF2'] = geo.star(F['F2'], sigma)
        B['sF4'] = geo.star(F['F4'], sigma)
        B['X2'] = scale(mp.exp(3 * ph / 2), B['sF2'])
        B['X4'] = scale(mp.exp(ph / 2), B['sF4'])
        B['XH'] = scale(mp.exp(-ph), geo.star(F['H'], sigma))
        return B, geo, ph


def ricci(cmp, x, p, geo):
    R = range(N)
    G, gi = geo.G, geo.gi
    dG, ddG, dph, ddph = (iib.numeric_derivs if cmp.numeric else iib.exact_derivs)(cmp, x, p)
    dgi = [[[-sum(gi[a][pp] * dG[pp][q][c] * gi[q][b] for pp in R for q in R if gi[a][pp] and gi[q][b])
             for c in R] for b in R] for a in R]
    Gam = [[[sum(gi[a][dd] * (dG[dd][b][c] + dG[dd][c][b] - dG[b][c][dd]) for dd in R if gi[a][dd]) / 2
             for c in R] for b in R] for a in R]
    W = geo.which
    dGam = [[[[sum(dgi[a][dd][e] * (dG[dd][b][c] + dG[dd][c][b] - dG[b][c][dd])
                   + gi[a][dd] * (ddG[dd][c][b][e] + ddG[dd][b][c][e] - ddG[b][c][dd][e]) for dd in R if W[a] == W[dd]) / 2
               for e in R] for c in R] for b in R] for a in R]
    Ric = [[sum(dGam[a][b][dd][a] - dGam[a][b][a][dd]
                + sum(Gam[a][a][e] * Gam[e][b][dd] - Gam[a][dd][e] * Gam[e][b][a] for e in R) for a in R)
            for dd in R] for b in R]
    box = sum(gi[a][b] * (ddph[a][b] - sum(Gam[k][a][b] * dph[k] for k in R)) for a in R for b in R)
    return Ric, dph, box


def check_point(cmp, x, p, sigma, signs=None):
    s1, s2, s3 = signs or (S1, S2, S3)
    R = range(N)
    B, geo, ph = cmp.bundle(x, p, sigma)
    G = geo.G
    Ric, dph, box = ricci(cmp, x, p, geo)
    m = B['m'][()]
    F2, H, F4 = B['F2'], B['H'], B['F4']
    C2, CH, C4 = geo.contract(F2, 2), geo.contract(H, 3), geo.contract(F4, 4)
    q2, qH, q4 = geo.square(F2, 2), geo.square(H, 3), geo.square(F4, 4)
    e = mp.exp
    T = [[dph[a] * dph[b] / 2 + e(5 * ph / 2) * m * m * G[a][b] / 16
          + e(3 * ph / 2) / 2 * (C2[a][b] - G[a][b] * q2 / 16)
          + e(-ph) / 4 * (CH[a][b] - G[a][b] * qH / 12)
          + e(ph / 2) / 12 * (C4[a][b] - 3 * G[a][b] * q4 / 32) for b in R] for a in R]
    out = {}
    out['Einstein'] = residual({(a, b): Ric[a][b] for a in R for b in R}, {(a, b): -T[a][b] for a in R for b in R})
    out['dilaton'] = residual({(): box}, {(): -5 * e(5 * ph / 2) * m * m / 4}, {(): -3 * e(3 * ph / 2) * q2 / 8},
                              {(): e(-ph) * qH / 12}, {(): -e(ph / 2) * q4 / 96})
    memo = {}
    def at(y):
        k = tuple(y)
        if k not in memo:
            memo[k] = cmp.bundle(y, p, sigma)[0]
        return memo[k]
    act = cmp.active
    dd_ = {k: ext_d(lambda y, k=k: at(y)[k], x, act) for k in ('X2', 'X4', 'XH', 'F2', 'H', 'F4', 'm')}
    out['F4 equation'] = residual(dd_['X4'], scale(-s1, wedge(H, F4)))
    out['F2 equation'] = residual(dd_['X2'], scale(-s2 * e(ph / 2), wedge(H, B['sF4'])))
    out['H equation'] = residual(dd_['XH'], scale(-s3 * e(ph / 2), wedge(F2, B['sF4'])),
                                 scale(s3 * s1 / 2, wedge(F4, F4)), scale(s3 * s2 * m * e(3 * ph / 2), B['sF2']))
    out['Bianchi dm'] = residual(dd_['m'])
    out['Bianchi dH'] = residual(dd_['H'])
    out['Bianchi dF2'] = residual(dd_['F2'], scale(-m, H))
    out['Bianchi dF4'] = residual(dd_['F4'], scale(-1, wedge(H, F2)))
    return out


def check_solution(sol, nparam=2, npts=2, seed=7, verbose=False, signs=None):
    dps = DPS_NUMERIC if sol['derivatives'] == 'numeric' else DPS
    with mp.workdps(dps):
        cmp = Compiled(sol)
        if cmp.numeric and dps < DPS_NUMERIC:
            return check_solution(dict(sol, derivatives='numeric'), nparam, npts, seed, verbose, signs)
        rng = random.Random(seed)
        worst = {1: {}, -1: {}}
        for _ in range(nparam):
            p = [mp.mpf(sp.N(_draw(rng, v), dps + 10)) for v in sol['params'].values()]
            for _ in range(npts):
                x = [mp.mpf(sp.N(_draw(rng, c['range']), dps + 10)) for c in sol['coords']]
                for sigma in (1, -1):
                    r = check_point(cmp, x, p, sigma, signs)
                    for k, (res, size) in r.items():
                        old = worst[sigma].get(k)
                        if old is None or res / max(1, size) > old[0] / max(1, old[1]):
                            worst[sigma][k] = (res, size)
        worst['mode'] = 'numeric' if cmp.numeric else 'exact'
        return worst


def passes(eqs):
    return all(res <= TOL * max(1, size) for res, size in eqs.values())
