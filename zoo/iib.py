"""Equations-of-motion checker for type IIB supergravity solutions given as JSON.

Conventions (Einstein frame, signature (-,+,...,+); the action of Polchinski's textbook, eq. (12.1.26),
written in Einstein frame):

    2 kappa^2 L = R*1 - 1/2 dphi^*dphi - 1/2 e^{2phi} F1^*F1 - 1/2 e^{-phi} H^*H - 1/2 e^{phi} F3^*F3
                  - 1/4 F5^*F5 - 1/2 C4^H^F3,
    F1 = dC0,  H = dB2,  F3 = dC2 - C0 H,  F5 = dC4 - 1/2 C2^H + 1/2 B2^dC2,  F5 = *F5.

Equations checked (|F|^2 = F_{M1..Mp}F^{M1..Mp}/p!, and F_MF_N means F_{M P..}F_N^{P..}):

    Einstein  R_MN = 1/2 d_M phi d_N phi + 1/2 e^{2phi} F1_M F1_N + 1/96 F5_M F5_N
                     + 1/4 e^{-phi} (H_M H_N - 1/12 g_MN H^2) + 1/4 e^{phi} (F3_M F3_N - 1/12 g_MN F3^2)
    dilaton   Box phi = e^{2phi} |F1|^2 - 1/2 e^{-phi} |H|^2 + 1/2 e^{phi} |F3|^2
    axion     d(e^{2phi} *F1) = - e^{phi} H ^ *F3
    F3        d(e^{phi} *F3)  = F5 ^ H
    H         d(e^{-phi} *H)  = e^{phi} F1 ^ *F3 - F5 ^ F3
    Bianchi   dF1 = 0,  dH = 0,  dF3 = -F1 ^ H,  dF5 = H ^ F3
    self-duality  F5 = *F5   (only when F5 is given in full)

Hodge star: (*F)_{M1..Mq} = (1/p!) sqrt|g| eps_{N1..Np M1..Mq} F^{N1..Np} with eps_{01..9} = sigma, the
same convention as the 5d checker, so that F^*F = |F|^2 vol. sigma is the sign of eps in the solution's own
coordinate order; both signs are tried and the ones that work are reported.

Method: as zoo/check.py. At random points and parameter values, the Ricci tensor and Box phi are built from
exact (symbolic) derivatives of the metric and dilaton; exterior derivatives of forms (including the starred
forms, whose components involve the metric) are taken by 4th-order central differences with step 1e-30 in
120-digit arithmetic, so the truncation error is far below the pass threshold. A solution passes if every
component of every equation is below TOL * max(1, size of the largest term in that equation).
"""
import itertools, json, math, random
import mpmath as mp
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, rationalize

N = 10
TOL = mp.mpf(10) ** -30
DPS = 120
STEP_EXP = -30      # finite-difference step 10**STEP_EXP, built at working precision when used


def stencil():
    """4th-order central-difference weights, created at the current working precision (creating them at
    import time would round them to 15 digits and limit every derivative to that accuracy)."""
    return [(-2, mp.mpf(1) / 12), (-1, mp.mpf(-8) / 12), (1, mp.mpf(8) / 12), (2, mp.mpf(-1) / 12)]
TRANSFORMS = standard_transformations + (rationalize,)
FORM_KEYS = ['F1', 'H', 'F3', 'F5']


# ---------------------------------------------------------------- symbolic differential forms
def perm_sign(seq):
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


class Form:
    """A differential form with SymPy coefficients: {sorted index tuple: coefficient}.
    In JSON strings, * between forms is the wedge product (and between a function and a form, ordinary
    multiplication), so 'sin(theta)*dtheta*dphi' is sin(theta) dtheta^dphi."""
    _op_priority = 1000

    def __init__(self, comps=None, deg=None):
        self.c = {k: v for k, v in (comps or {}).items() if v != 0}
        self.deg = deg if deg is not None else (len(next(iter(self.c))) if self.c else 0)

    @staticmethod
    def of(x):
        if isinstance(x, Form):
            return x
        return Form({(): sp.sympify(x)}, 0)

    def __add__(self, o):
        o = Form.of(o)
        if not o.c:
            return self
        if not self.c:
            return o
        if o.deg != self.deg:
            raise ValueError(f'cannot add a {self.deg}-form and a {o.deg}-form')
        c = dict(self.c)
        for k, v in o.c.items():
            c[k] = c.get(k, 0) + v
        return Form(c, self.deg)

    __radd__ = __add__

    def __neg__(self):
        return Form({k: -v for k, v in self.c.items()}, self.deg)

    def __sub__(self, o):
        return self + (-Form.of(o))

    def __rsub__(self, o):
        return Form.of(o) + (-self)

    def __mul__(self, o):
        return wedge_sym(self, Form.of(o))

    def __rmul__(self, o):
        return wedge_sym(Form.of(o), self)

    def __truediv__(self, o):
        if isinstance(o, Form):
            if o.deg != 0:
                raise ValueError('cannot divide by a form')
            o = o.c.get((), 0)
        return Form({k: v / o for k, v in self.c.items()}, self.deg)

    def __pow__(self, k):
        raise ValueError('use * for wedge products of forms; ** is not defined')

    def subs(self, *a):
        return Form({k: v.subs(*a) for k, v in self.c.items()}, self.deg)


def wedge_sym(A, B):
    out = {}
    for I, a in A.c.items():
        for J, b in B.c.items():
            if set(I) & set(J):
                continue
            K = I + J
            Ks = tuple(sorted(K))
            out[Ks] = out.get(Ks, 0) + perm_sign(K) * a * b
    return Form(out, A.deg + B.deg)


def make_d(X):
    def d(x):
        F = Form.of(x)
        out = {}
        for K, v in F.c.items():
            for i, xi in enumerate(X):
                if i in K:
                    continue
                dv = sp.diff(v, xi)
                if dv == 0:
                    continue
                s = (-1) ** sum(1 for k in K if k < i)
                I = tuple(sorted((i,) + K))
                out[I] = out.get(I, 0) + s * dv
        return Form(out, F.deg + 1)
    return d


# ---------------------------------------------------------------- reading the JSON
def _parse(s, local):
    if isinstance(s, (int, float)):
        return sp.nsimplify(s, rational=True)
    return parse_expr(str(s), local_dict=local, transformations=TRANSFORMS)


def load_solution(spec):
    """Turn one JSON solution object into symbolic data. See iib/README.md for the format."""
    coords = spec['coordinates']
    if len(coords) != N:
        raise ValueError(f'{spec.get("name")}: need {N} coordinates, got {len(coords)}')
    names = [c['name'] for c in coords]
    X = [sp.Symbol(n, real=True) for n in names]
    params = spec.get('parameters', {})
    P = {k: sp.Symbol(k, real=True) for k in params}
    base = dict(zip(names, X)); base.update(P)
    base.update({'diff': sp.diff, 'sqrt': sp.sqrt, 'log': sp.log, 'exp': sp.exp})
    d = make_d(X)
    flocal = dict(base); flocal['d'] = d
    flocal.update({'d' + n: Form({(i,): sp.Integer(1)}, 1) for i, n in enumerate(names)})
    for k, v in spec.get('definitions', {}).items():   # in order; may be functions or forms
        val = _parse(v, flocal)
        flocal[k] = val
        if not isinstance(val, Form):
            base[k] = val
    # metric: line element in commuting differentials dX, or an explicit matrix
    if isinstance(spec['metric'], list):
        g = sp.Matrix([[_parse(e, base) for e in row] for row in spec['metric']])
    else:
        dX = [sp.Symbol('_d_' + n) for n in names]
        mlocal = dict(base); mlocal.update({'d' + n: s for n, s in zip(names, dX)})
        ds2 = sp.expand(_parse(spec['metric'], mlocal))
        g = sp.zeros(N)
        for a in range(N):
            for b in range(N):
                g[a, b] = sp.diff(ds2, dX[a], dX[b]) / 2
        rest = sp.expand(ds2 - sum(g[a, b] * dX[a] * dX[b] for a in range(N) for b in range(N)))
        if rest != 0:
            raise ValueError('metric is not a quadratic form in the coordinate differentials')
    phi = _parse(spec.get('dilaton', 0), base)
    if spec.get('frame', 'einstein') == 'string':
        g = g * sp.exp(-phi / 2)
    elif spec.get('frame', 'einstein') != 'einstein':
        raise ValueError('frame must be "einstein" or "string"')
    forms = {}
    if 'C0' in spec and 'F1' in spec:
        raise ValueError('give C0 or F1, not both')
    forms['F1'] = d(_parse(spec['C0'], flocal)) if 'C0' in spec else Form.of(_parse(spec.get('F1', 0), flocal))
    for k in ('H', 'F3'):
        forms[k] = Form.of(_parse(spec.get(k, 0), flocal))
    if 'F5' in spec and 'F5_electric' in spec:
        raise ValueError('give F5 or F5_electric, not both')
    f5_full = 'F5' in spec
    forms['F5'] = Form.of(_parse(spec.get('F5', spec.get('F5_electric', 0)), flocal))
    for k, deg in (('F1', 1), ('H', 3), ('F3', 3), ('F5', 5)):
        if forms[k].c and forms[k].deg != deg:
            raise ValueError(f'{k} should be a {deg}-form, got a {forms[k].deg}-form')
    return dict(name=spec.get('name', '?'), X=X, P=P, params=params, coords=coords, g=g, phi=phi,
                forms=forms, f5_full=f5_full, orientation=spec.get('orientation', 'either'),
                expect=spec.get('expect', 'pass'))


# ---------------------------------------------------------------- numerical forms at a point
def blocks_of(g):
    """Connected components of the graph i ~ j iff g_ij != 0; g^{-1} has the same block structure."""
    parent = list(range(N))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for a in range(N):
        for b in range(a + 1, N):
            if g[a, b] != 0:
                parent[find(a)] = find(b)
    roots = {}
    for i in range(N):
        roots.setdefault(find(i), []).append(i)
    blist = list(roots.values())
    which = {i: k for k, bl in enumerate(blist) for i in bl}
    return blist, which


class Geo:
    def __init__(self, G, blocks):
        self.G = G
        Gm = mp.matrix(G)
        self.detg = mp.det(Gm)
        if self.detg >= 0:
            raise ValueError('metric is not Lorentzian at this point (det g >= 0)')
        gi = Gm ** -1
        blist, which = blocks
        self.gi = [[gi[a, b] if which[a] == which[b] else mp.mpf(0) for b in range(N)] for a in range(N)]
        self.sq = mp.sqrt(-self.detg)
        self.blist, self.which = blist, which

    def raise_(self, F):
        out = {}
        for J, v in F.items():
            if v == 0:
                continue
            groups = {}
            for j in J:
                groups.setdefault(self.which[j], []).append(j)
            choices = [itertools.combinations(self.blist[b], len(js)) for b, js in groups.items()]
            for combo in itertools.product(*choices):
                I = tuple(sorted(sum(combo, ())))
                m = mp.matrix([[self.gi[i][j] for j in J] for i in I])
                out[I] = out.get(I, 0) + mp.det(m) * v
        return out

    def star(self, F, sigma):
        out = {}
        for Nn, v in self.raise_(F).items():
            M = tuple(i for i in range(N) if i not in Nn)
            out[M] = out.get(M, 0) + sigma * self.sq * perm_sign(Nn + M) * v
        return out

    def square(self, F, p):          # F_{M1..Mp} F^{M1..Mp}
        Fu = self.raise_(F)
        return math.factorial(p) * sum(v * Fu.get(I, 0) for I, v in F.items())

    def contract(self, F, p):        # C[M][N] = F_{M P..} F_N^{P..}
        io = [interior(F, m) for m in range(N)]
        up = [self.raise_(f) for f in io]
        f = math.factorial(p - 1)
        return [[f * sum(v * up[b].get(K, 0) for K, v in io[a].items()) for b in range(N)] for a in range(N)]


def interior(F, m):
    out = {}
    for I, v in F.items():
        if m in I:
            pos = I.index(m)
            out[I[:pos] + I[pos + 1:]] = (-1) ** pos * v
    return out


def wedge(A, B):
    out = {}
    for I, a in A.items():
        for J, b in B.items():
            if set(I) & set(J):
                continue
            K = I + J
            Ks = tuple(sorted(K))
            out[Ks] = out.get(Ks, 0) + perm_sign(K) * a * b
    return out


def add(*Fs):
    out = {}
    for F in Fs:
        for k, v in F.items():
            out[k] = out.get(k, 0) + v
    return out


def scale(s, F):
    return {k: s * v for k, v in F.items()}


# ---------------------------------------------------------------- the check
class Compiled:
    """Lambdified metric (with exact first and second derivatives), dilaton and form components."""

    def __init__(self, sol):
        X, Ps = sol['X'], list(sol['P'].values())
        args = X + Ps
        lam = lambda e: sp.lambdify(args, e, modules='mpmath')
        g = sol['g']
        self.blocks = blocks_of(g)
        self.g = {(a, b): lam(g[a, b]) for a in range(N) for b in range(a, N) if g[a, b] != 0}
        self.dg, self.ddg = {}, {}
        for (a, b) in self.g:
            for c in range(N):
                e1 = sp.diff(g[a, b], X[c])
                if e1 == 0:
                    continue
                self.dg[(a, b, c)] = lam(e1)
                for dd in range(c, N):
                    e2 = sp.diff(e1, X[dd])
                    if e2 != 0:
                        self.ddg[(a, b, c, dd)] = lam(e2)
        phi = sol['phi']
        self.phi = lam(phi)
        self.dphi = {c: lam(sp.diff(phi, X[c])) for c in range(N) if sp.diff(phi, X[c]) != 0}
        self.ddphi = {(c, dd): lam(sp.diff(phi, X[c], X[dd])) for c in range(N) for dd in range(c, N)
                      if sp.diff(phi, X[c], X[dd]) != 0}
        self.forms = {k: {I: lam(v) for I, v in sol['forms'][k].c.items()} for k in FORM_KEYS}
        self.f5_full = sol['f5_full']
        free = set(g.free_symbols) | phi.free_symbols
        for k in FORM_KEYS:
            for v in sol['forms'][k].c.values():
                free |= v.free_symbols
        self.active = [i for i in range(N) if X[i] in free]

    def metric(self, x, p):
        G = [[mp.mpf(0)] * N for _ in range(N)]
        for (a, b), f in self.g.items():
            G[a][b] = G[b][a] = mp.mpmathify(f(*x, *p))
        return G

    def bundle(self, x, p, sigma):
        """All forms needed for the first-order equations, at the point x."""
        geo = Geo(self.metric(x, p), self.blocks)
        ph = mp.mpmathify(self.phi(*x, *p))
        F = {k: {I: mp.mpmathify(f(*x, *p)) for I, f in self.forms[k].items()} for k in FORM_KEYS}
        if not self.f5_full:
            F['F5'] = add(F['F5'], geo.star(F['F5'], sigma))
        s3 = geo.star(F['F3'], sigma)
        B = dict(F)
        B['sF3'] = s3
        B['X1'] = scale(mp.exp(2 * ph), geo.star(F['F1'], sigma))
        B['X3'] = scale(mp.exp(ph), s3)
        B['XH'] = scale(mp.exp(-ph), geo.star(F['H'], sigma))
        return B, geo, ph


def ext_d(fun, x, active):
    """Exterior derivative at x of the form-valued function fun, by central differences."""
    out = {}
    h = mp.mpf(10) ** STEP_EXP
    for c in active:
        acc = {}
        for k, w in stencil():
            y = list(x); y[c] += k * h
            for K, v in fun(y).items():
                acc[K] = acc.get(K, 0) + w * v / h
        for K, v in acc.items():
            if c in K:
                continue
            s = (-1) ** sum(1 for kk in K if kk < c)
            I = tuple(sorted((c,) + K))
            out[I] = out.get(I, 0) + s * v
    return out


def residual(*terms):
    """Max |sum of terms| over components, and the size of the largest single term."""
    tot = add(*terms)
    res = max([abs(v) for v in tot.values()] or [mp.mpf(0)])
    size = max([abs(v) for t in terms for v in t.values()] or [mp.mpf(0)])
    return res, size


def check_point(cmp, x, p, sigma):
    """Residuals {equation: (max residual, size of largest term)} at one point."""
    R = range(N)
    B, geo, ph = cmp.bundle(x, p, sigma)
    G, gi = geo.G, geo.gi
    # exact metric derivatives -> Christoffels -> Ricci (index layout of zoo/check.py)
    dG = [[[mp.mpf(0)] * N for _ in R] for _ in R]
    ddG = [[[[mp.mpf(0)] * N for _ in R] for _ in R] for _ in R]
    for (a, b, c), f in cmp.dg.items():
        dG[a][b][c] = dG[b][a][c] = mp.mpmathify(f(*x, *p))
    for (a, b, c, dd), f in cmp.ddg.items():
        v = mp.mpmathify(f(*x, *p))
        ddG[a][b][c][dd] = ddG[b][a][c][dd] = ddG[a][b][dd][c] = ddG[b][a][dd][c] = v   # d_dd d_c g_ab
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
    dph = [mp.mpmathify(cmp.dphi[c](*x, *p)) if c in cmp.dphi else mp.mpf(0) for c in R]
    ddph = [[mp.mpf(0)] * N for _ in R]
    for (c, dd), f in cmp.ddphi.items():
        ddph[c][dd] = ddph[dd][c] = mp.mpmathify(f(*x, *p))
    F1, H, F3, F5 = B['F1'], B['H'], B['F3'], B['F5']
    f1 = [F1.get((m,), mp.mpf(0)) for m in R]
    CH, C3, C5 = geo.contract(H, 3), geo.contract(F3, 3), geo.contract(F5, 5)
    H2, F32 = geo.square(H, 3), geo.square(F3, 3)
    F12 = sum(gi[a][b] * f1[a] * f1[b] for a in R for b in R)
    e, em = mp.exp(ph), mp.exp(-ph)
    T = [[dph[a] * dph[b] / 2 + e * e * f1[a] * f1[b] / 2 + C5[a][b] / 96
          + em / 4 * (CH[a][b] - G[a][b] * H2 / 12) + e / 4 * (C3[a][b] - G[a][b] * F32 / 12) for b in R] for a in R]
    out = {}
    out['Einstein'] = residual({(a, b): Ric[a][b] for a in R for b in R}, {(a, b): -T[a][b] for a in R for b in R})
    box = sum(gi[a][b] * (ddph[a][b] - sum(Gam[k][a][b] * dph[k] for k in R)) for a in R for b in R)
    out['dilaton'] = residual({(): box}, {(): -e * e * F12}, {(): em * H2 / 12}, {(): -e * F32 / 12})
    # first-order equations by finite differences of the starred forms
    act = cmp.active
    memo = {}
    def at(y):
        key = tuple(y)
        if key not in memo:
            memo[key] = cmp.bundle(y, p, sigma)[0]
        return memo[key]
    dd_ = {k: ext_d(lambda y, k=k: at(y)[k], x, act) for k in ('X1', 'X3', 'XH', 'F1', 'H', 'F3', 'F5')}
    out['axion'] = residual(dd_['X1'], scale(e, wedge(H, B['sF3'])))
    out['F3 equation'] = residual(dd_['X3'], scale(-1, wedge(F5, H)))
    out['H equation'] = residual(dd_['XH'], scale(-e, wedge(F1, B['sF3'])), wedge(F5, F3))
    out['Bianchi dF1'] = residual(dd_['F1'])
    out['Bianchi dH'] = residual(dd_['H'])
    out['Bianchi dF3'] = residual(dd_['F3'], wedge(F1, H))
    out['Bianchi dF5'] = residual(dd_['F5'], scale(-1, wedge(H, F3)))
    if cmp.f5_full:
        out['self-duality'] = residual(F5, scale(-1, geo.star(F5, sigma)))
    return out


def _draw(rng, spec):
    if isinstance(spec, (list, tuple)):
        lo, hi = (sp.nsimplify(v, rational=True) for v in spec)
        return lo + (hi - lo) * sp.Rational(rng.randint(1, 999), 1000)
    return sp.nsimplify(spec, rational=True)


def check_solution(sol, nparam=2, npts=2, seed=7, verbose=False):
    """Worst normalised residual per equation and orientation: {sigma: {eq: (res, size)}}."""
    with mp.workdps(DPS):
        cmp = Compiled(sol)
        rng = random.Random(seed)
        worst = {1: {}, -1: {}}
        for _ in range(nparam):
            p = [mp.mpf(sp.N(_draw(rng, v), DPS + 10)) for v in sol['params'].values()]
            for _ in range(npts):
                x = [mp.mpf(sp.N(_draw(rng, c['range']), DPS + 10)) for c in sol['coords']]
                for sigma in (1, -1):
                    r = check_point(cmp, x, p, sigma)
                    for k, (res, size) in r.items():
                        old = worst[sigma].get(k)
                        if old is None or res / max(1, size) > old[0] / max(1, old[1]):
                            worst[sigma][k] = (res, size)
                    if verbose:
                        print(f'  point done, sigma={sigma:+d}', flush=True)
        return worst


def passes(eqs):
    return all(res <= TOL * max(1, size) for res, size in eqs.values())


def load_json(path):
    """A file holds one solution object, a list of them, or {"solutions": [...]}."""
    data = json.load(open(path))
    if isinstance(data, dict) and 'solutions' in data:
        data = data['solutions']
    if isinstance(data, dict):
        data = [data]
    return data
