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
exact (symbolic) derivatives of the metric and dilaton, or, for large metrics ("derivatives": "numeric", or
automatically above AUTO_NUMERIC_OPS operations), from nested central differences at 170 digits;
exterior derivatives of forms (including the starred forms, whose components involve the metric) are taken
by 4th-order central differences with step 1e-30 in 120-digit arithmetic, so the truncation error is far
below the pass threshold. Functions defined by ODEs are solved by Gragg-Bulirsch-Stoer extrapolation to the
working precision (class ODEs, gbs_integrate). A solution passes if every component of every equation is
below TOL * max(1, size of the largest term in that equation).
"""
import itertools, json, math, random
import mpmath as mp
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, rationalize

N = 10
TOL = mp.mpf(10) ** -30
DPS = 120
DPS_NUMERIC = 170   # working precision when the curvature is taken by finite differences
FD_STEPS = (-45, -22)   # inner and outer steps 10**k for numerical second derivatives
AUTO_NUMERIC_OPS = 3000   # 'auto' switches to numerical curvature above this many operations in g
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
    # functions of one coordinate defined by first-order ODE systems: f' = rhs(x, f, ...)
    systems = []
    for sysd in spec.get('odes', []):
        var = sysd['variable']
        if var not in names:
            raise ValueError(f'ODE variable {var} is not a coordinate')
        xv = X[names.index(var)]
        funcs = {}
        for fn in sysd['equations']:
            if fn in base or fn in flocal:
                raise ValueError(f'ODE unknown {fn} clashes with another name')
            funcs[fn] = sp.Function(fn)(xv)
        base.update(funcs); flocal.update(funcs)
        systems.append(dict(var=names.index(var), xv=xv, names=list(funcs), funcs=list(funcs.values()), spec=sysd))
    for k, v in spec.get('definitions', {}).items():   # in order; may be functions or forms
        val = _parse(v, flocal)
        flocal[k] = val
        if not isinstance(val, Form):
            base[k] = val
    for sy in systems:
        sd = sy['spec']
        sy['rhs'] = [_parse(sd['equations'][n], base) for n in sy['names']]
        ini = sd['initial']
        sy['x0'] = _parse(ini['at'], base)
        sy['y0'] = [_parse(ini['values'][n], base) for n in sy['names']]
        for e in [sy['x0']] + sy['y0']:
            if e.free_symbols - set(P.values()):
                raise ValueError('ODE initial data may depend only on parameters')
    # metric: line element in commuting differentials dX, or an explicit matrix
    if isinstance(spec['metric'], list):
        g = sp.Matrix([[_parse(e, base) for e in row] for row in spec['metric']])
    else:
        dX = [sp.Symbol('_d_' + n) for n in names]
        mlocal = dict(base); mlocal.update({'d' + n: s for n, s in zip(names, dX)})
        # one-form definitions (e.g. vielbeins g1..g5) can be used in the line element: re-read them
        # with commuting differentials, where they become linear expressions in the dX
        for k, v in spec.get('definitions', {}).items():
            if isinstance(flocal.get(k), Form) and flocal[k].deg == 1:
                mlocal[k] = _parse(v, mlocal)
        ds2 = _parse(spec['metric'], mlocal)
        # quadratic in the dX iff it vanishes at dX = 0 and all third dX-derivatives vanish (exact test;
        # expanding the whole line element and subtracting can fail to cancel for large expressions)
        zero = {s_: 0 for s_ in dX}
        if (ds2.xreplace(zero) != 0 and sp.simplify(ds2.xreplace(zero)) != 0) or any(
                sp.diff(ds2, dX[a], dX[b], dX[c]) != 0
                for a in range(N) for b in range(a, N) for c in range(b, N) if ds2.has(dX[a], dX[b], dX[c])):
            raise ValueError('metric is not a quadratic form in the coordinate differentials')
        g = sp.zeros(N)
        for a in range(N):
            for b in range(a, N):
                g[a, b] = g[b, a] = sp.diff(ds2, dX[a], dX[b]) / 2   # ds2 = g_ab dX^a dX^b, summed over all a, b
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
    deriv = spec.get('derivatives', 'auto')
    if deriv not in ('auto', 'exact', 'numeric'):
        raise ValueError('derivatives must be "auto", "exact" or "numeric"')
    return dict(name=spec.get('name', '?'), X=X, P=P, params=params, coords=coords, g=g, phi=phi,
                forms=forms, f5_full=f5_full, orientation=spec.get('orientation', 'either'),
                expect=spec.get('expect', 'pass'), odes=systems, derivatives=deriv, flocal=flocal)


# ---------------------------------------------------------------- ODE-defined functions
class ODEs:
    """Functions defined by first-order ODE systems.

    Symbolically, every derivative of an unknown is replaced using the ODE itself (f' = rhs, f'' = d rhs/dx
    with f' replaced again, ...), and each unknown f(x) by a placeholder symbol, so exact derivatives of the
    metric stay exact. Numerically, each system is integrated by Gragg-Bulirsch-Stoer extrapolation
    (gbs_integrate) to the working precision, from the nearest point where the solution is already known,
    so values at finite-difference stencil points cost a single short step."""

    def __init__(self, systems, params):
        self.sys = systems
        self.Y = []
        self.sym = {}
        for sy in systems:
            sy['ysyms'] = [sp.Symbol('_ode_' + n) for n in sy['names']]
            self.Y += sy['ysyms']
            self.sym.update(dict(zip(sy['funcs'], sy['ysyms'])))
        self.params = params
        self._D = {}
        self._solvers = {}
        for sy in systems:
            sy['rhs_red'] = [self.reduce(r) for r in sy['rhs']]
            sy['F'] = sp.lambdify([sy['xv']] + sy['ysyms'] + params, sy['rhs_red'], modules='mpmath')
            sy['ini'] = sp.lambdify(params, [sy['x0']] + sy['y0'], modules='mpmath')

    def _sys_of(self, f):
        for sy in self.sys:
            if f in sy['funcs']:
                return sy
        return None

    def _deriv(self, f, k):
        """k-th derivative of the unknown f, as an expression in x, the unknowns and parameters."""
        key = (f, k)
        if key not in self._D:
            sy = self._sys_of(f)
            if k == 1:
                e = sy['rhs'][sy['funcs'].index(f)]
            else:
                e = sp.diff(self._deriv(f, k - 1), sy['xv'])
            self._D[key] = self._replace_derivs(e)
        return self._D[key]

    def _replace_derivs(self, e):
        for _ in range(50):
            ders = [dv for dv in e.atoms(sp.Derivative) if dv.expr in self.sym]
            if not ders:
                return e
            rep = {}
            for dv in ders:
                vs = dict(dv.variable_count)
                sy = self._sys_of(dv.expr)
                if set(vs) != {sy['xv']}:
                    rep[dv] = 0
                else:
                    rep[dv] = self._deriv(dv.expr, vs[sy['xv']])
            e = e.xreplace(rep)
        raise ValueError('could not eliminate derivatives of ODE unknowns')

    def reduce(self, e):
        e = sp.sympify(e)
        if not self.sys:
            return e
        return self._replace_derivs(e).xreplace(self.sym)

    def values(self, x, p):
        """Values of all unknowns at the point x (coordinates) for parameter values p."""
        out = []
        key = tuple(p)
        for k, sy in enumerate(self.sys):
            sk = (k, key)
            if sk not in self._solvers:
                vals = [mp.mpmathify(v) for v in sy['ini'](*p)]
                F = lambda xx, yy, sy=sy: [mp.mpmathify(v) for v in sy['F'](xx, *yy, *p)]
                self._solvers[sk] = (F, {vals[0]: vals[1:]})      # known points x -> y(x)
            F, known = self._solvers[sk]
            xv = x[sy['var']]
            if xv not in known:
                xs = min(known, key=lambda k: abs(k - xv))       # start from the nearest known point
                known[xv] = gbs_integrate(F, xs, known[xs], xv)
            out += list(known[xv])
        return out


def _midpoint(F, x, y, H, n):
    """Gragg's modified midpoint rule with n substeps, with the final smoothing step."""
    h = H / n
    z0 = list(y)
    f0 = F(x, z0)
    z1 = [a + h * b for a, b in zip(z0, f0)]
    for m in range(1, n):
        fm = F(x + m * h, z1)
        z0, z1 = z1, [a + 2 * h * b for a, b in zip(z0, fm)]
    fn = F(x + H, z1)
    return [(a + b + h * c) / 2 for a, b, c in zip(z1, z0, fn)]


def gbs_step(F, x, y, H, tol, kmax=48):
    """One Bulirsch-Stoer step: modified-midpoint solutions with n = 2, 4, 6, ... substeps, extrapolated
    to zero step size in h^2 (Neville). Returns y(x + H), or None if not converged within kmax levels."""
    ns, T = [], []
    for j in range(1, kmax + 1):
        n = 2 * j
        ns.append(n)
        row = [_midpoint(F, x, y, H, n)]
        for k in range(1, j):
            fac = (mp.mpf(ns[-1]) / ns[-1 - k]) ** 2 - 1
            row.append([a + (a - b) / fac for a, b in zip(row[k - 1], T[-1][k - 1])])
        T.append(row)
        if j >= 3:
            err = max(abs(a - b) for a, b in zip(row[-1], T[-2][-1]))
            scale = max([abs(a) for a in row[-1]] + [mp.mpf(1)])
            if err <= tol * scale:
                return row[-1]
    return None


def gbs_integrate(F, x0, y0, x1, H0=mp.mpf(1) / 4):
    """Integrate y' = F(x, y) from (x0, y0) to x1 to the working precision, with step control: steps are
    halved until a Bulirsch-Stoer step converges, and grown again after successes. Works in either
    direction. Uses 20 guard digits."""
    with mp.workdps(mp.mp.dps + 20):
        tol = mp.mpf(10) ** (-(mp.mp.dps - 15))
        x, y = mp.mpf(x0), [mp.mpf(v) for v in y0]
        x1 = mp.mpf(x1)
        H = min(abs(H0), abs(x1 - x)) * mp.sign(x1 - x)
        while x != x1:
            if abs(H) > abs(x1 - x):
                H = x1 - x
            ynew = gbs_step(F, x, y, H, tol)
            if ynew is None:
                H /= 2
                if abs(H) < mp.mpf(10) ** (-(mp.mp.dps // 2)):
                    raise ValueError(f'ODE integration failed near x = {mp.nstr(x, 8)} (singular point?)')
                continue
            x, y = x + H, ynew
            H *= mp.mpf(3) / 2
    return [+v for v in y]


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
                out[I] = out.get(I, 0) + det_small([[self.gi[i][j] for j in J] for i in I]) * v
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


def det_small(A):
    """Determinant of a small square matrix (list of lists) by Gaussian elimination with partial pivoting.
    (mpmath's det fails on some exactly singular matrices, which occur as minors of the inverse metric.)"""
    A = [list(r) for r in A]
    n = len(A)
    det = mp.mpf(1)
    for j in range(n):
        piv = max(range(j, n), key=lambda i: abs(A[i][j]))
        if A[piv][j] == 0:
            return mp.mpf(0)
        if piv != j:
            A[j], A[piv] = A[piv], A[j]
            det = -det
        det *= A[j][j]
        for i in range(j + 1, n):
            f = A[i][j] / A[j][j]
            if f:
                for k in range(j + 1, n):
                    A[i][k] -= f * A[j][k]
    return det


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
        self.ode = ODEs(sol['odes'], Ps)
        args = X + Ps + self.ode.Y
        lam = lambda e: sp.lambdify(args, self.ode.reduce(e), modules='mpmath')
        g = sol['g']
        mode = sol['derivatives']
        if mode == 'auto':
            ops = sum(sp.count_ops(g[a, b]) for a in range(N) for b in range(a, N) if g[a, b] != 0)
            mode = 'numeric' if ops > AUTO_NUMERIC_OPS else 'exact'
        self.numeric = mode == 'numeric'
        self.blocks = blocks_of(g)
        self.g = {(a, b): lam(g[a, b]) for a in range(N) for b in range(a, N) if g[a, b] != 0}
        self.dg, self.ddg = {}, {}
        phi = sol['phi']
        self.phi = lam(phi)
        self.dphi, self.ddphi = {}, {}
        if not self.numeric:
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

    def ev(self, f, x, p, ys=None):
        """Evaluate a compiled function at the point x (ODE unknowns solved there unless given)."""
        if ys is None:
            ys = self.ode.values(x, p) if self.ode.sys else []
        return mp.mpmathify(f(*x, *p, *ys))

    def metric(self, x, p):
        ys = self.ode.values(x, p) if self.ode.sys else []
        G = [[mp.mpf(0)] * N for _ in range(N)]
        for (a, b), f in self.g.items():
            G[a][b] = G[b][a] = self.ev(f, x, p, ys)
        return G

    def bundle(self, x, p, sigma):
        """All forms needed for the first-order equations, at the point x."""
        geo = Geo(self.metric(x, p), self.blocks)
        ys = self.ode.values(x, p) if self.ode.sys else []
        ph = self.ev(self.phi, x, p, ys)
        F = {k: {I: self.ev(f, x, p, ys) for I, f in self.forms[k].items()} for k in FORM_KEYS}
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


def exact_derivs(cmp, x, p):
    """dG[a][b][c] = d_c g_ab, ddG[a][b][c][d] = d_c d_d g_ab, and the same for phi, from exact derivatives."""
    R = range(N)
    ys = cmp.ode.values(x, p) if cmp.ode.sys else []
    dG = [[[mp.mpf(0)] * N for _ in R] for _ in R]
    ddG = [[[[mp.mpf(0)] * N for _ in R] for _ in R] for _ in R]
    for (a, b, c), f in cmp.dg.items():
        dG[a][b][c] = dG[b][a][c] = cmp.ev(f, x, p, ys)
    for (a, b, c, dd), f in cmp.ddg.items():
        v = cmp.ev(f, x, p, ys)
        ddG[a][b][c][dd] = ddG[b][a][c][dd] = ddG[a][b][dd][c] = ddG[b][a][dd][c] = v
    dph = [cmp.ev(cmp.dphi[c], x, p, ys) if c in cmp.dphi else mp.mpf(0) for c in R]
    ddph = [[mp.mpf(0)] * N for _ in R]
    for (c, dd), f in cmp.ddphi.items():
        ddph[c][dd] = ddph[dd][c] = cmp.ev(f, x, p, ys)
    return dG, ddG, dph, ddph


def numeric_derivs(cmp, x, p):
    """The same as exact_derivs, by nested 4th-order central differences: inner step 10**FD_STEPS[0],
    outer 10**FD_STEPS[1], in DPS_NUMERIC-digit arithmetic (truncation ~1e-88, round-off ~1e-100)."""
    R = range(N)
    h1, h2 = (mp.mpf(10) ** k for k in FD_STEPS)
    act = cmp.active
    def vals(y):     # metric (upper triangle as flat list) and phi at y
        G = cmp.metric(y, p)
        ys = cmp.ode.values(y, p) if cmp.ode.sys else []
        return [G[a][b] for a in R for b in R] + [cmp.ev(cmp.phi, y, p, ys)]
    def first(y, h):
        out = {}
        for c in act:
            acc = None
            for k, w in stencil():
                z = list(y); z[c] += k * h
                v = [w * u / h for u in vals(z)]
                acc = v if acc is None else [s + t for s, t in zip(acc, v)]
            out[c] = acc
        return out
    d1 = first(x, h1)
    d2 = {}
    for e in act:
        acc = None
        for k, w in stencil():
            z = list(x); z[e] += k * h2
            fz = first(z, h1)
            v = {c: [w * u / h2 for u in fz[c]] for c in act}
            acc = v if acc is None else {c: [s + t for s, t in zip(acc[c], v[c])] for c in act}
        d2[e] = acc
    zero = mp.mpf(0)
    dG = [[[d1[c][a * N + b] if c in d1 else zero for c in R] for b in R] for a in R]
    ddG = [[[[(d2[dd][c][a * N + b] + d2[c][dd][a * N + b]) / 2 if (c in d1 and dd in d1) else zero
              for dd in R] for c in R] for b in R] for a in R]
    dph = [d1[c][N * N] if c in d1 else zero for c in R]
    ddph = [[(d2[dd][c][N * N] + d2[c][dd][N * N]) / 2 if (c in d1 and dd in d1) else zero for dd in R] for c in R]
    return dG, ddG, dph, ddph


def check_point(cmp, x, p, sigma):
    """Residuals {equation: (max residual, size of largest term)} at one point."""
    R = range(N)
    B, geo, ph = cmp.bundle(x, p, sigma)
    G, gi = geo.G, geo.gi
    # exact metric derivatives -> Christoffels -> Ricci (index layout of zoo/check.py)
    if cmp.numeric:
        dG, ddG, dph, ddph = numeric_derivs(cmp, x, p)
    else:
        dG, ddG, dph, ddph = exact_derivs(cmp, x, p)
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
    dps = DPS_NUMERIC if sol['derivatives'] == 'numeric' else DPS
    with mp.workdps(dps):
        cmp = Compiled(sol)
        if cmp.numeric and dps < DPS_NUMERIC:      # 'auto' chose numerical curvature
            return check_solution(dict(sol, derivatives='numeric'), nparam, npts, seed, verbose)
        rng = random.Random(seed)
        worst = {1: {}, -1: {}}
        for _ in range(nparam):
            p = [mp.mpf(sp.N(_draw(rng, v), dps + 10)) for v in sol['params'].values()]
            for _ in range(npts):
                x = [mp.mpf(sp.N(_draw(rng, c['range']), dps + 10)) for c in sol['coords']]
                for sigma in (1, -1):
                    r = check_point(cmp, x, p, sigma)
                    for k, (res, size) in r.items():
                        old = worst[sigma].get(k)
                        if old is None or res / max(1, size) > old[0] / max(1, old[1]):
                            worst[sigma][k] = (res, size)
                    if verbose:
                        print(f'  point done, sigma={sigma:+d}', flush=True)
        worst['mode'] = 'numeric' if cmp.numeric else 'exact'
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
