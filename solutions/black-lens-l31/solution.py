"""Supersymmetric black lens with L(3,1) horizon (Tomizawa-Nozawa family), Gibbons-Hawking form:
H = 3/r_1 - 1/r_2 - 1/r_3, horizon at r_1 = 0, smooth centres at z_2 < z_3 whose positions are fixed by
the two bubble equations (solved numerically for each parameter draw).

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
import mpmath as mp
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2', '4'), ph: rr(0, 6), ps: rr(0, 12)}
PARAMS = {'k1': rr('1.70', '1.80'), 'k2': rr('2.20', '2.30'), 'k3': rr('2.45', '2.55'), 'l1': rr('2.70', '2.80')}

def _data(k1, k2, k3, l1, z2, z3):
    return {'centres': [0, z2, z3], 'H': (0, [3, -1, -1]), 'K': (0, [k1, k2, k3]), 'L': (1, [l1, k2**2, k3**2]),
            'M': (-R_(3, 2) * (k1 + k2 + k3), [0, k2**3 / 2, k3**3 / 2])}

_b2, _b3 = sp.Symbol('b2', positive=True), sp.Symbol('b3', positive=True)

def data(p):
    k1, k2, k3, l1 = p['k1'], p['k2'], p['k3'], p['l1']
    conds, _ = gh.regularity(_data(k1, k2, k3, l1, _b2, _b2 + _b3), horizons=(0,))
    conds = [c for c in conds if sp.simplify(c) != 0][-2:]            # the two bubble equations
    fn = sp.lambdify((_b2, _b3), conds, 'mpmath')
    with mp.workdps(60):
        x, y = mp.findroot(lambda a, b: fn(a, b), (mp.mpf('1.6'), mp.mpf('0.58')))
    return _data(k1, k2, k3, l1, sp.Float(x, 60), sp.Float(x + y, 60))

def build(p):
    d, _ = gh.regular_data(data(p), horizons=(0,))
    return gh.build(d)

def extra(Rn):
    """All regularity conditions (axis, infinity, smooth centres) at the solved positions."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p), horizons=(0,))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
