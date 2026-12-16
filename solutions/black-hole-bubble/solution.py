"""Supersymmetric black hole with an exterior bubble (Kunduri-Lucietti 2014), Gibbons-Hawking form:
H = 1/r - 1/r_1 + 1/r_2, with the horizon at r = 0 and smooth centres at z = a_1, a_2. Here the special
case k_0 = k_2 = 0, where the bubble equations give k_1^2 = 3(a_2 - a_1) and l_0 = a_2 - 2 a_1.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2.5', '4.5'), ph: rr(0, 6), ps: rr(0, 12)}
PARAMS = {'a1': rr('0.25', '0.6'), 'b': rr('1.2', 3), 's': lambda R: R.choice([1, -1])}

def data(p):
    a1, a2 = p['a1'], p['a1'] + p['b']
    k1 = p['s'] * sp.sqrt(3 * (a2 - a1)); l0 = a2 - 2 * a1
    return {'centres': [0, a1, a2], 'H': (0, [1, -1, 1]), 'K': (0, [0, k1, 0]), 'L': (1, [l0, k1**2, 0]),
            'M': (-R_(3, 2) * k1, [0, k1**3 / 2, 0])}

def build(p):
    d, _ = gh.regular_data(data(p), horizons=(0,))
    return gh.build(d)

def extra(Rn):
    """Regularity: no Dirac-Misner strings, and mu = 0 at infinity and at the smooth centres."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p), horizons=(0,))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
