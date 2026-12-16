"""Supersymmetric black lens with L(2,1) horizon (Kunduri-Lucietti), Gibbons-Hawking form.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2.5', '3.5'), ph: rr(0, 6), ps: rr(0, 12)}

PARAMS = {'k0': rr('-3.2', '-2.8'), 'k1': rr('-3.2', '-2.8'), 'l0': rr('0.8', '1.5')}

def data(p):
    k0, k1, l0 = p['k0'], p['k1'], p['l0']
    a1 = (-3 * l0 * k1 + 3 * k0 * k1**2 + 2 * k1**3) / (3 * (k0 + 2 * k1))      # bubble equation
    return {'centres': [0, a1], 'H': (0, [2, -1]), 'K': (0, [k0, k1]), 'L': (1, [l0, k1**2]),
            'M': (-R_(3, 2) * (k0 + k1), [0, k1**3 / 2])}

def build(p):
    d, _ = gh.regular_data(data(p), horizons=(0,))
    return gh.build(d)

def extra(Rn):
    """Regularity: no Dirac-Misner strings, and mu = 0 at infinity and at smooth centres."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p), horizons=(0,))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
