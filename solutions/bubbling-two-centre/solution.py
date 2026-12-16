"""Smooth two-centre bubbling solution: Gibbons-Hawking charges 3 and -2, both centres smooth.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2.5', '3.5'), ph: rr(0, 6), ps: rr(0, 12)}

PARAMS = {'k1': rr('0.5', 3), 'k2': rr('0.5', 3)}

def data(p):
    k1, k2 = p['k1'], p['k2']
    a = (2 * k1 + 3 * k2)**2 / 108                                              # bubble equation
    return {'centres': [0, a], 'H': (0, [3, -2]), 'K': (0, [k1, k2]), 'L': (1, [-k1**2 / 3, k2**2 / 2]),
            'M': (-R_(3, 2) * (k1 + k2), [k1**3 / 18, k2**3 / 8])}

def build(p):
    d, _ = gh.regular_data(data(p))
    return gh.build(d)

def extra(Rn):
    """Regularity: no Dirac-Misner strings, and mu = 0 at infinity and at smooth centres."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
