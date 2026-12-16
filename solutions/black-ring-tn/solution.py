"""Supersymmetric black ring in Taub-NUT (Gibbons-Hawking base H = h0 + 1/r); M fixed by regularity (zoo.gh).

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2.5', '3.5'), ph: rr(0, 6), ps: rr(0, 12)}

PARAMS = {'h0': rr('0.2', 2), 'q': rr('0.3', 2), 'Q': rr('1.5', 4), 'd': rr('0.3', 2)}

def data(p):
    h0, q, Q, d = p['h0'], p['q'], p['Q'], p['d']
    m0 = 3 * q / (4 * (1 + h0 * d))
    return {'centres': [0, d], 'H': (h0, [1, 0]), 'K': (0, [0, -q / 2]), 'L': (1, [0, (Q - q**2) / 4]),
            'M': (m0, [0, -m0 * d])}

def build(p):
    d, _ = gh.regular_data(data(p))
    return gh.build(d)

def extra(Rn):
    """Regularity: no Dirac-Misner strings, and mu = 0 at infinity and at smooth centres."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
