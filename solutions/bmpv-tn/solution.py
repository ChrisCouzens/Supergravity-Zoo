"""BMPV black hole at the nut of Taub-NUT (Gibbons-Hawking base H = h0 + 1/r), with M = m H.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2.5', '3.5'), ph: rr(0, 6), ps: rr(0, 12)}

PARAMS = {'h0': rr('0.2', 2), 'l': rr('0.3', 2), 'm': rr(-1, 1)}

def data(p):
    h0, l, m = p['h0'], p['l'], p['m']
    return {'centres': [0], 'H': (h0, [1]), 'K': (0, [0]), 'L': (1, [l]), 'M': (h0 * m, [m])}

def build(p):
    d, _ = gh.regular_data(data(p), horizons=(0,))
    return gh.build(d)

def extra(Rn):
    """Regularity: no Dirac-Misner strings, and mu = 0 at infinity and at smooth centres."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p), horizons=(0,))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
