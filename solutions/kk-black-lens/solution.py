"""Supersymmetric Kaluza-Klein black lens (Tomizawa 2018): Gibbons-Hawking base with
H = h0 + 2/r_1 - 1/r_2 (Taub-NUT asymptotics), horizon L(2,1) at r_1 = 0, smooth centre at z_2.
Regularity (zoo/gh.py) fixes m0 and z2 in closed form.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2', '7'), ph: rr(0, 6), ps: rr(0, 12)}
PARAMS = {'h0': rr('0.08', '0.12'), 'k1': rr('-3.1', '-2.9'), 'k2': rr('-3.1', '-2.9'), 'l1': rr('0.8', '1.5')}

def data(p):
    h0, k1, k2, l1 = p['h0'], p['k1'], p['k2'], p['l1']
    z2 = k2 * (3 * k1 * k2 + 2 * k2**2 - 3 * l1) / (-2 * h0 * k2**3 + 3 * k1 + 6 * k2)
    m0 = h0 * k2**3 / 2 - R_(3, 2) * (k1 + k2)
    return {'centres': [0, z2], 'H': (h0, [2, -1]), 'K': (0, [k1, k2]), 'L': (1, [l1, k2**2]), 'M': (m0, [0, k2**3 / 2])}

def build(p):
    d, _ = gh.regular_data(data(p), horizons=(0,))
    return gh.build(d)

def extra(Rn):
    """Regularity: no Dirac-Misner strings and mu = 0 at the smooth centre."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p), horizons=(0,))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
