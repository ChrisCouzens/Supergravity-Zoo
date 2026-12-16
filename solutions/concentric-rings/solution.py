"""Two concentric supersymmetric black rings on a flat base (H = 1/r); M fixed by regularity (zoo.gh).

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *
from zoo import gh

SAMPLES = {'eom': (1, 3), 'susy': (1, 2)}   # expensive: fewer samples
COORDS = {t: rr(0, 5), rho: rr('0.2', 3), gh.Z: rr('-2.5', '3.5'), ph: rr(0, 6), ps: rr(0, 12)}

PARAMS = {'q1': rr('0.3', 2), 'q2': rr('0.3', 2), 'Q1': rr('1.5', 4), 'Q2': rr('1.5', 4), 'd1': rr('0.3', 1), 'd2': rr('0.3', 1)}

def data(p):
    q1, q2, Q1, Q2, d1, d2 = (p[k] for k in ('q1', 'q2', 'Q1', 'Q2', 'd1', 'd2'))
    M1 = (3*Q1*d1*q2 - 3*Q2*d1*q1 - 12*d1*d2*q1 - 3*d1*q1**2*q2 + 3*d1*q1*q2**2) / (16*d2)
    M2 = (-3*Q1*d1*q2 - 3*Q1*d2*q2 + 3*Q2*d1*q1 + 3*Q2*d2*q1 - 12*d1*d2*q2 + 3*d1*q1**2*q2
          - 3*d1*q1*q2**2 - 12*d2**2*q2 + 3*d2*q1**2*q2 - 3*d2*q1*q2**2) / (16*d2)
    return {'centres': [0, d1, d1 + d2], 'H': (0, [1, 0, 0]), 'K': (0, [0, -q1 / 2, -q2 / 2]),
            'L': (1, [0, (Q1 - q1**2) / 4, (Q2 - q2**2) / 4]), 'M': (R_(3, 4) * (q1 + q2), [0, M1, M2])}

def build(p):
    d, _ = gh.regular_data(data(p))
    return gh.build(d)

def extra(Rn):
    """Regularity: no Dirac-Misner strings, and mu = 0 at infinity and at smooth centres."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    conds, _ = gh.regularity(data(p))
    return max([abs(sp.N(c, 50)) for c in conds] + [0])
