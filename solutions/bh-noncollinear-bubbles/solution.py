"""Black hole with two bubbles in non-collinear position: an explicit member of the class of
supersymmetric black holes with a single axial symmetry (Katona-Lucietti). Gibbons-Hawking base
H = 1/r_0 - 1/r_1 + 1/r_2 with the horizon at the origin and smooth centres off any common axis;
l_0 and k_2 are fixed by the bubble equations (zoo/gh3d.py), solved for each parameter draw.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
import mpmath as mp
from zoo.helpers import *
from zoo import gh3d

FD = True                                     # large expressions: finite-difference EOM check
SAMPLES = {'eom': (1, 2), 'susy': (1, 1)}
X_, Y_, Z_ = gh3d.X3
COORDS = {t: rr(0, 5), X_: rr(-2, 2), Y_: rr(-2, 2), Z_: rr(-1, 3), ps: rr(0, 12)}
PARAMS = {'k0': rr('0.2', '0.3'), 'k1': rr('1.9', '2.1')}
C1 = (R_(1, 2), 0, R_(1, 2)); C2 = (-R_(1, 2), R_(1, 2), 2)
_l0, _k2 = sp.symbols('l0 k2', real=True)

def _data(k0, k1, k2, l0):
    return {'centres': [(0, 0, 0), C1, C2], 'H': (0, [1, -1, 1]), 'K': (0, [k0, k1, k2]),
            'L': (1, [l0, k1**2, -k2**2]), 'M': (-R_(3, 2) * (k0 + k1 + k2), [0, k1**3 / 2, k2**3 / 2])}

def data(p):
    conds = [c for c in gh3d.regularity(_data(p['k0'], p['k1'], _k2, _l0), horizons=(0,)) if sp.simplify(c) != 0]
    fn = sp.lambdify((_l0, _k2), conds[:2], 'mpmath')
    with mp.workdps(60):
        l0, k2 = mp.findroot(lambda a, b: fn(a, b), (mp.mpf('0.98'), mp.mpf('0.28')))
    return _data(p['k0'], p['k1'], sp.Float(k2, 60), sp.Float(l0, 60))

def build(p):
    return gh3d.build(data(p))

def extra(Rn):
    """All regularity conditions: E_k = 0 at every centre, mu -> 0 at infinity, mu = 0 at smooth centres."""
    p = {k: gen(Rn) for k, gen in PARAMS.items()}
    return max([abs(sp.N(c, 50)) for c in gh3d.regularity(data(p), horizons=(0,))] + [0])
