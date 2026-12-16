"""Multi-centre black holes, checked with two centres in Cartesian coordinates.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'mu1': rr('0.2', 3), 'mu2': rr('0.2', 3), 'd': rr('0.5', 3)}
COORDS = CART

def build(p):
    finv = (1 + p['mu1'] / (x1**2 + x2**2 + x3**2 + x4**2)
              + p['mu2'] / ((x1 - p['d'])**2 + x2**2 + x3**2 + x4**2))
    f = 1 / finv
    return [t, x1, x2, x3, x4], metric_from(f, (0, 0, 0, 0), sp.eye(4)), timelike_A(f, (0, 0, 0, 0)), None
