"""Maximally supersymmetric plane wave, in Brinkmann coordinates.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'mu': rr('0.3', 2)}
COORDS = {u: rr(0, 3), v: rr(0, 3), x1: rr(-2, 2), x2: rr(-2, 2), x3: rr(-2, 2)}

def build(p):
    m = p['mu']
    g = sp.zeros(5)
    g[0, 1] = g[1, 0] = -1
    g[0, 0] = -m**2 / 9 * (x1**2 + x2**2 + 4 * x3**2)
    g[2, 2] = g[3, 3] = g[4, 4] = 1
    return [u, v, x1, x2, x3], g, [m / s3 * x3, 0, 0, 0, 0], None
