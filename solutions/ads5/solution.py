"""AdS5 in global coordinates (gauged theory).

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'ell': rr('0.5', 3)}
COORDS = {r: rr('0.2', 5), **ANGLES}

def build(p):
    l = p['ell']
    g = sp.zeros(5)
    g[0, 0] = -(1 + r**2 / l**2)
    g[1:, 1:] = flat_euler()
    g[1, 1] = 1 / (1 + r**2 / l**2)
    return [t, r, th, ph, ps], g, [0] * 5, l
