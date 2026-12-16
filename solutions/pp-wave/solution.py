"""Vacuum pp-wave, checked with a sample harmonic profile H.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'a': rr(-2, 2), 'b': rr(-2, 2)}
COORDS = {u: rr(0, 3), v: rr(0, 3), x1: rr(-3, 3), x2: rr(-3, 3), x3: rr(-3, 3)}

def build(p):
    H = sp.sin(p['a'] * u) * (x1**2 - x2**2) + p['b'] * u**2 * x1 * x3
    g = sp.zeros(5)
    g[0, 1] = g[1, 0] = 1; g[0, 0] = -H          # ds^2 = 2 du dv - H du^2 + dx.dx
    g[2, 2] = g[3, 3] = g[4, 4] = 1
    return [u, v, x1, x2, x3], g, [0] * 5, None
